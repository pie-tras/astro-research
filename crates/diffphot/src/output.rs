//! Write the run directory described in docs/diffphot-format.md.

use anyhow::{Context, Result};
use arrow::array::{ArrayRef, BooleanArray, Float64Array, Float64Builder, Int32Array, Int64Array, ListBuilder, StringArray};
use arrow::datatypes::{DataType, Field, Schema, SchemaRef};
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use std::path::Path;
use std::sync::Arc;

/// Target row group size for streamed Parquet tables.
pub const ROW_GROUP_ROWS: usize = 1 << 17;

/// Not-a-number is written as null.
pub fn f64s(v: impl IntoIterator<Item = f64>) -> ArrayRef {
    Arc::new(v.into_iter().map(|x| x.is_finite().then_some(x)).collect::<Float64Array>())
}
pub fn i32s(v: impl IntoIterator<Item = i32>) -> ArrayRef {
    Arc::new(Int32Array::from_iter_values(v))
}
pub fn i32_opt(v: impl IntoIterator<Item = Option<i32>>) -> ArrayRef {
    Arc::new(v.into_iter().collect::<Int32Array>())
}
pub fn i64s(v: impl IntoIterator<Item = i64>) -> ArrayRef {
    Arc::new(Int64Array::from_iter_values(v))
}
pub fn i64_opt(v: impl IntoIterator<Item = Option<i64>>) -> ArrayRef {
    Arc::new(v.into_iter().collect::<Int64Array>())
}
pub fn bools(v: impl IntoIterator<Item = bool>) -> ArrayRef {
    Arc::new(v.into_iter().map(Some).collect::<BooleanArray>())
}
pub fn strings(v: impl IntoIterator<Item = Option<String>>) -> ArrayRef {
    Arc::new(v.into_iter().collect::<StringArray>())
}

pub fn f64_lists<'a>(v: impl IntoIterator<Item = &'a [f64]>) -> ArrayRef {
    let mut b = ListBuilder::new(Float64Builder::new());
    for l in v {
        b.values().append_slice(l);
        b.append(true);
    }
    Arc::new(b.finish())
}

pub fn schema(fields: &[(&str, DataType)]) -> SchemaRef {
    Arc::new(Schema::new(fields.iter().map(|(n, t)| Field::new(*n, t.clone(), true)).collect::<Vec<_>>()))
}

fn writer_props(meta: &[(&str, String)], max_row_group_rows: usize) -> Result<WriterProperties> {
    Ok(WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_max_row_group_row_count(Some(max_row_group_rows))
        .set_key_value_metadata(Some(meta.iter().map(|(k, v)| KeyValue::new(k.to_string(), v.clone())).collect()))
        .build())
}

/// Streaming Parquet writer that flushes bounded row groups instead of buffering an entire table in RAM.
pub struct TableWriter {
    writer: ArrowWriter<std::fs::File>,
    schema: SchemaRef,
}

impl TableWriter {
    pub fn create(path: &Path, meta: &[(&str, String)], schema: SchemaRef) -> Result<TableWriter> {
        Self::with_row_group_rows(path, meta, schema, ROW_GROUP_ROWS)
    }

    pub fn with_row_group_rows(path: &Path, meta: &[(&str, String)], schema: SchemaRef, rows: usize) -> Result<TableWriter> {
        let props = writer_props(meta, rows.max(1))?;
        let file = std::fs::File::create(path).with_context(|| path.display().to_string())?;
        let writer = ArrowWriter::try_new(file, schema.clone(), Some(props))?;
        Ok(TableWriter { writer, schema })
    }

    pub fn write(&mut self, columns: Vec<ArrayRef>) -> Result<()> {
        let batch = RecordBatch::try_new(self.schema.clone(), columns)?;
        if batch.num_rows() > 0 {
            self.writer.write(&batch)?;
        }
        Ok(())
    }

    pub fn finish(self) -> Result<()> {
        self.writer.close()?;
        Ok(())
    }
}

pub fn table(path: &Path, meta: &[(&str, String)], columns: Vec<(&str, ArrayRef)>) -> Result<()> {
    let batch = RecordBatch::try_from_iter_with_nullable(columns.into_iter().map(|(n, a)| (n, a, true)))?;
    let props = writer_props(meta, ROW_GROUP_ROWS)?;
    let file = std::fs::File::create(path).with_context(|| path.display().to_string())?;
    let mut w = ArrowWriter::try_new(file, batch.schema(), Some(props))?;
    w.write(&batch)?;
    w.close()?;
    Ok(())
}

/// Identifier from a position: RA and Dec in steps of 1e-5 degrees (0.04 arcsec), cut off and not rounded. Published names such as
/// `RLMC-161216822050645` and every saved run hold these numbers, so the rule must not change.
pub fn position_id(ra: f64, dec: f64) -> i64 {
    let ra_step = ((ra.rem_euclid(360.0) * 1e5) as i64).rem_euclid(36_000_000);
    let dec_step = ((dec + 90.0).clamp(0.0, 180.0) * 1e5) as i64;
    ra_step * 20_000_000 + dec_step
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{Array, AsArray};
    use arrow::datatypes::{Float64Type, Int64Type};
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    #[test]
    fn position_id_keeps_published_numbers() {
        // A star from findings/, whose number rounding would change.
        assert_eq!(position_id(79.93286689060105, -69.34346120146728), 159_865_722_065_653);
        assert_eq!(position_id(-1e-18, -90.0), 0);
        assert_eq!(position_id(360.0, -90.0), 0);
        assert_eq!(position_id(180.0, 90.0), 18_000_000 * 20_000_000 + 18_000_000);
    }

    #[test]
    fn table_writer_streams_multiple_row_groups_and_metadata() {
        let path = std::env::temp_dir().join(format!("diffphot-stream-{}.parquet", std::process::id()));
        let meta = [("format_version", "1".to_string()), ("dataset", "test".to_string())];
        let sc = schema(&[("id", DataType::Int64), ("val", DataType::Float64)]);
        let mut w = TableWriter::with_row_group_rows(&path, &meta, sc, 100).unwrap();
        for chunk in 0..3 {
            let base = chunk * 100;
            w.write(vec![i64s(base..base + 100), f64s((base..base + 100).map(|i| if i == 42 { f64::NAN } else { i as f64 }))])
                .unwrap();
        }
        w.finish().unwrap();

        let builder = ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&path).unwrap()).unwrap();
        assert_eq!(builder.metadata().num_row_groups(), 3);
        let kv = builder.metadata().file_metadata().key_value_metadata().unwrap();
        assert!(kv.iter().any(|k| k.key == "format_version" && k.value.as_deref() == Some("1")));
        let mut got = Vec::new();
        for b in builder.build().unwrap() {
            let b = b.unwrap();
            let ids = b.column(0).as_primitive::<Int64Type>();
            let vals = b.column(1).as_primitive::<Float64Type>();
            for i in 0..b.num_rows() {
                got.push((ids.value(i), vals.is_valid(i).then(|| vals.value(i))));
            }
        }
        std::fs::remove_file(&path).unwrap();
        assert_eq!(got.len(), 300);
        assert_eq!(got[42], (42, None));
        assert_eq!(got[299], (299, Some(299.0)));
    }
}
