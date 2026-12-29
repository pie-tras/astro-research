//! Files of a store: `<table>/<dataset>/<section>.parquet`.

use crate::FORMAT_VERSION;
use crate::column;
use crate::schema::Table;
use anyhow::{Context, Result, ensure};
use arrow::array::{BooleanArray, RecordBatch};
use arrow::compute::filter_record_batch;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReaderBuilder};
use parquet::arrow::{ArrowWriter, ProjectionMask};
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::{WriterProperties, WriterVersion};
use parquet::file::statistics::Statistics;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};

/// What a file says about itself.
#[derive(Clone, Debug, Default)]
pub struct Origin {
    pub dataset: String,
    pub section: String,
    /// Program and version.
    pub software: String,
    /// More key-value metadata, such as `inputs` and `settings`.
    pub more: Vec<(String, String)>,
}

/// Write one file of a table to exactly this path, sorted and checked. Renaming it into place is up to the caller.
pub fn write(path: &Path, table: Table, origin: &Origin, rows: &RecordBatch) -> Result<()> {
    std::fs::write(path, encode(table, origin, rows)?).with_context(|| path.display().to_string())
}

/// The bytes of one file of a table, sorted and checked, for storage that is not a local path.
pub fn encode(table: Table, origin: &Origin, rows: &RecordBatch) -> Result<Vec<u8>> {
    table.check(rows)?;
    let rows = table.sorted(rows)?;
    let mut notes = vec![
        ("format_version".to_string(), FORMAT_VERSION.to_string()),
        ("table".into(), table.name().into()),
        ("dataset".into(), origin.dataset.clone()),
        ("section".into(), origin.section.clone()),
        ("software".into(), origin.software.clone()),
    ];
    notes.extend(origin.more.iter().cloned());
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_writer_version(WriterVersion::PARQUET_1_0)
        // Small groups, so that a few light curves can be read without the rest.
        .set_max_row_group_row_count(Some(1 << 17))
        .set_key_value_metadata(Some(notes.into_iter().map(|(k, v)| KeyValue::new(k, v)).collect()))
        .build();
    let mut w = ArrowWriter::try_new(Vec::new(), rows.schema(), Some(props))?;
    w.write(&rows)?;
    Ok(w.into_inner()?)
}

/// Read some columns of a file. With `only`, keep the rows whose key column is one of the sorted values, and skip the
/// row groups that hold none of them.
pub fn read(path: &Path, table: Table, columns: &[&str], only: Option<(&str, &[i64])>) -> Result<Vec<RecordBatch>> {
    let go = || -> Result<Vec<RecordBatch>> {
        let file = File::open(path)?;
        let meta = ArrowReaderMetadata::load(&file, Default::default())?;
        let notes = meta.metadata().file_metadata().key_value_metadata();
        let note = |k: &str| notes.into_iter().flatten().find(|n| n.key == k).and_then(|n| n.value.clone()).unwrap_or_default();
        ensure!(note("format_version") == FORMAT_VERSION, "format version is '{}', not {FORMAT_VERSION}", note("format_version"));
        ensure!(note("table") == table.name(), "this is table '{}', not {}", note("table"), table.name());
        let mut need = columns.to_vec();
        if let Some((k, _)) = only {
            need.push(k);
        }
        let schema = meta.metadata().file_metadata().schema_descr_ptr();
        // By top-level name, so that lists are found too.
        let roots = need.iter().map(|n| meta.schema().index_of(n).with_context(|| format!("no column {n}"))).collect::<Result<Vec<_>>>()?;
        let mask = ProjectionMask::roots(&schema, roots);
        let groups = match only {
            None => (0..meta.metadata().num_row_groups()).collect(),
            Some((k, ids)) => {
                let leaf = (0..schema.num_columns()).find(|&i| schema.column(i).path().string() == k).context("no key column")?;
                let may_hold = |g: &usize| match meta.metadata().row_group(*g).column(leaf).statistics() {
                    Some(Statistics::Int64(s)) => match (s.min_opt(), s.max_opt()) {
                        (Some(lo), Some(hi)) => ids.get(ids.partition_point(|i| i < lo)).is_some_and(|i| i <= hi),
                        _ => true,
                    },
                    _ => true,
                };
                (0..meta.metadata().num_row_groups()).filter(may_hold).collect()
            }
        };
        let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta).with_projection(mask).with_row_groups(groups).with_batch_size(1 << 16).build()?;
        let mut out = Vec::new();
        for b in reader {
            let mut b = b?;
            if let Some((k, ids)) = only {
                let keep: BooleanArray = column::ids(&b, k)?.iter().map(|i| Some(ids.binary_search(i).is_ok())).collect();
                b = filter_record_batch(&b, &keep)?;
            }
            if b.num_rows() > 0 {
                out.push(b);
            }
        }
        Ok(out)
    };
    go().with_context(|| path.display().to_string())
}

pub fn valid_name(s: &str) -> bool {
    !s.is_empty() && !s.starts_with(['.', '_']) && s.bytes().all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
}

pub struct Store {
    pub root: PathBuf,
}

/// The measurements of one source in one band, in time order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct LightCurve {
    pub dataset: String,
    pub source_id: i64,
    pub band: String,
    pub time: Vec<f64>,
    /// NaN where there is none.
    pub flux: Vec<f64>,
    pub flux_err: Vec<f64>,
    pub flag: Vec<i32>,
}

impl Store {
    pub fn new(root: impl Into<PathBuf>) -> Store {
        Store { root: root.into() }
    }

    pub fn path(&self, table: Table, dataset: &str, section: &str) -> Result<PathBuf> {
        ensure!(valid_name(dataset) && dataset.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_'), "bad dataset name '{dataset}'");
        ensure!(valid_name(section), "bad section name '{section}'");
        Ok(self.root.join(table.name()).join(dataset).join(format!("{section}.parquet")))
    }

    /// Write a section's file and move it into place, replacing an earlier one.
    pub fn write(&self, table: Table, origin: &Origin, rows: &RecordBatch) -> Result<PathBuf> {
        let path = self.path(table, &origin.dataset, &origin.section)?;
        let dir = path.parent().unwrap();
        std::fs::create_dir_all(dir).with_context(|| dir.display().to_string())?;
        let draft = dir.join(format!("_{}.{}.tmp", origin.section, std::process::id()));
        let done = write(&draft, table, origin, rows).and_then(|()| Ok(std::fs::rename(&draft, &path)?));
        if done.is_err() {
            std::fs::remove_file(&draft).ok();
        }
        done.with_context(|| path.display().to_string())?;
        Ok(path)
    }

    /// Every file of a table, or of one dataset in it, sorted by name.
    pub fn files(&self, table: Table, dataset: Option<&str>) -> Result<Vec<PathBuf>> {
        let base = self.root.join(table.name());
        let list = |d: &Path| -> Result<Vec<PathBuf>> {
            if !d.is_dir() {
                return Ok(Vec::new());
            }
            let mut v = std::fs::read_dir(d)?.map(|e| Ok(e?.path())).collect::<Result<Vec<_>>>()?;
            v.retain(|p| p.file_name().is_some_and(|n| !n.to_string_lossy().starts_with(['.', '_'])));
            v.sort();
            Ok(v)
        };
        let dirs = match dataset {
            Some(d) => vec![base.join(d)],
            None => list(&base)?,
        };
        let mut out = Vec::new();
        for d in dirs {
            out.extend(list(&d)?.into_iter().filter(|p| p.extension().is_some_and(|e| e == "parquet")));
        }
        Ok(out)
    }

    /// Some columns of a table, from all its files. See [`read`] for `only`.
    pub fn read(&self, table: Table, dataset: Option<&str>, columns: &[&str], only: Option<(&str, &[i64])>) -> Result<Vec<RecordBatch>> {
        let parts = self.files(table, dataset)?.par_iter().map(|p| read(p, table, columns, only)).collect::<Result<Vec<_>>>()?;
        Ok(parts.into_iter().flatten().collect())
    }

    /// Light curves of the given sources, one per band and section. With `relative`, fluxes are divided by the source's
    /// reference flux, and are NaN for a source that has none.
    pub fn light_curves(&self, dataset: &str, sources: &[i64], relative: bool) -> Result<Vec<LightCurve>> {
        let mut want = sources.to_vec();
        want.sort_unstable();
        want.dedup();
        let only = Some(("source_id", &want[..]));
        let sections = self.files(Table::Measurements, Some(dataset))?;
        let parts = sections.par_iter().map(|path| -> Result<Vec<LightCurve>> {
            let mut out: Vec<LightCurve> = Vec::new();
            for b in read(path, Table::Measurements, &["source_id", "band", "time", "flux", "flux_err", "flag"], only)? {
                let (id, band, flag) = (column::ids(&b, "source_id")?, column::texts(&b, "band")?, column::flags(&b, "flag")?);
                let (t, f, e) = (column::numbers(&b, "time")?, column::numbers(&b, "flux")?, column::numbers(&b, "flux_err")?);
                for i in 0..b.num_rows() {
                    let band = band[i].as_deref().unwrap_or_default();
                    if out.last().is_none_or(|l| l.source_id != id[i] || l.band != band) {
                        out.push(LightCurve { dataset: dataset.into(), source_id: id[i], band: band.into(), ..Default::default() });
                    }
                    let l = out.last_mut().unwrap();
                    l.time.push(t[i]);
                    l.flux.push(f[i]);
                    l.flux_err.push(e[i]);
                    l.flag.push(flag[i]);
                }
            }
            // A section's fluxes go with that section's reference.
            let same = self.root.join(Table::Sources.name()).join(dataset).join(path.file_name().unwrap());
            if relative && !out.is_empty() {
                let mut reference: HashMap<(i64, String), f64> = HashMap::new();
                if same.exists() {
                    for b in read(&same, Table::Sources, &["source_id", "band", "ref_flux"], only)? {
                        let rows = column::ids(&b, "source_id")?.into_iter().zip(column::texts(&b, "band")?).zip(column::numbers(&b, "ref_flux")?);
                        reference.extend(rows.map(|((i, b), f)| ((i, b.unwrap_or_default()), f)));
                    }
                }
                for l in &mut out {
                    // `survey` writes no sources and Gaia's list only G, so without a row use the curve's own median. A
                    // row without a flux is a transient, which has no normal flux.
                    let r = reference.get(&(l.source_id, l.band.clone())).copied().unwrap_or_else(|| median(l));
                    let r = if r > 0.0 { r } else { f64::NAN };
                    l.flux.iter_mut().chain(&mut l.flux_err).for_each(|v| *v /= r);
                }
            }
            Ok(out)
        });
        Ok(parts.collect::<Result<Vec<_>>>()?.into_iter().flatten().collect())
    }
}

/// Median of the good fluxes, NaN if there are none.
fn median(l: &LightCurve) -> f64 {
    let mut v: Vec<f64> = l.flux.iter().zip(&l.flag).filter(|(f, k)| f.is_finite() && **k == 0).map(|(f, _)| *f).collect();
    let k = v.len() / 2;
    if v.is_empty() { f64::NAN } else { *v.select_nth_unstable_by(k, f64::total_cmp).1 }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::*;

    #[test]
    fn writes_and_finds_a_few_light_curves() {
        let root = std::env::temp_dir().join(format!("photdata-store-{}", std::process::id()));
        let s = Store::new(&root);
        // 3000 stars of 100 points: three row groups.
        let n = 300_000usize;
        let id = |i: usize| (i / 100) as i64 * 7;
        let rows = Table::Measurements.batch(vec![
            ("dataset", same("test", n)),
            ("source_id", i64s((0..n).map(id))),
            ("band", same("r", n)),
            ("time", f64s((0..n).map(|i| (i % 100) as f64))),
            ("flux", f64s((0..n).map(|i| if i % 100 == 3 { f64::NAN } else { 10.0 + id(i) as f64 }))),
            ("flux_err", f64s((0..n).map(|_| 0.5))),
            ("flag", i32s((0..n).map(|i| i32::from(i % 100 == 3)))),
        ]).unwrap();
        let sources = Table::Sources.batch(vec![
            ("dataset", same("test", 3000)),
            ("band", same("r", 3000)),
            ("source_id", i64s((0..3000).map(|i| i * 7))),
            ("healpix29", i64s(0..3000)),
            ("ra", f64s(vec![1.0; 3000])),
            ("dec", f64s(vec![1.0; 3000])),
            ("epoch", f64s(vec![2016.0; 3000])),
            ("ref_flux", f64s((0..3000).map(|i| (10 + i * 7) as f64 / 2.0))),
        ]).unwrap();
        let o = Origin { dataset: "test".into(), section: "a-1".into(), software: "test".into(), more: vec![] };
        let path = s.write(Table::Measurements, &o, &rows).unwrap();
        s.write(Table::Sources, &o, &sources).unwrap();
        assert_eq!(std::fs::read(&path).unwrap(), encode(Table::Measurements, &o, &rows).unwrap());
        std::fs::write(path.with_file_name("_draft.parquet"), "not a table").unwrap();
        let c = s.light_curves("test", &[7 * 2999, 14, 15], true).unwrap();
        assert_eq!(c.iter().map(|c| c.source_id).collect::<Vec<_>>(), [14, 7 * 2999]);
        assert!(c[0].time.len() == 100 && c[0].flux[5] == 2.0 && c[0].flux[3].is_nan() && c[0].flag[3] == 1);
        assert_eq!(s.light_curves("test", &[14], false).unwrap()[0].flux[0], 24.0);
        // A band that the sources table does not list, as BP and RP of Gaia, is relative to its own median. A listed
        // star without a flux is a transient and stays without a scale.
        let list = |band: &str, flux: f64| {
            let row = vec![
                ("dataset", same("test", 1)), ("band", same(band, 1)), ("source_id", i64s([14])), ("healpix29", i64s([1])), ("ra", f64s([1.0])),
                ("dec", f64s([1.0])), ("epoch", f64s([2016.0])), ("ref_flux", f64s([flux])),
            ];
            s.write(Table::Sources, &o, &Table::Sources.batch(row).unwrap()).unwrap();
            s.light_curves("test", &[14], true).unwrap()[0].flux[5]
        };
        assert_eq!([list("g", 5.0), list("r", 48.0)], [1.0, 0.5]);
        assert!(list("r", f64::NAN).is_nan());
        // Without a sources table, each curve is relative to its own median.
        std::fs::remove_file(s.path(Table::Sources, "test", "a-1").unwrap()).unwrap();
        let c = s.light_curves("test", &[14], true).unwrap();
        assert!(c[0].flux[5] == 1.0 && c[0].flux_err[5] == 0.5 / 24.0 && c[0].flux[3].is_nan());
        assert!(s.read(Table::Measurements, None, &["nothing"], None).is_err());
        assert!(read(&path, Table::Sources, &["ra"], None).is_err());
        assert!(s.path(Table::Events, "Bad", "x").is_err() && s.path(Table::Events, "a", "../x").is_err());
        std::fs::remove_dir_all(root).unwrap();
    }
}
