//! Per-table sidecar index: `<table>/_index.parquet`.
//!
//! Because the file name begins with `_`, [`Store::files`] ignores it automatically. Each row summarizes one section
//! parquet file with its row count, byte size, and min/max bounds for indexed ID, sky, and time columns.

use crate::FORMAT_VERSION;
use crate::column::{self, f64s, i64_opt, i64s, strings};
use crate::schema::Table;
use crate::sky;
use crate::store::{self, Store};
use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use arrow::datatypes::{DataType, Field, Schema};
use cdshealpix::nested;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReaderBuilder};
use parquet::arrow::{ArrowWriter, ProjectionMask};
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::{EnabledStatistics, WriterProperties, WriterVersion};
use parquet::file::statistics::Statistics;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Name of the per-table sidecar index file.
pub const INDEX_FILE: &str = "_index.parquet";

/// Integer ID/sky columns tracked with min/max bounds in `_index.parquet`.
pub const INDEXED_I64_COLUMNS: [&str; 6] = ["healpix29", "source_id", "event_id", "exposure_id", "object_id", "link_id"];

/// One row of `<table>/_index.parquet`, describing one data file.
#[derive(Clone, Debug, PartialEq)]
pub struct IndexEntry {
    pub dataset: String,
    pub section: String,
    /// Path relative to `<table>/`, separated with `/`, e.g. `gaia_dr4/s01.parquet`.
    pub rel_path: String,
    pub row_count: i64,
    pub byte_size: i64,
    pub healpix29_min: Option<i64>,
    pub healpix29_max: Option<i64>,
    pub time_min: Option<f64>,
    pub time_max: Option<f64>,
    pub source_id_min: Option<i64>,
    pub source_id_max: Option<i64>,
    pub event_id_min: Option<i64>,
    pub event_id_max: Option<i64>,
    pub exposure_id_min: Option<i64>,
    pub exposure_id_max: Option<i64>,
    pub object_id_min: Option<i64>,
    pub object_id_max: Option<i64>,
    pub link_id_min: Option<i64>,
    pub link_id_max: Option<i64>,
}

impl IndexEntry {
    fn i64_bounds(&self, column: &str) -> Option<(Option<i64>, Option<i64>)> {
        match column {
            "healpix29" => Some((self.healpix29_min, self.healpix29_max)),
            "source_id" => Some((self.source_id_min, self.source_id_max)),
            "event_id" => Some((self.event_id_min, self.event_id_max)),
            "exposure_id" => Some((self.exposure_id_min, self.exposure_id_max)),
            "object_id" => Some((self.object_id_min, self.object_id_max)),
            "link_id" => Some((self.link_id_min, self.link_id_max)),
            _ => None,
        }
    }

    /// Whether this file may contain any value in `sorted_ids` for `column`.
    /// Conservatively returns `true` for unindexed columns or non-empty files lacking min/max bounds.
    pub fn may_hold_ids(&self, column: &str, sorted_ids: &[i64]) -> bool {
        if sorted_ids.is_empty() || self.row_count == 0 {
            return false;
        }
        let Some(bounds) = self.i64_bounds(column) else {
            return true;
        };
        match bounds {
            (Some(lo), Some(hi)) => sorted_ids.get(sorted_ids.partition_point(|&i| i < lo)).is_some_and(|&i| i <= hi),
            _ => true,
        }
    }

    /// Whether this file may contain any value in the inclusive `ranges` for `column`.
    pub fn may_hold_ranges(&self, column: &str, ranges: &[(i64, i64)]) -> bool {
        if ranges.is_empty() || self.row_count == 0 {
            return false;
        }
        let Some(bounds) = self.i64_bounds(column) else {
            return true;
        };
        match bounds {
            (Some(lo), Some(hi)) => ranges.iter().any(|&(a, b)| a <= hi && b >= lo),
            _ => true,
        }
    }

    /// Whether this file may contain a `time` within `[t_min, t_max]`.
    pub fn may_overlap_time(&self, t_min: f64, t_max: f64) -> bool {
        if self.row_count == 0 {
            return false;
        }
        match (self.time_min, self.time_max) {
            (Some(lo), Some(hi)) => lo <= t_max && hi >= t_min,
            _ => true,
        }
    }
}

/// Whether `column` is one of the indexed `Int64` columns in `_index.parquet`.
pub fn is_indexed_i64_column(column: &str) -> bool {
    INDEXED_I64_COLUMNS.contains(&column)
}

/// Arrow schema of `<table>/_index.parquet`.
pub fn schema() -> Arc<Schema> {
    Arc::new(Schema::new(vec![
        Field::new("dataset", DataType::Utf8, false),
        Field::new("section", DataType::Utf8, false),
        Field::new("rel_path", DataType::Utf8, false),
        Field::new("row_count", DataType::Int64, false),
        Field::new("byte_size", DataType::Int64, false),
        Field::new("healpix29_min", DataType::Int64, true),
        Field::new("healpix29_max", DataType::Int64, true),
        Field::new("time_min", DataType::Float64, true),
        Field::new("time_max", DataType::Float64, true),
        Field::new("source_id_min", DataType::Int64, true),
        Field::new("source_id_max", DataType::Int64, true),
        Field::new("event_id_min", DataType::Int64, true),
        Field::new("event_id_max", DataType::Int64, true),
        Field::new("exposure_id_min", DataType::Int64, true),
        Field::new("exposure_id_max", DataType::Int64, true),
        Field::new("object_id_min", DataType::Int64, true),
        Field::new("object_id_max", DataType::Int64, true),
        Field::new("link_id_min", DataType::Int64, true),
        Field::new("link_id_max", DataType::Int64, true),
    ]))
}

/// Path to `<table>/_index.parquet` inside `store`.
pub fn index_path(store: &Store, table: Table) -> PathBuf {
    store.root.join(table.name()).join(INDEX_FILE)
}

/// Compute covering inclusive order-29 HEALPix ranges for a sky cone.
pub fn cone_healpix29_ranges(ra: f64, dec: f64, radius_deg: f64) -> Result<Vec<(i64, i64)>> {
    ensure!(ra.is_finite() && dec.is_finite() && dec.abs() <= 90.0, "invalid cone center ({ra}, {dec})");
    ensure!(radius_deg.is_finite() && radius_deg >= 0.0, "invalid cone radius {radius_deg}");
    if radius_deg == 0.0 {
        let h = sky::try_healpix29(ra, dec)?;
        return Ok(vec![(h, h)]);
    }
    if radius_deg >= 180.0 {
        return Ok(vec![(0, (12i64 << 58) - 1)]);
    }
    let mut lon = ra.rem_euclid(360.0);
    if lon >= 360.0 {
        lon = 0.0;
    }
    let mut lon_rad = lon.to_radians();
    if lon_rad >= std::f64::consts::TAU {
        lon_rad = 0.0;
    }
    let lat_rad = dec.to_radians().clamp(-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2);
    // Cells about an eighth of the radius across keep overshoot small and range counts compact.
    let depth = (0..=20u8).find(|&d| 58.6 / f64::from(1u32 << d) < radius_deg / 8.0).unwrap_or(20);
    let bmoc = nested::cone_coverage_approx(depth, lon_rad, lat_rad, radius_deg.to_radians());
    let shift = 2 * (29 - depth);
    let mut raw: Vec<(i64, i64)> = bmoc
        .flat_iter()
        .map(|h| ((h << shift) as i64, (((h + 1) << shift) - 1) as i64))
        .collect();
    raw.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(raw.len());
    for (a, b) in raw {
        match out.last_mut() {
            Some(last) if a <= last.1.saturating_add(1) => last.1 = last.1.max(b),
            _ => out.push((a, b)),
        }
    }
    Ok(out)
}

fn rel_path_of(base: &Path, path: &Path) -> Result<(String, String, String)> {
    let rel = path.strip_prefix(base).with_context(|| format!("{} is not under {}", path.display(), base.display()))?;
    let dataset = rel
        .parent()
        .and_then(|p| p.file_name())
        .map(|n| n.to_string_lossy().into_owned())
        .with_context(|| format!("cannot determine dataset from {}", path.display()))?;
    let section = path
        .file_stem()
        .map(|n| n.to_string_lossy().into_owned())
        .with_context(|| format!("cannot determine section from {}", path.display()))?;
    let rel_str = rel
        .components()
        .map(|c| c.as_os_str().to_string_lossy().into_owned())
        .collect::<Vec<_>>()
        .join("/");
    Ok((dataset, section, rel_str))
}

fn i64_min_max(path: &Path, meta: &ArrowReaderMetadata, col: &str) -> Result<(Option<i64>, Option<i64>)> {
    let md = meta.metadata();
    let schema = md.file_metadata().schema_descr_ptr();
    let Some(leaf) = (0..schema.num_columns()).find(|&i| schema.column(i).path().string() == col) else {
        return Ok((None, None));
    };
    if md.file_metadata().num_rows() == 0 {
        return Ok((None, None));
    }
    let mut lo: Option<i64> = None;
    let mut hi: Option<i64> = None;
    let mut need_scan = false;
    for g in 0..md.num_row_groups() {
        let rg = md.row_group(g);
        match rg.column(leaf).statistics() {
            Some(Statistics::Int64(s)) => match (s.min_opt(), s.max_opt()) {
                (Some(&a), Some(&b)) => {
                    lo = Some(lo.map_or(a, |x| x.min(a)));
                    hi = Some(hi.map_or(b, |x| x.max(b)));
                }
                _ if s.null_count_opt() == Some(rg.num_rows() as u64) => {}
                _ => {
                    need_scan = true;
                    break;
                }
            },
            _ => {
                need_scan = true;
                break;
            }
        }
    }
    if !need_scan {
        return Ok((lo, hi));
    }
    let root = meta.schema().index_of(col).with_context(|| format!("no column {col}"))?;
    let mask = ProjectionMask::roots(&schema, [root]);
    let file = File::open(path)?;
    let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta.clone())
        .with_projection(mask)
        .with_batch_size(1 << 16)
        .build()?;
    let (mut s_lo, mut s_hi): (Option<i64>, Option<i64>) = (None, None);
    for b in reader {
        let b = b?;
        for v in column::integers(&b, col)?.into_iter().flatten() {
            s_lo = Some(s_lo.map_or(v, |x| x.min(v)));
            s_hi = Some(s_hi.map_or(v, |x| x.max(v)));
        }
    }
    Ok((s_lo, s_hi))
}

fn f64_min_max(path: &Path, meta: &ArrowReaderMetadata, col: &str) -> Result<(Option<f64>, Option<f64>)> {
    let md = meta.metadata();
    let schema = md.file_metadata().schema_descr_ptr();
    let Some(leaf) = (0..schema.num_columns()).find(|&i| schema.column(i).path().string() == col) else {
        return Ok((None, None));
    };
    if md.file_metadata().num_rows() == 0 {
        return Ok((None, None));
    }
    let mut lo: Option<f64> = None;
    let mut hi: Option<f64> = None;
    let mut need_scan = false;
    for g in 0..md.num_row_groups() {
        let rg = md.row_group(g);
        match rg.column(leaf).statistics() {
            Some(Statistics::Double(s)) => match (s.min_opt(), s.max_opt()) {
                (Some(&a), Some(&b)) if a.is_finite() && b.is_finite() => {
                    lo = Some(lo.map_or(a, |x| x.min(a)));
                    hi = Some(hi.map_or(b, |x| x.max(b)));
                }
                _ if s.null_count_opt() == Some(rg.num_rows() as u64) => {}
                _ => {
                    need_scan = true;
                    break;
                }
            },
            _ => {
                need_scan = true;
                break;
            }
        }
    }
    if !need_scan {
        return Ok((lo, hi));
    }
    let root = meta.schema().index_of(col).with_context(|| format!("no column {col}"))?;
    let mask = ProjectionMask::roots(&schema, [root]);
    let file = File::open(path)?;
    let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta.clone())
        .with_projection(mask)
        .with_batch_size(1 << 16)
        .build()?;
    let (mut s_lo, mut s_hi): (Option<f64>, Option<f64>) = (None, None);
    for b in reader {
        let b = b?;
        for v in column::numbers(&b, col)? {
            if v.is_finite() {
                s_lo = Some(s_lo.map_or(v, |x| x.min(v)));
                s_hi = Some(s_hi.map_or(v, |x| x.max(v)));
            }
        }
    }
    Ok((s_lo, s_hi))
}

fn summarize_file(base: &Path, table: Table, path: &Path) -> Result<IndexEntry> {
    let (dataset, section, rel_path) = rel_path_of(base, path)?;
    let file = File::open(path).with_context(|| path.display().to_string())?;
    let byte_size = file.metadata()?.len() as i64;
    let meta = ArrowReaderMetadata::load(&file, Default::default()).with_context(|| path.display().to_string())?;
    let notes = meta.metadata().file_metadata().key_value_metadata();
    let note = |k: &str| notes.into_iter().flatten().find(|n| n.key == k).and_then(|n| n.value.clone()).unwrap_or_default();
    ensure!(note("format_version") == FORMAT_VERSION, "{}: format version is '{}', not {FORMAT_VERSION}", path.display(), note("format_version"));
    ensure!(note("table") == table.name(), "{}: table is '{}', not {}", path.display(), note("table"), table.name());
    let row_count = meta.metadata().file_metadata().num_rows();
    let (healpix29_min, healpix29_max) = i64_min_max(path, &meta, "healpix29")?;
    let (time_min, time_max) = f64_min_max(path, &meta, "time")?;
    let (source_id_min, source_id_max) = i64_min_max(path, &meta, "source_id")?;
    let (event_id_min, event_id_max) = i64_min_max(path, &meta, "event_id")?;
    let (exposure_id_min, exposure_id_max) = i64_min_max(path, &meta, "exposure_id")?;
    let (object_id_min, object_id_max) = i64_min_max(path, &meta, "object_id")?;
    let (link_id_min, link_id_max) = i64_min_max(path, &meta, "link_id")?;
    Ok(IndexEntry {
        dataset,
        section,
        rel_path,
        row_count,
        byte_size,
        healpix29_min,
        healpix29_max,
        time_min,
        time_max,
        source_id_min,
        source_id_max,
        event_id_min,
        event_id_max,
        exposure_id_min,
        exposure_id_max,
        object_id_min,
        object_id_max,
        link_id_min,
        link_id_max,
    })
}

fn encode_entries(table: Table, entries: &[IndexEntry]) -> Result<Vec<u8>> {
    let sc = schema();
    let batch = RecordBatch::try_new(
        sc.clone(),
        vec![
            strings(entries.iter().map(|e| e.dataset.as_str())),
            strings(entries.iter().map(|e| e.section.as_str())),
            strings(entries.iter().map(|e| e.rel_path.as_str())),
            i64s(entries.iter().map(|e| e.row_count)),
            i64s(entries.iter().map(|e| e.byte_size)),
            i64_opt(entries.iter().map(|e| e.healpix29_min)),
            i64_opt(entries.iter().map(|e| e.healpix29_max)),
            f64s(entries.iter().map(|e| e.time_min.unwrap_or(f64::NAN))),
            f64s(entries.iter().map(|e| e.time_max.unwrap_or(f64::NAN))),
            i64_opt(entries.iter().map(|e| e.source_id_min)),
            i64_opt(entries.iter().map(|e| e.source_id_max)),
            i64_opt(entries.iter().map(|e| e.event_id_min)),
            i64_opt(entries.iter().map(|e| e.event_id_max)),
            i64_opt(entries.iter().map(|e| e.exposure_id_min)),
            i64_opt(entries.iter().map(|e| e.exposure_id_max)),
            i64_opt(entries.iter().map(|e| e.object_id_min)),
            i64_opt(entries.iter().map(|e| e.object_id_max)),
            i64_opt(entries.iter().map(|e| e.link_id_min)),
            i64_opt(entries.iter().map(|e| e.link_id_max)),
        ],
    )?;
    let notes = vec![
        KeyValue::new("format_version".to_string(), FORMAT_VERSION.to_string()),
        KeyValue::new("table".to_string(), "_index".to_string()),
        KeyValue::new("indexed_table".to_string(), table.name().to_string()),
    ];
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_writer_version(WriterVersion::PARQUET_1_0)
        .set_statistics_enabled(EnabledStatistics::Page)
        .set_key_value_metadata(Some(notes))
        .build();
    let mut w = ArrowWriter::try_new(Vec::new(), sc, Some(props))?;
    w.write(&batch)?;
    Ok(w.into_inner()?)
}

fn decode_entries(path: &Path, table: Table) -> Result<Vec<IndexEntry>> {
    let file = File::open(path).with_context(|| path.display().to_string())?;
    let meta = ArrowReaderMetadata::load(&file, Default::default()).with_context(|| path.display().to_string())?;
    let notes = meta.metadata().file_metadata().key_value_metadata();
    let note = |k: &str| notes.into_iter().flatten().find(|n| n.key == k).and_then(|n| n.value.clone()).unwrap_or_default();
    ensure!(note("format_version") == FORMAT_VERSION, "{}: index format version is '{}', not {FORMAT_VERSION}", path.display(), note("format_version"));
    ensure!(note("table") == "_index", "{}: not a photdata index file", path.display());
    ensure!(note("indexed_table") == table.name(), "{}: index is for '{}', not {}", path.display(), note("indexed_table"), table.name());
    let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta).with_batch_size(1 << 16).build()?;
    let mut out = Vec::new();
    for b in reader {
        let b = b?;
        let ds = column::texts(&b, "dataset")?;
        let sec = column::texts(&b, "section")?;
        let rel = column::texts(&b, "rel_path")?;
        let rows = column::ids(&b, "row_count")?;
        let bytes = column::ids(&b, "byte_size")?;
        let hp_lo = column::integers(&b, "healpix29_min")?;
        let hp_hi = column::integers(&b, "healpix29_max")?;
        let t_lo = column::numbers(&b, "time_min")?;
        let t_hi = column::numbers(&b, "time_max")?;
        let s_lo = column::integers(&b, "source_id_min")?;
        let s_hi = column::integers(&b, "source_id_max")?;
        let ev_lo = column::integers(&b, "event_id_min")?;
        let ev_hi = column::integers(&b, "event_id_max")?;
        let ex_lo = column::integers(&b, "exposure_id_min")?;
        let ex_hi = column::integers(&b, "exposure_id_max")?;
        let o_lo = column::integers(&b, "object_id_min")?;
        let o_hi = column::integers(&b, "object_id_max")?;
        let l_lo = column::integers(&b, "link_id_min")?;
        let l_hi = column::integers(&b, "link_id_max")?;
        let opt_f = |v: f64| v.is_finite().then_some(v);
        for i in 0..b.num_rows() {
            out.push(IndexEntry {
                dataset: ds[i].clone().context("index dataset is null")?,
                section: sec[i].clone().context("index section is null")?,
                rel_path: rel[i].clone().context("index rel_path is null")?,
                row_count: rows[i],
                byte_size: bytes[i],
                healpix29_min: hp_lo[i],
                healpix29_max: hp_hi[i],
                time_min: opt_f(t_lo[i]),
                time_max: opt_f(t_hi[i]),
                source_id_min: s_lo[i],
                source_id_max: s_hi[i],
                event_id_min: ev_lo[i],
                event_id_max: ev_hi[i],
                exposure_id_min: ex_lo[i],
                exposure_id_max: ex_hi[i],
                object_id_min: o_lo[i],
                object_id_max: o_hi[i],
                link_id_min: l_lo[i],
                link_id_max: l_hi[i],
            });
        }
    }
    Ok(out)
}

/// Filter `files` using `_index.parquet` when present. A file that the index does not list, or that was written after the index,
/// is kept, because its bounds are not known.
pub(crate) fn prune_files(
    store: &Store,
    table: Table,
    files: Vec<PathBuf>,
    keep: impl Fn(&IndexEntry) -> bool,
) -> Result<Vec<PathBuf>> {
    if files.is_empty() {
        return Ok(files);
    }
    let Some(entries) = store.load_index(table)? else {
        return Ok(files);
    };
    let base = store.root.join(table.name());
    let indexed_at = std::fs::metadata(index_path(store, table)).and_then(|m| m.modified()).ok();
    let current = |p: &Path, e: &IndexEntry| {
        std::fs::metadata(p).is_ok_and(|m| m.len() as i64 == e.byte_size && m.modified().ok().zip(indexed_at).is_some_and(|(file, index)| file < index))
    };
    let by_rel: HashMap<String, IndexEntry> = entries.into_iter().map(|e| (e.rel_path.clone(), e)).collect();
    let mut out = Vec::with_capacity(files.len());
    for p in files {
        let Ok((_, _, rel)) = rel_path_of(&base, &p) else {
            out.push(p);
            continue;
        };
        match by_rel.get(&rel) {
            Some(entry) if !keep(entry) && current(&p, entry) => {}
            _ => out.push(p),
        }
    }
    Ok(out)
}

impl Store {
    /// Rebuild `<table>/_index.parquet` from all data files currently in `table`. Returns the number of indexed files.
    pub fn rebuild_index(&self, table: Table) -> Result<usize> {
        let base = self.root.join(table.name());
        let files = self.files(table, None)?;
        let mut entries = files
            .par_iter()
            .map(|p| summarize_file(&base, table, p))
            .collect::<Result<Vec<_>>>()?;
        entries.sort_by(|a, b| a.dataset.cmp(&b.dataset).then(a.section.cmp(&b.section)).then(a.rel_path.cmp(&b.rel_path)));
        std::fs::create_dir_all(&base).with_context(|| base.display().to_string())?;
        let target = index_path(self, table);
        let bytes = encode_entries(table, &entries)?;
        store::write_atomic(&target, "_index", &bytes)?;
        Ok(entries.len())
    }

    /// Rebuild `_index.parquet` for every table that has a directory or files in the store.
    pub fn index_all(&self) -> Result<Vec<(Table, usize)>> {
        let mut out = Vec::new();
        for t in Table::ALL {
            let base = self.root.join(t.name());
            if base.is_dir() {
                out.push((t, self.rebuild_index(t)?));
            }
        }
        Ok(out)
    }

    /// Load `<table>/_index.parquet` if it exists.
    pub fn load_index(&self, table: Table) -> Result<Option<Vec<IndexEntry>>> {
        let path = index_path(self, table);
        if !path.exists() {
            return Ok(None);
        }
        decode_entries(&path, table).map(Some)
    }

    /// Candidate files for `only = Some((column, ids))`, pruned by `_index.parquet` when present.
    pub fn candidate_files_for_ids(&self, table: Table, dataset: Option<&str>, column: &str, ids: &[i64]) -> Result<Vec<PathBuf>> {
        let files = self.files(table, dataset)?;
        if !is_indexed_i64_column(column) {
            return Ok(files);
        }
        let mut sorted = ids.to_vec();
        sorted.sort_unstable();
        sorted.dedup();
        prune_files(self, table, files, |e| e.may_hold_ids(column, &sorted))
    }

    /// Candidate files for a sky cone query, pruned by `_index.parquet` HEALPix ranges when present.
    pub fn candidate_files_for_cone(&self, table: Table, dataset: Option<&str>, ra: f64, dec: f64, radius_deg: f64) -> Result<Vec<PathBuf>> {
        let files = self.files(table, dataset)?;
        let ranges = cone_healpix29_ranges(ra, dec, radius_deg)?;
        prune_files(self, table, files, |e| e.may_hold_ranges("healpix29", &ranges))
    }

    /// Verify that `<table>/_index.parquet` exists (when the table has files) and matches every file's path, row count, and byte size.
    pub fn check_index(&self, table: Table) -> Result<()> {
        let files = self.files(table, None)?;
        let Some(entries) = self.load_index(table)? else {
            ensure!(files.is_empty(), "{}: missing {}", table.name(), INDEX_FILE);
            return Ok(());
        };
        let base = self.root.join(table.name());
        let mut indexed: HashMap<&str, &IndexEntry> = HashMap::new();
        for e in &entries {
            ensure!(indexed.insert(e.rel_path.as_str(), e).is_none(), "{}: duplicate index entry {}", table.name(), e.rel_path);
        }
        let mut seen = HashSet::new();
        for p in &files {
            let (_, _, rel) = rel_path_of(&base, p)?;
            let entry = indexed.get(rel.as_str()).with_context(|| format!("{}: {} is missing from {INDEX_FILE}", table.name(), rel))?;
            let meta_fs = std::fs::metadata(p)?;
            ensure!(entry.byte_size == meta_fs.len() as i64, "{}: stale byte_size for {rel} in {INDEX_FILE}", table.name());
            let file = File::open(p)?;
            let md = ArrowReaderMetadata::load(&file, Default::default())?;
            ensure!(entry.row_count == md.metadata().file_metadata().num_rows(), "{}: stale row_count for {rel} in {INDEX_FILE}", table.name());
            seen.insert(rel);
        }
        for e in &entries {
            ensure!(seen.contains(e.rel_path.as_str()), "{}: extra entry {} in {INDEX_FILE}", table.name(), e.rel_path);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::{f64s, i64s, same};
    use crate::store::Origin;

    #[test]
    fn prunes_120_file_store_for_id_and_cone() {
        let root = std::env::temp_dir().join(format!("photdata-index-120-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);

        // Spread 120 disjoint sections evenly across RA=[0, 360) at dec=0 with disjoint source_id ranges.
        let mut target_ra = 0.0;
        let mut target_dec = 0.0;
        let mut target_id = 0i64;
        for sec in 0..120usize {
            let ra = sec as f64 * 3.0;
            let dec = 0.0;
            let base_id = sec as i64 * 1000;
            if sec == 73 {
                target_ra = ra;
                target_dec = dec;
                target_id = base_id + 42;
            }
            let n = 100usize;
            let batch = Table::Sources
                .batch(vec![
                    ("dataset", same("test", n)),
                    ("band", same("r", n)),
                    ("source_id", i64s((0..n as i64).map(|i| base_id + i))),
                    ("healpix29", i64s((0..n).map(|i| sky::healpix29(ra + i as f64 * 0.001, dec)))),
                    ("ra", f64s((0..n).map(|i| ra + i as f64 * 0.001))),
                    ("dec", f64s(vec![dec; n])),
                    ("epoch", f64s(vec![2020.0; n])),
                ])
                .unwrap();
            let origin = Origin { dataset: "test".into(), section: format!("s{sec:03}"), software: "test".into(), more: Vec::new() };
            store.write(Table::Sources, &origin, &batch).unwrap();
        }

        assert_eq!(store.rebuild_index(Table::Sources).unwrap(), 120);
        store.check_index(Table::Sources).unwrap();

        let id_cands = store.candidate_files_for_ids(Table::Sources, Some("test"), "source_id", &[target_id]).unwrap();
        assert!(id_cands.len() <= 4, "expected <= 4 candidates for source_id, got {}", id_cands.len());
        let id_rows = store.read(Table::Sources, Some("test"), &["source_id", "ra"], Some(("source_id", &[target_id]))).unwrap();
        assert_eq!(column::ids(&id_rows[0], "source_id").unwrap(), [target_id]);

        let cone_cands = store.candidate_files_for_cone(Table::Sources, Some("test"), target_ra + 0.042, target_dec, 0.002).unwrap();
        assert!(cone_cands.len() <= 4, "expected <= 4 candidates for cone, got {}", cone_cands.len());
        let cone_rows = store.read_cone(Table::Sources, Some("test"), target_ra + 0.042, target_dec, 0.002, &["source_id"]).unwrap();
        let found: Vec<i64> = cone_rows.iter().flat_map(|b| column::ids(b, "source_id").unwrap()).collect();
        assert!(found.contains(&target_id), "cone did not return target_id={target_id}: {found:?}");
        assert!(cone_rows.iter().all(|b| b.column_by_name("ra").is_none() && b.column_by_name("dec").is_none()));

        // Cone crossing RA = 0/360 finds section s000.
        let wrap_rows = store.read_cone(Table::Sources, Some("test"), 359.999, 0.0, 0.005, &["source_id"]).unwrap();
        let wrap_ids: Vec<i64> = wrap_rows.iter().flat_map(|b| column::ids(b, "source_id").unwrap()).collect();
        assert!(wrap_ids.contains(&0), "wrapped cone missed source 0: {wrap_ids:?}");

        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_section_written_after_the_index_is_still_read() {
        let root = std::env::temp_dir().join(format!("photdata-index-stale-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);
        let put = |section: &str, id: i64, ra: f64| {
            let b = Table::Sources.batch(vec![
                ("dataset", same("test", 1)), ("band", same("r", 1)), ("source_id", i64s([id])), ("healpix29", i64s([sky::healpix29(ra, 0.0)])),
                ("ra", f64s([ra])), ("dec", f64s([0.0])), ("epoch", f64s([2020.0])),
            ]).unwrap();
            let o = Origin { dataset: "test".into(), section: section.into(), software: "test".into(), more: Vec::new() };
            store.write(Table::Sources, &o, &b).unwrap();
        };
        put("a", 1, 10.0);
        put("b", 2, 20.0);
        std::thread::sleep(std::time::Duration::from_millis(20));
        store.rebuild_index(Table::Sources).unwrap();
        assert_eq!(store.candidate_files_for_ids(Table::Sources, Some("test"), "source_id", &[2]).unwrap().len(), 1);
        std::thread::sleep(std::time::Duration::from_millis(20));
        // The same number of rows, other contents.
        put("a", 7, 70.0);
        let n = |b: Vec<RecordBatch>| b.iter().map(RecordBatch::num_rows).sum::<usize>();
        assert_eq!(n(store.read(Table::Sources, Some("test"), &["ra"], Some(("source_id", &[7]))).unwrap()), 1);
        assert_eq!(n(store.read_cone(Table::Sources, Some("test"), 70.0, 0.0, 0.01, &["source_id"]).unwrap()), 1);
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn cone_ranges_cover_poles_and_wrap() {
        for (ra, dec, r) in [(0.0, 0.0, 0.5), (359.9, 0.0, 0.5), (120.0, 89.9, 0.5), (240.0, -89.9, 0.5)] {
            let ranges = cone_healpix29_ranges(ra, dec, r).unwrap();
            assert!(!ranges.is_empty());
            let h = sky::healpix29(ra, dec);
            assert!(ranges.iter().any(|&(a, b)| a <= h && h <= b), "center missing for ({ra}, {dec}, {r})");
        }
        assert!(cone_healpix29_ranges(f64::NAN, 0.0, 1.0).is_err());
        assert!(cone_healpix29_ranges(0.0, 0.0, -0.1).is_err());
    }
}
