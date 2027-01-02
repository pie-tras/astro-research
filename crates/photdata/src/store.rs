//! Files of a store: `<table>/<dataset>/<section>.parquet`.

use crate::FORMAT_VERSION;
use crate::column;
use crate::index;
use crate::schema::Table;
use crate::sky;
use anyhow::{Context, Result, ensure};
use arrow::array::{BooleanArray, RecordBatch};
use arrow::compute::filter_record_batch;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReaderBuilder, RowSelection, RowSelector};
use parquet::arrow::{ArrowWriter, ProjectionMask};
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::{KeyValue, PageIndexPolicy};
use parquet::file::page_index::column_index::ColumnIndexMetaData;
use parquet::file::properties::{EnabledStatistics, WriterProperties, WriterVersion};
use parquet::file::statistics::Statistics;
use rayon::prelude::*;
use std::collections::HashMap;
use std::collections::hash_map::DefaultHasher;
use std::ffi::OsString;
use std::fs::File;
use std::hash::{Hash, Hasher};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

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

/// Write bytes to a unique sibling temp file, fsync it, rename into `path`, and fsync the parent directory on Unix.
pub(crate) fn write_atomic(path: &Path, stem: &str, bytes: &[u8]) -> Result<()> {
    let dir = path.parent().context("path has no parent directory")?;
    std::fs::create_dir_all(dir).with_context(|| dir.display().to_string())?;
    let mut hasher = DefaultHasher::new();
    std::thread::current().id().hash(&mut hasher);
    let tid_hash = hasher.finish();
    let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
    let draft = dir.join(format!("_{stem}.{}.{tid_hash:x}.{seq}.tmp", std::process::id()));
    let done = (|| -> Result<()> {
        let mut f = File::create(&draft)?;
        f.write_all(bytes)?;
        f.sync_all()?;
        drop(f);
        std::fs::rename(&draft, path)?;
        #[cfg(unix)]
        {
            File::open(dir)?.sync_all()?;
        }
        Ok(())
    })();
    if done.is_err() {
        std::fs::remove_file(&draft).ok();
    }
    done.with_context(|| path.display().to_string())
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
        .set_statistics_enabled(EnabledStatistics::Page)
        .set_key_value_metadata(Some(notes.into_iter().map(|(k, v)| KeyValue::new(k, v)).collect()))
        .build();
    let mut w = ArrowWriter::try_new(Vec::new(), rows.schema(), Some(props))?;
    w.write(&rows)?;
    Ok(w.into_inner()?)
}

fn overlaps_ids(sorted_ids: &[i64], lo: i64, hi: i64) -> bool {
    sorted_ids.get(sorted_ids.partition_point(|&i| i < lo)).is_some_and(|&i| i <= hi)
}

fn project_out(b: RecordBatch, drop_cols: &[&str]) -> Result<RecordBatch> {
    if drop_cols.is_empty() {
        return Ok(b);
    }
    let keep: Vec<usize> = (0..b.num_columns()).filter(|&i| !drop_cols.contains(&b.schema().field(i).name().as_str())).collect();
    if keep.len() == b.num_columns() {
        return Ok(b);
    }
    if keep.is_empty() {
        return Ok(RecordBatch::try_new_with_options(
            std::sync::Arc::new(arrow::datatypes::Schema::empty()),
            Vec::new(),
            &arrow::array::RecordBatchOptions::new().with_row_count(Some(b.num_rows())),
        )?);
    }
    Ok(b.project(&keep)?)
}

/// Read some columns of a file. With `only`, keep the rows whose key column is one of the given values (sorted and
/// deduplicated internally), skipping row groups and pages that hold none of them. If the key column is not listed in
/// `columns`, it is projected out of the returned batches.
pub fn read(path: &Path, table: Table, columns: &[&str], only: Option<(&str, &[i64])>) -> Result<Vec<RecordBatch>> {
    let go = || -> Result<Vec<RecordBatch>> {
        let owned_ids = only.map(|(_, ids)| {
            let mut v = ids.to_vec();
            v.sort_unstable();
            v.dedup();
            v
        });
        let only = only.zip(owned_ids.as_deref()).map(|((k, _), ids)| (k, ids));
        let file = File::open(path)?;
        let options = if only.is_some() {
            ArrowReaderOptions::new().with_page_index_policy(PageIndexPolicy::Optional)
        } else {
            ArrowReaderOptions::default()
        };
        let meta = ArrowReaderMetadata::load(&file, options)?;
        let notes = meta.metadata().file_metadata().key_value_metadata();
        let note = |k: &str| notes.into_iter().flatten().find(|n| n.key == k).and_then(|n| n.value.clone()).unwrap_or_default();
        ensure!(note("format_version") == FORMAT_VERSION, "format version is '{}', not {FORMAT_VERSION}", note("format_version"));
        ensure!(note("table") == table.name(), "this is table '{}', not {}", note("table"), table.name());
        let mut need = columns.to_vec();
        let drop_key = match only {
            Some((k, _)) if !columns.contains(&k) => {
                need.push(k);
                true
            }
            _ => false,
        };
        let schema = meta.metadata().file_metadata().schema_descr_ptr();
        // By top-level name, so that lists are found too.
        let roots = need.iter().map(|n| meta.schema().index_of(n).with_context(|| format!("no column {n}"))).collect::<Result<Vec<_>>>()?;
        let mask = ProjectionMask::roots(&schema, roots);
        let (groups, row_selection) = match only {
            None => ((0..meta.metadata().num_row_groups()).collect(), None),
            Some((k, ids)) => {
                let leaf = (0..schema.num_columns()).find(|&i| schema.column(i).path().string() == k).context("no key column")?;
                if ids.is_empty() {
                    return Ok(Vec::new());
                }
                let md = meta.metadata();
                let page_index = md.page_index();
                let mut kept_groups = Vec::new();
                let mut selectors = Vec::new();
                let mut any_skipped = false;
                for g in 0..md.num_row_groups() {
                    let rg = md.row_group(g);
                    let rg_rows = rg.num_rows() as usize;
                    let rg_may_hold = match rg.column(leaf).statistics() {
                        Some(Statistics::Int64(s)) => match (s.min_opt(), s.max_opt()) {
                            (Some(&lo), Some(&hi)) => overlaps_ids(ids, lo, hi),
                            _ => s.null_count_opt() != Some(rg.num_rows() as u64),
                        },
                        _ => true,
                    };
                    if !rg_may_hold {
                        continue;
                    }
                    let group_selectors = (|| -> Option<Vec<RowSelector>> {
                        let pi = page_index?;
                        let ColumnIndexMetaData::INT64(bounds) = pi.column_index(g, leaf)? else { return None };
                        let pages = pi.offset_index(g, leaf)?.page_locations();
                        if pages.is_empty() {
                            return None;
                        }
                        let mut sel = Vec::with_capacity(pages.len());
                        for p in 0..pages.len() {
                            let start = pages[p].first_row_index as usize;
                            let end = pages.get(p + 1).map_or(rg_rows, |n| n.first_row_index as usize);
                            if end < start || end > rg_rows {
                                return None;
                            }
                            let len = end - start;
                            if len == 0 {
                                continue;
                            }
                            let keep = match (bounds.min_value(p), bounds.max_value(p)) {
                                (Some(&lo), Some(&hi)) => overlaps_ids(ids, lo, hi),
                                _ => bounds.null_count(p) != Some(len as i64),
                            };
                            sel.push(if keep { RowSelector::select(len) } else { RowSelector::skip(len) });
                        }
                        Some(sel)
                    })();
                    match group_selectors {
                        Some(sel) => {
                            if sel.iter().all(|s| s.skip) {
                                continue;
                            }
                            if sel.iter().any(|s| s.skip) {
                                any_skipped = true;
                            }
                            kept_groups.push(g);
                            selectors.extend(sel);
                        }
                        None => {
                            kept_groups.push(g);
                            selectors.push(RowSelector::select(rg_rows));
                        }
                    }
                }
                if kept_groups.is_empty() {
                    return Ok(Vec::new());
                }
                (kept_groups, any_skipped.then(|| RowSelection::from(selectors)))
            }
        };
        let mut builder = ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta)
            .with_projection(mask)
            .with_row_groups(groups)
            .with_batch_size(1 << 16);
        if let Some(sel) = row_selection {
            builder = builder.with_row_selection(sel);
        }
        let reader = builder.build()?;
        let mut out = Vec::new();
        for b in reader {
            let mut b = b?;
            if let Some((k, ids)) = only {
                let keep: BooleanArray = column::integers(&b, k)?.iter().map(|i| Some(i.is_some_and(|v| ids.binary_search(&v).is_ok()))).collect();
                b = filter_record_batch(&b, &keep)?;
            }
            if b.num_rows() > 0 {
                if drop_key && let Some((k, _)) = only {
                    b = project_out(b, &[k])?;
                }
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

fn valid_dataset(s: &str) -> bool {
    valid_name(s) && s.bytes().all(|b| b.is_ascii_lowercase() || b.is_ascii_digit() || b == b'_')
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
        ensure!(valid_dataset(dataset), "bad dataset name '{dataset}'");
        ensure!(valid_name(section), "bad section name '{section}'");
        Ok(self.root.join(table.name()).join(dataset).join(format!("{section}.parquet")))
    }

    /// Write a section's file and move it into place, replacing an earlier one.
    pub fn write(&self, table: Table, origin: &Origin, rows: &RecordBatch) -> Result<PathBuf> {
        let path = self.path(table, &origin.dataset, &origin.section)?;
        let bytes = encode(table, origin, rows)?;
        write_atomic(&path, &origin.section, &bytes)?;
        Ok(path)
    }

    /// Every file of a table, or of one dataset in it, sorted by name.
    pub fn files(&self, table: Table, dataset: Option<&str>) -> Result<Vec<PathBuf>> {
        if let Some(d) = dataset {
            ensure!(valid_dataset(d), "bad dataset name '{d}'");
        }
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

    /// Some columns of a table, from all its files (pruned by `_index.parquet` when present and `only` uses an indexed column).
    pub fn read(&self, table: Table, dataset: Option<&str>, columns: &[&str], only: Option<(&str, &[i64])>) -> Result<Vec<RecordBatch>> {
        let files = match only {
            Some((k, ids)) => self.candidate_files_for_ids(table, dataset, k, ids)?,
            None => self.files(table, dataset)?,
        };
        let parts = files.par_iter().map(|p| read(p, table, columns, only)).collect::<Result<Vec<_>>>()?;
        Ok(parts.into_iter().flatten().collect())
    }

    /// Read rows within `radius_deg` of `(ra, dec)`, using `_index.parquet` HEALPix pruning when present and exact angular
    /// separation filtering. Columns `ra` and `dec` are projected out if not listed in `columns`.
    pub fn read_cone(
        &self,
        table: Table,
        dataset: Option<&str>,
        ra: f64,
        dec: f64,
        radius_deg: f64,
        columns: &[&str],
    ) -> Result<Vec<RecordBatch>> {
        let ranges = index::cone_healpix29_ranges(ra, dec, radius_deg)?;
        let files = self.files(table, dataset)?;
        let files = if table.fields().iter().any(|f| f.name() == "healpix29") {
            index::prune_files(self, table, files, |e| e.may_hold_ranges("healpix29", &ranges))?
        } else {
            files
        };
        let mut need = columns.to_vec();
        let mut drop_cols = Vec::new();
        for k in ["ra", "dec"] {
            if !columns.contains(&k) {
                need.push(k);
                drop_cols.push(k);
            }
        }
        let parts = files
            .par_iter()
            .map(|p| -> Result<Vec<RecordBatch>> {
                let mut out = Vec::new();
                for b in read(p, table, &need, None)? {
                    let (row_ra, row_dec) = (column::numbers(&b, "ra")?, column::numbers(&b, "dec")?);
                    let keep: BooleanArray = row_ra
                        .iter()
                        .zip(&row_dec)
                        .map(|(&r, &d)| Some(r.is_finite() && d.is_finite() && sky::separation(ra, dec, r, d) <= radius_deg))
                        .collect();
                    let b = filter_record_batch(&b, &keep)?;
                    if b.num_rows() > 0 {
                        out.push(project_out(b, &drop_cols)?);
                    }
                }
                Ok(out)
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(parts.into_iter().flatten().collect())
    }

    /// Light curves of the given sources, one per band and section. With `relative`, fluxes are divided by the source's
    /// reference flux (searched across all `sources/<dataset>/*.parquet` files, preferring the matching section name),
    /// falling back to the curve's own median when no `(source_id, band)` row exists. An explicit null `ref_flux` remains
    /// NaN for transients.
    pub fn light_curves(&self, dataset: &str, sources: &[i64], relative: bool) -> Result<Vec<LightCurve>> {
        let mut want = sources.to_vec();
        want.sort_unstable();
        want.dedup();
        let only = Some(("source_id", &want[..]));
        let sections = self.candidate_files_for_ids(Table::Measurements, Some(dataset), "source_id", &want)?;
        type RefFluxMap = HashMap<(i64, String), f64>;
        type RefFluxByFile = HashMap<OsString, RefFluxMap>;
        let (by_file, global_ref): (RefFluxByFile, RefFluxMap) = if relative && !want.is_empty() {
            let source_files = self.candidate_files_for_ids(Table::Sources, Some(dataset), "source_id", &want)?;
            let per_file = source_files
                .par_iter()
                .map(|p| -> Result<(OsString, RefFluxMap)> {
                    let mut map = HashMap::new();
                    for b in read(p, Table::Sources, &["source_id", "band", "ref_flux"], only)? {
                        let rows = column::ids(&b, "source_id")?.into_iter().zip(column::texts(&b, "band")?).zip(column::numbers(&b, "ref_flux")?);
                        map.extend(rows.map(|((i, b), f)| ((i, b.unwrap_or_default()), f)));
                    }
                    Ok((p.file_name().unwrap_or_default().to_os_string(), map))
                })
                .collect::<Result<Vec<_>>>()?;
            let mut global = HashMap::new();
            let mut by_file = HashMap::with_capacity(per_file.len());
            for (name, map) in per_file {
                for (k, v) in &map {
                    global.entry(k.clone()).or_insert(*v);
                }
                by_file.insert(name, map);
            }
            (by_file, global)
        } else {
            (HashMap::new(), HashMap::new())
        };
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
            if relative && !out.is_empty() {
                let same = path.file_name().and_then(|n| by_file.get(n));
                for l in &mut out {
                    let key = (l.source_id, l.band.clone());
                    // Prefer the matching section's reference, then any other section's row, then the curve's own median.
                    // A row present with null (NaN) ref_flux is a transient and stays NaN.
                    let r = same
                        .and_then(|m| m.get(&key))
                        .or_else(|| global_ref.get(&key))
                        .copied()
                        .unwrap_or_else(|| median(l));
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
        let _ = std::fs::remove_dir_all(&root);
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

        // Verify page-level index metadata is emitted by encode().
        let f = File::open(&path).unwrap();
        let md = ArrowReaderMetadata::load(&f, ArrowReaderOptions::new().with_page_index_policy(PageIndexPolicy::Optional)).unwrap();
        assert!(md.metadata().page_index().is_some(), "expected page index in written parquet");

        let c = s.light_curves("test", &[7 * 2999, 14, 15], true).unwrap();
        assert_eq!(c.iter().map(|c| c.source_id).collect::<Vec<_>>(), [14, 7 * 2999]);
        assert!(c[0].time.len() == 100 && c[0].flux[5] == 2.0 && c[0].flux[3].is_nan() && c[0].flag[3] == 1);
        assert_eq!(s.light_curves("test", &[14], false).unwrap()[0].flux[0], 24.0);

        // Unsorted/duplicate `only` IDs work, and key column is projected out when not requested.
        let filtered = read(&path, Table::Measurements, &["time", "flux"], Some(("source_id", &[7 * 2999, 14, 14, 7 * 2999]))).unwrap();
        assert_eq!(filtered.iter().map(RecordBatch::num_rows).sum::<usize>(), 200);
        assert!(filtered.iter().all(|b| b.column_by_name("source_id").is_none()));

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

        // Cross-section ref_flux lookup: reference stored in a different section filename is found.
        std::fs::remove_file(s.path(Table::Sources, "test", "a-1").unwrap()).unwrap();
        let other_o = Origin { dataset: "test".into(), section: "other".into(), software: "test".into(), more: vec![] };
        let other_src = Table::Sources.batch(vec![
            ("dataset", same("test", 1)), ("band", same("r", 1)), ("source_id", i64s([14])), ("healpix29", i64s([1])), ("ra", f64s([1.0])),
            ("dec", f64s([1.0])), ("epoch", f64s([2016.0])), ("ref_flux", f64s([12.0])),
        ]).unwrap();
        s.write(Table::Sources, &other_o, &other_src).unwrap();
        assert_eq!(s.light_curves("test", &[14], true).unwrap()[0].flux[5], 2.0);
        std::fs::remove_file(s.path(Table::Sources, "test", "other").unwrap()).unwrap();

        // Without a sources table, each curve is relative to its own median.
        let c = s.light_curves("test", &[14], true).unwrap();
        assert!(c[0].flux[5] == 1.0 && c[0].flux_err[5] == 0.5 / 24.0 && c[0].flux[3].is_nan());

        // Nullable key column handling in `read(..., only)`.
        let lm_o = Origin { dataset: "all".into(), section: "nullkeys".into(), software: "test".into(), more: vec![] };
        let lm = Table::LinkMembers.batch(vec![
            ("link_id", i64s([1, 2, 3])),
            ("event_id", i64_opt([Some(10), None, Some(30)])),
            ("time", f64s([1.0, 2.0, 3.0])),
        ]).unwrap();
        let lm_path = s.write(Table::LinkMembers, &lm_o, &lm).unwrap();
        let got_lm = read(&lm_path, Table::LinkMembers, &["link_id"], Some(("event_id", &[30, 10, 10]))).unwrap();
        let got_ids: Vec<i64> = got_lm.iter().flat_map(|b| column::ids(b, "link_id").unwrap()).collect();
        assert_eq!(got_ids, [1, 3]);
        assert!(got_lm.iter().all(|b| b.column_by_name("event_id").is_none()));

        // Invalid dataset names are rejected by both path() and files().
        assert!(s.read(Table::Measurements, None, &["nothing"], None).is_err());
        assert!(read(&path, Table::Sources, &["ra"], None).is_err());
        assert!(s.path(Table::Events, "Bad", "x").is_err() && s.path(Table::Events, "a", "../x").is_err());
        assert!(s.files(Table::Events, Some("../evil")).is_err());
        assert!(s.files(Table::Events, Some("Bad")).is_err());

        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn concurrent_writes_do_not_collide() {
        let root = std::env::temp_dir().join(format!("photdata-concurrent-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let s = std::sync::Arc::new(Store::new(&root));
        let handles: Vec<_> = (0..8)
            .map(|t| {
                let s = s.clone();
                std::thread::spawn(move || {
                    for k in 0..5 {
                        let b = Table::Bands
                            .batch(vec![
                                ("dataset", same("test", 1)),
                                ("band", strings([format!("b{t}_{k}")])),
                                ("native_unit", same("uJy", 1)),
                            ])
                            .unwrap();
                        let o = Origin { dataset: "test".into(), section: "shared".into(), software: "test".into(), more: vec![] };
                        s.write(Table::Bands, &o, &b).unwrap();
                    }
                })
            })
            .collect();
        for h in handles {
            h.join().unwrap();
        }
        let rows = s.read(Table::Bands, Some("test"), &["band"], None).unwrap();
        assert_eq!(rows.iter().map(RecordBatch::num_rows).sum::<usize>(), 1);
        std::fs::remove_dir_all(root).unwrap();
    }
}
