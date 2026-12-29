//! The result files of a section. All knowledge of their layout is in this file.
//!
//! The columns are those of the `gaiaphot` commands, so the light curves can be read by `gaiaphot
//! lightcurves` and `gaiaphot events`. They will become the common tables of `photdata`.

use crate::config::Config;
use crate::steps::{Curves, Found, Results};
use anyhow::Result;
use arrow::array::{ArrayRef, Float32Array, Float64Array, Int64Array, RecordBatch, StringArray, UInt32Array};
use gaiaphot::lightcurve::Summary;
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use std::sync::Arc;

/// Raise when the columns change.
pub const VERSION: u32 = 1;

pub const DATASET: &str = "gaia_dr4";
const TABLES: [&str; 3] = ["stars", "events", "curves"];

pub fn path(table: &str, section: &str) -> String {
    format!("store/{table}/{DATASET}/{section}.parquet")
}

/// Every file a section can have, whatever the settings.
pub fn paths(section: &str) -> Vec<String> {
    TABLES.iter().map(|t| path(t, section)).collect()
}

/// Name and content of each file.
pub fn encode(section: &str, c: &Curves, r: &Results, cfg: &Config, info: &[(&str, String)]) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out = vec![(path("events", section), parquet(&events(c, &r.events)?, info)?)];
    if cfg.save.stars {
        out.push((path("stars", section), parquet(&stars(c, &r.summaries)?, info)?));
    }
    if cfg.save.curves {
        out.push((path("curves", section), parquet(&curves(c, &r.events)?, info)?));
    }
    Ok(out)
}

fn parquet(b: &RecordBatch, info: &[(&str, String)]) -> Result<Vec<u8>> {
    let info = info.iter().map(|(k, v)| KeyValue::new(k.to_string(), v.clone())).collect();
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_key_value_metadata(Some(info))
        .build();
    let mut w = ArrowWriter::try_new(Vec::new(), b.schema(), Some(props))?;
    w.write(b)?;
    Ok(w.into_inner()?)
}

fn stars(c: &Curves, s: &[Summary]) -> Result<RecordBatch> {
    let real = |g: fn(&Summary) -> f64| Arc::new(Float32Array::from_iter_values(s.iter().map(|s| g(s) as f32))) as ArrayRef;
    let count = |g: fn(&Summary) -> usize| Arc::new(UInt32Array::from_iter_values(s.iter().map(|s| g(s) as u32))) as ArrayRef;
    Ok(RecordBatch::try_from_iter([
        ("source_id", Arc::new(Int64Array::from(c.sources.clone())) as ArrayRef),
        ("n", count(|s| s.n)),
        ("mean_mag", real(|s| s.mean_mag)),
        ("mean_mag_error", real(|s| s.mean_mag_err)),
        ("n_clipped", count(|s| s.clipped.n)),
        ("clipped_mean", real(|s| s.clipped.mean)),
        ("clipped_median", real(|s| s.clipped.median)),
        ("clipped_std", real(|s| s.clipped.std)),
        ("chi2_red", real(|s| s.chi2_red)),
        ("best_frequency", real(|s| s.peak.freq)),
        ("ls_power", real(|s| s.peak.power)),
        ("ls_fap", Arc::new(Float64Array::from_iter_values(s.iter().map(|s| s.peak.fap)))),
    ])?)
}

fn events(c: &Curves, e: &[Found]) -> Result<RecordBatch> {
    let real = |g: &dyn Fn(&Found) -> f64| Arc::new(Float64Array::from_iter_values(e.iter().map(g))) as ArrayRef;
    let same_star = e.chunk_by(|a, b| a.star == b.star).flat_map(|s| s.iter().map(|_| s.len() as u32));
    Ok(RecordBatch::try_from_iter_with_nullable([
        ("source_id", Arc::new(Int64Array::from_iter_values(e.iter().map(|e| c.sources[e.star]))) as ArrayRef, false),
        ("events_of_source", Arc::new(UInt32Array::from_iter_values(same_star)), false),
        ("start_time", real(&|e| c.time[e.event.start]), false),
        ("end_time", real(&|e| c.time[e.event.start + e.event.width - 1]), false),
        ("points", Arc::new(UInt32Array::from_iter_values(e.iter().map(|e| e.event.width as u32))), false),
        ("level", real(&|e| e.event.level), false),
        ("height", real(&|e| e.event.height), false),
        ("snr", real(&|e| e.event.snr), false),
        ("outside_chi2", real(&|e| e.event.outside_chi2), false),
        ("rejected", Arc::new(StringArray::from_iter(e.iter().map(|e| e.rejected.as_deref()))), true),
    ])?)
}

/// Full light curves of the stars that have an event nobody rejected.
fn curves(c: &Curves, e: &[Found]) -> Result<RecordBatch> {
    let mut stars: Vec<usize> = e.iter().filter(|e| e.rejected.is_none()).map(|e| e.star).collect();
    stars.dedup();
    let points = || stars.iter().flat_map(|&s| c.offsets[s]..c.offsets[s + 1]);
    let column = |v: &[f64]| Arc::new(Float64Array::from_iter_values(points().map(|k| v[k]))) as ArrayRef;
    let ids = stars.iter().flat_map(|&s| std::iter::repeat_n(c.sources[s], c.offsets[s + 1] - c.offsets[s]));
    Ok(RecordBatch::try_from_iter([
        ("source_id", Arc::new(Int64Array::from_iter_values(ids)) as ArrayRef),
        ("g_obs_time", column(&c.time)),
        ("g_flux", column(&c.flux)),
        ("g_flux_error", column(&c.err)),
    ])?)
}
