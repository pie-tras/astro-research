//! The result files of a section. All knowledge of their layout is in this file.
//!
//! They are the common tables of `photdata`, and two of our own: `stars`, with a row per star, and `bright`, with the
//! transits of bright stars. Those also disturb stars of other sections, which can be looked up once all are done.

use crate::config::Config;
use crate::steps::{Curves, Found, Results};
use anyhow::{Context, Result};
use arrow::array::{ArrayRef, BooleanArray, Float32Array, Float64Array, Int64Array, Int64Builder, ListBuilder, RecordBatch, UInt32Array};
use arrow::compute::{concat_batches, filter_record_batch};
use gaiaphot::lightcurve::Summary;
use gaiaphot::vet::{self, Status};
use parquet::arrow::ArrowWriter;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::metadata::KeyValue;
use parquet::file::properties::WriterProperties;
use photdata::column::{self, f64s, i32s, i64s, same, string_opt, strings};
use photdata::schema::Table;
use photdata::store::Origin;
use photdata::{gaia, id, sky, time};
use std::sync::Arc;

/// Raise when what is written into the tables changes.
pub const VERSION: u32 = 3;

const STARS: &str = "stars";
const BRIGHT: &str = "bright";
const COMMON: [Table; 3] = [Table::Events, Table::Exposures, Table::Measurements];

pub fn path(table: &str, section: &str) -> String {
    format!("store/{table}/{}/{section}.parquet", gaia::DR4)
}

/// Every file a section can have, whatever the settings.
pub fn paths(section: &str) -> Vec<String> {
    COMMON.iter().map(|t| t.name()).chain([STARS, BRIGHT]).map(|t| path(t, section)).collect()
}

/// Name and content of each file.
pub fn encode(c: &Curves, r: &Results, cfg: &Config, o: &Origin) -> Result<Vec<(String, Vec<u8>)>> {
    let mut out = vec![
        common(Table::Events, &events(c, &r.events)?, o)?,
        common(Table::Exposures, &gaia::passes(&c.raw)?, o)?,
        (path(BRIGHT, &o.section), own(BRIGHT, &RecordBatch::try_from_iter([("transit_id", i64s(r.bright.iter().copied()))])?, o)?),
    ];
    if cfg.save.stars {
        out.push((path(STARS, &o.section), own(STARS, &stars(c, &r.summaries)?, o)?));
    }
    if cfg.save.curves {
        out.push(common(Table::Measurements, &measurements(c, &r.events)?, o)?);
    }
    Ok(out)
}

/// The table that says what Gaia's bands are; the same for all sections.
pub fn bands() -> Result<(String, Vec<u8>)> {
    let o = Origin { dataset: gaia::DR4.into(), section: "all".into(), software: format!("survey {}", env!("SURVEY_COMMIT")), more: Vec::new() };
    common(Table::Bands, &gaia::bands()?, &o)
}

fn common(table: Table, rows: &RecordBatch, o: &Origin) -> Result<(String, Vec<u8>)> {
    Ok((path(table.name(), &o.section), photdata::store::encode(table, o, rows)?))
}

/// A file of rows that were read from `stars` files.
pub fn encode_stars(rows: &RecordBatch, o: &Origin) -> Result<Vec<u8>> {
    own(STARS, rows, o)
}

fn own(table: &str, b: &RecordBatch, o: &Origin) -> Result<Vec<u8>> {
    let notes = [("table", table), ("dataset", &o.dataset), ("section", &o.section), ("software", &o.software)];
    let notes = notes.into_iter().chain(o.more.iter().map(|(k, v)| (k.as_str(), v.as_str())));
    let props = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
        .set_key_value_metadata(Some(notes.map(|(k, v)| KeyValue::new(k.to_string(), v.to_string())).collect()))
        .build();
    let mut w = ArrowWriter::try_new(Vec::new(), b.schema(), Some(props))?;
    w.write(b)?;
    Ok(w.into_inner()?)
}

/// 32-bit numbers, because there are about 2.8 billion rows. Missing ones are null.
fn stars(c: &Curves, s: &[Summary]) -> Result<RecordBatch> {
    let real = |g: fn(&Summary) -> f64| {
        Arc::new(s.iter().map(|s| Some(g(s) as f32).filter(|x| x.is_finite())).collect::<Float32Array>()) as ArrayRef
    };
    let count = |g: fn(&Summary) -> usize| Arc::new(UInt32Array::from_iter_values(s.iter().map(|s| g(s) as u32))) as ArrayRef;
    Ok(RecordBatch::try_from_iter_with_nullable([
        ("source_id", Arc::new(Int64Array::from(c.sources.clone())) as ArrayRef, false),
        ("n", count(|s| s.n), false),
        ("mean_mag", real(|s| s.mean_mag), true),
        ("mean_mag_error", real(|s| s.mean_mag_err), true),
        ("n_clipped", count(|s| s.clipped.n), false),
        ("clipped_mean", real(|s| s.clipped.mean), true),
        ("clipped_median", real(|s| s.clipped.median), true),
        ("clipped_std", real(|s| s.clipped.std), true),
        ("chi2_red", real(|s| s.chi2_red), true),
        ("best_frequency", real(|s| s.peak.freq), true),
        ("ls_power", real(|s| s.peak.power), true),
        // Reaches far below what 32 bits can hold.
        ("ls_fap", Arc::new(s.iter().map(|s| Some(s.peak.fap).filter(|x| x.is_finite())).collect::<Float64Array>()), true),
    ])?)
}

fn events(c: &Curves, e: &[Found]) -> Result<RecordBatch> {
    let band = &gaia::BANDS[0];
    let n = e.len();
    let real = |g: &dyn Fn(&Found) -> f64| f64s(e.iter().map(g));
    let source = |e: &Found| c.sources[e.star];
    let tdb = |k: usize| time::tcb_to_tdb(c.time[k]);
    // The point furthest from the level, in the direction of the event and in units of its error.
    let peaks: Vec<usize> = e
        .iter()
        .map(|e| {
            let v = &e.event;
            let height = |k: &usize| (c.flux[*k] - v.level) / c.err[*k] * v.snr.signum();
            let usable = (v.start..v.start + v.width).filter(|&k| c.flux[k].is_finite() && c.err[k] > 0.0);
            usable.max_by(|a, b| height(a).total_cmp(&height(b))).context("an event without a usable point")
        })
        .collect::<Result<_>>()?;
    let places: Vec<(f64, f64)> = e.iter().map(|e| gaia::cell_position(source(e))).collect();
    let amplitude = |e: &Found| e.event.height * e.event.level * band.ujy;
    // Most events are rejected, and nobody asks where they were seen.
    let mut transits = ListBuilder::new(Int64Builder::new());
    for e in e {
        match c.transit.get(e.event.start..e.event.start + e.event.width) {
            Some(t) if worth_a_look(e) => transits.append_value(t.iter().map(|&t| Some(t))),
            _ => transits.append_null(),
        }
    }
    let same_star: Vec<usize> = e.chunk_by(|a, b| a.star == b.star).flat_map(|s| s.iter().map(|_| s.len())).collect();
    let params = e.iter().zip(&same_star).map(|(e, n)| {
        serde_json::json!({"outside_chi2": (e.event.outside_chi2 * 1e3).round() / 1e3, "events_of_source": n}).to_string()
    });
    Table::Events.batch(vec![
        ("event_id", i64s(e.iter().zip(&peaks).map(|(e, &k)| id::event(gaia::DR4, "box", band.name, source(e), tdb(k))))),
        ("dataset", same(gaia::DR4, n)),
        ("band", same(band.name, n)),
        ("search", same("box", n)),
        ("kind", strings(e.iter().map(|e| if e.event.snr < 0.0 { "dip" } else { "brightening" }))),
        ("source_id", i64s(e.iter().map(source))),
        ("healpix29", i64s(places.iter().map(|p| sky::healpix29(p.0, p.1)))),
        ("ra", f64s(places.iter().map(|p| p.0))),
        ("dec", f64s(places.iter().map(|p| p.1))),
        ("ra_err", f64s(vec![gaia::CELL_ERR; n])),
        ("dec_err", f64s(vec![gaia::CELL_ERR; n])),
        ("time_start", real(&|e| tdb(e.event.start))),
        ("time_peak", f64s(peaks.iter().map(|&k| tdb(k)))),
        ("time_end", real(&|e| tdb(e.event.start + e.event.width - 1))),
        ("n_points", i32s(e.iter().map(|e| e.event.width as i32))),
        ("snr", real(&|e| e.event.snr.abs())),
        ("baseline", real(&|e| e.event.level * band.ujy)),
        ("amplitude", real(&amplitude)),
        ("amplitude_err", real(&|e| amplitude(e).abs() / e.event.snr.abs())),
        ("params", strings(params)),
        ("transit_ids", Arc::new(transits.finish())),
        ("vet_status", strings(e.iter().map(|e| e.verdict.status.name()))),
        ("vet_reasons", string_opt(e.iter().map(|e| Some(vet::reason_names(e.verdict.reasons)).filter(|r| !r.is_empty())))),
    ])
}

/// Not rejected, or only because the star varies often, as flare stars do.
fn worth_a_look(e: &Found) -> bool {
    e.verdict.status != Status::Reject || e.verdict.reasons == vet::BUSY_STAR
}

/// Light curves in all bands of the stars that have an event [`worth_a_look`].
fn measurements(c: &Curves, e: &[Found]) -> Result<RecordBatch> {
    let mut ids: Vec<i64> = e.iter().filter(|e| worth_a_look(e)).map(|e| c.sources[e.star]).collect();
    ids.dedup();
    let mut kept = Vec::new();
    for b in &c.raw {
        let keep: BooleanArray = column::ids(b, "source_id")?.iter().map(|i| Some(ids.binary_search(i).is_ok())).collect();
        kept.push(filter_record_batch(b, &keep)?);
    }
    let schema = kept.first().context("the section is empty")?.schema();
    gaia::measurements(&concat_batches(&schema, &kept)?)
}
