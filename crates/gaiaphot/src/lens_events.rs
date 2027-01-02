//! Microlensing events of a dataset in the common store, as rows of its events table.
//!
//! After fitting each star with [`crate::lens::classify`], [`save_with`] (and [`save`] with default
//! [`VetOptions`]) applies section-wide and baseline vetting before writing `Table::Events`:
//!
//! - [`COINCIDENT_PEAK`]: too many distinct `Lens` candidates in the section peak within the same
//!   short, multi-day, or multi-week window relative to the empirical observation density.
//! - [`CORRELATED_NEIGHBOR`]: nearby stars (`3"`–`3'` away, excluding `< 3"` crowded PSF wings) in
//!   the same band brighten synchronously with the candidate's lens profile (catching localized
//!   persistence, scattered light, diffraction spikes, and ZP/background jumps).
//! - [`PERIODIC_BASELINE`]: out-of-event fit residuals show statistically significant Lomb-Scargle
//!   periodicity with non-trivial amplitude relative to the candidate peak.
//! - [`ACTIVE_BASELINE`]: out-of-event fit residuals exhibit significant multi-season/chronological
//!   baseline drift or time-correlated scatter relative to point-to-point empirical noise.
//!
//! Rejected events are still written with `vet_status = "reject"` and comma-separated `vet_reasons`
//! so downstream consumers (`correlate`, `eventview`) skip them while keeping full audit provenance.

use crate::ffp_filter::{self, FfpFilterOptions};
use crate::lens::{self, Band, Fit, Options, Report, Verdict};
use crate::ls;
use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ArrowReaderOptions, ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder};
use photdata::column::{f64s, flags, i32s, i64s, ids, numbers, same, string_opt, strings, texts};
use photdata::schema::Table;
use photdata::store::{self, Origin, Store};
use photdata::{gaia, id, sky};
use rayon::prelude::*;
use std::collections::HashMap;
use std::f64::consts::TAU;
use std::fs::File;
use std::path::Path;

/// Rejection reason bits written into `vet_reasons`.
pub const COINCIDENT_PEAK: u32 = 1;
pub const CORRELATED_NEIGHBOR: u32 = 1 << 1;
pub const PERIODIC_BASELINE: u32 = 1 << 2;
pub const ACTIVE_BASELINE: u32 = 1 << 3;

pub const REASON_NAMES: [(u32, &str); 4] = [
    (COINCIDENT_PEAK, "coincident_peak"),
    (CORRELATED_NEIGHBOR, "correlated_neighbor"),
    (PERIODIC_BASELINE, "periodic_baseline"),
    (ACTIVE_BASELINE, "active_baseline"),
];

/// Names of the active vetting rejection reasons, comma-separated.
pub fn reason_names(reasons: u32) -> String {
    REASON_NAMES.iter().filter(|(bit, _)| reasons & bit != 0).map(|(_, name)| *name).collect::<Vec<_>>().join(",")
}

/// Thresholds for section-wide cross-star coincidence and baseline-activity vetting.
#[derive(Clone, Copy, Debug)]
pub struct VetOptions {
    /// Half-widths (in time units, days for TDB) tested for section-wide peak clustering.
    pub coincidence_windows: [f64; 5],
    /// Minimum number of *other* `Lens` stars inside a window (`2` = cluster of at least 3 stars).
    pub min_coincident_others: usize,
    /// Minimum observed/expected ratio for temporal peak clustering.
    pub min_coincident_ratio: f64,
    /// Maximum Bonferroni-adjusted Poisson tail probability for temporal peak clustering.
    pub max_coincident_fap: f64,
    /// Maximum fraction of total section observations a coincidence window may span.
    pub max_window_obs_fraction: f64,

    /// Minimum separation (arcsec) for neighbor correlation, excluding `< 3"` PSF-wing bleed.
    pub min_neighbor_sep_arcsec: f64,
    /// Maximum separation (arcsec) for localized SCA/amplifier neighbor correlation (`180"` = `3'`).
    pub neighbor_radius_arcsec: f64,
    /// Maximum number of nearby field stars evaluated per candidate.
    pub max_neighbors: usize,
    /// Single-neighbor template-matched SNR and Pearson correlation cut (synchronous pair / spike).
    pub neighbor_single_snr: f64,
    pub neighbor_single_corr: f64,
    /// Multi-neighbor (`>= 2` neighbors) template-matched SNR and correlation cut.
    pub neighbor_multi_snr: f64,
    pub neighbor_multi_corr: f64,
    pub min_correlated_neighbors: usize,
    /// Ensemble local-patch median neighbor SNR cut (requires `>= 5` evaluated neighbors).
    pub neighbor_ensemble_snr: f64,

    /// Minimum out-of-event points required before running baseline periodicity / activity tests.
    pub min_baseline_points: usize,
    /// Maximum GLS frequency searched (cycles per time unit) on out-of-event residuals.
    pub max_ls_freq: f64,
    /// Minimum GLS power, maximum Baluev FAP, and minimum sinusoid semi-amplitude / event peak ratio.
    pub min_periodic_power: f64,
    pub max_periodic_fap: f64,
    pub min_periodic_ratio: f64,

    /// Time gap defining separate observing seasons for multi-season baseline drift checks.
    pub season_gap_days: f64,
    /// Minimum empirical significance (`sigma`) and peak-fraction for block/seasonal baseline drift.
    pub min_drift_sigma: f64,
    pub min_drift_ratio: f64,
    /// Minimum `mad_out / sigma_diff`, correlated amplitude / event peak ratio, and formal outside `chi2_red`.
    pub min_corr_scatter_ratio: f64,
    pub min_corr_amp_ratio: f64,
    pub min_active_noise: f64,

    /// Target maximum valid measurements held in RAM per Pass-1 streaming chunk (complete stars are
    /// never split across chunks; `usize::MAX` loads the whole section as a single chunk).
    pub chunk_points: usize,
    /// When true, gate `lens::classify` in Pass 1 with [`ffp_filter::scan_ffp`] across bands.
    pub use_ffp_prefilter: bool,
    /// Matched-filter options used when `use_ffp_prefilter` is true.
    pub ffp_options: FfpFilterOptions,
}

impl Default for VetOptions {
    fn default() -> Self {
        Self {
            coincidence_windows: [0.01, 0.05, 0.5, 3.0, 15.0],
            min_coincident_others: 2,
            min_coincident_ratio: 2.5,
            max_coincident_fap: 1e-3,
            max_window_obs_fraction: 0.75,

            min_neighbor_sep_arcsec: 3.0,
            neighbor_radius_arcsec: 180.0,
            max_neighbors: 64,
            neighbor_single_snr: 7.0,
            neighbor_single_corr: 0.65,
            neighbor_multi_snr: 4.5,
            neighbor_multi_corr: 0.40,
            min_correlated_neighbors: 2,
            neighbor_ensemble_snr: 2.5,

            min_baseline_points: 20,
            max_ls_freq: 5.0,
            min_periodic_power: 0.20,
            max_periodic_fap: 1e-4,
            min_periodic_ratio: 0.10,

            season_gap_days: 30.0,
            min_drift_sigma: 5.0,
            min_drift_ratio: 0.15,
            min_corr_scatter_ratio: 2.0,
            min_corr_amp_ratio: 0.10,
            min_active_noise: 2.0,

            chunk_points: 4_000_000,
            use_ffp_prefilter: false,
            ffp_options: FfpFilterOptions::default(),
        }
    }
}

/// Diagnostic vetting metrics recorded for each microlensing candidate.
#[derive(Clone, Copy, Debug)]
pub struct VetReport {
    pub reasons: u32,
    pub coincident_others: usize,
    pub coincident_p: f64,
    pub coincident_window: f64,
    pub neighbors_checked: usize,
    pub neighbor_hits: usize,
    pub neighbor_max_snr: f64,
    pub neighbor_max_corr: f64,
    pub neighbor_median_snr: f64,
    pub baseline_ls_power: f64,
    pub baseline_ls_fap: f64,
    pub baseline_ls_ratio: f64,
    pub baseline_drift_z: f64,
    pub baseline_drift_ratio: f64,
    pub baseline_corr_ratio: f64,
    pub baseline_corr_amp_ratio: f64,
}

impl Default for VetReport {
    fn default() -> Self {
        Self {
            reasons: 0,
            coincident_others: 0,
            coincident_p: 1.0,
            coincident_window: f64::NAN,
            neighbors_checked: 0,
            neighbor_hits: 0,
            neighbor_max_snr: f64::NAN,
            neighbor_max_corr: f64::NAN,
            neighbor_median_snr: f64::NAN,
            baseline_ls_power: f64::NAN,
            baseline_ls_fap: f64::NAN,
            baseline_ls_ratio: f64::NAN,
            baseline_drift_z: f64::NAN,
            baseline_drift_ratio: f64::NAN,
            baseline_corr_ratio: f64::NAN,
            baseline_corr_amp_ratio: f64::NAN,
        }
    }
}

/// What was done with one section.
pub struct Done {
    pub section: String,
    pub stars: usize,
    /// Surviving (non-rejected) microlensing candidates written as `unconfirmed`.
    pub lenses: usize,
    /// Candidates flagged as `reject` by section/baseline vetting.
    pub rejected: usize,
}

#[derive(Default)]
struct Points {
    time: Vec<f64>,
    flux: Vec<f64>,
    err: Vec<f64>,
}

struct Star {
    id: i64,
    /// One per band asked for; empty where the star has none.
    bands: Vec<Points>,
}

struct Found<'a> {
    star_idx: usize,
    star: &'a Star,
    report: Report,
}

struct FoundOwned {
    star: Star,
    report: Report,
}

/// Compact per-star record of which bands contain at least 13 valid points (neighbor eligibility).
struct EligibleStars {
    stride: usize,
    ids: Vec<i64>,
    bits: Vec<u64>,
}

impl EligibleStars {
    fn new(n_bands: usize) -> Self {
        Self { stride: n_bands.div_ceil(64).max(1), ids: Vec::new(), bits: Vec::new() }
    }

    fn record(&mut self, star: &Star) {
        let mut any = false;
        let base = self.bits.len();
        self.bits.resize(base + self.stride, 0);
        for (k, b) in star.bands.iter().enumerate() {
            if b.time.len() >= 13 {
                self.bits[base + (k / 64)] |= 1u64 << (k % 64);
                any = true;
            }
        }
        if any {
            self.ids.push(star.id);
        } else {
            self.bits.truncate(base);
        }
    }

    #[inline]
    fn id(&self, idx: usize) -> i64 {
        self.ids[idx]
    }

    #[inline]
    fn has_band(&self, idx: usize, band_idx: usize) -> bool {
        let word = self.bits[idx * self.stride + (band_idx / 64)];
        (word & (1u64 << (band_idx % 64))) != 0
    }
}

/// Fit every star of a dataset and save those that look like lensing, one file per section. Sections without any of
/// the `bands` are skipped. `section` picks one.
///
/// The file is named after the section with `-microlensing` added, so that it stands beside other searches' events.
pub fn save(store: &Store, dataset: &str, section: Option<&str>, bands: &[String], opt: Options) -> Result<Vec<Done>> {
    save_with(store, dataset, section, bands, opt, VetOptions::default())
}

/// As [`save`], with explicit [`VetOptions`] for cross-star coincidence, baseline-activity vetting,
/// bounded-RAM chunked streaming, and optional FFP matched-filter pre-filtering.
pub fn save_with(store: &Store, dataset: &str, section: Option<&str>, bands: &[String], opt: Options, vet_opt: VetOptions) -> Result<Vec<Done>> {
    ensure!(!bands.is_empty() && bands.iter().enumerate().all(|(i, b)| !bands[..i].contains(b)), "bands must be given once each");
    let opt = Options { only_events: true, ..opt };
    let mut done = Vec::new();
    for path in store.files(Table::Measurements, Some(dataset))? {
        let name = path.file_stem().context("a file without a name")?.to_string_lossy().into_owned();
        if section.is_some_and(|s| s != name) {
            continue;
        }
        let (t_min, t_max, time_total, valid_rows) = prescan_time_bounds(&path, bands)?;
        if valid_rows == 0 {
            continue;
        }
        let (star_count, found_owned, hist, eligible) = stream_pass1(&path, bands, opt, &vet_opt, t_min, t_max, time_total)?;
        if star_count == 0 {
            continue;
        }
        let found: Vec<Found<'_>> = found_owned
            .iter()
            .enumerate()
            .map(|(star_idx, f)| Found { star_idx, star: &f.star, report: f.report.clone() })
            .collect();
        let fp = load_found_places(store, dataset, &name, &found)?;
        let vets = vet_section_streamed(&path, dataset, bands, &found, &fp.known, &hist, &eligible, opt.gamma, &vet_opt)?;
        let rejected = vets.iter().filter(|v| v.reasons != 0).count();
        let kept = found.len() - rejected;
        let origin = Origin {
            dataset: dataset.into(),
            section: format!("{name}-microlensing"),
            software: format!("gaiaphot {}", env!("CARGO_PKG_VERSION")),
            more: vec![("settings".into(), serde_json::json!({ "bands": bands, "limb_darkening": opt.gamma, "min_improvement": opt.min_improvement }).to_string())],
        };
        // Also when nothing was found, to replace the file of an earlier run.
        store.write(Table::Events, &origin, &table(dataset, bands, opt.gamma, &found, &fp.places, &vets)?)?;
        done.push(Done { section: name, stars: star_count, lenses: kept, rejected });
    }
    ensure!(!done.is_empty(), "no measurements of {dataset} in {} in {}", bands.join(", "), store.root.display());
    Ok(done)
}

fn open_measurement_reader(path: &Path, columns: &[&str]) -> Result<ParquetRecordBatchReader> {
    let go = || -> Result<ParquetRecordBatchReader> {
        let file = File::open(path)?;
        let meta = ArrowReaderMetadata::load(&file, ArrowReaderOptions::default())?;
        let notes = meta.metadata().file_metadata().key_value_metadata();
        let note = |k: &str| notes.into_iter().flatten().find(|n| n.key == k).and_then(|n| n.value.clone()).unwrap_or_default();
        ensure!(
            note("format_version") == photdata::FORMAT_VERSION,
            "format version is '{}', not {}",
            note("format_version"),
            photdata::FORMAT_VERSION
        );
        ensure!(note("table") == Table::Measurements.name(), "this is table '{}', not {}", note("table"), Table::Measurements.name());
        let schema = meta.metadata().file_metadata().schema_descr_ptr();
        let roots = columns.iter().map(|n| meta.schema().index_of(n).with_context(|| format!("no column {n}"))).collect::<Result<Vec<_>>>()?;
        let mask = ProjectionMask::roots(&schema, roots);
        Ok(ParquetRecordBatchReaderBuilder::new_with_metadata(file, meta).with_projection(mask).with_batch_size(1 << 16).build()?)
    };
    go().with_context(|| path.display().to_string())
}

/// Fast O(1)-RAM pre-scan over filtered measurement rows to establish exact `TimeHistogram` bounds.
fn prescan_time_bounds(path: &Path, bands: &[String]) -> Result<(f64, f64, u64, u64)> {
    let (mut t_min, mut t_max, mut time_total, mut valid_rows) = (f64::INFINITY, f64::NEG_INFINITY, 0u64, 0u64);
    for b in open_measurement_reader(path, &["band", "time", "flux", "flux_err", "flag"])? {
        let b = b?;
        let (band, flag) = (texts(&b, "band")?, flags(&b, "flag")?);
        let (t, f, e) = (numbers(&b, "time")?, numbers(&b, "flux")?, numbers(&b, "flux_err")?);
        for i in 0..b.num_rows() {
            if bands.iter().any(|x| band[i].as_ref() == Some(x)) && flag[i] == 0 && f[i].is_finite() && e[i] > 0.0 {
                valid_rows += 1;
                if t[i].is_finite() {
                    t_min = t_min.min(t[i]);
                    t_max = t_max.max(t[i]);
                    time_total += 1;
                }
            }
        }
    }
    Ok((t_min, t_max, time_total, valid_rows))
}

fn flush_chunk(
    chunk: Vec<Star>,
    opt: Options,
    vet_opt: &VetOptions,
    hist: &mut TimeHistogramBuilder,
    eligible: &mut EligibleStars,
    star_count: &mut usize,
    found: &mut Vec<FoundOwned>,
) {
    if chunk.is_empty() {
        return;
    }
    for s in &chunk {
        for b in &s.bands {
            for &t in &b.time {
                hist.add(t);
            }
        }
        eligible.record(s);
    }
    *star_count += chunk.len();
    let hits: Vec<FoundOwned> = chunk
        .into_par_iter()
        .filter_map(|star| {
            if vet_opt.use_ffp_prefilter {
                let passes = star.bands.iter().any(|b| {
                    !b.time.is_empty() && ffp_filter::scan_ffp(&b.time, &b.flux, &b.err, &vet_opt.ffp_options).passes_prefilter
                });
                if !passes {
                    return None;
                }
            }
            let curves: Vec<Band> = star.bands.iter().map(|b| Band { time: &b.time, flux: &b.flux, err: &b.err }).collect();
            let report = lens::classify(&curves, opt)?;
            (report.verdict == Verdict::Lens).then_some(FoundOwned { star, report })
        })
        .collect();
    found.extend(hits);
}

/// Stream `Table::Measurements` in bounded chunks without ever splitting a `source_id`.
fn stream_pass1(
    path: &Path,
    bands: &[String],
    opt: Options,
    vet_opt: &VetOptions,
    t_min: f64,
    t_max: f64,
    time_total: u64,
) -> Result<(usize, Vec<FoundOwned>, TimeHistogram, EligibleStars)> {
    let mut hist = TimeHistogramBuilder::new(t_min, t_max, time_total);
    let mut eligible = EligibleStars::new(bands.len());
    let mut star_count = 0usize;
    let mut found = Vec::new();
    let mut chunk: Vec<Star> = Vec::new();
    let mut chunk_pts = 0usize;
    let mut current: Option<Star> = None;
    let mut current_pts = 0usize;

    for b in open_measurement_reader(path, &["source_id", "band", "time", "flux", "flux_err", "flag"])? {
        let b = b?;
        let (id, band, flag) = (ids(&b, "source_id")?, texts(&b, "band")?, flags(&b, "flag")?);
        let (t, f, e) = (numbers(&b, "time")?, numbers(&b, "flux")?, numbers(&b, "flux_err")?);
        for i in 0..b.num_rows() {
            let Some(k) = bands.iter().position(|x| band[i].as_ref() == Some(x)) else { continue };
            if flag[i] != 0 || !(f[i].is_finite() && e[i] > 0.0) {
                continue;
            }
            // The table is sorted by source; finish the previous star before starting the next.
            if current.as_ref().is_some_and(|s| s.id != id[i]) {
                let prev = current.take().unwrap();
                chunk.push(prev);
                chunk_pts += current_pts;
                current_pts = 0;
                if chunk_pts >= vet_opt.chunk_points {
                    flush_chunk(std::mem::take(&mut chunk), opt, vet_opt, &mut hist, &mut eligible, &mut star_count, &mut found);
                    chunk_pts = 0;
                }
            }
            let star = current.get_or_insert_with(|| Star { id: id[i], bands: bands.iter().map(|_| Points::default()).collect() });
            let p = &mut star.bands[k];
            p.time.push(t[i]);
            p.flux.push(f[i]);
            p.err.push(e[i]);
            current_pts += 1;
        }
    }
    if let Some(last) = current.take() {
        chunk.push(last);
    }
    flush_chunk(chunk, opt, vet_opt, &mut hist, &mut eligible, &mut star_count, &mut found);
    Ok((star_count, found, hist.finish(), eligible))
}

fn load_neighbors(path: &Path, bands: &[String], need_ids: &[i64]) -> Result<HashMap<i64, Star>> {
    let mut stars: HashMap<i64, Star> = HashMap::with_capacity(need_ids.len());
    if need_ids.is_empty() {
        return Ok(stars);
    }
    for b in store::read(path, Table::Measurements, &["source_id", "band", "time", "flux", "flux_err", "flag"], Some(("source_id", need_ids)))? {
        let (id, band, flag) = (ids(&b, "source_id")?, texts(&b, "band")?, flags(&b, "flag")?);
        let (t, f, e) = (numbers(&b, "time")?, numbers(&b, "flux")?, numbers(&b, "flux_err")?);
        for i in 0..b.num_rows() {
            let Some(k) = bands.iter().position(|x| band[i].as_ref() == Some(x)) else { continue };
            if flag[i] != 0 || !(f[i].is_finite() && e[i] > 0.0) {
                continue;
            }
            let star = stars
                .entry(id[i])
                .or_insert_with(|| Star { id: id[i], bands: bands.iter().map(|_| Points::default()).collect() });
            let p = &mut star.bands[k];
            p.time.push(t[i]);
            p.flux.push(f[i]);
            p.err.push(e[i]);
        }
    }
    Ok(stars)
}

struct FoundPlaces {
    places: Vec<[f64; 4]>,
    known: HashMap<i64, [f64; 4]>,
}

/// Position of each candidate (with error) plus the loaded `Sources` table lookup map for Pass-2 neighbor queries.
fn load_found_places(store: &Store, dataset: &str, section: &str, found: &[Found<'_>]) -> Result<FoundPlaces> {
    if found.is_empty() {
        return Ok(FoundPlaces { places: Vec::new(), known: HashMap::new() });
    }
    let mut known: HashMap<i64, [f64; 4]> = HashMap::new();
    let path = store.path(Table::Sources, dataset, section)?;
    if path.exists() {
        for b in store::read(&path, Table::Sources, &["source_id", "ra", "dec", "ra_err", "dec_err"], None)? {
            let (id, ra, dec) = (ids(&b, "source_id")?, numbers(&b, "ra")?, numbers(&b, "dec")?);
            let (ra_err, dec_err) = (numbers(&b, "ra_err")?, numbers(&b, "dec_err")?);
            known.extend((0..id.len()).map(|i| (id[i], [ra[i], dec[i], ra_err[i], dec_err[i]])));
        }
    }
    let places: Vec<[f64; 4]> = found
        .iter()
        .map(|f| match known.get(&f.star.id) {
            Some(p) => Ok(*p),
            None if dataset == gaia::DR4 => {
                let (ra, dec) = gaia::cell_position(f.star.id);
                Ok([ra, dec, gaia::CELL_ERR, gaia::CELL_ERR])
            }
            None => anyhow::bail!("source {} is not in {}", f.star.id, path.display()),
        })
        .collect::<Result<_>>()?;
    Ok(FoundPlaces { places, known })
}

struct TimeHistogramBuilder {
    t_min: f64,
    t_max: f64,
    bin_dt: f64,
    inv: f64,
    counts: Vec<u64>,
    total: u64,
}

impl TimeHistogramBuilder {
    fn new(t_min: f64, t_max: f64, total: u64) -> Self {
        if total == 0 || !(t_max > t_min) {
            Self { t_min: 0.0, t_max: 0.0, bin_dt: 0.0, inv: 0.0, counts: Vec::new(), total }
        } else {
            let bin_dt = (t_max - t_min) / TimeHistogram::BINS as f64;
            Self { t_min, t_max, bin_dt, inv: 1.0 / bin_dt, counts: vec![0u64; TimeHistogram::BINS], total }
        }
    }

    #[inline]
    fn add(&mut self, t: f64) {
        if !self.counts.is_empty() && t.is_finite() {
            let idx = (((t - self.t_min) * self.inv) as usize).min(TimeHistogram::BINS - 1);
            self.counts[idx] += 1;
        }
    }

    fn finish(self) -> TimeHistogram {
        if self.counts.is_empty() {
            return TimeHistogram { t_min: 0.0, t_max: 0.0, bin_dt: 0.0, prefix: vec![0, self.total], total: self.total };
        }
        let mut prefix = Vec::with_capacity(TimeHistogram::BINS + 1);
        let mut acc = 0u64;
        prefix.push(0);
        for c in self.counts {
            acc += c;
            prefix.push(acc);
        }
        TimeHistogram { t_min: self.t_min, t_max: self.t_max, bin_dt: self.bin_dt, prefix, total: self.total }
    }
}

/// Compact fixed-memory empirical observation density histogram across a section's time span.
struct TimeHistogram {
    t_min: f64,
    t_max: f64,
    bin_dt: f64,
    prefix: Vec<u64>,
    total: u64,
}

impl TimeHistogram {
    const BINS: usize = 8192;

    #[cfg(test)]
    fn build(stars: &[Star]) -> Self {
        let (mut t_min, mut t_max, mut total) = (f64::INFINITY, f64::NEG_INFINITY, 0u64);
        for s in stars {
            for b in &s.bands {
                for &t in &b.time {
                    if t.is_finite() {
                        t_min = t_min.min(t);
                        t_max = t_max.max(t);
                        total += 1;
                    }
                }
            }
        }
        let mut builder = TimeHistogramBuilder::new(t_min, t_max, total);
        for s in stars {
            for b in &s.bands {
                for &t in &b.time {
                    builder.add(t);
                }
            }
        }
        builder.finish()
    }

    /// Fraction of all section observations falling inside `[center - half_width, center + half_width]`.
    fn fraction(&self, center: f64, half_width: f64) -> f64 {
        if self.total == 0 || !(self.t_max > self.t_min) || !(half_width > 0.0) {
            return 1.0;
        }
        let lo_t = (center - half_width).max(self.t_min);
        let hi_t = (center + half_width).min(self.t_max);
        if hi_t <= lo_t {
            return 0.0;
        }
        let n_bins = self.prefix.len() - 1;
        let cdf = |t: f64| -> f64 {
            let pos = ((t - self.t_min) / self.bin_dt).clamp(0.0, n_bins as f64);
            let b = pos.floor() as usize;
            if b >= n_bins {
                return self.total as f64;
            }
            let frac = pos - b as f64;
            let base = self.prefix[b] as f64;
            let count = (self.prefix[b + 1] - self.prefix[b]) as f64;
            base + frac * count
        };
        ((cdf(hi_t) - cdf(lo_t)) / self.total as f64).clamp(0.0, 1.0)
    }

    /// Uniform calendar fraction of `[center - half_width, center + half_width]` clipped to `[t_min, t_max]`.
    fn span_fraction(&self, center: f64, half_width: f64) -> f64 {
        if self.total == 0 || !(self.t_max > self.t_min) || !(half_width > 0.0) {
            return 1.0;
        }
        let lo_t = (center - half_width).max(self.t_min);
        let hi_t = (center + half_width).min(self.t_max);
        if hi_t <= lo_t {
            return 0.0;
        }
        ((hi_t - lo_t) / (self.t_max - self.t_min)).clamp(0.0, 1.0)
    }
}

/// Exact upper-tail Poisson probability `P(X >= k | X ~ Poisson(lambda))` without cancellation or underflow.
pub(crate) fn poisson_tail(k: usize, lambda: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if !(lambda > 0.0) {
        return 0.0;
    }
    if lambda.is_infinite() {
        return 1.0;
    }
    if k == 1 {
        return -(-lambda).exp_m1();
    }
    if (k as f64) <= lambda {
        // Lower tail P(X <= k - 1) <= 0.5; sum downward from its largest term j = k - 1 in log-space
        // so large lambda (>= 745, where exp(-lambda) underflows to 0) stays accurate.
        let km1 = (k - 1) as f64;
        let ln_p = -lambda + km1 * lambda.ln() - libm::lgamma(k as f64);
        let mut term = ln_p.exp();
        if term == 0.0 {
            return 1.0;
        }
        let mut sum = term;
        let mut j = k - 1;
        while j > 0 && term > 1e-16 * sum {
            term *= j as f64 / lambda;
            sum += term;
            j -= 1;
            if (k - 1) - j > 100_000 {
                break;
            }
        }
        return (1.0 - sum).clamp(0.0, 1.0);
    }
    // Direct upper-tail sum starting at j = k avoids catastrophic cancellation down to ~1e-300.
    let kf = k as f64;
    let ln_p = -lambda + kf * lambda.ln() - libm::lgamma(kf + 1.0);
    let mut term = ln_p.exp();
    if term == 0.0 {
        return 0.0;
    }
    let mut sum = term;
    let mut j = k;
    while term > 1e-16 * sum {
        j += 1;
        term *= lambda / j as f64;
        sum += term;
        if j - k > 100_000 {
            break;
        }
    }
    sum.min(1.0)
}

fn median_in_place(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let mid = n / 2;
    let (_, &mut hi, _) = v.select_nth_unstable_by(mid, f64::total_cmp);
    if n % 2 == 1 {
        hi
    } else {
        let (_, &mut lo, _) = v[..mid].select_nth_unstable_by(mid - 1, f64::total_cmp);
        0.5 * (lo + hi)
    }
}

/// Robust standard deviation `1.4826 * MAD` around the median.
fn robust_mad(values: &[f64]) -> (f64, f64) {
    if values.is_empty() {
        return (f64::NAN, f64::NAN);
    }
    let mut buf = values.to_vec();
    let med = median_in_place(&mut buf);
    for x in &mut buf {
        *x = (*x - med).abs();
    }
    (med, 1.4826 * median_in_place(&mut buf))
}

/// Exact inverse-variance weighted sinusoid semi-amplitude `sqrt(a^2 + b^2)` for
/// `y ≈ c0 + a cos(2π f (t - mid)) + b sin(2π f (t - mid))`.
pub(crate) fn sinusoid_amplitude(t: &[f64], y: &[f64], dy: &[f64], freq: f64) -> f64 {
    let n = t.len();
    if n < 4 || !(freq > 0.0 && freq.is_finite()) {
        return 0.0;
    }
    let (lo, hi) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
    let mid = 0.5 * (lo + hi);
    // Scale errors by the smallest positive error before squaring, then normalize weights by `sw`
    // so the normal matrix has a[0][0] == 1 at any flux scale (from Jy to bright Gaia counts).
    let min_err = dy.iter().copied().filter(|&e| e > 0.0 && e.is_finite()).fold(f64::INFINITY, f64::min);
    if !min_err.is_finite() {
        return 0.0;
    }
    let mut a = [[0.0f64; 3]; 3];
    let mut rhs = [0.0f64; 3];
    let mut sw = 0.0;
    for i in 0..n {
        if !(t[i].is_finite() && y[i].is_finite() && dy[i] > 0.0 && dy[i].is_finite()) {
            continue;
        }
        let rel = dy[i] / min_err;
        let w = 1.0 / (rel * rel);
        if !w.is_finite() {
            continue;
        }
        sw += w;
        let (s, c) = (TAU * freq * (t[i] - mid)).sin_cos();
        let row = [1.0, c, s];
        for r in 0..3 {
            rhs[r] += w * row[r] * y[i];
            for col in r..3 {
                a[r][col] += w * row[r] * row[col];
            }
        }
    }
    if !(sw > 0.0 && sw.is_finite()) {
        return 0.0;
    }
    let inv_sw = 1.0 / sw;
    for r in 0..3 {
        rhs[r] *= inv_sw;
        for col in r..3 {
            a[r][col] *= inv_sw;
            a[col][r] = a[r][col];
        }
    }
    let Some(sol) = solve3(a, rhs) else { return 0.0 };
    sol[1].hypot(sol[2])
}

fn solve3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for k in 0..3 {
        let (mut p, mut best) = (k, a[k][k].abs());
        for (i, row) in a.iter().enumerate().skip(k + 1) {
            if row[k].abs() > best {
                (p, best) = (i, row[k].abs());
            }
        }
        if !(best > 1e-12) {
            return None;
        }
        if p != k {
            a.swap(k, p);
            b.swap(k, p);
        }
        let diag = a[k][k];
        for i in (k + 1)..3 {
            let f = a[i][k] / diag;
            b[i] -= f * b[k];
            for j in k..3 {
                a[i][j] -= f * a[k][j];
            }
        }
    }
    let mut x = [0.0; 3];
    for k in (0..3).rev() {
        let mut s = b[k];
        for j in (k + 1)..3 {
            s -= a[k][j] * x[j];
        }
        x[k] = s / a[k][k];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// Streamed section vetting: select spatial neighbors from `EligibleStars` + `Sources`, load only the
/// union of uncached neighbor light curves via `store::read(..., only)`, then run all four checks in parallel.
#[allow(clippy::too_many_arguments)]
fn vet_section_streamed(
    path: &Path,
    dataset: &str,
    bands: &[String],
    found: &[Found<'_>],
    known: &HashMap<i64, [f64; 4]>,
    hist: &TimeHistogram,
    eligible: &EligibleStars,
    gamma: f64,
    opt: &VetOptions,
) -> Result<Vec<VetReport>> {
    if found.is_empty() {
        return Ok(Vec::new());
    }
    let sky_of = |sid: i64| -> Option<[f64; 2]> {
        match known.get(&sid) {
            Some(p) if p[0].is_finite() && p[1].is_finite() => Some([p[0], p[1]]),
            _ if dataset == gaia::DR4 => {
                let (ra, dec) = gaia::cell_position(sid);
                Some([ra, dec])
            }
            _ => None,
        }
    };

    // Build a dec-sorted index of eligible stars (`>= 13` valid points in at least one band).
    let mut by_dec: Vec<(f64, f64, usize)> = (0..eligible.ids.len())
        .filter_map(|i| sky_of(eligible.id(i)).map(|[ra, dec]| (dec, ra, i)))
        .collect();
    by_dec.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.2.cmp(&b.2)));

    let found_map: HashMap<i64, &Star> = found.iter().map(|f| (f.star.id, f.star)).collect();
    let selected: Vec<Option<(usize, Vec<i64>)>> = found
        .iter()
        .map(|cand| select_neighbors(cand, sky_of(cand.star.id), eligible, &by_dec, gamma, opt))
        .collect();

    let mut need_ids: Vec<i64> = selected
        .iter()
        .flatten()
        .flat_map(|(_, ids)| ids.iter().copied())
        .filter(|sid| !found_map.contains_key(sid))
        .collect();
    need_ids.sort_unstable();
    need_ids.dedup();
    let neighbor_stars = load_neighbors(path, bands, &need_ids)?;

    Ok(vet_candidates(found, &selected, hist, gamma, opt, |sid| {
        found_map.get(&sid).copied().or_else(|| neighbor_stars.get(&sid))
    }))
}

/// Evaluate all four section/baseline vetting rules across every `Verdict::Lens` candidate in memory (tests).
#[cfg(test)]
fn vet_section(stars: &[Star], all_sky: &[Option<[f64; 2]>], found: &[Found<'_>], gamma: f64, opt: &VetOptions) -> Vec<VetReport> {
    if found.is_empty() {
        return Vec::new();
    }
    let hist = TimeHistogram::build(stars);
    let n_bands = stars.first().map_or(0, |s| s.bands.len());
    let mut eligible = EligibleStars::new(n_bands);
    let mut by_id: HashMap<i64, &Star> = HashMap::with_capacity(stars.len());
    let mut sky_by_id: HashMap<i64, [f64; 2]> = HashMap::with_capacity(stars.len());
    for (i, s) in stars.iter().enumerate() {
        eligible.record(s);
        by_id.insert(s.id, s);
        if let Some(p) = all_sky.get(i).copied().flatten() {
            sky_by_id.insert(s.id, p);
        }
    }
    let mut by_dec: Vec<(f64, f64, usize)> = (0..eligible.ids.len())
        .filter_map(|i| sky_by_id.get(&eligible.id(i)).map(|&[ra, dec]| (dec, ra, i)))
        .collect();
    by_dec.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.2.cmp(&b.2)));

    let selected: Vec<Option<(usize, Vec<i64>)>> = found
        .iter()
        .map(|cand| select_neighbors(cand, all_sky.get(cand.star_idx).copied().flatten(), &eligible, &by_dec, gamma, opt))
        .collect();

    vet_candidates(found, &selected, &hist, gamma, opt, |sid| by_id.get(&sid).copied())
}

fn vet_candidates<'a>(
    found: &[Found<'_>],
    selected: &[Option<(usize, Vec<i64>)>],
    hist: &TimeHistogram,
    gamma: f64,
    opt: &VetOptions,
    lookup: impl Fn(i64) -> Option<&'a Star> + Sync,
) -> Vec<VetReport> {
    // Sorted candidate peak times for O(log M) temporal coincidence counts.
    let mut peak_times: Vec<f64> = found.iter().map(|f| f.report.best().t0).filter(|t| t.is_finite()).collect();
    peak_times.sort_unstable_by(f64::total_cmp);

    found
        .par_iter()
        .map(|cand| {
            let mut vr = VetReport::default();
            check_coincident_peaks(cand, &peak_times, hist, opt, &mut vr);
            if let Some((band_idx, ref neighbor_ids)) = selected[cand.star_idx] {
                check_correlated_neighbors(cand, band_idx, neighbor_ids, &lookup, gamma, opt, &mut vr);
            }
            check_baseline_activity(cand, gamma, opt, &mut vr);
            vr
        })
        .collect()
}

fn check_coincident_peaks(cand: &Found, peak_times: &[f64], hist: &TimeHistogram, opt: &VetOptions, vr: &mut VetReport) {
    let n_cand = peak_times.len();
    if n_cand <= opt.min_coincident_others {
        return;
    }
    let t0 = cand.report.best().t0;
    if !t0.is_finite() {
        return;
    }
    let active_windows: Vec<(f64, f64)> = opt
        .coincidence_windows
        .iter()
        .copied()
        .filter(|&w| w > 0.0 && w.is_finite())
        .filter_map(|w| {
            // Floor empirical observation density by uniform calendar span so peaks falling inside
            // daytime, weather, or scanning-law gaps never collapse expected counts to 0 (p = 0).
            let f = hist.fraction(t0, w).max(hist.span_fraction(t0, w));
            (f < opt.max_window_obs_fraction).then_some((w, f))
        })
        .collect();
    let trials = (n_cand * active_windows.len()).max(1) as f64;

    let mut best_triggered = false;
    for (w, f_obs) in active_windows {
        let lo = peak_times.partition_point(|&t| t < t0 - w);
        let hi = peak_times.partition_point(|&t| t <= t0 + w);
        let others = hi.saturating_sub(lo).saturating_sub(1);
        if others < opt.min_coincident_others {
            continue;
        }
        let expected = ((n_cand - 1) as f64) * f_obs;
        let ratio = others as f64 / expected.max(1e-9);
        let p_adj = (poisson_tail(others, expected) * trials).min(1.0);
        let triggered = ratio >= opt.min_coincident_ratio && p_adj <= opt.max_coincident_fap;
        if triggered {
            vr.reasons |= COINCIDENT_PEAK;
        }
        let better_score = p_adj < vr.coincident_p || (p_adj == vr.coincident_p && others > vr.coincident_others);
        if (triggered && !best_triggered) || (triggered == best_triggered && better_score) {
            best_triggered = triggered;
            vr.coincident_others = others;
            vr.coincident_p = p_adj;
            vr.coincident_window = w;
        }
    }
}

/// Magnification excess `A(t) - 1`, clamping `u` to `>= 1e-12` like `crate::lens` so `u0 = 0` point sources stay finite.
fn mag_excess(fit: &Fit, gamma: f64, t: f64) -> f64 {
    let u = fit.u0.hypot((t - fit.t0) / fit.te).max(1e-12);
    lens::magnification(u, fit.rho.unwrap_or(0.0), gamma) - 1.0
}

/// Peak magnification excess `A - 1` actually reached across the star's observed epochs
/// (matching `crate::lens::classify` and avoiding singular `u0 = 0` point-source blowup in gaps).
fn observed_peak_excess(star: &Star, fit: &Fit, gamma: f64) -> f64 {
    let mut peak = 0.0f64;
    for b in &star.bands {
        for &t in &b.time {
            if t.is_finite() {
                let ex = mag_excess(fit, gamma, t);
                if ex.is_finite() {
                    peak = peak.max(ex);
                }
            }
        }
    }
    peak
}

fn select_neighbors(
    cand: &Found<'_>,
    cand_sky: Option<[f64; 2]>,
    eligible: &EligibleStars,
    by_dec: &[(f64, f64, usize)],
    gamma: f64,
    opt: &VetOptions,
) -> Option<(usize, Vec<i64>)> {
    let [ra0, dec0] = cand_sky?;
    let fit = cand.report.best();
    let band_idx = primary_band(cand.star, fit);
    if !(fit.te > 0.0) || !(observed_peak_excess(cand.star, fit, gamma) > 0.0) {
        return None;
    }
    let r_min = opt.min_neighbor_sep_arcsec / 3600.0;
    let r_max = opt.neighbor_radius_arcsec / 3600.0;
    if !(r_max > r_min) || opt.max_neighbors == 0 {
        return None;
    }
    let lo = by_dec.partition_point(|x| x.0 < dec0 - r_max);
    let hi = by_dec.partition_point(|x| x.0 <= dec0 + r_max);
    let mut nearby: Vec<(f64, i64)> = Vec::new();
    for &(dec, ra, e_idx) in &by_dec[lo..hi] {
        let sid = eligible.id(e_idx);
        if sid == cand.star.id || !eligible.has_band(e_idx, band_idx) {
            continue;
        }
        let sep = sky::separation(ra0, dec0, ra, dec);
        if sep >= r_min && sep <= r_max {
            nearby.push((sep, sid));
        }
    }
    if nearby.is_empty() {
        return None;
    }
    nearby.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let selected = sample_neighbors(&nearby, opt.max_neighbors, 30.0 / 3600.0);
    Some((band_idx, selected))
}

fn check_correlated_neighbors<'a>(
    cand: &Found<'_>,
    band_idx: usize,
    neighbor_ids: &[i64],
    lookup: &impl Fn(i64) -> Option<&'a Star>,
    gamma: f64,
    opt: &VetOptions,
    vr: &mut VetReport,
) {
    let fit = cand.report.best();
    let rho = fit.rho.unwrap_or(0.0);
    let peak_excess = observed_peak_excess(cand.star, fit, gamma);
    if !(fit.te > 0.0) || !(peak_excess > 0.0) {
        return;
    }
    let te_eff = fit.te * rho.max(1.0);
    let local_half = 5.0 * te_eff;
    let template = |t: f64| (mag_excess(fit, gamma, t) / peak_excess).clamp(0.0, 1.0);

    let mut snrs: Vec<f64> = Vec::with_capacity(neighbor_ids.len());
    let mut single_hit = false;
    let mut multi_hits = 0usize;
    let mut best_tier = 0u8;

    for &sid in neighbor_ids {
        let Some(star) = lookup(sid) else { continue };
        let Some(pts) = star.bands.get(band_idx) else { continue };
        let Some((snr, corr)) = neighbor_template_match(pts, fit.t0, local_half, template) else { continue };
        snrs.push(snr);
        let is_single = snr >= opt.neighbor_single_snr && corr >= opt.neighbor_single_corr;
        let is_multi = snr >= opt.neighbor_multi_snr && corr >= opt.neighbor_multi_corr;
        if is_single {
            single_hit = true;
        }
        if is_multi {
            multi_hits += 1;
        }
        let tier = if is_single { 2 } else if is_multi { 1 } else { 0 };
        if tier > best_tier || (tier == best_tier && (!vr.neighbor_max_snr.is_finite() || snr > vr.neighbor_max_snr)) {
            best_tier = tier;
            vr.neighbor_max_snr = snr;
            vr.neighbor_max_corr = corr;
        }
    }

    vr.neighbors_checked = snrs.len();
    vr.neighbor_hits = multi_hits;
    if !snrs.is_empty() {
        vr.neighbor_median_snr = median_in_place(&mut snrs);
    }
    if single_hit
        || multi_hits >= opt.min_correlated_neighbors
        || (vr.neighbors_checked >= 5 && vr.neighbor_median_snr >= opt.neighbor_ensemble_snr)
    {
        vr.reasons |= CORRELATED_NEIGHBOR;
    }
}

/// Deterministic two-ring neighbor selection: up to half from the tightest ring (`<= inner_deg`)
/// and the rest evenly strided across the wider local patch, capped at `limit`.
fn sample_neighbors<T: Copy>(sorted: &[(f64, T)], limit: usize, inner_deg: f64) -> Vec<T> {
    if sorted.len() <= limit {
        return sorted.iter().map(|x| x.1).collect();
    }
    let split = sorted.partition_point(|x| x.0 <= inner_deg);
    let inner_take = (limit / 2).min(split);
    let mut out: Vec<T> = sorted[..inner_take].iter().map(|x| x.1).collect();
    let rest = &sorted[inner_take..];
    let need = limit - out.len();
    if need > 0 && !rest.is_empty() {
        for k in 0..need {
            let pos = k * rest.len() / need;
            out.push(rest[pos].1);
        }
    }
    out
}

/// Drop isolated single-point outliers (`> 20` errors and `> 20` times the spread of their ±2 immediate
/// time neighbors), matching `crate::lens` so Gaia BP/RP single-epoch glitches cannot corrupt neighbor
/// template matching or baseline Lomb-Scargle power.
fn without_glitches_sorted(mut rows: Vec<(f64, f64, f64)>) -> Vec<(f64, f64, f64)> {
    rows.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n = rows.len();
    if n < 5 {
        return rows;
    }
    let mut keep = Vec::with_capacity(n);
    for (k, &row) in rows.iter().enumerate() {
        let (mut lo, mut hi, mut err) = (f64::INFINITY, f64::NEG_INFINITY, row.2);
        for (j, &(_, fj, ej)) in rows.iter().enumerate().take((k + 3).min(n)).skip(k.saturating_sub(2)) {
            if j != k {
                lo = lo.min(fj);
                hi = hi.max(fj);
                err = err.max(ej);
            }
        }
        let f = row.1;
        if (f - hi).max(lo - f) <= 20.0 * err.max(hi - lo) {
            keep.push(row);
        }
    }
    keep
}

/// Compute `(template_snr, weighted_pearson_r)` of a neighbor's light curve against a candidate's normalized lens profile.
///
/// Both metrics come from the same MAD-rescaled weighted linear regression (`f = c + A * m`) over the
/// local window `|t - t0| <= local_half` (falling back to all points when the local window is sparse),
/// so flat seasonal zero-point offsets cannot bias `snr`, baseline uncertainty is properly accounted for,
/// and `snr` and `corr` always share the same sign.
fn neighbor_template_match(pts: &Points, t0: f64, local_half: f64, template: impl Fn(f64) -> f64) -> Option<(f64, f64)> {
    let clean = without_glitches_sorted(
        (0..pts.time.len())
            .filter_map(|i| {
                let (t, f, e) = (pts.time[i], pts.flux[i], pts.err[i]);
                (t.is_finite() && f.is_finite() && e.is_finite() && e > 0.0).then_some((t, f, e))
            })
            .collect(),
    );
    let n = clean.len();
    let mut m_vals = Vec::with_capacity(n);
    let (mut n_in, mut n_out, mut local_in, mut local_out) = (0usize, 0usize, 0usize, 0usize);
    for &(t, _, _) in &clean {
        let m = template(t);
        m_vals.push(m);
        let in_local = (t - t0).abs() <= local_half;
        if m > 0.1 {
            n_in += 1;
            if in_local {
                local_in += 1;
            }
        } else {
            n_out += 1;
            if in_local {
                local_out += 1;
            }
        }
    }
    if n_in < 5 || n_out < 8 {
        return None;
    }
    let use_all = local_out < 8 || local_in < 5;

    let mut base_flux: Vec<f64> = (0..n)
        .filter(|&i| (use_all || (clean[i].0 - t0).abs() <= local_half) && m_vals[i] <= 0.1)
        .map(|i| clean[i].1)
        .collect();
    let base = median_in_place(&mut base_flux);
    let mut out_z: Vec<f64> = (0..n)
        .filter(|&i| (use_all || (clean[i].0 - t0).abs() <= local_half) && m_vals[i] <= 0.1)
        .map(|i| ((clean[i].1 - base) / clean[i].2).abs())
        .collect();
    let scale = (1.4826 * median_in_place(&mut out_z)).max(1.0);

    // Rescale formal errors by the smallest error in the active window so weights lie in (0, 1] without overflow.
    let mut min_err = f64::INFINITY;
    for &(t, _, e) in &clean {
        if use_all || (t - t0).abs() <= local_half {
            min_err = min_err.min(e);
        }
    }
    if !(min_err > 0.0 && min_err.is_finite()) {
        return None;
    }

    let (mut sw, mut sm, mut sf) = (0.0, 0.0, 0.0);
    for i in 0..n {
        if !use_all && (clean[i].0 - t0).abs() > local_half {
            continue;
        }
        let rel = clean[i].2 / min_err;
        let w = 1.0 / (rel * rel);
        sw += w;
        sm += w * m_vals[i];
        sf += w * (clean[i].1 - base);
    }
    if !(sw > 0.0) {
        return None;
    }
    let (mean_m, mean_f) = (sm / sw, sf / sw);
    let (mut cov, mut vm, mut vf) = (0.0, 0.0, 0.0);
    for i in 0..n {
        if !use_all && (clean[i].0 - t0).abs() > local_half {
            continue;
        }
        let rel = clean[i].2 / min_err;
        let w = 1.0 / (rel * rel);
        let dm = m_vals[i] - mean_m;
        let df = (clean[i].1 - base) - mean_f;
        cov += w * dm * df;
        vm += w * dm * dm;
        vf += w * df * df;
    }
    if !(vm > 0.0) {
        return None;
    }
    let snr = cov / (vm.sqrt() * min_err * scale);
    let corr = if vf > 0.0 { cov / (vm * vf).sqrt() } else { 0.0 };
    Some((snr, corr))
}

fn check_baseline_activity(cand: &Found, gamma: f64, opt: &VetOptions, vr: &mut VetReport) {
    let fit = cand.report.best();
    if !(fit.te > 0.0) {
        return;
    }
    let peak_excess = observed_peak_excess(cand.star, fit, gamma);
    if !(peak_excess > 0.0) {
        return;
    }

    let mut prepared = ls::Prepared::default();
    let mut ws = ls::Workspace::default();
    let mut power = Vec::new();
    let (mut ls_triggered, mut drift_triggered, mut corr_triggered) = (false, false, false);

    for (b_idx, pts) in cand.star.bands.iter().enumerate() {
        let Some(&fs) = fit.source_flux.get(b_idx) else { continue };
        let Some(&fb) = fit.blend_flux.get(b_idx) else { continue };
        let amp = fs * peak_excess;
        if !(amp > 0.0) || pts.time.len() < opt.min_baseline_points {
            continue;
        }

        // Evaluate baseline behavior on out-of-event *fit residuals* so genuine long-tE Paczynski wings
        // are subtracted out while repeating/drifting variables remain untouched.
        let mut out: Vec<(f64, f64, f64)> = Vec::new();
        for i in 0..pts.time.len() {
            if !pts.time[i].is_finite() {
                continue;
            }
            let ex = mag_excess(fit, gamma, pts.time[i]);
            if ex <= 0.1 * peak_excess {
                let resid = pts.flux[i] - (fb + fs * (ex + 1.0));
                if resid.is_finite() && pts.err[i] > 0.0 && pts.err[i].is_finite() {
                    out.push((pts.time[i], resid, pts.err[i]));
                }
            }
        }
        let out = without_glitches_sorted(out);
        if out.len() < opt.min_baseline_points {
            continue;
        }

        let n_out = out.len();
        let t_out: Vec<f64> = out.iter().map(|x| x.0).collect();
        let r_out: Vec<f64> = out.iter().map(|x| x.1).collect();
        let e_out: Vec<f64> = out.iter().map(|x| x.2).collect();

        // Empirical point-to-point noise is invariant to slow trends and underquoted formal errors.
        let mut diffs: Vec<f64> = r_out.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
        let mut err_buf = e_out.clone();
        let med_err = median_in_place(&mut err_buf);
        let sigma_diff = if !diffs.is_empty() { 1.4826 * median_in_place(&mut diffs) / std::f64::consts::SQRT_2 } else { 0.0 };
        let sigma_emp = sigma_diff.max(0.5 * med_err).max(1e-12);
        // Skip extremely noisy auxiliary bands where the event amplitude itself is barely above single-point scatter.
        if amp < 3.0 * sigma_emp && n_out < 60 {
            continue;
        }

        // 1. Generalised Lomb-Scargle periodicity on out-of-event residuals.
        let out_span = t_out[n_out - 1] - t_out[0];
        let mut dt_pos: Vec<f64> = t_out.windows(2).map(|w| w[1] - w[0]).filter(|&d| d > 0.0).collect();
        if out_span > 0.0 && !dt_pos.is_empty() {
            let dt_med = median_in_place(&mut dt_pos);
            let fmax = (0.5 / dt_med).min(opt.max_ls_freq).min(20_000.0 / (5.0 * out_span));
            let grid = ls::Grid::auto(&t_out, 5.0, fmax);
            if grid.n > 0 {
                prepared.fill(&t_out, &r_out, &e_out);
                power.resize(grid.n, 0.0);
                ls::power_into(&prepared, grid, &mut ws, &mut power);
                let peak = ls::best_peak(&t_out, &e_out, grid, &power);
                if peak.power.is_finite() && peak.fap.is_finite() {
                    let ls_amp = sinusoid_amplitude(&t_out, &r_out, &e_out, peak.freq);
                    let ls_ratio = ls_amp / amp;
                    let triggered = peak.power >= opt.min_periodic_power && peak.fap <= opt.max_periodic_fap && ls_ratio >= opt.min_periodic_ratio;
                    if triggered {
                        vr.reasons |= PERIODIC_BASELINE;
                    }
                    let better = !vr.baseline_ls_fap.is_finite() || peak.fap < vr.baseline_ls_fap;
                    if (triggered && !ls_triggered) || (triggered == ls_triggered && better) {
                        ls_triggered = triggered;
                        vr.baseline_ls_power = peak.power;
                        vr.baseline_ls_fap = peak.fap;
                        vr.baseline_ls_ratio = ls_ratio;
                    }
                }
            }
        }

        // 2a. Multi-season (or chronological quarter) baseline median drift.
        let blocks = split_blocks(&t_out, opt.season_gap_days);
        let mut block_stats: Vec<(f64, f64)> = Vec::with_capacity(blocks.len());
        for range in blocks {
            let len = range.end - range.start;
            if len < 5 {
                continue;
            }
            let mut slice = r_out[range].to_vec();
            let med = median_in_place(&mut slice);
            let se = 1.2533141373155 * sigma_emp / (len as f64).sqrt();
            block_stats.push((med, se));
        }
        if block_stats.len() >= 2 {
            let lo = block_stats.iter().copied().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
            let hi = block_stats.iter().copied().max_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
            let drift_amp = hi.0 - lo.0;
            let drift_z = drift_amp / lo.1.hypot(hi.1);
            let drift_ratio = drift_amp / amp;
            let triggered = drift_z >= opt.min_drift_sigma && drift_ratio >= opt.min_drift_ratio;
            if triggered {
                vr.reasons |= ACTIVE_BASELINE;
            }
            let better = !vr.baseline_drift_z.is_finite() || drift_z > vr.baseline_drift_z;
            if (triggered && !drift_triggered) || (triggered == drift_triggered && better) {
                drift_triggered = triggered;
                vr.baseline_drift_z = drift_z;
                vr.baseline_drift_ratio = drift_ratio;
            }
        }

        // 2b. Time-correlated baseline scatter vs point-to-point empirical noise (robust inverse Von Neumann check).
        let (_, mad_out) = robust_mad(&r_out);
        let corr_ratio = mad_out / sigma_emp;
        let corr_amp = (mad_out * mad_out - sigma_emp * sigma_emp).max(0.0).sqrt();
        let corr_amp_ratio = corr_amp / amp;
        let triggered = corr_ratio >= opt.min_corr_scatter_ratio
            && corr_amp_ratio >= opt.min_corr_amp_ratio
            && cand.report.noise >= opt.min_active_noise;
        if triggered {
            vr.reasons |= ACTIVE_BASELINE;
        }
        let better = !vr.baseline_corr_ratio.is_finite() || corr_ratio > vr.baseline_corr_ratio;
        if (triggered && !corr_triggered) || (triggered == corr_triggered && better) {
            corr_triggered = triggered;
            vr.baseline_corr_ratio = corr_ratio;
            vr.baseline_corr_amp_ratio = corr_amp_ratio;
        }
    }
}

/// Split sorted out-of-event timestamps into observing seasons (gaps `> gap_days`) when at least two
/// seasons hold `>= 5` points; otherwise split into 4 equal-count chronological blocks.
fn split_blocks(t_sorted: &[f64], gap_days: f64) -> Vec<std::ops::Range<usize>> {
    let n = t_sorted.len();
    let mut seasons = Vec::new();
    let mut start = 0;
    for i in 1..n {
        if t_sorted[i] - t_sorted[i - 1] > gap_days {
            if i - start >= 5 {
                seasons.push(start..i);
            }
            start = i;
        }
    }
    if n - start >= 5 {
        seasons.push(start..n);
    }
    if seasons.len() >= 2 {
        return seasons;
    }
    let k = (n / 5).min(4);
    if k < 2 {
        return Vec::new();
    }
    (0..k).map(|i| (i * n / k)..((i + 1) * n / k)).collect()
}

/// Best-sampled band with positive source flux (breaking ties toward earlier bands, falling back to best-sampled non-empty band).
fn primary_band(star: &Star, fit: &Fit) -> usize {
    star.bands
        .iter()
        .enumerate()
        .filter(|&(i, b)| !b.time.is_empty() && fit.source_flux.get(i).copied().unwrap_or(0.0) > 0.0)
        .max_by(|&(i, a), &(j, b)| a.time.len().cmp(&b.time.len()).then_with(|| j.cmp(&i)))
        .or_else(|| {
            star.bands
                .iter()
                .enumerate()
                .filter(|(_, b)| !b.time.is_empty())
                .max_by(|&(i, a), &(j, b)| a.time.len().cmp(&b.time.len()).then_with(|| j.cmp(&i)))
        })
        .map_or(0, |(i, _)| i)
}

/// The points during the event, where the fit exceeds a tenth of its peak: first, nearest to the peak, last, and count.
fn span(star: &Star, fit: &Fit, gamma: f64) -> (f64, f64, f64, usize) {
    let excess = |t: f64| mag_excess(fit, gamma, t);
    let least = 0.1 * observed_peak_excess(star, fit, gamma);
    let all = || star.bands.iter().flat_map(|b| &b.time).copied().filter(|t| t.is_finite());
    let nearest = all().min_by(|a, b| (a - fit.t0).abs().total_cmp(&(b - fit.t0).abs())).unwrap_or(fit.t0);
    all().filter(|&t| excess(t) > least).fold((nearest, nearest, nearest, 0), |s, t| (s.0.min(t), nearest, s.2.max(t), s.3 + 1))
}

/// The fit in the form that `correlate lenses` reads. Errors are scaled up when the star scatters more than they say.
fn params(r: &Report, bands: &[String], gamma: f64, vr: &VetReport) -> serde_json::Value {
    let (f, unit) = (r.best(), r.noise.max(1.0));
    let size = if f.rho.is_some() { 4 } else { 3 };
    let cov: Vec<Vec<f64>> = f.covariance[..size].iter().map(|row| row[..size].iter().map(|c| c * unit).collect()).collect();
    let finite = |x: f64| x.is_finite().then_some(x);
    let mut p = serde_json::json!({
        "t0": f.t0, "te": f.te, "u0": f.u0, "cov": cov, "bands": bands, "limb_darkening": gamma,
        "source_flux": f.source_flux, "blend_flux": f.blend_flux, "noise": r.noise, "preference": r.preference, "misfit": r.misfit,
        "vet": {
            "coincident_others": vr.coincident_others,
            "coincident_p": finite(vr.coincident_p),
            "coincident_window": finite(vr.coincident_window),
            "neighbors_checked": vr.neighbors_checked,
            "neighbor_hits": vr.neighbor_hits,
            "neighbor_max_snr": finite(vr.neighbor_max_snr),
            "neighbor_max_corr": finite(vr.neighbor_max_corr),
            "neighbor_median_snr": finite(vr.neighbor_median_snr),
            "baseline_ls_power": finite(vr.baseline_ls_power),
            "baseline_ls_fap": finite(vr.baseline_ls_fap),
            "baseline_ls_ratio": finite(vr.baseline_ls_ratio),
            "baseline_drift_z": finite(vr.baseline_drift_z),
            "baseline_drift_ratio": finite(vr.baseline_drift_ratio),
            "baseline_corr_ratio": finite(vr.baseline_corr_ratio),
            "baseline_corr_amp_ratio": finite(vr.baseline_corr_amp_ratio),
        }
    });
    if let Some(rho) = f.rho {
        p["rho"] = rho.into();
    }
    p
}

fn table(dataset: &str, bands: &[String], gamma: f64, found: &[Found], places: &[[f64; 4]], vets: &[VetReport]) -> Result<RecordBatch> {
    let n = found.len();
    let spans: Vec<_> = found.iter().map(|f| span(f.star, f.report.best(), gamma)).collect();
    // Fluxes are those of the first band in which the star was seen.
    let seen: Vec<usize> = found.iter().map(|f| f.star.bands.iter().position(|b| !b.time.is_empty()).unwrap_or(0)).collect();
    let real = |g: &dyn Fn(usize, &Fit, &Report) -> f64| f64s(found.iter().enumerate().map(|(i, f)| g(i, f.report.best(), &f.report)));
    Table::Events.batch(vec![
        ("event_id", i64s((0..n).map(|i| id::event(dataset, "microlensing", &bands[seen[i]], found[i].star.id, spans[i].1)))),
        ("dataset", same(dataset, n)),
        ("band", strings(seen.iter().map(|&k| &bands[k]))),
        ("search", same("microlensing", n)),
        ("kind", same("microlensing", n)),
        ("source_id", i64s(found.iter().map(|f| f.star.id))),
        ("healpix29", i64s(places.iter().map(|p| sky::healpix29(p[0], p[1])))),
        ("ra", f64s(places.iter().map(|p| p[0]))),
        ("dec", f64s(places.iter().map(|p| p[1]))),
        ("ra_err", f64s(places.iter().map(|p| p[2]))),
        ("dec_err", f64s(places.iter().map(|p| p[3]))),
        ("time_start", f64s(spans.iter().map(|s| s.0))),
        ("time_peak", f64s(spans.iter().map(|s| s.1))),
        ("time_end", f64s(spans.iter().map(|s| s.2))),
        ("duration", real(&|_, f, _| 2.0 * f.te)),
        ("n_points", i32s(spans.iter().map(|s| s.3 as i32))),
        ("snr", real(&|_, f, r| ((r.chi2_constant - f.chi2) / r.noise.max(1.0)).max(0.0).sqrt())),
        ("baseline", real(&|i, f, _| f.source_flux[seen[i]] + f.blend_flux[seen[i]])),
        ("amplitude", real(&|i, f, _| {
            let excess = if f.u0 > 0.0 || f.rho.is_some() {
                lens::magnification(f.u0, f.rho.unwrap_or(0.0), gamma) - 1.0
            } else {
                observed_peak_excess(found[i].star, f, gamma)
            };
            f.source_flux[seen[i]] * excess
        })),
        ("params", strings(found.iter().zip(vets).map(|(f, v)| params(&f.report, bands, gamma, v).to_string()))),
        // Unconfirmed when shape and vetting pass; reject when section or baseline vetting triggers.
        ("vet_status", strings(vets.iter().map(|v| if v.reasons == 0 { "unconfirmed" } else { "reject" }))),
        ("vet_reasons", string_opt(vets.iter().map(|v| (v.reasons != 0).then(|| reason_names(v.reasons))))),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use photdata::column::{f64s, i32s, i64s, same, texts};

    /// Deterministic SplitMix64 + Box-Muller RNG for reproducible synthetic light curves.
    struct Rng(u64);
    impl Rng {
        fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        }
        fn uniform(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            let u1 = self.uniform().max(1e-15);
            let u2 = self.uniform();
            (-2.0 * u1.ln()).sqrt() * (TAU * u2).cos()
        }
    }

    struct TempDir(std::path::PathBuf);
    impl TempDir {
        fn new(tag: &str) -> Self {
            static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
            let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!("lens-vet-{tag}-{}-{n}", std::process::id()));
            let _ = std::fs::remove_dir_all(&path);
            std::fs::create_dir_all(&path).unwrap();
            Self(path)
        }
    }
    impl Drop for TempDir {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    struct SynthStar {
        id: i64,
        ra: f64,
        dec: f64,
        time: Vec<f64>,
        flux: Vec<f64>,
        err: Vec<f64>,
    }

    fn write_synth_store(root: &std::path::Path, dataset: &str, section: &str, band: &str, stars: &[SynthStar]) -> Store {
        let store = Store::new(root);
        let origin = Origin { dataset: dataset.into(), section: section.into(), software: "test".into(), more: vec![] };
        let total: usize = stars.iter().map(|s| s.time.len()).sum();
        let mut sids = Vec::with_capacity(total);
        let mut ts = Vec::with_capacity(total);
        let mut fs = Vec::with_capacity(total);
        let mut es = Vec::with_capacity(total);
        for s in stars {
            sids.extend(std::iter::repeat_n(s.id, s.time.len()));
            ts.extend_from_slice(&s.time);
            fs.extend_from_slice(&s.flux);
            es.extend_from_slice(&s.err);
        }
        store
            .write(
                Table::Measurements,
                &origin,
                &Table::Measurements
                    .batch(vec![
                        ("dataset", same(dataset, total)),
                        ("source_id", i64s(sids)),
                        ("band", same(band, total)),
                        ("time", f64s(ts)),
                        ("flux", f64s(fs)),
                        ("flux_err", f64s(es)),
                        ("flag", i32s(vec![0; total])),
                    ])
                    .unwrap(),
            )
            .unwrap();
        store
            .write(
                Table::Sources,
                &origin,
                &Table::Sources
                    .batch(vec![
                        ("dataset", same(dataset, stars.len())),
                        ("band", same(band, stars.len())),
                        ("source_id", i64s(stars.iter().map(|s| s.id))),
                        ("healpix29", i64s(stars.iter().map(|s| sky::healpix29(s.ra, s.dec)))),
                        ("ra", f64s(stars.iter().map(|s| s.ra))),
                        ("dec", f64s(stars.iter().map(|s| s.dec))),
                        ("epoch", f64s(vec![2027.0; stars.len()])),
                    ])
                    .unwrap(),
            )
            .unwrap();
        store
    }

    fn read_verdicts(store: &Store) -> HashMap<i64, (String, Option<String>, serde_json::Value)> {
        let mut out = HashMap::new();
        for b in store.read(Table::Events, None, &["source_id", "vet_status", "vet_reasons", "params"], None).unwrap() {
            let sid = ids(&b, "source_id").unwrap();
            let status = texts(&b, "vet_status").unwrap();
            let reasons = texts(&b, "vet_reasons").unwrap();
            let params = texts(&b, "params").unwrap();
            for i in 0..sid.len() {
                let p: serde_json::Value = serde_json::from_str(params[i].as_deref().unwrap()).unwrap();
                out.insert(sid[i], (status[i].clone().unwrap(), reasons[i].clone(), p));
            }
        }
        out
    }

    fn lens_curve(time: &[f64], shape: (f64, f64, f64), flux: (f64, f64, f64), rng: &mut Rng) -> Vec<f64> {
        let ((t0, te, u0), (base, src, sigma)) = (shape, flux);
        time.iter()
            .map(|&t| base + src * (lens::magnification(u0.hypot((t - t0) / te), 0.0, 0.0) - 1.0) + sigma * rng.normal())
            .collect()
    }

    // ---- Level 1: Arithmetic ----

    #[test]
    fn poisson_tail_matches_exact_analytical() {
        assert_eq!(poisson_tail(0, 3.5), 1.0);
        assert_eq!(poisson_tail(2, 0.0), 0.0);
        for lambda in [1e-4f64, 0.05, 0.5, 2.0, 5.0, 12.0] {
            let e = (-lambda).exp();
            let p1 = -(-lambda).exp_m1();
            let p2 = (1.0 - e * (1.0 + lambda)).max(0.0);
            let p3 = (1.0 - e * (1.0 + lambda + 0.5 * lambda * lambda)).max(0.0);
            assert!((poisson_tail(1, lambda) - p1).abs() < 1e-13, "k=1 lambda={lambda}");
            assert!((poisson_tail(2, lambda) - p2).abs() < 1e-13, "k=2 lambda={lambda}");
            assert!((poisson_tail(3, lambda) - p3).abs() < 1e-13, "k=3 lambda={lambda}");
        }
        // Deep upper tail must stay accurate without cancellation (0.00056^2 / 2 ≈ 1.568e-7).
        let small = poisson_tail(2, 0.00056);
        assert!((small - 1.5675e-7).abs() < 1e-10, "small={small}");
        // MOA j-class extreme tail (303 others vs 9.27 expected).
        assert!(poisson_tail(303, 9.27) < 1e-200);
        // Large lambda (>= 745, where exp(-lambda) underflows to 0) must stay accurate for k <= lambda.
        let p800 = poisson_tail(800, 800.0);
        let p801 = poisson_tail(801, 800.0);
        let pmf800 = (-800.0 + 800.0 * 800.0f64.ln() - libm::lgamma(801.0)).exp();
        assert!((0.504..0.506).contains(&p800), "p800={p800}");
        assert!(((p800 - p801) - pmf800).abs() < 1e-12, "p800={p800} p801={p801} pmf800={pmf800}");
        assert_eq!(poisson_tail(500, 1000.0), 1.0);
    }

    #[test]
    fn sinusoid_amplitude_recovers_exact_amplitude() {
        let mut rng = Rng::new(42);
        let t: Vec<f64> = (0..120).map(|i| i as f64 * 0.43 + 0.1 * rng.uniform()).collect();
        let freq = 1.0 / 7.3;
        let amp = 14.5;
        let y: Vec<f64> = t.iter().map(|&x| 100.0 + amp * (TAU * freq * x + 0.7).cos()).collect();
        let dy: Vec<f64> = (0..t.len()).map(|i| 0.5 + (i % 5) as f64 * 0.2).collect();
        let got = sinusoid_amplitude(&t, &y, &dy, freq);
        assert!((got - amp).abs() < 1e-11, "got={got}");
        for scale in [10.0, 1e12, 1e-12] {
            let dy_scaled: Vec<f64> = dy.iter().map(|e| e * scale).collect();
            let got_scaled = sinusoid_amplitude(&t, &y, &dy_scaled, freq);
            assert!((got_scaled - amp).abs() < 1e-11, "scale={scale} got_scaled={got_scaled}");
        }
    }

    #[test]
    fn time_histogram_respects_seasonal_gaps_and_sub_bin_windows() {
        // Two 100-day seasons separated by a 265-day winter gap.
        let mut t = Vec::new();
        for season_start in [0.0, 365.0] {
            for k in 0..1000 {
                t.push(season_start + k as f64 * 0.1);
            }
        }
        let star = Star { id: 1, bands: vec![Points { time: t.clone(), flux: vec![1.0; t.len()], err: vec![0.1; t.len()] }] };
        let hist = TimeHistogram::build(&[star]);
        // Inside the winter gap: zero observations.
        assert!(hist.fraction(230.0, 15.0) < 1e-6);
        // Inside season 1: ±10 d = 20 d out of 200 active days => ~10% of observations.
        let f_season = hist.fraction(50.0, 10.0);
        assert!((f_season - 0.10).abs() < 0.01, "f_season={f_season}");
        // Sub-bin window (±0.01 d = 0.02 d) scales smoothly down rather than inflating to full bin width.
        let f_tiny = hist.fraction(50.0, 0.01);
        assert!(f_tiny < 5e-4, "f_tiny={f_tiny}");
        // Piecewise-linear CDF must remain strictly monotone across season boundaries.
        assert!(hist.fraction(99.9, 0.02) <= hist.fraction(99.9, 0.10));
        assert!(hist.fraction(99.9, 0.10) <= hist.fraction(99.9, 0.50));
    }

    #[test]
    fn reason_names_formats_all_flags() {
        assert_eq!(reason_names(0), "");
        assert_eq!(reason_names(COINCIDENT_PEAK), "coincident_peak");
        assert_eq!(
            reason_names(COINCIDENT_PEAK | CORRELATED_NEIGHBOR | PERIODIC_BASELINE | ACTIVE_BASELINE),
            "coincident_peak,correlated_neighbor,periodic_baseline,active_baseline"
        );
    }

    // ---- Level 2: Real lenses survive all vetting rules ----

    #[test]
    fn real_lenses_survive_underquoted_errors_long_wings_psf_bleed_and_mild_spots() {
        let dir = TempDir::new("real-lenses");
        let mut rng = Rng::new(101);
        // 72-day Roman-like season sampled every 0.1 d (720 epochs, fast in debug + release).
        let time: Vec<f64> = (0..720).map(|i| 1000.0 + i as f64 * 0.1).collect();
        let mut stars = Vec::new();

        // 1. Short FFP with 2x underquoted formal errors (noise ~ 4.0) + 8 quiet neighbors 10"-120" away,
        // plus isolated single-epoch 500-flux glitches (Gaia BP/RP-style) in Star 1's baseline and in one
        // neighbor right at Star 1's peak (t = 1015.0) to verify single-point glitch immunity.
        let mut f1 = lens_curve(&time, (1015.0, 0.5, 0.15), (100.0, 50.0, 1.0), &mut rng);
        f1[500] += 500.0;
        stars.push(SynthStar { id: 1, ra: 268.0, dec: -29.0, time: time.clone(), flux: f1, err: vec![0.5; time.len()] });
        for k in 0..8 {
            let off_deg = (15.0 + k as f64 * 15.0) / 3600.0;
            let mut f: Vec<f64> = time.iter().map(|_| 100.0 + 1.0 * rng.normal()).collect();
            if k == 0 {
                f[150] += 500.0;
            }
            stars.push(SynthStar { id: 100 + k, ra: 268.0 + off_deg, dec: -29.0, time: time.clone(), flux: f, err: vec![0.5; time.len()] });
        }

        // 2. Long-tE real microlensing event (tE = 7.0 d in 72-day season): Paczynski wings must NOT trigger active_baseline.
        let f2 = lens_curve(&time, (1036.0, 7.0, 0.30), (100.0, 40.0, 0.8), &mut rng);
        stars.push(SynthStar { id: 2, ra: 268.5, dec: -29.0, time: time.clone(), flux: f2, err: vec![0.8; time.len()] });

        // 3. Crowded-bulge bright lens with a < 3" PSF-wing neighbor carrying 25% of its exact curve.
        let f3 = lens_curve(&time, (1052.0, 0.8, 0.15), (100.0, 60.0, 0.8), &mut rng);
        let f3_bleed = lens_curve(&time, (1052.0, 0.8, 0.15), (50.0, 15.0, 0.8), &mut rng);
        stars.push(SynthStar { id: 3, ra: 269.0, dec: -29.0, time: time.clone(), flux: f3, err: vec![0.8; time.len()] });
        stars.push(SynthStar {
            id: 300,
            ra: 269.0 + 1.2 / 3600.0, // 1.2" away (< 3" min_neighbor_sep_arcsec)
            dec: -29.0,
            time: time.clone(),
            flux: f3_bleed,
            err: vec![0.8; time.len()],
        });

        // 4. Real bright microlensing (+300 peak) on a mildly spotted host star (1.5% baseline sine << 10% cut).
        let f4: Vec<f64> = time
            .iter()
            .map(|&t| {
                100.0
                    + 50.0 * (lens::magnification(0.15f64.hypot((t - 1062.0) / 0.6), 0.0, 0.0) - 1.0)
                    + 1.5 * (TAU * t / 6.3).sin()
                    + 0.4 * rng.normal()
            })
            .collect();
        stars.push(SynthStar { id: 4, ra: 269.5, dec: -29.0, time: time.clone(), flux: f4, err: vec![0.4; time.len()] });

        let store = write_synth_store(&dir.0, "roman_sim", "s0", "F146", &stars);
        let done = save(&store, "roman_sim", None, &["F146".into()], Options::default()).unwrap();
        let verdicts = read_verdicts(&store);

        for sid in [1, 2, 3, 4] {
            let (status, reasons, _) = verdicts.get(&sid).unwrap_or_else(|| panic!("real lens star {sid} missing"));
            assert_eq!(status, "unconfirmed", "real lens star {sid} falsely rejected: {reasons:?}");
            assert!(reasons.is_none(), "real lens star {sid} had reasons: {reasons:?}");
        }
        assert!(done[0].lenses >= 4 && done[0].rejected == 0, "done: lenses={} rejected={}", done[0].lenses, done[0].rejected);
    }

    // ---- Level 3: Known MOA-II & Roman failure modes are rejected ----

    #[test]
    fn moa_monthly_cluster_rejected_while_isolated_real_lenses_survive() {
        let dir = TempDir::new("moa-cluster");
        let mut rng = Rng::new(202);
        // Three 120-day bulge seasons separated by 245-day winter gaps (~850 days total).
        let mut time = Vec::new();
        for s in 0..3 {
            let t0 = 2000.0 + s as f64 * 365.0;
            for k in 0..240 {
                time.push(t0 + k as f64 * 0.5);
            }
        }
        let mut stars = Vec::new();
        // 10 j-class artifacts all peaking in the same 10-day window of season 1, spaced > 5' apart so
        // only temporal coincidence (`coincident_peak`) is exercised.
        for k in 0..10 {
            let peak = 2420.0 + (k as f64 - 4.5) * 0.9;
            let f = lens_curve(&time, (peak, 2.5, 0.25), (100.0, 45.0, 0.8), &mut rng);
            stars.push(SynthStar {
                id: 1000 + k,
                ra: 270.0 + k as f64 * 0.15,
                dec: -29.0,
                time: time.clone(),
                flux: f,
                err: vec![0.8; time.len()],
            });
        }
        // Two real isolated microlensing events in seasons 0 and 2.
        for (sid, peak, ra) in [(1, 2060.0, 268.0), (2, 2790.0, 268.5)] {
            let f = lens_curve(&time, (peak, 3.0, 0.20), (100.0, 50.0, 0.8), &mut rng);
            stars.push(SynthStar { id: sid, ra, dec: -29.0, time: time.clone(), flux: f, err: vec![0.8; time.len()] });
        }

        let store = write_synth_store(&dir.0, "moa_sim", "s0", "R", &stars);
        let done = save(&store, "moa_sim", None, &["R".into()], Options::default()).unwrap();
        assert_eq!((done[0].lenses, done[0].rejected), (2, 10));

        let verdicts = read_verdicts(&store);
        for k in 0..10 {
            let (status, reasons, p) = &verdicts[&(1000 + k)];
            assert_eq!(status, "reject", "cluster artifact {k} should be rejected");
            assert!(reasons.as_deref().unwrap_or("").contains("coincident_peak"), "reasons={reasons:?}");
            assert!(p["vet"]["coincident_others"].as_u64().unwrap() >= 3, "vet={}", p["vet"]);
            assert!(p["vet"]["coincident_p"].as_f64().unwrap() <= 1e-3, "vet={}", p["vet"]);
        }
        for sid in [1, 2] {
            let (status, reasons, _) = &verdicts[&sid];
            assert_eq!(status, "unconfirmed", "real lens {sid} should survive");
            assert!(reasons.is_none());
        }
    }

    #[test]
    fn roman_short_global_zp_glitch_rejected() {
        let dir = TempDir::new("roman-zp");
        let mut rng = Rng::new(303);
        // 10-day Roman-like cadence (0.02 d step = 500 epochs).
        let time: Vec<f64> = (0..500).map(|i| 5000.0 + i as f64 * 0.02).collect();
        let mut stars = Vec::new();
        // 4 stars peaking within 10 minutes of t = 5004.20 d, far apart (> 10') on sky.
        for k in 0..4 {
            let peak = 5004.20 + (k as f64 - 1.5) * 0.002;
            let f = lens_curve(&time, (peak, 0.08, 0.20), (100.0, 50.0, 0.6), &mut rng);
            stars.push(SynthStar {
                id: 10 + k,
                ra: 268.0 + k as f64 * 0.2,
                dec: -29.0,
                time: time.clone(),
                flux: f,
                err: vec![0.6; time.len()],
            });
        }
        let store = write_synth_store(&dir.0, "roman_sim", "s0", "F146", &stars);
        let done = save(&store, "roman_sim", None, &["F146".into()], Options::default()).unwrap();
        assert_eq!((done[0].lenses, done[0].rejected), (0, 4));
        let verdicts = read_verdicts(&store);
        for k in 0..4 {
            assert_eq!(verdicts[&(10 + k)].0, "reject");
            assert!(verdicts[&(10 + k)].1.as_deref().unwrap().contains("coincident_peak"));
        }
    }

    #[test]
    fn correlated_neighbor_catches_synchronous_pair_and_local_background_patch() {
        let dir = TempDir::new("neighbors");
        let mut rng = Rng::new(404);
        let time: Vec<f64> = (0..400).map(|i| 3000.0 + i as f64 * 0.05).collect();
        let mut stars = Vec::new();

        // Case A: Only 2 stars in this region (synchronous pair 25" apart): star 1 fits Lens, star 101 shows
        // the exact same synchronous bump (e.g. bright-star PSF/ZP glitch or diffraction spike).
        let f_a = lens_curve(&time, (3006.0, 0.5, 0.20), (100.0, 45.0, 0.8), &mut rng);
        let f_a_nbr = lens_curve(&time, (3006.0, 0.5, 0.20), (80.0, 12.0, 0.8), &mut rng);
        stars.push(SynthStar { id: 1, ra: 268.0, dec: -29.0, time: time.clone(), flux: f_a, err: vec![0.8; time.len()] });
        stars.push(SynthStar {
            id: 101,
            ra: 268.0 + 25.0 / 3600.0,
            dec: -29.0,
            time: time.clone(),
            flux: f_a_nbr,
            err: vec![0.8; time.len()],
        });

        // Case B: Local scattered-light patch around star 2 (at 269.0, -29.0): 6 faint neighbors 15"-90" away
        // each rise by only ~3.5 sigma during star 2's bump (individually below single-neighbor 7 sigma, caught by ensemble median >= 2.5).
        let f_b = lens_curve(&time, (3014.0, 0.6, 0.20), (100.0, 50.0, 0.8), &mut rng);
        stars.push(SynthStar { id: 2, ra: 269.0, dec: -29.0, time: time.clone(), flux: f_b, err: vec![0.8; time.len()] });
        for k in 0..6 {
            let f_patch: Vec<f64> = time
                .iter()
                .map(|&t| 100.0 + 0.5 * (lens::magnification(0.20f64.hypot((t - 3014.0) / 0.6), 0.0, 0.0) - 1.0) + 1.0 * rng.normal())
                .collect();
            stars.push(SynthStar {
                id: 200 + k,
                ra: 269.0 + (15.0 + k as f64 * 12.0) / 3600.0,
                dec: -29.0,
                time: time.clone(),
                flux: f_patch,
                err: vec![1.0; time.len()],
            });
        }

        let store = write_synth_store(&dir.0, "roman_sim", "s0", "F146", &stars);
        let done = save(&store, "roman_sim", None, &["F146".into()], Options::default()).unwrap();
        let verdicts = read_verdicts(&store);
        assert_eq!(done[0].lenses, 0, "both local-artifact candidates should be rejected");
        for sid in [1, 2] {
            let (status, reasons, _) = &verdicts[&sid];
            assert_eq!(status, "reject", "star {sid} should be rejected");
            assert!(reasons.as_deref().unwrap_or("").contains("correlated_neighbor"), "star {sid} reasons={reasons:?}");
        }
    }

    #[test]
    fn periodic_and_drifting_and_irregular_baselines_are_rejected() {
        let dir = TempDir::new("baselines");
        let mut rng = Rng::new(505);
        let time: Vec<f64> = (0..600).map(|i| 4000.0 + i as f64 * 0.1).collect();
        let mut stars = Vec::new();

        // 1. Periodic variable baseline (P = 0.9 d, semi-amplitude ~12.5% of bump peak): each half-cycle
        // holds only ~4 points so lens::classify's boxcar `elsewhere` stays < 7 while GLS integrates ~66 cycles.
        let peak_mag = lens::magnification(0.15, 0.0, 0.0) - 1.0; // ~5.72
        let amp_target = 60.0 * peak_mag; // ~343
        let f_per: Vec<f64> = time
            .iter()
            .map(|&t| {
                100.0
                    + 60.0 * (lens::magnification(0.15f64.hypot((t - 4030.0) / 3.5), 0.0, 0.0) - 1.0)
                    + (0.125 * amp_target) * (TAU * t / 0.9).sin()
                    + 10.0 * rng.normal()
            })
            .collect();
        stars.push(SynthStar { id: 1, ra: 268.0, dec: -29.0, time: time.clone(), flux: f_per, err: vec![10.0; time.len()] });

        // 2. Multi-season drifting baseline: 3 seasons of 120 epochs (gaps > 30 d) drifting monotonically
        // (-9.5% -> 0% -> +9.5% of peak = 19% total shift). Season 1 matches the 3-season mean and the
        // well-sampled bump clears lens::classify (`Verdict::Lens`) before `active_baseline` catches the drift.
        let peak_s2 = 80.0 * (lens::magnification(0.20, 0.0, 0.0) - 1.0); // ~324
        let mut t_multi = Vec::new();
        for s in 0..3 {
            for k in 0..120 {
                t_multi.push(4000.0 + s as f64 * 200.0 + k as f64 * 0.25);
            }
        }
        let f_drift: Vec<f64> = t_multi
            .iter()
            .map(|&t| {
                let season_shift = if t < 4100.0 {
                    -0.095 * peak_s2
                } else if t > 4350.0 {
                    0.095 * peak_s2
                } else {
                    0.0
                };
                250.0
                    + season_shift
                    + 80.0 * (lens::magnification(0.20f64.hypot((t - 4215.0) / 5.0), 0.0, 0.0) - 1.0)
                    + 6.0 * rng.normal()
            })
            .collect();
        stars.push(SynthStar { id: 2, ra: 268.5, dec: -29.0, time: t_multi, flux: f_drift, err: vec![6.0; 360] });

        // 3. Smooth irregular (AR(1) red-noise) variable baseline: mad_out >> sigma_diff with amplitude > 10% of peak.
        let mut walk = 0.0;
        let f_red: Vec<f64> = time
            .iter()
            .map(|&t| {
                walk = 0.90 * walk + 18.5 * rng.normal();
                250.0
                    + walk
                    + 60.0 * (lens::magnification(0.15f64.hypot((t - 4030.0) / 4.0), 0.0, 0.0) - 1.0)
                    + 6.0 * rng.normal()
            })
            .collect();
        stars.push(SynthStar { id: 3, ra: 269.0, dec: -29.0, time: time.clone(), flux: f_red, err: vec![6.0; time.len()] });

        let store = write_synth_store(&dir.0, "var_sim", "s0", "F146", &stars);
        let done = save(&store, "var_sim", None, &["F146".into()], Options::default()).unwrap();
        let verdicts = read_verdicts(&store);

        let diag = |sid: i64| {
            let s = stars.iter().find(|s| s.id == sid).unwrap();
            let r = lens::classify(&[Band { time: &s.time, flux: &s.flux, err: &s.err }], Options::default());
            format!("{:?}", r.map(|x| (x.verdict, x.elsewhere, x.misfit, x.preference, x.noise, x.at_limit, x.whole)))
        };

        let (s1, r1, p1) = verdicts.get(&1).unwrap_or_else(|| panic!("periodic star did not reach Lens: {}", diag(1)));
        assert_eq!(s1, "reject", "periodic variable must be rejected, params={p1}");
        assert!(r1.as_deref().unwrap_or("").contains("periodic_baseline"), "reasons={r1:?}");
        assert!(p1["vet"]["baseline_ls_power"].as_f64().unwrap() >= 0.20, "vet={}", p1["vet"]);
        assert!(p1["vet"]["baseline_ls_fap"].as_f64().unwrap() <= 1e-4, "vet={}", p1["vet"]);
        assert!(p1["vet"]["baseline_ls_ratio"].as_f64().unwrap() >= 0.10, "vet={}", p1["vet"]);

        let (s2, r2, p2) = verdicts.get(&2).unwrap_or_else(|| panic!("drifting multi-season star did not reach Lens: {}", diag(2)));
        assert_eq!(s2, "reject", "drifting star must be rejected, params={p2}");
        assert!(r2.as_deref().unwrap_or("").contains("active_baseline"), "reasons={r2:?}");
        assert!(p2["vet"]["baseline_drift_z"].as_f64().unwrap() >= 5.0, "vet={}", p2["vet"]);
        assert!(p2["vet"]["baseline_drift_ratio"].as_f64().unwrap() >= 0.15, "vet={}", p2["vet"]);

        let (s3, r3, p3) = verdicts.get(&3).unwrap_or_else(|| panic!("red-noise variable did not reach Lens: {}", diag(3)));
        assert_eq!(s3, "reject", "irregular red-noise variable must be rejected, params={p3}");
        assert!(r3.as_deref().unwrap_or("").contains("active_baseline"), "reasons={r3:?}");
        assert!(p3["vet"]["baseline_corr_ratio"].as_f64().unwrap() >= 2.0, "vet={}", p3["vet"]);
        assert!(p3["vet"]["baseline_corr_amp_ratio"].as_f64().unwrap() >= 0.10, "vet={}", p3["vet"]);
        assert_eq!(done[0].lenses, 0);
    }

    // ---- Level 4: False-rejection rate on uniformly distributed random real events ----

    #[test]
    fn random_uniform_lenses_have_low_false_rejection_rate() {
        let mut rng = Rng::new(777);
        let opt = VetOptions::default();
        let t: Vec<f64> = (0..1000).map(|i| i as f64 * 0.072).collect(); // 72-day season
        let star = Star { id: 0, bands: vec![Points { time: t.clone(), flux: vec![1.0; t.len()], err: vec![0.1; t.len()] }] };
        let hist = TimeHistogram::build(&[star]);

        let mut total = 0usize;
        let mut flagged = 0usize;
        for _ in 0..50 {
            let mut peaks: Vec<f64> = (0..6).map(|_| rng.uniform() * 72.0).collect();
            peaks.sort_unstable_by(f64::total_cmp);
            for &t0 in &peaks {
                let dummy = Star { id: 0, bands: vec![] };
                let fit = Fit {
                    t0,
                    te: 1.0,
                    u0: 0.2,
                    rho: None,
                    covariance: [[0.0; 4]; 4],
                    source_flux: vec![10.0],
                    blend_flux: vec![90.0],
                    chi2: 100.0,
                    n: 100,
                };
                let report = Report {
                    verdict: Verdict::Lens,
                    point: fit,
                    disc: None,
                    flare: lens::FlareFit { peak: t0, width: 1.0, rise: 0.1, height: vec![10.0], chi2: 200.0 },
                    chi2_constant: 2000.0,
                    elsewhere: 1.0,
                    whole: true,
                    at_limit: false,
                    noise: 1.0,
                    preference: 100.0,
                    points: 20,
                    misfit: 1.0,
                };
                let cand = Found { star_idx: 0, star: &dummy, report };
                let mut vr = VetReport::default();
                check_coincident_peaks(&cand, &peaks, &hist, &opt, &mut vr);
                total += 1;
                if vr.reasons & COINCIDENT_PEAK != 0 {
                    flagged += 1;
                }
            }
        }
        assert!(flagged * 100 <= total, "false-rejection rate too high: {flagged}/{total}");
    }

    #[test]
    fn gap_peaks_and_u0_zero_and_seasonal_neighbor_offsets_handled_cleanly() {
        let opt = VetOptions::default();

        // 1. Observing-gap floor: 200 uniformly spaced candidates over a 100-day season with a 10-day gap
        // [45, 55]; 3 real long-tE events peaking at 49.6, 50.0, 50.4 inside the gap must not get p = 0.
        let t_gap: Vec<f64> = (0..1000).map(|i| i as f64 * 0.1).filter(|&t| !(45.0..=55.0).contains(&t)).collect();
        let obs_star = Star { id: 0, bands: vec![Points { time: t_gap.clone(), flux: vec![1.0; t_gap.len()], err: vec![0.1; t_gap.len()] }] };
        let hist = TimeHistogram::build(&[obs_star]);
        assert_eq!(hist.fraction(50.0, 0.5), 0.0);
        let mut peaks: Vec<f64> = (0..200).map(|i| (i as f64 + 0.5) * 0.5).collect();
        peaks.sort_unstable_by(f64::total_cmp);
        let mk_report = |t0: f64, u0: f64, te: f64, fs: f64, fb: f64| Report {
            verdict: Verdict::Lens,
            point: Fit { t0, te, u0, rho: None, covariance: [[0.0; 4]; 4], source_flux: vec![fs], blend_flux: vec![fb], chi2: 100.0, n: 200 },
            disc: None,
            flare: lens::FlareFit { peak: t0, width: 1.0, rise: 0.1, height: vec![fs], chi2: 200.0 },
            chi2_constant: 2000.0,
            elsewhere: 1.0,
            whole: true,
            at_limit: false,
            noise: 1.0,
            preference: 100.0,
            points: 20,
            misfit: 1.0,
        };
        let dummy = Star { id: 0, bands: vec![] };
        let gap_cand = Found { star_idx: 0, star: &dummy, report: mk_report(50.0, 0.2, 5.0, 10.0, 90.0) };
        let mut vr_gap = VetReport::default();
        check_coincident_peaks(&gap_cand, &peaks, &hist, &opt, &mut vr_gap);
        assert_eq!(vr_gap.reasons & COINCIDENT_PEAK, 0, "gap peak falsely rejected: {vr_gap:?}");

        // 2. Point-source candidate with exact u0 = 0.0 peaking between epochs must not bail on NaN:
        // both periodic baseline and synchronous neighbor correlation must still fire.
        let mut rng = Rng::new(808);
        let t_u0: Vec<f64> = (0..400).map(|i| 1000.0 + (i as f64 + 0.5) * 0.1).collect(); // avoids exact 1020.0
        let t0_u0 = 1020.0;
        let te_u0 = 2.0;
        let base_fit = Fit { t0: t0_u0, te: te_u0, u0: 0.0, rho: None, covariance: [[0.0; 4]; 4], source_flux: vec![20.0], blend_flux: vec![100.0], chi2: 100.0, n: 400 };
        let obs_peak = t_u0.iter().map(|&t| mag_excess(&base_fit, 0.0, t)).fold(0.0f64, f64::max);
        let f_u0: Vec<f64> = t_u0
            .iter()
            .map(|&t| 100.0 + 20.0 * (mag_excess(&base_fit, 0.0, t) + 1.0) + 0.20 * (20.0 * obs_peak) * (TAU * t / 1.3).sin() + 1.0 * rng.normal())
            .collect();
        let f_u0_nbr: Vec<f64> = t_u0.iter().map(|&t| 80.0 + 5.0 * mag_excess(&base_fit, 0.0, t) + 1.0 * rng.normal()).collect();
        let stars_u0 = vec![
            Star { id: 1, bands: vec![Points { time: t_u0.clone(), flux: f_u0, err: vec![1.0; t_u0.len()] }] },
            Star { id: 2, bands: vec![Points { time: t_u0.clone(), flux: f_u0_nbr, err: vec![1.0; t_u0.len()] }] },
        ];
        let sky_u0 = vec![Some([268.0, -29.0]), Some([268.0 + 20.0 / 3600.0, -29.0])];
        let found_u0 = vec![Found { star_idx: 0, star: &stars_u0[0], report: mk_report(t0_u0, 0.0, te_u0, 20.0, 100.0) }];
        let vets_u0 = vet_section(&stars_u0, &sky_u0, &found_u0, 0.0, &opt);
        assert_ne!(vets_u0[0].reasons & PERIODIC_BASELINE, 0, "u0=0 periodic baseline missed: {:?}", vets_u0[0]);
        assert_ne!(vets_u0[0].reasons & CORRELATED_NEIGHBOR, 0, "u0=0 neighbor missed: {:?}", vets_u0[0]);

        // 3. Multi-season flat seasonal zero-point shift (+0.8 sigma across all of season 1) on 8 nearby
        // neighbors must NOT falsely trigger CORRELATED_NEIGHBOR on a real microlensing event in season 1.
        let dir = TempDir::new("seasonal-zp");
        let mut t_ms = Vec::new();
        for s in 0..3 {
            let start = 2000.0 + s as f64 * 365.0;
            for k in 0..240 {
                t_ms.push(start + k as f64 * 0.5);
            }
        }
        let mut ms_stars = Vec::new();
        let f_real = lens_curve(&t_ms, (2425.0, 2.5, 0.20), (100.0, 50.0, 0.8), &mut rng);
        ms_stars.push(SynthStar { id: 1, ra: 268.0, dec: -29.0, time: t_ms.clone(), flux: f_real, err: vec![0.8; t_ms.len()] });
        for k in 0..8 {
            let f_nbr: Vec<f64> = t_ms
                .iter()
                .map(|&t| {
                    let zp = if (2300.0..2600.0).contains(&t) { 0.8 * 0.8 } else { 0.0 };
                    100.0 + zp + 0.8 * rng.normal()
                })
                .collect();
            ms_stars.push(SynthStar {
                id: 100 + k,
                ra: 268.0 + (15.0 + k as f64 * 12.0) / 3600.0,
                dec: -29.0,
                time: t_ms.clone(),
                flux: f_nbr,
                err: vec![0.8; t_ms.len()],
            });
        }
        let store = write_synth_store(&dir.0, "moa_zp", "s0", "R", &ms_stars);
        let done = save(&store, "moa_zp", None, &["R".into()], Options::default()).unwrap();
        let verdicts = read_verdicts(&store);
        assert_eq!((done[0].lenses, done[0].rejected), (1, 0), "verdicts={verdicts:?}");
        assert_eq!(verdicts[&1].0, "unconfirmed");

        // 4. primary_band picks the best-sampled band with positive source_flux (tie-breaking to lower index).
        let mb_star = Star {
            id: 9,
            bands: vec![
                Points { time: vec![1.0; 4], flux: vec![1.0; 4], err: vec![0.1; 4] },
                Points { time: vec![1.0; 200], flux: vec![1.0; 200], err: vec![0.1; 200] },
            ],
        };
        let mb_fit = Fit { t0: 1.0, te: 1.0, u0: 0.2, rho: None, covariance: [[0.0; 4]; 4], source_flux: vec![5.0, 10.0], blend_flux: vec![10.0, 10.0], chi2: 1.0, n: 204 };
        assert_eq!(primary_band(&mb_star, &mb_fit), 1);
        let eq_star = Star {
            id: 10,
            bands: vec![
                Points { time: vec![1.0; 50], flux: vec![1.0; 50], err: vec![0.1; 50] },
                Points { time: vec![1.0; 50], flux: vec![1.0; 50], err: vec![0.1; 50] },
            ],
        };
        assert_eq!(primary_band(&eq_star, &mb_fit), 0);
    }
}
