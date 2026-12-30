//! The steps one section goes through: read, search, vet. Saving follows in `tables.rs`.

use crate::config::{Config, Events};
use crate::manifest::{Counts, Section};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, AsArray, RecordBatch};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use gaiaphot::events::{self, Event};
use gaiaphot::vet::{self, Verdict};
use gaiaphot::lightcurve::{self, Summary};
use gaiaphot::remote::{self, RemoteParquet};
use gaiaphot::mag;
use rayon::prelude::*;

/// Light curves of many stars. Star `i` is the points `offsets[i]..offsets[i + 1]`, in order of time.
#[derive(Default)]
pub struct Curves {
    pub sources: Vec<i64>,
    pub offsets: Vec<usize>,
    /// Barycentric TCB days since JD 2455197.5, as in the archive.
    pub time: Vec<f64>,
    pub flux: Vec<f64>,
    pub err: Vec<f64>,
    /// BP and RP flux and error, CCDs per G flux, and how the pixels were read out. Empty if not read.
    pub bp: [Vec<f64>; 2],
    pub rp: [Vec<f64>; 2],
    pub n_ccd: Vec<i32>,
    pub window: Vec<i32>,
    /// Where on the detectors and when on board each point was seen. Empty if not read.
    pub transit: Vec<i64>,
    /// The rows as they came, with every column that was read.
    pub raw: Vec<RecordBatch>,
}

const COLUMNS: [&str; 4] = ["source_id", "g_obs_time", "g_flux", "g_flux_error"];
/// Read as well, to be saved with the stars that have an event.
const SAVED: [&str; 3] = ["bp_obs_time", "rp_obs_time", "transit_proc_flags"];
/// Used by the event filter. It skips the tests whose columns are missing.
const FILTER: [&str; 7] = ["bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error", "g_n_obs", "transit_acq_flags", TRANSIT];
const TRANSIT: &str = "transit_id";

/// Download the light curves of a section. Nothing is written to disk.
pub fn read(s: &Section) -> Result<Curves> {
    let size = remote::get_range(&s.url, "0-0")?.1;
    ensure!(size == s.bytes, "{} has {size} bytes and not the {} in the plan; `survey refresh` updates the plan", s.url, s.bytes);
    let file = RemoteParquet::open(&s.url, COLUMNS[0], &[&COLUMNS[..], &SAVED, &FILTER].concat())?;
    let all = [(i64::MIN, i64::MAX)];
    let batches = file.prune(&all).into_iter().map(|g| file.read(g, &all)).collect::<Result<Vec<_>>>()?;
    Curves::new(batches)
}

/// A column as numbers, with NaN for null.
fn numbers(b: &RecordBatch, name: &str) -> Result<Vec<f64>> {
    let c = cast(b.column_by_name(name).with_context(|| format!("no column {name}"))?, &DataType::Float64)?;
    Ok(c.as_primitive::<Float64Type>().iter().map(|x| x.unwrap_or(f64::NAN)).collect())
}

impl Curves {
    /// From tables in the layout of the DR4 epoch photometry. Points without a time are left out.
    pub fn new(batches: Vec<RecordBatch>) -> Result<Curves> {
        let mut id: Vec<i64> = Vec::new();
        let mut columns: [Vec<f64>; 3] = Default::default();
        for b in &batches {
            let ids = cast(b.column_by_name(COLUMNS[0]).context("no column source_id")?, &DataType::Int64)?;
            ensure!(ids.null_count() == 0, "source_id has nulls");
            id.extend_from_slice(ids.as_primitive::<Int64Type>().values());
            for (out, name) in columns.iter_mut().zip(&COLUMNS[1..]) {
                out.extend(numbers(b, name)?);
            }
        }
        let [time, flux, err] = columns;
        // The files are sorted by source already, which makes this quick.
        let mut order: Vec<usize> = (0..id.len()).filter(|&i| time[i].is_finite()).collect();
        order.sort_by(|&i, &j| id[i].cmp(&id[j]).then(time[i].total_cmp(&time[j])));
        let mut c = Curves { offsets: vec![0], ..Default::default() };
        for (k, &i) in order.iter().enumerate() {
            if c.sources.last() != Some(&id[i]) {
                if k > 0 {
                    c.offsets.push(k);
                }
                c.sources.push(id[i]);
            }
        }
        if !order.is_empty() {
            c.offsets.push(order.len());
        }
        let take = |v: &[f64]| order.iter().map(|&i| v[i]).collect();
        (c.time, c.flux, c.err) = (take(&time), take(&flux), take(&err));
        // Columns are read one at a time, which bounds the memory.
        let starts: Vec<usize> = batches.iter().scan(0, |n, b| { let s = *n; *n += b.num_rows(); Some(s) }).collect();
        let pick = |name: &str| -> Result<Vec<f64>> {
            if batches.iter().any(|b| b.column_by_name(name).is_none()) {
                return Ok(Vec::new());
            }
            let parts = batches.iter().map(|b| numbers(b, name)).collect::<Result<Vec<_>>>()?;
            Ok(order.iter().map(|&i| { let p = starts.partition_point(|&s| s <= i) - 1; parts[p][i - starts[p]] }).collect())
        };
        // Missing counts and flags become 0.
        let whole = |v: Vec<f64>| v.into_iter().map(|x| x as i32).collect();
        c.bp = [pick(FILTER[0])?, pick(FILTER[1])?];
        c.rp = [pick(FILTER[2])?, pick(FILTER[3])?];
        (c.n_ccd, c.window) = (whole(pick(FILTER[4])?), whole(pick(FILTER[5])?));
        if batches.iter().all(|b| b.column_by_name(TRANSIT).is_some()) {
            let mut all = Vec::with_capacity(id.len());
            for b in &batches {
                let ids = cast(b.column_by_name(TRANSIT).context("no transit_id")?, &DataType::Int64)?;
                all.extend(ids.as_primitive::<Int64Type>().iter().map(|x| x.unwrap_or(0)));
            }
            c.transit = order.iter().map(|&i| all[i]).collect();
        }
        c.raw = batches;
        Ok(c)
    }

    pub fn push(&mut self, source: i64, time: &[f64], flux: &[f64], err: &[f64]) {
        if self.offsets.is_empty() {
            self.offsets.push(0);
        }
        self.sources.push(source);
        self.time.extend_from_slice(time);
        self.flux.extend_from_slice(flux);
        self.err.extend_from_slice(err);
        self.offsets.push(self.time.len());
    }
}

/// An event of star `star`, an index into [`Curves::sources`].
#[derive(Clone, Debug)]
pub struct Found {
    pub star: usize,
    pub event: Event,
    pub verdict: Verdict,
}

pub struct Results {
    pub summaries: Vec<Summary>,
    pub events: Vec<Found>,
    /// `transit_id` of every measurement of the bright stars, which disturb others.
    pub bright: Vec<i64>,
    pub counts: Counts,
}

fn view(c: &Curves) -> vet::Curves<'_> {
    vet::Curves {
        offsets: &c.offsets,
        time: &c.time,
        flux: &c.flux,
        err: &c.err,
        bp: [&c.bp[0], &c.bp[1]],
        rp: [&c.rp[0], &c.rp[1]],
        n_ccd: &c.n_ccd,
        window: &c.window,
        transit: &c.transit,
    }
}

/// Judge every event. All are kept and marked; none is removed.
fn judged(c: &vet::Curves, found: Vec<(events::Found, Vec<Event>)>) -> Vec<Found> {
    let limits = vet::Limits::default();
    let measures = vet::measure(c, &found, &limits);
    let stars = found.into_iter().zip(measures).enumerate();
    stars.flat_map(|(star, (f, m))| f.1.into_iter().zip(m).map(move |(event, m)| Found { star, event, verdict: vet::judge(&m, &limits) })).collect()
}

pub fn process(c: &Curves, cfg: &Config) -> Results {
    process_with_gpu(c, cfg, None).expect("CPU section processing does not fail")
}

/// Like [`process`], offloading eligible Lomb-Scargle period searches to `gpu` when provided
/// and overlapping GPU period search with CPU event detection.
pub fn process_with_gpu(c: &Curves, cfg: &Config, gpu: Option<&gaiaphot::ls_gpu::GpuLs>) -> Result<Results> {
    let (summaries, found) = if gpu.is_some() && cfg.period.fmax > 0.0 {
        std::thread::scope(|scope| {
            let sum = scope.spawn(|| summarize_with_gpu(c, cfg, gpu));
            let found = find(c, &c.flux, &cfg.events);
            (sum.join().expect("summarize thread panicked"), found)
        })
    } else {
        (summarize_with_gpu(c, cfg, gpu), find(c, &c.flux, &cfg.events))
    };
    let summaries = summaries?;
    let bright = vet::bright_transits(&view(c), &vet::Limits::default());
    let scales: Vec<f64> = found.iter().map(|f| f.0.error_scale).collect();
    let events = judged(&view(c), found);
    let count = |s| events.iter().filter(|e| e.verdict.status == s).count() as u64;
    let mut counts = Counts {
        stars: c.sources.len() as u64,
        points: c.time.len() as u64,
        events: events.len() as u64,
        events_passed: count(vet::Status::Pass),
        events_unconfirmed: count(vet::Status::Unconfirmed),
        ..Default::default()
    };
    fakes_with_gpu(c, &scales, cfg, gpu, &mut counts)?;
    Ok(Results { summaries, events, bright, counts })
}

fn summarize_with_gpu(c: &Curves, cfg: &Config, gpu: Option<&gaiaphot::ls_gpu::GpuLs>) -> Result<Vec<Summary>> {
    let p = &cfg.period;
    let opt = lightcurve::Options { zero_point: mag::DR4.g, sigma: 3.0, maxiters: 5, fmax: p.fmax, samples_per_peak: p.samples_per_peak };
    lightcurve::try_summarize_with_gpu(&c.time, &c.flux, &c.err, &c.offsets, opt, gpu)
}

/// The events of each star, in its own fluxes or in changed ones.
fn find(c: &Curves, flux: &[f64], e: &Events) -> Vec<(events::Found, Vec<Event>)> {
    let (mut groups, mut stars) = (vec![0], vec![0]);
    for w in c.offsets.windows(2) {
        groups.extend(events::split_at_gaps(&c.time[w[0]..w[1]], e.gap).iter().skip(1).map(|g| w[0] + g));
        stars.push(groups.len() - 1);
    }
    let opt = events::Options { max_width: e.max_width, side: e.side, min_outside: e.min_outside, threshold: e.threshold, scale_errors: true };
    events::find(flux, &c.err, &groups, &stars, opt)
}

/// Uniform in [0, 1), fixed by the star and `salt`, so that a repeated section gives the same result.
fn random(source: i64, salt: u64) -> f64 {
    let mut z = (source as u64).wrapping_add((salt + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}

/// Points a star needs before a fake signal in it should surely be found.
const FAKE_MIN_POINTS: usize = 25;
/// Depth of a fake dip, and amplitude of a fake sine, in units of the star's scatter.
const FAKE_DIP: f64 = 11.0;
const FAKE_SINE: f64 = 4.0;

/// Put a clear signal into copies of a few stars, and count how often the searches find it and what the filter
/// says of the dips. The copies are never saved. This tells a run that works from one that silently finds nothing.
fn fakes_with_gpu(c: &Curves, scales: &[f64], cfg: &Config, gpu: Option<&gaiaphot::ls_gpu::GpuLs>, counts: &mut Counts) -> Result<()> {
    if cfg.checks.fake_one_in == 0 {
        return Ok(());
    }
    let share = 1.0 / cfg.checks.fake_one_in as f64;
    // Dips are put into the whole section, because the filter compares stars. They are alike in all bands.
    let mut dips = Curves { bp: c.bp.clone(), rp: c.rp.clone(), ..Default::default() };
    dips.flux = c.flux.clone();
    let mut dip_at = Vec::new();
    let (mut sines, mut frequency) = (Curves::default(), Vec::new());
    for (i, &id) in c.sources.iter().enumerate() {
        if random(id, 0) >= share {
            continue;
        }
        let good: Vec<usize> = (c.offsets[i]..c.offsets[i + 1])
            .filter(|&k| c.flux[k].is_finite() && c.flux[k] > 0.0 && c.err[k].is_finite() && c.err[k] > 0.0)
            .collect();
        if good.len() < FAKE_MIN_POINTS {
            continue;
        }
        let of = |v: &[f64]| good.iter().map(|&k| v[k]).collect::<Vec<f64>>();
        let (time, mut flux, err) = (of(&c.time), of(&c.flux), of(&c.err));
        // NaN, from a star without a measured scatter, leaves the errors as they are.
        let scale = scales[i].max(1.0);
        let k = (random(id, 1) * good.len() as f64) as usize;
        let original = flux[k];
        let depth = FAKE_DIP * scale * err[k];
        dips.flux[good[k]] -= depth;
        for band in [&mut dips.bp[0], &mut dips.rp[0]] {
            if let Some(f) = band.get_mut(good[k]) {
                *f *= 1.0 - depth / original;
            }
        }
        dip_at.push((i, good[k]));

        if cfg.period.fmax > 0.0 {
            let f = cfg.period.fmax * (0.05 + 0.9 * random(id, 2));
            let phase = random(id, 3);
            for ((x, t), e) in flux.iter_mut().zip(&time).zip(&err) {
                *x += FAKE_SINE * scale * e * (std::f64::consts::TAU * ((f * t).fract() + phase)).sin();
            }
            sines.push(id, &time, &flux, &err);
            frequency.push(f);
        }
    }
    counts.fake_dips = dip_at.len() as u64;
    if !dip_at.is_empty() {
        let changed = vet::Curves { flux: &dips.flux, bp: [&dips.bp[0], &dips.bp[1]], rp: [&dips.rp[0], &dips.rp[1]], ..view(c) };
        let events = judged(&changed, find(c, &dips.flux, &cfg.events));
        for &(star, at) in &dip_at {
            let from = events.partition_point(|e| e.star < star);
            let own = events[from..].iter().take_while(|e| e.star == star);
            let hit = own.filter(|e| e.event.snr < 0.0 && (e.event.start..e.event.start + e.event.width).contains(&at));
            if let Some(status) = hit.map(|e| e.verdict.status).min_by_key(|s| *s as u8) {
                counts.fake_dips_found += 1;
                counts.fake_dips_passed += u64::from(status == vet::Status::Pass);
                counts.fake_dips_rejected += u64::from(status == vet::Status::Reject);
            }
        }
    }
    if !frequency.is_empty() {
        let found = summarize_with_gpu(&sines, cfg, gpu)?;
        counts.fake_periods = found.len() as u64;
        counts.fake_periods_found = found
            .par_iter()
            .enumerate()
            .filter(|(i, s)| {
                let t = &sines.time[sines.offsets[*i]..sines.offsets[i + 1]];
                (s.peak.freq - frequency[*i]).abs() < 1.0 / (t[t.len() - 1] - t[0])
            })
            .count() as u64;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use gaiaphot::ls_gpu::{GpuLs, GpuMode};

    #[test]
    fn process_with_gpu_matches_cpu_including_fakes() {
        let gpu = GpuLs::new(GpuMode::ForceAny).expect("GPU or Mesa Vulkan adapter").expect("ForceAny");
        let mut c = Curves::default();
        for s in 0..40i64 {
            let mut x = (s as u64 + 1).wrapping_mul(6364136223846793005);
            let mut rand = || {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (x >> 40) as f64 / (1u64 << 24) as f64
            };
            let t: Vec<f64> = (0..55).map(|k| 1700.0 + 18.0 * k as f64 + 7.0 * rand()).collect();
            let f0 = 0.05 + 0.4 * rand();
            let mut f: Vec<f64> = t
                .iter()
                .map(|&ti| 1000.0 + 25.0 * (std::f64::consts::TAU * (f0 * ti).fract()).sin() + 3.0 * (rand() - 0.5))
                .collect();
            if s % 5 == 0 {
                f[25] -= 40.0;
            }
            let e = vec![1.5; t.len()];
            c.push(1000 + s, &t, &f, &e);
        }
        let mut cfg = Config::parse(crate::config::DEFAULT).unwrap();
        cfg.period.fmax = 0.6;
        cfg.checks.fake_one_in = 3;

        let cpu = process(&c, &cfg);
        let got = process_with_gpu(&c, &cfg, Some(&gpu)).unwrap();
        assert_eq!(cpu.counts, got.counts);
        assert_eq!(cpu.events.len(), got.events.len());
        assert!(got.counts.fake_periods > 0 && got.counts.fake_periods_found == got.counts.fake_periods);
        for (i, (a, b)) in cpu.summaries.iter().zip(&got.summaries).enumerate() {
            assert!((a.peak.freq - b.peak.freq).abs() < 1e-12, "star {i} freq");
            assert!((a.peak.power - b.peak.power).abs() < 1e-10, "star {i} power");
            assert!((a.peak.fap - b.peak.fap).abs() < 1e-10, "star {i} fap");
        }
    }
}
