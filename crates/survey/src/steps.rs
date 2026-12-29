//! The steps one section goes through: read, search, vet. Saving follows in `tables.rs`.

use crate::config::{Config, Events};
use crate::manifest::{Counts, Section};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, AsArray, RecordBatch};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use gaiaphot::events::{self, Event};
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
    /// The rows as they came, with every column that was read.
    pub raw: Vec<RecordBatch>,
}

const COLUMNS: [&str; 4] = ["source_id", "g_obs_time", "g_flux", "g_flux_error"];
/// Read as well, to be saved with the stars that have an event.
const MORE: [&str; 7] =
    ["bp_obs_time", "bp_flux", "bp_flux_error", "rp_obs_time", "rp_flux", "rp_flux_error", "transit_proc_flags"];

/// Download the light curves of a section. Nothing is written to disk.
pub fn read(s: &Section) -> Result<Curves> {
    let size = remote::get_range(&s.url, "0-0")?.1;
    ensure!(size == s.bytes, "{} has {size} bytes and not the {} in the plan; `survey refresh` updates the plan", s.url, s.bytes);
    let file = RemoteParquet::open(&s.url, COLUMNS[0], &[&COLUMNS[..], &MORE].concat())?;
    let all = [(i64::MIN, i64::MAX)];
    let batches = file.prune(&all).into_iter().map(|g| file.read(g, &all)).collect::<Result<Vec<_>>>()?;
    Curves::new(batches)
}

impl Curves {
    /// From tables in the layout of the DR4 epoch photometry. Points without a time are left out.
    pub fn new(batches: Vec<RecordBatch>) -> Result<Curves> {
        let mut id: Vec<i64> = Vec::new();
        let mut columns: [Vec<f64>; 3] = Default::default();
        for b in &batches {
            let column = |n: &str, t| Ok::<_, anyhow::Error>(cast(b.column_by_name(n).with_context(|| format!("no column {n}"))?, t)?);
            let ids = column(COLUMNS[0], &DataType::Int64)?;
            ensure!(ids.null_count() == 0, "source_id has nulls");
            id.extend_from_slice(ids.as_primitive::<Int64Type>().values());
            for (out, name) in columns.iter_mut().zip(&COLUMNS[1..]) {
                out.extend(column(name, &DataType::Float64)?.as_primitive::<Float64Type>().iter().map(|x| x.unwrap_or(f64::NAN)));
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
    /// Why the event is not believed. None if it is, or if nothing looked at it.
    pub rejected: Option<String>,
}

pub struct Results {
    pub summaries: Vec<Summary>,
    pub events: Vec<Found>,
    pub counts: Counts,
}

/// Raise when [`vet`] changes its verdicts.
pub const VET_VERSION: u32 = 0;

/// Decide which events are false. Every event is kept and marked, never removed.
///
/// Nothing is rejected yet: the rules are being written separately and are called from here. They see a whole
/// section, so they can compare stars that were observed at the same moment.
pub fn vet(_curves: &Curves, _events: &mut [Found]) {}

pub fn process(c: &Curves, cfg: &Config) -> Results {
    let summaries = summarize(c, cfg);
    let (scales, mut events) = find(c, &cfg.events);
    vet(c, &mut events);
    let mut counts = Counts {
        stars: c.sources.len() as u64,
        points: c.time.len() as u64,
        events: events.len() as u64,
        events_rejected: events.iter().filter(|e| e.rejected.is_some()).count() as u64,
        ..Default::default()
    };
    fakes(c, &scales, cfg, &mut counts);
    Results { summaries, events, counts }
}

fn summarize(c: &Curves, cfg: &Config) -> Vec<Summary> {
    let p = &cfg.period;
    let opt = lightcurve::Options { zero_point: mag::DR4.g, sigma: 3.0, maxiters: 5, fmax: p.fmax, samples_per_peak: p.samples_per_peak };
    lightcurve::summarize(&c.time, &c.flux, &c.err, &c.offsets, opt)
}

/// The factor applied to the errors of each star, and all events.
fn find(c: &Curves, e: &Events) -> (Vec<f64>, Vec<Found>) {
    let (mut groups, mut stars) = (vec![0], vec![0]);
    for w in c.offsets.windows(2) {
        groups.extend(events::split_at_gaps(&c.time[w[0]..w[1]], e.gap).iter().skip(1).map(|g| w[0] + g));
        stars.push(groups.len() - 1);
    }
    let opt = events::Options { max_width: e.max_width, side: e.side, min_outside: e.min_outside, threshold: e.threshold, scale_errors: true };
    let found = events::find(&c.flux, &c.err, &groups, &stars, opt);
    let scales = found.iter().map(|f| f.0.error_scale).collect();
    let events = found.into_iter().enumerate().flat_map(|(star, f)| f.1.into_iter().map(move |event| Found { star, event, rejected: None })).collect();
    (scales, events)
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

/// Copy a few stars, add a clear signal, and count how often the searches find it. The copies are
/// never saved. This tells a run that works from one that silently finds nothing.
fn fakes(c: &Curves, scales: &[f64], cfg: &Config, counts: &mut Counts) {
    if cfg.checks.fake_one_in == 0 {
        return;
    }
    let share = 1.0 / cfg.checks.fake_one_in as f64;
    let (mut dips, mut dip_at) = (Curves::default(), Vec::new());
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
        flux[k] -= FAKE_DIP * scale * err[k];
        dips.push(id, &time, &flux, &err);
        dip_at.push(dips.offsets[dips.offsets.len() - 2] + k);

        if cfg.period.fmax > 0.0 {
            flux[k] = original;
            let f = cfg.period.fmax * (0.05 + 0.9 * random(id, 2));
            let phase = random(id, 3);
            for ((x, t), e) in flux.iter_mut().zip(&time).zip(&err) {
                *x += FAKE_SINE * scale * e * (std::f64::consts::TAU * ((f * t).fract() + phase)).sin();
            }
            sines.push(id, &time, &flux, &err);
            frequency.push(f);
        }
    }
    let (_, found) = find(&dips, &cfg.events);
    let mut seen = vec![false; dip_at.len()];
    for f in found {
        let (e, at) = (f.event, dip_at[f.star]);
        seen[f.star] |= e.snr < 0.0 && (e.start..e.start + e.width).contains(&at);
    }
    counts.fake_dips = seen.len() as u64;
    counts.fake_dips_found = seen.iter().filter(|&&s| s).count() as u64;
    if !frequency.is_empty() {
        let found = summarize(&sines, cfg);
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
}
