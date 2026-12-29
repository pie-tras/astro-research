//! Box least squares transit search, the model of `astropy.timeseries.BoxLeastSquares.power`
//! with `method="fast"`.
//!
//! astropy walks every phase bin for every trial duration. The box statistic can only change where
//! a bin holding data enters or leaves the window, so for a sparse light curve (Gaia has tens to
//! hundreds of epochs against thousands of bins) it is enough to visit those bins. Dense ones are
//! walked bin by bin with vector instructions. Either way the candidates are evaluated with the same arithmetic in the same order, so the answers are bit-identical.

use crate::dispatch;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Objective {
    LogLikelihood,
    Snr,
}

#[derive(Clone, Copy, Debug)]
pub struct Config<'a> {
    pub durations: &'a [f64],
    /// Phase bins per shortest duration.
    pub oversample: usize,
    pub objective: Objective,
    /// astropy overwrites the last, partly filled phase bin with a copy of the first, which drops
    /// the observations that fall in it. `false` reproduces that; `true` keeps them.
    pub keep_last_bin: bool,
    /// astropy copies only the first `oversample` bins past the end of the period, so a dip longer than the shortest
    /// duration loses points when it crosses phase zero. `false` reproduces that; `true` lets every duration cross.
    pub wrap: bool,
}

/// Best box at one trial period. All fields but `power` are NaN if no box had points in and out of
/// transit with a positive depth (`power` is then -inf).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoxFit {
    pub power: f64,
    pub depth: f64,
    pub depth_err: f64,
    pub depth_snr: f64,
    pub log_likelihood: f64,
    pub duration: f64,
    pub transit_time: f64,
}

const EMPTY: BoxFit = BoxFit {
    power: f64::NEG_INFINITY,
    depth: f64::NAN,
    depth_err: f64::NAN,
    depth_snr: f64::NAN,
    log_likelihood: f64::NAN,
    duration: f64::NAN,
    transit_time: f64::NAN,
};

#[derive(Default)]
struct Scratch {
    index: Vec<u32>,
    /// Per-bin sums of (y·ivar, ivar). All zero between periods.
    bins: Vec<[f64; 2]>,
    bits: Vec<u64>,
    /// Occupied bins in order, and the cumulative sums before each, plus the total at the end.
    occupied: Vec<u32>,
    cum: Vec<[f64; 2]>,
    /// Candidate windows: first bin and sums inside.
    start: Vec<u32>,
    y_in: Vec<f64>,
    ivar_in: Vec<f64>,
    power: Vec<f64>,
    /// Cumulative sums at every bin, used instead of `occupied` when most bins hold data.
    dense: [Vec<f64>; 2],
}

struct Search<'a> {
    cfg: Config<'a>,
    /// Times relative to the first one, and the first one.
    t: Vec<f64>,
    t0: f64,
    /// (y·ivar, ivar)
    obs: Vec<[f64; 2]>,
    sum: [f64; 2],
    bin: f64,
}

/// Phase bin of each time, plus one. Must round exactly as `floor(wrap(t, period) / bin)` does with
/// true divisions. Multiplying by reciprocals is several times faster and can only differ when a
/// quotient is within rounding of an integer, so those (rare) chunks are redone with divisions.
#[inline(always)]
fn index_body<const FMA: bool>(t: &[f64], period: f64, bin: f64, out: &mut [u32]) {
    const CHUNK: usize = 32;
    let (inv_p, inv_b) = (1.0 / period, 1.0 / bin);
    // Room for a few ulp at the largest quotient that occurs.
    let near = |q: f64| (q - (q + 0.5).floor()).abs() < 1e-14 * q + 1e-13;
    for (t, out) in t.chunks(CHUNK).zip(out.chunks_mut(CHUNK)) {
        let mut close = 0u32;
        for i in 0..t.len() {
            let cycles = t[i] * inv_p;
            let q = (t[i] - period * cycles.floor()) * inv_b;
            out[i] = q as u32 + 1;
            close |= (near(cycles) | near(q)) as u32;
        }
        if close != 0 {
            for i in 0..t.len() {
                out[i] = ((t[i] - period * (t[i] / period).floor()) / bin) as u32 + 1;
            }
        }
    }
}

#[inline(always)]
fn differences_body<const FMA: bool>(cum: &[f64], gap: usize, out: &mut [f64]) {
    let n = out.len();
    let (a, b) = (&cum[..n], &cum[gap..gap + n]);
    for i in 0..n {
        out[i] = b[i] - a[i];
    }
}

dispatch! {
    fn differences(cum: &[f64], gap: usize, out: &mut [f64]) => differences_body
}

dispatch! {
    fn index(t: &[f64], period: f64, bin: f64, out: &mut [u32]) => index_body
}

/// Objective of each candidate, -inf where it is not a valid dip. Returns the largest.
#[inline(always)]
fn objective_body<const FMA: bool>(
    snr: bool, sum: [f64; 2], y_in: &[f64], ivar_in: &[f64], out: &mut [f64], best: &mut f64,
) {
    let n = out.len();
    let (y_in, ivar_in) = (&y_in[..n], &ivar_in[..n]);
    for i in 0..n {
        let iv = ivar_in[i];
        let iv_out = sum[1] - iv;
        let depth = (sum[0] - y_in[i]) / iv_out - y_in[i] / iv;
        let like = 0.5 * iv * depth * depth;
        let value = if snr { depth / (1.0 / iv + 1.0 / iv_out).sqrt() } else { like };
        let ok = (iv >= f64::EPSILON) & (iv_out >= f64::EPSILON) & (depth >= 0.0);
        out[i] = if ok { value } else { f64::NEG_INFINITY };
    }
    let mut m = [f64::NEG_INFINITY; 8];
    let (chunks, tail) = out.as_chunks::<8>();
    for c in chunks {
        for l in 0..8 {
            m[l] = if c[l] > m[l] { c[l] } else { m[l] };
        }
    }
    *best = m.iter().chain(tail).copied().fold(f64::NEG_INFINITY, f64::max);
}

dispatch! {
    fn objective(snr: bool, sum: [f64; 2], y_in: &[f64], ivar_in: &[f64], out: &mut [f64], best: &mut f64) => objective_body
}

impl Search<'_> {
    fn one(&self, period: f64, s: &mut Scratch) -> BoxFit {
        let os = self.cfg.oversample;
        let first_pad = (period / self.bin).ceil() as usize;
        let shift = self.cfg.keep_last_bin as usize;
        let bins = |d: f64| (d / self.bin).round() as usize;
        // Durations are no longer than the period, so the copy never needs more than one turn.
        let pad = if self.cfg.wrap { self.cfg.durations.iter().map(|&d| bins(d)).fold(os, usize::max).min(first_pad) } else { os };
        let n_bins = first_pad + pad + shift;
        if s.bins.len() < n_bins + 1 {
            s.bins.resize(n_bins + 1, [0.0; 2]);
            s.bits.resize(n_bins / 64 + 1, 0);
        }
        s.index.resize(self.t.len(), 0);
        index(&self.t, period, self.bin, &mut s.index);
        for (&b, o) in s.index.iter().zip(&self.obs) {
            let (b, slot) = (b as usize, &mut s.bins[b as usize]);
            *slot = [slot[0] + o[0], slot[1] + o[1]];
            s.bits[b / 64] |= 1 << (b % 64);
        }
        // Pad past the end of the period with a copy of its first bins.
        for n in 1..=pad {
            let to = first_pad + shift + n - 1;
            s.bins[to] = s.bins[n];
            let bit = s.bits[n / 64] >> (n % 64) & 1;
            s.bits[to / 64] = s.bits[to / 64] & !(1 << (to % 64)) | bit << (to % 64);
        }
        s.occupied.clear();
        s.cum.clear();
        s.cum.push([0.0; 2]);
        let mut acc = [0.0; 2];
        let filled: u32 = s.bits[..=n_bins / 64].iter().map(|w| w.count_ones()).sum();
        let dense = filled as usize > n_bins / 6;
        if dense {
            s.bits[..=n_bins / 64].fill(0);
            let [cy, ci] = &mut s.dense;
            cy.resize(n_bins + 1, 0.0);
            ci.resize(n_bins + 1, 0.0);
            for ((v, y), i) in s.bins[..=n_bins].iter_mut().zip(cy).zip(ci) {
                acc = [acc[0] + v[0], acc[1] + v[1]];
                *v = [0.0; 2];
                (*y, *i) = (acc[0], acc[1]);
            }
        } else {
            for w in 0..=n_bins / 64 {
                let mut m = std::mem::take(&mut s.bits[w]);
                while m != 0 {
                    let b = w * 64 + m.trailing_zeros() as usize;
                    m &= m - 1;
                    let v = std::mem::take(&mut s.bins[b]);
                    acc = [acc[0] + v[0], acc[1] + v[1]];
                    s.occupied.push(b as u32);
                    s.cum.push(acc);
                }
            }
        }

        let mut best = EMPTY;
        for &d in self.cfg.durations {
            let dur = bins(d);
            if dur > n_bins {
                continue;
            }
            // Later starts than the end of the period would only repeat the first ones.
            let n_max = if self.cfg.wrap { (n_bins - dur).min(first_pad + shift) } else { n_bins - dur };
            let count = if dense {
                let count = n_max + 1;
                s.y_in.resize(count.max(s.y_in.len()), 0.0);
                s.ivar_in.resize(count.max(s.ivar_in.len()), 0.0);
                differences(&s.dense[0], dur, &mut s.y_in[..count]);
                differences(&s.dense[1], dur, &mut s.ivar_in[..count]);
                count
            } else {
                windows(dur as u32, n_max as u32, s)
            };
            self.choose(period, dur, count, dense, s, &mut best);
        }
        best
    }

    /// Evaluate the first `count` candidate windows and keep the best if it beats `best`.
    fn choose(&self, period: f64, dur: usize, count: usize, dense: bool, s: &mut Scratch, best: &mut BoxFit) {
        s.power.resize(count.max(s.power.len()), 0.0);
        let snr = self.cfg.objective == Objective::Snr;
        let mut top = f64::NEG_INFINITY;
        objective(snr, self.sum, &s.y_in[..count], &s.ivar_in[..count], &mut s.power[..count], &mut top);
        if top > best.power {
            // The first of equals, as astropy keeps.
            let i = s.power[..count].iter().position(|&p| p == top).expect("the maximum is present");
            let start = if dense { i as f64 } else { f64::from(s.start[i]) };
            let (y_in, ivar_in) = (s.y_in[i], s.ivar_in[i]);
            let ivar_out = self.sum[1] - ivar_in;
            let depth = (self.sum[0] - y_in) / ivar_out - y_in / ivar_in;
            let depth_err = (1.0 / ivar_in + 1.0 / ivar_out).sqrt();
            let duration = dur as f64 * self.bin;
            *best = BoxFit {
                power: top,
                depth,
                depth_err,
                depth_snr: depth / depth_err,
                log_likelihood: 0.5 * ivar_in * depth * depth,
                duration,
                transit_time: (start * self.bin + 0.5 * duration) % period + self.t0,
            };
        }
    }
}

/// List, in increasing order, each window start `n <= n_max` at which the sums change.
fn windows(dur: u32, n_max: u32, s: &mut Scratch) -> usize {
    let occ = &s.occupied[..];
    let most = 2 * occ.len() + 1;
    if s.start.len() < most {
        s.start.resize(most, 0);
    }
    if s.y_in.len() < most {
        s.y_in.resize(most, 0.0);
        s.ivar_in.resize(most, 0.0);
    }
    // lo / hi: number of occupied bins <= n and <= n + dur.
    let (mut lo, mut hi, mut n, mut count) = (0, occ.partition_point(|&b| b <= dur), 0u32, 0);
    // `n` becomes u32::MAX, beyond any n_max, once every bin has entered and left the window.
    while n <= n_max {
        let (a, b) = (s.cum[lo], s.cum[hi]);
        s.start[count] = n;
        s.y_in[count] = b[0] - a[0];
        s.ivar_in[count] = b[1] - a[1];
        count += 1;
        let next_lo = if lo < occ.len() { occ[lo] } else { u32::MAX };
        let next_hi = if hi < occ.len() { occ[hi] - dur } else { u32::MAX };
        n = next_lo.min(next_hi);
        lo += (next_lo == n) as usize;
        hi += (next_hi == n) as usize;
    }
    count
}

fn search<'a>(t: &[f64], y: &[f64], dy: &[f64], periods: &[f64], cfg: Config<'a>) -> Result<Search<'a>, String> {
    if t.is_empty() || t.len() != y.len() || t.len() != dy.len() {
        return Err("t, y and dy must have the same non-zero length".into());
    }
    if t.iter().chain(y).any(|x| !x.is_finite()) || !dy.iter().all(|&e| e > 0.0 && e.is_finite()) {
        return Err("t and y must be finite, and dy finite and positive".into());
    }
    let min = |v: &[f64]| v.iter().copied().fold(f64::INFINITY, f64::min);
    let (pmin, dmin) = (min(periods), min(cfg.durations));
    let dmax = cfg.durations.iter().copied().fold(0.0, f64::max);
    if cfg.oversample == 0 || !(dmin >= f64::EPSILON) || !periods.iter().all(|p| p.is_finite()) || !(dmax <= pmin) {
        return Err("durations must be positive and no longer than the shortest period".into());
    }
    let pmax = periods.iter().copied().fold(0.0, f64::max);
    if pmax / dmin * cfg.oversample as f64 > 1e9 {
        return Err("too many phase bins: raise the shortest duration or lower the longest period".into());
    }
    let ivar: Vec<f64> = dy.iter().map(|e| 1.0 / (e * e)).collect();
    // Removing the median first, as astropy does, keeps the sums small and well conditioned.
    let mut sorted = y.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let mid = y.len() / 2;
    let median = if y.len() % 2 == 1 { sorted[mid] } else { 0.5 * (sorted[mid - 1] + sorted[mid]) };
    let obs: Vec<[f64; 2]> = y.iter().zip(&ivar).map(|(y, w)| [(y - median) * w, *w]).collect();
    let t0 = min(t);
    Ok(Search {
        cfg,
        t: t.iter().map(|t| t - t0).collect(),
        t0,
        sum: obs.iter().fold([0.0; 2], |a, o| [a[0] + o[0], a[1] + o[1]]),
        obs,
        bin: dmin / cfg.oversample as f64,
    })
}

/// Search every trial period on the calling thread.
pub fn power(t: &[f64], y: &[f64], dy: &[f64], periods: &[f64], cfg: Config) -> Result<Vec<BoxFit>, String> {
    let s = search(t, y, dy, periods, cfg)?;
    let mut scratch = Scratch::default();
    Ok(periods.iter().map(|&p| s.one(p, &mut scratch)).collect())
}

/// [`power`] over the rayon pool.
pub fn power_par(t: &[f64], y: &[f64], dy: &[f64], periods: &[f64], cfg: Config) -> Result<Vec<BoxFit>, String> {
    let s = search(t, y, dy, periods, cfg)?;
    Ok(periods.par_iter().with_min_len(64).map_init(Scratch::default, |sc, &p| s.one(p, sc)).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A transit five times the shortest duration, at every phase: only `wrap` recovers the same depth and power
    /// everywhere. Dense and sparse curves take different paths through the search.
    #[test]
    fn long_dips_across_phase_zero() {
        let (period, dur) = (3.0, 0.25);
        let durations = [0.05, dur];
        for n in [90, 6000] {
            let t: Vec<f64> = (0..n).map(|i| 60.0 * (i as f64 * 0.618_033_988_749_895).fract()).collect();
            let dy = vec![0.01; n];
            let run = |phase: f64, wrap: bool| {
                let y: Vec<f64> = t.iter().map(|t| if (t - phase + 0.5 * dur).rem_euclid(period) < dur { 0.9 } else { 1.0 }).collect();
                let cfg = Config { durations: &durations, oversample: 10, objective: Objective::Snr, keep_last_bin: true, wrap };
                (power(&t, &y, &dy, &[period], cfg).unwrap()[0], y.iter().filter(|y| **y < 0.95).count())
            };
            let mut lost = 1.0f64;
            for k in 0..60 {
                let phase = k as f64 * 0.05;
                let ((b, inside), (a, _)) = (run(phase, true), run(phase, false));
                let ideal = 0.1 / 0.01 * (inside as f64 * (n - inside) as f64 / n as f64).sqrt();
                // Bins are a tenth of the shortest duration, so an edge can cost a few points.
                assert!(b.power > 0.93 * ideal, "n {n} phase {phase}: {} of {ideal}", b.power);
                assert!(b.power >= a.power - 1e-9);
                let off = (b.transit_time - t.iter().copied().fold(f64::MAX, f64::min) - phase + 0.5 * period).rem_euclid(period) - 0.5 * period;
                assert!(off.abs() < 0.05 || n < 1000, "n {n} phase {phase}: centre off by {off}");
                lost = lost.min(a.power / ideal);
            }
            assert!(lost < 0.85, "without wrap the worst phase keeps {lost}");
        }
    }
}
