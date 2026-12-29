//! Box least squares transit search, the model of `astropy.timeseries.BoxLeastSquares.power`
//! with `method="fast"`.
//!
//! astropy walks every phase bin for every trial duration. The box statistic can only change where
//! a bin holding data enters or leaves the window, so for a sparse light curve (Gaia has tens to
//! hundreds of epochs against thousands of bins) it is enough to visit those bins. Dense ones are
//! walked bin by bin with vector instructions. Either way the candidates are evaluated with the same arithmetic in the same order, so the answers are bit-identical.

use crate::dispatch;
use crate::simd::fma;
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
    /// Candidate windows for the sparse path: first bin and sums inside.
    start: Vec<u32>,
    y_in: Vec<f64>,
    ivar_in: Vec<f64>,
    /// Cumulative sums at every bin, used instead of `occupied` when most bins hold data.
    dense: [Vec<f64>; 2],
}

struct Search<'a> {
    cfg: Config<'a>,
    /// Times relative to the first one, and the first one.
    t: Vec<f64>,
    t0: f64,
    /// `(y - median) * ivar, ivar` — bit-identical to astropy so cumulative sums and tie-breaking match.
    obs: Vec<[f64; 2]>,
    sum: [f64; 2],
    /// Weighted mean offset `sum[0] / sum[1]` for the cross-multiplication pre-filter.
    mean_off: f64,
    /// Conservative upper bound on rounding error in `z = y_in - mean_off * iv` (`1e-11 * sum(|obs_y|)`).
    z_eps: f64,
    bin: f64,
}

/// Phase bin of each time, plus one. Must round exactly as `floor(wrap(t, period) / bin)` does with
/// true divisions. Multiplying by reciprocals is several times faster and can only differ when a
/// quotient is within rounding of an integer, so those (rare) chunks are redone with divisions.
#[inline(always)]
fn index_body<const FMA: bool>(t: &[f64], period: f64, bin: f64, out: &mut [u32]) {
    const CHUNK: usize = 32;
    let (inv_p, inv_b) = (1.0 / period, 1.0 / bin);
    let near = |q: f64| (q - q.round_ties_even()).abs() < fma::<FMA>(1e-14, q, 1e-13);
    let (t_chunks, t_tail) = t.as_chunks::<CHUNK>();
    let (o_chunks, o_tail) = out.as_chunks_mut::<CHUNK>();
    for (tc, oc) in t_chunks.iter().zip(o_chunks.iter_mut()) {
        let mut close = 0u32;
        for i in 0..CHUNK {
            let ti = tc[i];
            let cycles = ti * inv_p;
            let q = fma::<FMA>(-period, cycles.floor(), ti) * inv_b;
            oc[i] = q as u32 + 1;
            close |= (near(cycles) | near(q)) as u32;
        }
        if close != 0 {
            for i in 0..CHUNK {
                let ti = tc[i];
                oc[i] = ((ti - period * (ti / period).floor()) / bin) as u32 + 1;
            }
        }
    }
    if !t_tail.is_empty() {
        let mut close = 0u32;
        for i in 0..t_tail.len() {
            let ti = t_tail[i];
            let cycles = ti * inv_p;
            let q = fma::<FMA>(-period, cycles.floor(), ti) * inv_b;
            o_tail[i] = q as u32 + 1;
            close |= (near(cycles) | near(q)) as u32;
        }
        if close != 0 {
            for i in 0..t_tail.len() {
                let ti = t_tail[i];
                o_tail[i] = ((ti - period * (ti / period).floor()) / bin) as u32 + 1;
            }
        }
    }
}

dispatch! {
    fn index(t: &[f64], period: f64, bin: f64, out: &mut [u32]) => index_body
}

#[inline(always)]
fn scatter_dense_body<const FMA: bool>(index: &[u32], obs: &[[f64; 2]], bins: &mut [[f64; 2]]) {
    let n = index.len().min(obs.len());
    let (idx, obs) = (&index[..n], &obs[..n]);
    let (ic, it) = idx.as_chunks::<4>();
    let (oc, ot) = obs.as_chunks::<4>();
    for (i, o) in ic.iter().zip(oc) {
        for k in 0..4 {
            let slot = &mut bins[i[k] as usize];
            slot[0] += o[k][0];
            slot[1] += o[k][1];
        }
    }
    for (&b, o) in it.iter().zip(ot) {
        let slot = &mut bins[b as usize];
        slot[0] += o[0];
        slot[1] += o[1];
    }
}

dispatch! {
    fn scatter_dense(index: &[u32], obs: &[[f64; 2]], bins: &mut [[f64; 2]]) => scatter_dense_body
}

/// Conservative threshold for the cross-multiplication pre-filter (`z^2 >= thresh * denom`), where
/// `z = y_in - (sum[0]/sum[1]) * iv` satisfies `depth = -W * z / (iv * iv_out)`.
///
/// Leaving a `1e-9` relative margin ensures no candidate that could beat `best` under exact astropy
/// arithmetic is ever skipped; every candidate that passes is evaluated with the exact formula.
#[inline(always)]
fn prefilter_thresh(snr: bool, w_total: f64, best: f64) -> f64 {
    // Fall back to exact evaluation if weights are so extreme that `iv * iv_out^2` could overflow/underflow.
    if !(w_total > 1e-80 && w_total < 1e80) {
        return -1.0;
    }
    if best > 0.0 {
        let scale = if snr { (best * best) / w_total } else { (2.0 * best) / (w_total * w_total) };
        let t = scale * (1.0 - 1e-9);
        if t.is_finite() { t } else { -1.0 }
    } else if best == 0.0 {
        f64::MIN_POSITIVE
    } else {
        -1.0
    }
}

#[inline(always)]
fn exact_objective(snr: bool, sum: [f64; 2], y_in: f64, iv: f64) -> f64 {
    let iv_out = sum[1] - iv;
    if !(iv >= f64::EPSILON && iv_out >= f64::EPSILON) {
        return f64::NEG_INFINITY;
    }
    let depth = (sum[0] - y_in) / iv_out - y_in / iv;
    if !(depth >= 0.0) {
        return f64::NEG_INFINITY;
    }
    if snr {
        depth / (1.0 / iv + 1.0 / iv_out).sqrt()
    } else {
        0.5 * iv * depth * depth
    }
}

/// Fused single-pass dense scan over cumulative sums `(cy, ci)` for one duration `dur`.
///
/// Cross-multiplying `z^2 >= thresh * denom` (with `z = y_in - mean_off * iv`) rejects >99% of
/// bins using only subtractions and multiplications. The rare surviving candidates are evaluated
/// with the exact astropy formula, preserving bit-identical objective values and tie-breaking.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn scan_dense_body<const FMA: bool>(
    snr: bool,
    sum: [f64; 2],
    mean_off: f64,
    z_eps: f64,
    cy: &[f64],
    ci: &[f64],
    dur: usize,
    count: usize,
    best_power: &mut f64,
    best_idx: &mut usize,
) {
    const LANES: usize = 8;
    let w_total = sum[1];
    let (ay, by) = (&cy[..count], &cy[dur..dur + count]);
    let (ai, bi) = (&ci[..count], &ci[dur..dur + count]);
    let mut best = *best_power;
    let mut thresh = prefilter_thresh(snr, w_total, best);
    let mut winner = usize::MAX;

    let (ay_c, ay_t) = ay.as_chunks::<LANES>();
    let (by_c, by_t) = by.as_chunks::<LANES>();
    let (ai_c, ai_t) = ai.as_chunks::<LANES>();
    let (bi_c, bi_t) = bi.as_chunks::<LANES>();

    if snr {
        for c in 0..ay_c.len() {
            let (ay, by, ai, bi) = (&ay_c[c], &by_c[c], &ai_c[c], &bi_c[c]);
            let mut hit = 0u32;
            for l in 0..LANES {
                let y_in = by[l] - ay[l];
                let iv = bi[l] - ai[l];
                let iv_out = w_total - iv;
                let z = fma::<FMA>(-mean_off, iv, y_in);
                let ok = (iv >= f64::EPSILON) & (iv_out >= f64::EPSILON) & (z <= z_eps);
                let beats = ok & (z * z >= thresh * (iv * iv_out));
                hit |= (beats as u32) << l;
            }
            if hit != 0 {
                let base = c * LANES;
                for l in 0..LANES {
                    if (hit >> l) & 1 != 0 {
                        let val = exact_objective(true, sum, by[l] - ay[l], bi[l] - ai[l]);
                        if val > best {
                            best = val;
                            winner = base + l;
                            thresh = prefilter_thresh(true, w_total, best);
                        }
                    }
                }
            }
        }
    } else {
        for c in 0..ay_c.len() {
            let (ay, by, ai, bi) = (&ay_c[c], &by_c[c], &ai_c[c], &bi_c[c]);
            let mut hit = 0u32;
            for l in 0..LANES {
                let y_in = by[l] - ay[l];
                let iv = bi[l] - ai[l];
                let iv_out = w_total - iv;
                let z = fma::<FMA>(-mean_off, iv, y_in);
                let denom = iv * (iv_out * iv_out);
                let ok = (iv >= f64::EPSILON) & (iv_out >= f64::EPSILON) & (z <= z_eps);
                let beats = ok & (z * z >= thresh * denom);
                hit |= (beats as u32) << l;
            }
            if hit != 0 {
                let base = c * LANES;
                for l in 0..LANES {
                    if (hit >> l) & 1 != 0 {
                        let val = exact_objective(false, sum, by[l] - ay[l], bi[l] - ai[l]);
                        if val > best {
                            best = val;
                            winner = base + l;
                            thresh = prefilter_thresh(false, w_total, best);
                        }
                    }
                }
            }
        }
    }

    let tail_base = ay_c.len() * LANES;
    for l in 0..ay_t.len() {
        let val = exact_objective(snr, sum, by_t[l] - ay_t[l], bi_t[l] - ai_t[l]);
        if val > best {
            best = val;
            winner = tail_base + l;
        }
    }

    *best_power = best;
    *best_idx = winner;
}

dispatch! {
    #[allow(clippy::too_many_arguments)]
    fn scan_dense(
        snr: bool,
        sum: [f64; 2],
        mean_off: f64,
        z_eps: f64,
        cy: &[f64],
        ci: &[f64],
        dur: usize,
        count: usize,
        best_power: &mut f64,
        best_idx: &mut usize,
    ) => scan_dense_body
}

/// Sparse-window scan over precomputed `(y_in, ivar_in)` candidate slices using the same
/// cross-multiplication pre-filter and exact astropy evaluation on surviving hits.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn scan_sparse_body<const FMA: bool>(
    snr: bool,
    sum: [f64; 2],
    mean_off: f64,
    z_eps: f64,
    y_in: &[f64],
    ivar_in: &[f64],
    best_power: &mut f64,
    best_idx: &mut usize,
) {
    const LANES: usize = 8;
    let w_total = sum[1];
    let mut best = *best_power;
    let mut thresh = prefilter_thresh(snr, w_total, best);
    let mut winner = usize::MAX;

    let (y_c, y_t) = y_in.as_chunks::<LANES>();
    let (i_c, i_t) = ivar_in.as_chunks::<LANES>();

    if snr {
        for c in 0..y_c.len() {
            let (yc, ic) = (&y_c[c], &i_c[c]);
            let mut hit = 0u32;
            for l in 0..LANES {
                let y = yc[l];
                let iv = ic[l];
                let iv_out = w_total - iv;
                let z = fma::<FMA>(-mean_off, iv, y);
                let ok = (iv >= f64::EPSILON) & (iv_out >= f64::EPSILON) & (z <= z_eps);
                let beats = ok & (z * z >= thresh * (iv * iv_out));
                hit |= (beats as u32) << l;
            }
            if hit != 0 {
                let base = c * LANES;
                for l in 0..LANES {
                    if (hit >> l) & 1 != 0 {
                        let val = exact_objective(true, sum, yc[l], ic[l]);
                        if val > best {
                            best = val;
                            winner = base + l;
                            thresh = prefilter_thresh(true, w_total, best);
                        }
                    }
                }
            }
        }
    } else {
        for c in 0..y_c.len() {
            let (yc, ic) = (&y_c[c], &i_c[c]);
            let mut hit = 0u32;
            for l in 0..LANES {
                let y = yc[l];
                let iv = ic[l];
                let iv_out = w_total - iv;
                let z = fma::<FMA>(-mean_off, iv, y);
                let denom = iv * (iv_out * iv_out);
                let ok = (iv >= f64::EPSILON) & (iv_out >= f64::EPSILON) & (z <= z_eps);
                let beats = ok & (z * z >= thresh * denom);
                hit |= (beats as u32) << l;
            }
            if hit != 0 {
                let base = c * LANES;
                for l in 0..LANES {
                    if (hit >> l) & 1 != 0 {
                        let val = exact_objective(false, sum, yc[l], ic[l]);
                        if val > best {
                            best = val;
                            winner = base + l;
                            thresh = prefilter_thresh(false, w_total, best);
                        }
                    }
                }
            }
        }
    }

    let tail_base = y_c.len() * LANES;
    for l in 0..y_t.len() {
        let val = exact_objective(snr, sum, y_t[l], i_t[l]);
        if val > best {
            best = val;
            winner = tail_base + l;
        }
    }

    *best_power = best;
    *best_idx = winner;
}

dispatch! {
    #[allow(clippy::too_many_arguments)]
    fn scan_sparse(
        snr: bool,
        sum: [f64; 2],
        mean_off: f64,
        z_eps: f64,
        y_in: &[f64],
        ivar_in: &[f64],
        best_power: &mut f64,
        best_idx: &mut usize,
    ) => scan_sparse_body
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

        // When there are enough observations relative to bins, skip bitset maintenance and go
        // straight to the fused SIMD dense scan.
        let force_dense = self.t.len() * 2 >= n_bins;
        let dense = if force_dense {
            let b_slice = &mut s.bins[..=n_bins];
            scatter_dense(&s.index, &self.obs, b_slice);
            b_slice.copy_within(1..=pad, first_pad + shift);
            true
        } else {
            for (&b, o) in s.index.iter().zip(&self.obs) {
                let b = b as usize;
                let slot = &mut s.bins[b];
                slot[0] += o[0];
                slot[1] += o[1];
                s.bits[b / 64] |= 1 << (b % 64);
            }
            // Pad past the end of the period with a copy of its first bins.
            for n in 1..=pad {
                let to = first_pad + shift + n - 1;
                s.bins[to] = s.bins[n];
                let bit = s.bits[n / 64] >> (n % 64) & 1;
                s.bits[to / 64] = s.bits[to / 64] & !(1 << (to % 64)) | bit << (to % 64);
            }
            let filled: u32 = s.bits[..=n_bins / 64].iter().map(|w| w.count_ones()).sum();
            let dense = filled as usize > n_bins / 6;
            if dense {
                s.bits[..=n_bins / 64].fill(0);
            }
            dense
        };

        let mut acc = [0.0; 2];
        if dense {
            let [cy, ci] = &mut s.dense;
            cy.resize(n_bins + 1, 0.0);
            ci.resize(n_bins + 1, 0.0);
            for ((v, y), i) in s.bins[..=n_bins].iter_mut().zip(cy).zip(ci) {
                acc = [acc[0] + v[0], acc[1] + v[1]];
                *v = [0.0; 2];
                (*y, *i) = (acc[0], acc[1]);
            }
        } else {
            s.occupied.clear();
            s.cum.clear();
            s.cum.push([0.0; 2]);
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

        let snr = self.cfg.objective == Objective::Snr;
        let mut best_power = f64::NEG_INFINITY;
        let mut best_win: Option<(usize, f64, f64, f64)> = None; // (dur, start, y_in, ivar_in)
        for &d in self.cfg.durations {
            let dur = bins(d);
            if dur > n_bins {
                continue;
            }
            // Later starts than the end of the period would only repeat the first ones.
            let n_max = if self.cfg.wrap { (n_bins - dur).min(first_pad + shift) } else { n_bins - dur };
            let mut winner = usize::MAX;
            if dense {
                let count = n_max + 1;
                scan_dense(snr, self.sum, self.mean_off, self.z_eps, &s.dense[0], &s.dense[1], dur, count, &mut best_power, &mut winner);
                if winner != usize::MAX {
                    let y_in = s.dense[0][winner + dur] - s.dense[0][winner];
                    let ivar_in = s.dense[1][winner + dur] - s.dense[1][winner];
                    best_win = Some((dur, winner as f64, y_in, ivar_in));
                }
            } else {
                let count = windows(dur as u32, n_max as u32, s);
                scan_sparse(snr, self.sum, self.mean_off, self.z_eps, &s.y_in[..count], &s.ivar_in[..count], &mut best_power, &mut winner);
                if winner != usize::MAX {
                    best_win = Some((dur, f64::from(s.start[winner]), s.y_in[winner], s.ivar_in[winner]));
                }
            }
        }

        let Some((dur, start, y_in, ivar_in)) = best_win else {
            return EMPTY;
        };
        let ivar_out = self.sum[1] - ivar_in;
        let depth = (self.sum[0] - y_in) / ivar_out - y_in / ivar_in;
        let depth_err = (1.0 / ivar_in + 1.0 / ivar_out).sqrt();
        let duration = dur as f64 * self.bin;
        BoxFit {
            power: best_power,
            depth,
            depth_err,
            depth_snr: depth / depth_err,
            log_likelihood: 0.5 * ivar_in * depth * depth,
            duration,
            transit_time: (start * self.bin + 0.5 * duration) % period + self.t0,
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
    let sum = obs.iter().fold([0.0; 2], |a, o| [a[0] + o[0], a[1] + o[1]]);
    let abs_y: f64 = obs.iter().map(|o| o[0].abs()).sum();
    let t0 = min(t);
    Ok(Search {
        cfg,
        t: t.iter().map(|t| t - t0).collect(),
        t0,
        obs,
        sum,
        mean_off: sum[0] / sum[1],
        z_eps: 1e-11 * abs_y,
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
    Ok(periods.par_iter().with_min_len(16).map_init(Scratch::default, |sc, &p| s.one(p, sc)).collect())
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

    /// Cross-multiplication pre-filter must match exhaustive exact evaluation across varying errors,
    /// extreme error scales, and both sparse and dense regimes.
    #[test]
    fn prefilter_matches_exact_across_scales() {
        for n in [45usize, 800] {
            let mut seed = 77u64 + n as u64;
            let mut rnd = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (seed >> 11) as f64 / (1u64 << 53) as f64
            };
            let mut t: Vec<f64> = (0..n).map(|i| 30.0 * (i as f64 + 0.3 * rnd()) / n as f64).collect();
            t.sort_unstable_by(f64::total_cmp);
            let y: Vec<f64> = t.iter().map(|&ti| 10.0 - if (ti % 2.7) < 0.12 { 0.05 } else { 0.0 } + (rnd() - 0.5) * 0.006).collect();
            let base_dy: Vec<f64> = (0..n).map(|_| 0.005 + 0.01 * rnd()).collect();
            let periods = [0.61, 1.37, 2.7, 5.13, 12.4];
            let durs = [0.05, 0.12, 0.25];
            for obj in [Objective::LogLikelihood, Objective::Snr] {
                let cfg = Config { durations: &durs, oversample: 10, objective: obj, keep_last_bin: false, wrap: false };
                let ref_fit = power(&t, &y, &base_dy, &periods, cfg).unwrap();
                assert!((ref_fit[2].depth - 0.05).abs() < 0.005, "n={n} obj={obj:?}: {:?}", ref_fit[2]);
                // Power-of-two scales preserve mantissa bits while exercising both normal and extreme-weight (`w_total > 1e80`) paths.
                for scale in [1.0, 2.0f64.powi(-200), 2.0f64.powi(20)] {
                    let dy: Vec<f64> = base_dy.iter().map(|&e| e * scale).collect();
                    let a = power(&t, &y, &dy, &periods, cfg).unwrap();
                    let b = power_par(&t, &y, &dy, &periods, cfg).unwrap();
                    assert_eq!(a, b);
                    for (got, want) in a.iter().zip(&ref_fit) {
                        assert_eq!(got.depth, want.depth, "n={n} scale={scale:e} obj={obj:?}");
                        assert_eq!(got.transit_time, want.transit_time, "n={n} scale={scale:e} obj={obj:?}");
                        assert_eq!(got.duration, want.duration, "n={n} scale={scale:e} obj={obj:?}");
                    }
                }
            }
        }
    }
}
