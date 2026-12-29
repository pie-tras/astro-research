//! Fast Folding Algorithm (Staelin 1969; Morello et al. 2020) for transit searches on regularly
//! sampled (possibly gapped) light curves such as Roman GBTDS (12.1 min) and TESS/Kepler.
//!
//! Binned BLS folds all `N` observations independently at every trial period (`O(N · N_P)`).
//! For evenly sampled cadences, the FFA reuses partial folded sums across adjacent trial periods
//! in a power-of-two butterfly (`O(N log(N / p))` per integer base period `p`), scanning tens of
//! thousands of coherent periods over a 72-day Roman season in milliseconds with contiguous SIMD
//! additions. Missing cadences simply contribute zero weight.

use crate::bls::{self, BoxFit, Objective};
use crate::dispatch;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug)]
pub struct Config<'a> {
    /// Shortest and longest trial period to search (same time units as `t`).
    pub period_min: f64,
    pub period_max: f64,
    /// Trial box transit durations (same time units as `t`).
    pub durations: &'a [f64],
    /// Cadence bin width (same time units as `t`). `None` estimates it from the median positive time step.
    pub dt: Option<f64>,
    /// Number of top periodogram peaks to refine in exact `f64` with [`bls::power`] (`0` skips refinement).
    pub refine_top: usize,
}

#[derive(Clone, Debug)]
pub struct ResultFfa {
    /// Trial periods evaluated, in ascending order.
    pub periods: Vec<f64>,
    /// Best boxcar dip SNR across `durations` at each trial period.
    pub snr: Vec<f64>,
    /// Period of the highest peak (refined in `f64` when `refine_top > 0`).
    pub best_period: f64,
    /// Transit fit at `best_period`.
    pub best: BoxFit,
    /// Cadence bin width used for folding.
    pub dt: f64,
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
    src_y: Vec<f32>,
    dst_y: Vec<f32>,
    src_w: Vec<f32>,
    dst_w: Vec<f32>,
    cy: Vec<f32>,
    cw: Vec<f32>,
}

/// `out[x] = a[x] + b[(x + shift) % len]` split into two contiguous SIMD additions.
#[inline(always)]
fn add_rot_body<const FMA: bool>(a: &[f32], b: &[f32], shift: usize, out: &mut [f32]) {
    let n = out.len();
    let (a, b) = (&a[..n], &b[..n]);
    let split = n - shift;
    for i in 0..split {
        out[i] = a[i] + b[i + shift];
    }
    for i in 0..shift {
        out[split + i] = a[split + i] + b[i];
    }
}

dispatch! {
    fn add_rot(a: &[f32], b: &[f32], shift: usize, out: &mut [f32]) => add_rot_body
}

/// Fused single-pass `f32` boxcar dip scan over circular cumulative sums `(cy, cw)`.
///
/// With weighted-mean-centered observations (`sum(y_w) = 0`) and unit total weight (`sum(w) = 1`),
/// `SNR^2 = w_total * y_in^2 / (w_in * (1 - w_in))` for `y_in < 0`. Cross-multiplying rejects >99%
/// of phase bins with multiplications alone.
#[inline(always)]
fn scan_profile_body<const FMA: bool>(
    cy: &[f32],
    cw: &[f32],
    dur: usize,
    count: usize,
    min_w: f32,
    best_score: &mut f32,
    best_start: &mut usize,
) {
    const LANES: usize = 16;
    let (ay, by) = (&cy[..count], &cy[dur..dur + count]);
    let (aw, bw) = (&cw[..count], &cw[dur..dur + count]);
    let mut best = *best_score;
    let mut thresh = if best > 0.0 { best * (1.0 - 1e-5) } else { 0.0 };
    let mut winner = usize::MAX;

    let (ay_c, ay_t) = ay.as_chunks::<LANES>();
    let (by_c, by_t) = by.as_chunks::<LANES>();
    let (aw_c, aw_t) = aw.as_chunks::<LANES>();
    let (bw_c, bw_t) = bw.as_chunks::<LANES>();

    for c in 0..ay_c.len() {
        let (ay, by, aw, bw) = (&ay_c[c], &by_c[c], &aw_c[c], &bw_c[c]);
        let mut hit = 0u32;
        for l in 0..LANES {
            let y_in = by[l] - ay[l];
            let w = bw[l] - aw[l];
            let w_out = 1.0 - w;
            let ok = (w >= min_w) & (w_out >= min_w) & (y_in < 0.0);
            let beats = ok & (y_in * y_in >= thresh * (w * w_out));
            hit |= (beats as u32) << l;
        }
        if hit != 0 {
            let base = c * LANES;
            for l in 0..LANES {
                if (hit >> l) & 1 != 0 {
                    let y_in = by[l] - ay[l];
                    let w = bw[l] - aw[l];
                    let w_out = 1.0 - w;
                    let score = (y_in * y_in) / (w * w_out);
                    if score > best {
                        best = score;
                        winner = base + l;
                        thresh = best * (1.0 - 1e-5);
                    }
                }
            }
        }
    }

    let tail_base = ay_c.len() * LANES;
    for l in 0..ay_t.len() {
        let y_in = by_t[l] - ay_t[l];
        let w = bw_t[l] - aw_t[l];
        let w_out = 1.0 - w;
        if w >= min_w && w_out >= min_w && y_in < 0.0 {
            let score = (y_in * y_in) / (w * w_out);
            if score > best {
                best = score;
                winner = tail_base + l;
            }
        }
    }

    *best_score = best;
    *best_start = winner;
}

dispatch! {
    fn scan_profile(
        cy: &[f32],
        cw: &[f32],
        dur: usize,
        count: usize,
        min_w: f32,
        best_score: &mut f32,
        best_start: &mut usize,
    ) => scan_profile_body
}

struct PreparedGrid {
    t0: f64,
    dt: f64,
    w_total: f64,
    min_w: f32,
    grid_y: Vec<f32>,
    grid_w: Vec<f32>,
    p_min: usize,
    p_max: usize,
    dur_bins: Vec<usize>,
    period_min: f64,
    period_max: f64,
}

fn prepare(t: &[f64], y: &[f64], dy: &[f64], cfg: Config<'_>) -> Result<PreparedGrid, String> {
    if t.len() < 4 || t.len() != y.len() || t.len() != dy.len() {
        return Err("t, y and dy must have the same length (>= 4)".into());
    }
    if t.iter().chain(y).any(|x| !x.is_finite()) || !dy.iter().all(|&e| e > 0.0 && e.is_finite()) {
        return Err("t and y must be finite, and dy finite and positive".into());
    }
    if !(cfg.period_min.is_finite() && cfg.period_max.is_finite() && cfg.period_min > 0.0 && cfg.period_min <= cfg.period_max) {
        return Err("period_min and period_max must be positive and increasing".into());
    }
    if cfg.durations.is_empty() || !cfg.durations.iter().all(|&d| d.is_finite() && d > 0.0 && d < cfg.period_min) {
        return Err("durations must be non-empty, positive, and shorter than period_min".into());
    }

    let (t0, t1) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
    let span = t1 - t0;
    if !(span > 0.0) {
        return Err("time baseline must be positive".into());
    }
    let dt = match cfg.dt {
        Some(dt) => {
            if !(dt.is_finite() && dt > 0.0) {
                return Err("dt must be positive and finite".into());
            }
            dt
        }
        None => {
            let mut ts = t.to_vec();
            ts.sort_unstable_by(f64::total_cmp);
            let mut diffs: Vec<f64> = ts.windows(2).map(|w| w[1] - w[0]).filter(|&d| d > 0.0).collect();
            if diffs.is_empty() {
                return Err("cannot estimate cadence from identical timestamps".into());
            }
            let mid = diffs.len() / 2;
            *diffs.select_nth_unstable_by(mid, f64::total_cmp).1
        }
    };

    let n_grid = ((span / dt).round() as usize) + 1;
    if n_grid > 5_000_000 {
        return Err("grid exceeds 5M samples; pass a larger dt or use bls::power for sparse light curves".into());
    }
    let p_min = (cfg.period_min / dt).floor().max(2.0) as usize;
    let p_max = (cfg.period_max / dt).ceil() as usize;
    if p_max >= n_grid {
        return Err("period_max must be shorter than the light-curve baseline".into());
    }

    let ivar: Vec<f64> = dy.iter().map(|e| 1.0 / (e * e)).collect();
    let w_total: f64 = ivar.iter().sum();
    let inv_w = 1.0 / w_total;
    let mut sorted = y.to_vec();
    sorted.sort_unstable_by(f64::total_cmp);
    let mid = y.len() / 2;
    let median = if y.len() % 2 == 1 { sorted[mid] } else { 0.5 * (sorted[mid - 1] + sorted[mid]) };
    let mean = median + y.iter().zip(&ivar).map(|(&y, &w)| (y - median) * w).sum::<f64>() * inv_w;

    // Accumulate in f64 before downcasting to f32 so repeated observations in one bin stay exact.
    let mut gy = vec![0.0f64; n_grid];
    let mut gw = vec![0.0f64; n_grid];
    for ((&ti, &yi), &w) in t.iter().zip(y).zip(&ivar) {
        let idx = ((ti - t0) / dt).round() as usize;
        if idx < n_grid {
            let wn = w * inv_w;
            gy[idx] += (yi - mean) * wn;
            gw[idx] += wn;
        }
    }
    let grid_y: Vec<f32> = gy.into_iter().map(|v| v as f32).collect();
    let grid_w: Vec<f32> = gw.into_iter().map(|v| v as f32).collect();

    let mut dur_bins: Vec<usize> = cfg.durations.iter().map(|&d| (d / dt).round().max(1.0) as usize).collect();
    dur_bins.sort_unstable();
    dur_bins.dedup();
    if dur_bins.iter().all(|&d| d >= p_min) {
        return Err("all durations exceed period_min in cadence bins".into());
    }

    Ok(PreparedGrid {
        t0,
        dt,
        w_total,
        min_w: (f64::EPSILON * inv_w).max(1e-7) as f32,
        grid_y,
        grid_w,
        p_min,
        p_max,
        dur_bins,
        period_min: cfg.period_min,
        period_max: cfg.period_max,
    })
}

/// Output of folding one integer base period `p0`: `(periods, snrs, best_tuple)`.
/// `best_tuple` is `(score_f32, period, dur_bins, start_bin, y_in, w_in)`.
type BaseOut = (Vec<f64>, Vec<f64>, Option<(f32, f64, usize, usize, f32, f32)>);

fn fold_base(g: &PreparedGrid, p0: usize, s: &mut Scratch) -> BaseOut {
    let n = g.grid_y.len();
    let rows = n.div_ceil(p0);
    let m = rows.next_power_of_two().max(2);
    let total = m * p0;

    s.src_y.resize(total, 0.0);
    s.dst_y.resize(total, 0.0);
    s.src_w.resize(total, 0.0);
    s.dst_w.resize(total, 0.0);

    s.src_y[..n].copy_from_slice(&g.grid_y);
    s.src_y[n..total].fill(0.0);
    s.src_w[..n].copy_from_slice(&g.grid_w);
    s.src_w[n..total].fill(0.0);

    // Staelin butterfly: after stage `k`, row `j` in `0..m` holds the folded profile for linear
    // shift `j` across `m - 1` row steps (`period = (p0 + j / (m - 1)) * dt`).
    let stages = m.trailing_zeros() as usize;
    for stage in 0..stages {
        let group = 1 << stage;
        let pair = group << 1;
        for base in (0..m).step_by(pair) {
            if base >= rows {
                // Entire pair is zero-padded beyond the light curve.
                let r = base * p0..(base + pair) * p0;
                s.dst_y[r.clone()].fill(0.0);
                s.dst_w[r].fill(0.0);
                continue;
            }
            let b_empty = base + group >= rows;
            for j in 0..pair {
                let i = j >> 1;
                let shift = ((j + 1) >> 1) % p0;
                let dst_r = (base + j) * p0..(base + j + 1) * p0;
                let a_r = (base + i) * p0..(base + i + 1) * p0;
                if b_empty {
                    s.dst_y[dst_r.clone()].copy_from_slice(&s.src_y[a_r.clone()]);
                    s.dst_w[dst_r].copy_from_slice(&s.src_w[a_r]);
                } else {
                    let b_r = (base + group + i) * p0..(base + group + i + 1) * p0;
                    add_rot(&s.src_y[a_r.clone()], &s.src_y[b_r.clone()], shift, &mut s.dst_y[dst_r.clone()]);
                    add_rot(&s.src_w[a_r], &s.src_w[b_r], shift, &mut s.dst_w[dst_r]);
                }
            }
        }
        std::mem::swap(&mut s.src_y, &mut s.dst_y);
        std::mem::swap(&mut s.src_w, &mut s.dst_w);
    }

    let max_dur = g.dur_bins.iter().copied().filter(|&d| d < p0).max().unwrap_or(0);
    if max_dur == 0 {
        return (Vec::new(), Vec::new(), None);
    }
    let pad_len = p0 + max_dur;
    s.cy.resize(pad_len + 1, 0.0);
    s.cw.resize(pad_len + 1, 0.0);

    let inv_m1 = 1.0 / (m - 1) as f64;
    let n_shifts = if p0 == g.p_max { m } else { m - 1 };
    let mut periods = Vec::with_capacity(n_shifts);
    let mut snrs = Vec::with_capacity(n_shifts);
    let mut best_all: Option<(f32, f64, usize, usize, f32, f32)> = None;

    for shift in 0..n_shifts {
        let period = (p0 as f64 + shift as f64 * inv_m1) * g.dt;
        if period < g.period_min || period > g.period_max {
            continue;
        }
        let py = &s.src_y[shift * p0..(shift + 1) * p0];
        let pw = &s.src_w[shift * p0..(shift + 1) * p0];
        let (mut ay, mut aw) = (0.0f32, 0.0f32);
        s.cy[0] = 0.0;
        s.cw[0] = 0.0;
        for i in 0..p0 {
            ay += py[i];
            aw += pw[i];
            s.cy[i + 1] = ay;
            s.cw[i + 1] = aw;
        }
        for i in 0..max_dur {
            ay += py[i];
            aw += pw[i];
            s.cy[p0 + 1 + i] = ay;
            s.cw[p0 + 1 + i] = aw;
        }

        let mut best_score = 0.0f32;
        let mut best_dur = 0usize;
        let mut best_start = usize::MAX;
        for &d in &g.dur_bins {
            if d >= p0 {
                break;
            }
            let mut winner = usize::MAX;
            scan_profile(&s.cy, &s.cw, d, p0, g.min_w, &mut best_score, &mut winner);
            if winner != usize::MAX {
                best_dur = d;
                best_start = winner;
            }
        }
        let snr = if best_start != usize::MAX { (g.w_total * best_score as f64).sqrt() } else { f64::NEG_INFINITY };
        periods.push(period);
        snrs.push(snr);
        if best_start != usize::MAX && best_all.is_none_or(|b| best_score > b.0) {
            let y_in = s.cy[best_start + best_dur] - s.cy[best_start];
            let w_in = s.cw[best_start + best_dur] - s.cw[best_start];
            best_all = Some((best_score, period, best_dur, best_start, y_in, w_in));
        }
    }

    (periods, snrs, best_all)
}

fn finish(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    cfg: Config<'_>,
    g: &PreparedGrid,
    parts: Vec<BaseOut>,
    parallel: bool,
) -> Result<ResultFfa, String> {
    let total: usize = parts.iter().map(|p| p.0.len()).sum();
    let mut periods = Vec::with_capacity(total);
    let mut snr = Vec::with_capacity(total);
    let mut best_raw: Option<(f32, f64, usize, usize, f32, f32)> = None;
    for (ps, ss, b) in parts {
        periods.extend(ps);
        snr.extend(ss);
        if let Some(cand) = b
            && best_raw.is_none_or(|cur| cand.0 > cur.0)
        {
            best_raw = Some(cand);
        }
    }

    let Some((_, raw_period, raw_dur_bins, raw_start, raw_y, raw_w)) = best_raw else {
        return Ok(ResultFfa { periods, snr, best_period: f64::NAN, best: EMPTY, dt: g.dt });
    };

    if cfg.refine_top == 0 {
        let rw = raw_w as f64;
        let ivar_in = rw * g.w_total;
        let ivar_out = g.w_total - ivar_in;
        let depth = -(raw_y as f64) / (rw * (1.0 - rw));
        let depth_err = (1.0 / ivar_in + 1.0 / ivar_out).sqrt();
        let depth_snr = depth / depth_err;
        let duration = raw_dur_bins as f64 * g.dt;
        let fit = BoxFit {
            power: depth_snr,
            depth,
            depth_err,
            depth_snr,
            log_likelihood: 0.5 * ivar_in * depth * depth,
            duration,
            transit_time: (raw_start as f64 * g.dt + 0.5 * duration) % raw_period + g.t0,
        };
        return Ok(ResultFfa { periods, snr, best_period: raw_period, best: fit, dt: g.dt });
    }

    // Refine the top `refine_top` distinct peaks in exact `f64` on the unbinned data via `bls`.
    let span = (g.grid_y.len() as f64 * g.dt).max(raw_period);
    let mut order: Vec<usize> = (0..snr.len()).filter(|&i| snr[i].is_finite()).collect();
    order.sort_unstable_by(|&a, &b| snr[b].total_cmp(&snr[a]));
    let mut seeds: Vec<f64> = Vec::with_capacity(cfg.refine_top);
    for idx in order {
        let p = periods[idx];
        let sep = 0.5 * p * p / span;
        if seeds.iter().all(|&q| (q - p).abs() > sep) {
            seeds.push(p);
            if seeds.len() == cfg.refine_top {
                break;
            }
        }
    }
    let mut fine_periods = Vec::new();
    for p in seeds {
        let dp = (p * p / span) * 0.1;
        for k in -12..=12 {
            let cand = p + k as f64 * dp;
            if cand >= cfg.period_min && cand <= cfg.period_max {
                fine_periods.push(cand);
            }
        }
    }
    fine_periods.sort_unstable_by(f64::total_cmp);
    let bls_cfg = bls::Config {
        durations: cfg.durations,
        oversample: 10,
        objective: Objective::Snr,
        keep_last_bin: true,
        wrap: true,
    };
    let fits = if parallel {
        bls::power_par(t, y, dy, &fine_periods, bls_cfg)?
    } else {
        bls::power(t, y, dy, &fine_periods, bls_cfg)?
    };
    let (best_i, best) = fits
        .into_iter()
        .enumerate()
        .max_by(|a, b| a.1.power.total_cmp(&b.1.power))
        .unwrap_or((0, EMPTY));
    let best_period = if best.power.is_finite() { fine_periods[best_i] } else { raw_period };
    Ok(ResultFfa { periods, snr, best_period, best, dt: g.dt })
}

/// Fast Folding Algorithm search on the calling thread.
pub fn search(t: &[f64], y: &[f64], dy: &[f64], cfg: Config<'_>) -> Result<ResultFfa, String> {
    let g = prepare(t, y, dy, cfg)?;
    let mut scratch = Scratch::default();
    let parts: Vec<BaseOut> = (g.p_min..=g.p_max).map(|p0| fold_base(&g, p0, &mut scratch)).collect();
    finish(t, y, dy, cfg, &g, parts, false)
}

/// [`search`] over the rayon pool.
pub fn search_par(t: &[f64], y: &[f64], dy: &[f64], cfg: Config<'_>) -> Result<ResultFfa, String> {
    let g = prepare(t, y, dy, cfg)?;
    let parts: Vec<BaseOut> = (g.p_min..=g.p_max)
        .into_par_iter()
        .map_init(Scratch::default, |sc, p0| fold_base(&g, p0, sc))
        .collect();
    finish(t, y, dy, cfg, &g, parts, true)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Level 1 check: folded FFA profiles at exact integer periods match direct folding to f32 rounding.
    #[test]
    fn integer_period_profiles_match_direct_folding() {
        let n = 500;
        let dt = 0.01;
        let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
        let y: Vec<f64> = (0..n).map(|i| 1.0 + 0.01 * ((i as f64 * 0.37).sin())).collect();
        let dy = vec![0.002; n];
        let cfg = Config { period_min: 0.25, period_max: 0.60, durations: &[0.03], dt: Some(dt), refine_top: 0 };
        let g = prepare(&t, &y, &dy, cfg).unwrap();
        let mut sc = Scratch::default();
        for p0 in [25usize, 37, 50] {
            let _ = fold_base(&g, p0, &mut sc);
            // Row 0 of the output butterfly is exact shift=0 (exact integer period p0 * dt).
            for phase in 0..p0 {
                let want_y: f64 = (phase..n).step_by(p0).map(|i| g.grid_y[i] as f64).sum();
                let want_w: f64 = (phase..n).step_by(p0).map(|i| g.grid_w[i] as f64).sum();
                assert!((sc.src_y[phase] as f64 - want_y).abs() < 1e-6, "p0={p0} phase={phase}");
                assert!((sc.src_w[phase] as f64 - want_w).abs() < 1e-6, "p0={p0} phase={phase}");
            }
        }
    }

    /// Level 2 check: recover a shallow transit in a Roman-like 72-day, 12.1-min gapped light curve.
    #[test]
    fn recovers_roman_cadence_transit_with_gaps() {
        let dt = 12.1 / 1440.0;
        let n = 8500;
        let period = 3.2145;
        let duration = 0.11;
        let t0 = 1.37;
        let depth = 0.0035;
        let mut seed = 12345u64;
        let mut next_norm = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
            };
            (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
        };
        let (mut t, mut y, mut dy) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            // Drop ~10% of cadences (simulated gaps/cosmic rays).
            if (i % 97) < 5 || (i > 4000 && i < 4250) {
                continue;
            }
            let ti = 500.0 + i as f64 * dt;
            let phase = (ti - t0 + 0.5 * duration).rem_euclid(period);
            let dip = if phase < duration { depth } else { 0.0 };
            t.push(ti);
            y.push(1.0 - dip + 0.002 * next_norm());
            dy.push(0.002);
        }
        let durs = [0.05, 0.10, 0.15];
        let cfg = Config { period_min: 0.5, period_max: 20.0, durations: &durs, dt: None, refine_top: 5 };
        let res = search_par(&t, &y, &dy, cfg).unwrap();
        let res_1t = search(&t, &y, &dy, cfg).unwrap();
        assert_eq!(res.periods.len(), res_1t.periods.len());
        assert!((res.best_period - res_1t.best_period).abs() < 1e-12);
        assert!((res.best_period - period).abs() < 0.005, "got period {}", res.best_period);
        assert!((res.best.depth - depth).abs() < 0.0005, "got depth {}", res.best.depth);
        assert!(res.best.depth_snr > 20.0, "got snr {}", res.best.depth_snr);

        let raw = search_par(&t, &y, &dy, Config { refine_top: 0, ..cfg }).unwrap();
        assert!((raw.best_period - period).abs() < 0.01, "raw period {}", raw.best_period);
        assert!((raw.best.depth - depth).abs() < 0.001, "raw depth {}", raw.best.depth);
        assert!(raw.best.depth_snr > 18.0, "raw snr {}", raw.best.depth_snr);
    }
}
