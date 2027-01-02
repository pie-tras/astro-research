//! Single-band and two-band variability feature extraction (Stetson J/K/L,
//! von Neumann eta, higher moments, excess variance, and achromatic color slope).

use anyhow::{Result, bail};
use rayon::prelude::*;

/// Stetson (1996) normalization constant `sqrt(2 / pi)` for Gaussian `K`.
pub const STETSON_GAUSSIAN_K: f64 = 0.798;

/// Standard summary variability features extracted from a single-band light curve.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VariabilityFeatures {
    pub n: usize,
    pub weighted_mean: f64,
    pub median: f64,
    pub mad: f64,
    pub iqr: f64,
    pub std: f64,
    pub skewness: f64,
    /// Unbiased excess kurtosis (expected value `0.0` for Gaussian noise).
    pub kurtosis: f64,
    pub reduced_chi2: f64,
    /// Normalized excess variance `(var - mean(dy^2)) / weighted_mean^2`.
    pub excess_variance: f64,
    /// Half of the 5th-to-95th percentile range: `(p95 - p5) / 2`.
    pub amplitude: f64,
    /// Fraction of epochs with `|y_i - weighted_mean| > std`.
    pub beyond_1std: f64,
    /// Fraction of epochs with `|y_i - weighted_mean| > 2 * std`.
    pub beyond_2std: f64,
    /// von Neumann ratio `eta` on time-sorted epochs (`~2.0` for white noise, `<< 0.5` for smooth variables).
    pub von_neumann_eta: f64,
    pub stetson_j: f64,
    pub stetson_k: f64,
    pub stetson_l: f64,
}

impl VariabilityFeatures {
    fn empty(n: usize) -> Self {
        Self {
            n,
            weighted_mean: f64::NAN,
            median: f64::NAN,
            mad: f64::NAN,
            iqr: f64::NAN,
            std: f64::NAN,
            skewness: f64::NAN,
            kurtosis: f64::NAN,
            reduced_chi2: f64::NAN,
            excess_variance: f64::NAN,
            amplitude: f64::NAN,
            beyond_1std: f64::NAN,
            beyond_2std: f64::NAN,
            von_neumann_eta: f64::NAN,
            stetson_j: f64::NAN,
            stetson_k: f64::NAN,
            stetson_l: f64::NAN,
        }
    }
}

/// Weighted Deming/York fractional-residual slope between two synchronized bands.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ColorSlope {
    pub slope: f64,
    pub slope_err: f64,
    pub corr: f64,
    pub n_pairs: usize,
}

impl ColorSlope {
    fn empty(n_pairs: usize) -> Self {
        Self { slope: f64::NAN, slope_err: f64::NAN, corr: f64::NAN, n_pairs }
    }
}

#[derive(Default)]
struct FeatureScratch {
    pts: Vec<(f64, f64, f64)>,
    vals: Vec<f64>,
    abs_dev: Vec<f64>,
    delta: Vec<f64>,
}

/// Linear-interpolation percentile (Type-7) on a non-empty sorted slice.
fn percentile_sorted(sorted: &[f64], p: f64) -> f64 {
    debug_assert!(!sorted.is_empty());
    if sorted.len() == 1 {
        return sorted[0];
    }
    let pos = p.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(sorted.len() - 1);
    let frac = pos - lo as f64;
    sorted[lo] + frac * (sorted[hi] - sorted[lo])
}

fn median_unsorted(buf: &mut [f64]) -> f64 {
    let n = buf.len();
    debug_assert!(n > 0);
    let mid = n / 2;
    let (_, &mut upper, _) = buf.select_nth_unstable_by(mid, f64::total_cmp);
    if n % 2 == 1 {
        upper
    } else {
        let lower = buf[..mid].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lower + upper)
    }
}

fn extract_one(t: &[f64], y: &[f64], dy: &[f64], pair_dt_days: f64, s: &mut FeatureScratch) -> Result<VariabilityFeatures> {
    if t.len() != y.len() || t.len() != dy.len() {
        bail!("mismatched input lengths: t={}, y={}, dy={}", t.len(), y.len(), dy.len());
    }
    s.pts.clear();
    for ((&ti, &yi), &ei) in t.iter().zip(y).zip(dy) {
        if ti.is_finite() && yi.is_finite() && ei.is_finite() && ei > 0.0 {
            s.pts.push((ti, yi, ei));
        }
    }
    let n = s.pts.len();
    if n == 0 {
        return Ok(VariabilityFeatures::empty(0));
    }
    if !s.pts.windows(2).all(|w| w[0].0 <= w[1].0) {
        s.pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    }

    let nf = n as f64;
    let mut sw = 0.0;
    let mut swy = 0.0;
    let mut sum_y = 0.0;
    let mut sum_e2 = 0.0;
    s.vals.clear();
    s.vals.reserve(n);
    for &(_, yi, ei) in &s.pts {
        let wi = 1.0 / (ei * ei);
        sw += wi;
        swy += wi * yi;
        sum_y += yi;
        sum_e2 += ei * ei;
        s.vals.push(yi);
    }
    let weighted_mean = if sw.is_finite() && sw > 0.0 { swy / sw } else { f64::NAN };
    let mean_y = sum_y / nf;
    let mean_e2 = sum_e2 / nf;

    s.vals.sort_unstable_by(f64::total_cmp);
    let median = percentile_sorted(&s.vals, 0.5);
    s.abs_dev.clear();
    s.abs_dev.extend(s.vals.iter().map(|&v| (v - median).abs()));
    let mad = median_unsorted(&mut s.abs_dev);

    let mut out = VariabilityFeatures::empty(n);
    out.weighted_mean = weighted_mean;
    out.median = median;
    out.mad = mad;

    if n < 2 {
        return Ok(out);
    }

    let p5 = percentile_sorted(&s.vals, 0.05);
    let p25 = percentile_sorted(&s.vals, 0.25);
    let p75 = percentile_sorted(&s.vals, 0.75);
    let p95 = percentile_sorted(&s.vals, 0.95);
    out.iqr = p75 - p25;
    out.amplitude = 0.5 * (p95 - p5);

    let mut m2_sum = 0.0;
    let mut m3_sum = 0.0;
    let mut m4_sum = 0.0;
    let mut chi2 = 0.0;
    let mut diff2_sum = 0.0;
    let scale_delta = (nf / (nf - 1.0)).sqrt();
    let mut sum_abs_delta = 0.0;
    let mut sum_delta2 = 0.0;
    s.delta.clear();
    s.delta.reserve(n);

    for (i, &(_, yi, ei)) in s.pts.iter().enumerate() {
        let d_unw = yi - mean_y;
        let d2 = d_unw * d_unw;
        m2_sum += d2;
        m3_sum += d2 * d_unw;
        m4_sum += d2 * d2;

        let z = (yi - weighted_mean) / ei;
        chi2 += z * z;
        let del = scale_delta * z;
        s.delta.push(del);
        sum_abs_delta += del.abs();
        sum_delta2 += del * del;

        if i + 1 < n {
            let dy_step = s.pts[i + 1].1 - yi;
            diff2_sum += dy_step * dy_step;
        }
    }

    let var = m2_sum / (nf - 1.0);
    let m2 = m2_sum / nf;
    let std = var.sqrt();
    out.std = std;
    out.reduced_chi2 = chi2 / (nf - 1.0);
    if weighted_mean.is_finite() && weighted_mean != 0.0 {
        out.excess_variance = (var - mean_e2) / (weighted_mean * weighted_mean);
    }

    if std > 0.0 && std.is_finite() && weighted_mean.is_finite() {
        let mut b1 = 0usize;
        let mut b2 = 0usize;
        for &(_, yi, _) in &s.pts {
            let dev = (yi - weighted_mean).abs();
            if dev > std {
                b1 += 1;
                if dev > 2.0 * std {
                    b2 += 1;
                }
            }
        }
        out.beyond_1std = b1 as f64 / nf;
        out.beyond_2std = b2 as f64 / nf;
    }

    if m2_sum > 0.0 {
        out.von_neumann_eta = diff2_sum / m2_sum;
    }

    if n >= 3 && m2 > 0.0 {
        let m3 = m3_sum / nf;
        let g1 = m3 / (m2 * m2.sqrt());
        out.skewness = (nf * (nf - 1.0)).sqrt() / (nf - 2.0) * g1;
    }
    if n >= 4 && m2 > 0.0 {
        let m4 = m4_sum / nf;
        let raw_kurt = m4 / (m2 * m2);
        out.kurtosis = ((nf - 1.0) / ((nf - 2.0) * (nf - 3.0))) * ((nf + 1.0) * (raw_kurt - 3.0) + 6.0);
    }

    if sum_delta2 > 0.0 && sum_delta2.is_finite() {
        let mean_abs = sum_abs_delta / nf;
        let rms = (sum_delta2 / nf).sqrt();
        out.stetson_k = mean_abs / rms;
    }

    // Stetson J pairing on time-sorted epochs:
    // If pair_dt_days > 0, pair non-overlapping adjacent epochs with dt <= pair_dt_days.
    // If pair_dt_days <= 0, fall back to consecutive non-overlapping pairs (0,1), (2,3), ...
    let use_dt = pair_dt_days.is_finite() && pair_dt_days > 0.0;
    let mut sum_p = 0.0;
    let mut n_pairs = 0usize;
    let mut i = 0usize;
    while i + 1 < n {
        let dt = s.pts[i + 1].0 - s.pts[i].0;
        if !use_dt || dt <= pair_dt_days {
            let pk = s.delta[i] * s.delta[i + 1];
            sum_p += pk.signum() * pk.abs().sqrt();
            n_pairs += 1;
            i += 2;
        } else {
            i += 1;
        }
    }
    if n_pairs > 0 {
        out.stetson_j = sum_p / n_pairs as f64;
        if out.stetson_k.is_finite() {
            out.stetson_l = out.stetson_j * out.stetson_k / STETSON_GAUSSIAN_K;
        }
    }

    Ok(out)
}

/// Extract standard variability features from a single-band light curve.
///
/// Filters non-finite timestamps/values and non-finite/non-positive errors, and sorts by time
/// internally if unsorted. Metrics undefined at small `n` are returned as `NaN`.
///
/// For `stetson_j`, when `pair_dt_days > 0`, non-overlapping adjacent observations separated by
/// `dt <= pair_dt_days` are paired; when `pair_dt_days <= 0`, consecutive non-overlapping pairs
/// `(0, 1), (2, 3), ...` are used.
pub fn extract_features(t: &[f64], y: &[f64], dy: &[f64], pair_dt_days: f64) -> Result<VariabilityFeatures> {
    let mut scratch = FeatureScratch::default();
    extract_one(t, y, dy, pair_dt_days, &mut scratch)
}

/// Extract [`VariabilityFeatures`] in parallel across CSR-packed light curves.
///
/// Source `i` spans `offsets[i]..offsets[i + 1]`. Requires `offsets` to be either empty or
/// start at `0`, be monotonically non-decreasing, and end at `t.len()`.
pub fn extract_features_batch(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    offsets: &[usize],
    pair_dt_days: f64,
) -> Result<Vec<VariabilityFeatures>> {
    if t.len() != y.len() || t.len() != dy.len() {
        bail!("mismatched input lengths: t={}, y={}, dy={}", t.len(), y.len(), dy.len());
    }
    if offsets.is_empty() {
        return Ok(Vec::new());
    }
    if offsets[0] != 0 || *offsets.last().unwrap() != t.len() {
        bail!("offsets must start at 0 and end at {} (got {}..{})", t.len(), offsets[0], offsets.last().unwrap());
    }
    for w in offsets.windows(2) {
        if w[0] > w[1] {
            bail!("offsets must be non-decreasing: found {} > {}", w[0], w[1]);
        }
    }
    let n_stars = offsets.len() - 1;
    (0..n_stars)
        .into_par_iter()
        .map_init(FeatureScratch::default, |scratch, i| {
            let r = offsets[i]..offsets[i + 1];
            extract_one(&t[r.clone()], &y[r.clone()], &dy[r], pair_dt_days, scratch)
        })
        .collect()
}

fn filter_and_sort_band(t: &[f64], y: &[f64], dy: &[f64]) -> Vec<(f64, f64, f64)> {
    let mut pts = Vec::new();
    if t.len() != y.len() || t.len() != dy.len() {
        return pts;
    }
    for ((&ti, &yi), &ei) in t.iter().zip(y).zip(dy) {
        if ti.is_finite() && yi.is_finite() && ei.is_finite() && ei > 0.0 {
            pts.push((ti, yi, ei));
        }
    }
    if !pts.windows(2).all(|w| w[0].0 <= w[1].0) {
        pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    }
    pts
}

/// Greedy one-to-one nearest-neighbor matching between two time-sorted bands within `pair_dt_days`.
fn match_two_band_pairs(b1: &[(f64, f64, f64)], b2: &[(f64, f64, f64)], pair_dt_days: f64) -> Vec<(usize, usize)> {
    let mut pairs = Vec::new();
    if !pair_dt_days.is_finite() || pair_dt_days <= 0.0 || b1.is_empty() || b2.is_empty() {
        return pairs;
    }
    let mut j_start = 0usize;
    let mut used = vec![false; b2.len()];
    for (i, &(t1, _, _)) in b1.iter().enumerate() {
        while j_start < b2.len() && b2[j_start].0 < t1 - pair_dt_days {
            j_start += 1;
        }
        let mut best_j = None;
        let mut best_dt = f64::INFINITY;
        let mut j = j_start;
        while j < b2.len() && b2[j].0 <= t1 + pair_dt_days {
            if !used[j] {
                let dt = (b2[j].0 - t1).abs();
                if dt < best_dt {
                    best_dt = dt;
                    best_j = Some(j);
                }
            }
            j += 1;
        }
        if let Some(j_match) = best_j {
            used[j_match] = true;
            pairs.push((i, j_match));
        }
    }
    pairs
}

fn weighted_mean(pts: &[(f64, f64, f64)]) -> f64 {
    let mut sw = 0.0;
    let mut swy = 0.0;
    for &(_, y, e) in pts {
        let w = 1.0 / (e * e);
        sw += w;
        swy += w * y;
    }
    if sw.is_finite() && sw > 0.0 { swy / sw } else { f64::NAN }
}

/// Two-band Stetson (1996) `J` index using greedy one-to-one nearest-epoch matching within `pair_dt_days`.
///
/// Returns `NaN` on mismatched lengths, insufficient usable points, non-positive `pair_dt_days`, or zero matched pairs.
pub fn stetson_j_two_band(
    t1: &[f64],
    y1: &[f64],
    dy1: &[f64],
    t2: &[f64],
    y2: &[f64],
    dy2: &[f64],
    pair_dt_days: f64,
) -> f64 {
    let b1 = filter_and_sort_band(t1, y1, dy1);
    let b2 = filter_and_sort_band(t2, y2, dy2);
    if b1.len() < 2 || b2.len() < 2 {
        return f64::NAN;
    }
    let pairs = match_two_band_pairs(&b1, &b2, pair_dt_days);
    if pairs.is_empty() {
        return f64::NAN;
    }
    let m1 = weighted_mean(&b1);
    let m2 = weighted_mean(&b2);
    if !m1.is_finite() || !m2.is_finite() {
        return f64::NAN;
    }
    let s1 = (b1.len() as f64 / (b1.len() - 1) as f64).sqrt();
    let s2 = (b2.len() as f64 / (b2.len() - 1) as f64).sqrt();

    let mut sum_p = 0.0;
    for &(i, j) in &pairs {
        let d1 = s1 * (b1[i].1 - m1) / b1[i].2;
        let d2 = s2 * (b2[j].1 - m2) / b2[j].2;
        let pk = d1 * d2;
        sum_p += pk.signum() * pk.abs().sqrt();
    }
    sum_p / pairs.len() as f64
}

/// Compute the weighted errors-in-variables (Deming / York 2004) slope of fractional flux residuals
/// `(y2 / med2 - 1)` vs `(y1 / med1 - 1)` across nearest epoch pairs within `pair_dt_days`.
///
/// A lensed star that gives all the light in both bands produces `slope ≈ 1.0`, whereas chromatic flares differ from `1.0`.
///
/// Light of other stars changes this: the slope of a true lens is the ratio of the two bands' shares of lensed light. With
/// 60% of the light lensed in one band and 30% in the other it is 2. In crowded fields a slope away from 1 is therefore no
/// reason to reject a lens; use `ffp_filter::check_achromaticity`, which fits the other light.
#[allow(clippy::too_many_arguments)]
pub fn color_slope(
    t1: &[f64],
    y1: &[f64],
    dy1: &[f64],
    t2: &[f64],
    y2: &[f64],
    dy2: &[f64],
    pair_dt_days: f64,
) -> ColorSlope {
    let b1 = filter_and_sort_band(t1, y1, dy1);
    let b2 = filter_and_sort_band(t2, y2, dy2);
    if b1.is_empty() || b2.is_empty() {
        return ColorSlope::empty(0);
    }
    let pairs = match_two_band_pairs(&b1, &b2, pair_dt_days);
    let n_pairs = pairs.len();
    if n_pairs < 2 {
        return ColorSlope::empty(n_pairs);
    }

    let mut v1: Vec<f64> = b1.iter().map(|&(_, y, _)| y).collect();
    let mut v2: Vec<f64> = b2.iter().map(|&(_, y, _)| y).collect();
    let med1 = median_unsorted(&mut v1);
    let med2 = median_unsorted(&mut v2);
    if !med1.is_finite() || !med2.is_finite() || med1 == 0.0 || med2 == 0.0 {
        return ColorSlope::empty(n_pairs);
    }

    let mut x = Vec::with_capacity(n_pairs);
    let mut y = Vec::with_capacity(n_pairs);
    let mut wx = Vec::with_capacity(n_pairs);
    let mut wy = Vec::with_capacity(n_pairs);
    let mut sum_x = 0.0;
    let mut sum_y = 0.0;
    let mut sum_sx2 = 0.0;
    let mut sum_sy2 = 0.0;

    for &(i, j) in &pairs {
        let xi = b1[i].1 / med1 - 1.0;
        let yi = b2[j].1 / med2 - 1.0;
        let sx = b1[i].2 / med1.abs();
        let sy = b2[j].2 / med2.abs();
        let sxi2 = sx * sx;
        let syi2 = sy * sy;
        if !sxi2.is_finite() || !syi2.is_finite() || sxi2 <= 0.0 || syi2 <= 0.0 {
            return ColorSlope::empty(n_pairs);
        }
        x.push(xi);
        y.push(yi);
        wx.push(1.0 / sxi2);
        wy.push(1.0 / syi2);
        sum_x += xi;
        sum_y += yi;
        sum_sx2 += sxi2;
        sum_sy2 += syi2;
    }

    let nf = n_pairs as f64;
    let mx = sum_x / nf;
    let my = sum_y / nf;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    let mut sxy = 0.0;
    for (&xi, &yi) in x.iter().zip(&y) {
        let dx = xi - mx;
        let dyv = yi - my;
        sxx += dx * dx;
        syy += dyv * dyv;
        sxy += dx * dyv;
    }
    let corr = if sxx > 0.0 && syy > 0.0 { (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0) } else { f64::NAN };

    // Closed-form Deming initial estimate using ratio of mean error variances.
    let lambda = sum_sy2 / sum_sx2;
    let init_slope = if sxy.abs() > 1e-30 {
        let diff = syy - lambda * sxx;
        (diff + (diff * diff + 4.0 * lambda * sxy * sxy).sqrt()) / (2.0 * sxy)
    } else if sxx > 0.0 {
        sxy / sxx
    } else {
        return ColorSlope { slope: f64::NAN, slope_err: f64::NAN, corr, n_pairs };
    };

    // York (2004) iterative weighted errors-in-variables refinement (uncorrelated x/y errors).
    let mut b = init_slope;
    let mut w_eff = vec![0.0; n_pairs];
    let mut beta = vec![0.0; n_pairs];
    for _ in 0..50 {
        let mut sw = 0.0;
        let mut swx = 0.0;
        let mut swy = 0.0;
        for k in 0..n_pairs {
            let wk = (wx[k] * wy[k]) / (b * b * wy[k] + wx[k]);
            w_eff[k] = wk;
            sw += wk;
            swx += wk * x[k];
            swy += wk * y[k];
        }
        if !sw.is_finite() || sw <= 0.0 {
            b = init_slope;
            break;
        }
        let x_bar = swx / sw;
        let y_bar = swy / sw;
        let mut num = 0.0;
        let mut den = 0.0;
        for k in 0..n_pairs {
            let uk = x[k] - x_bar;
            let vk = y[k] - y_bar;
            let bk = w_eff[k] * (uk / wy[k] + b * vk / wx[k]);
            beta[k] = bk;
            num += w_eff[k] * bk * vk;
            den += w_eff[k] * bk * uk;
        }
        if !num.is_finite() || !den.is_finite() || den.abs() <= 1e-30 {
            break;
        }
        let b_new = num / den;
        if !b_new.is_finite() {
            break;
        }
        let converged = (b_new - b).abs() <= 1e-12 * (1.0 + b_new.abs());
        b = b_new;
        if converged {
            break;
        }
    }

    // Recompute exact York (2004) asymptotic standard error at the converged slope `b`.
    let mut sw = 0.0;
    let mut swx = 0.0;
    let mut swy = 0.0;
    for k in 0..n_pairs {
        let wk = (wx[k] * wy[k]) / (b * b * wy[k] + wx[k]);
        w_eff[k] = wk;
        sw += wk;
        swx += wk * x[k];
        swy += wk * y[k];
    }
    let slope_err = if sw.is_finite() && sw > 0.0 {
        let x_bar = swx / sw;
        let y_bar = swy / sw;
        let mut sw_xadj = 0.0;
        for k in 0..n_pairs {
            let uk = x[k] - x_bar;
            let vk = y[k] - y_bar;
            let bk = w_eff[k] * (uk / wy[k] + b * vk / wx[k]);
            beta[k] = x_bar + bk;
            sw_xadj += w_eff[k] * beta[k];
        }
        let x_adj_bar = sw_xadj / sw;
        let mut info = 0.0;
        for k in 0..n_pairs {
            let u = beta[k] - x_adj_bar;
            info += w_eff[k] * u * u;
        }
        if info.is_finite() && info > 0.0 { info.sqrt().recip() } else { f64::NAN }
    } else {
        f64::NAN
    };

    ColorSlope { slope: b, slope_err, corr, n_pairs }
}
