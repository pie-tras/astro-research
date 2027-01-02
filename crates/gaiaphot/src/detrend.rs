//! Fast transit detrending, exact `O(N)` Matérn-3/2 Gaussian process regression, and ensemble
//! systematics removal (Cotrending Basis Vectors and SysRem).
//!
//! All methods operate directly on sorted timestamps `t` (handling irregular and gapped cadences)
//! and never panic on invalid inputs, returning [`anyhow::Error`] instead.

use anyhow::{Result, ensure};
use rayon::prelude::*;

/// Scale factor converting raw MAD (`median(|x - median(x)|)`) to Gaussian-equivalent sigma.
const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;
const LN_2PI: f64 = 1.837_877_066_409_345_3;
/// Maximum number of cubic B-spline knot intervals permitted to guard against runaway allocations.
const MAX_PSPLINE_INTERVALS: usize = 50_000;

/// Single-star detrending model.
#[derive(Clone, Copy, Debug)]
pub enum Method {
    /// Wōtan-style sliding Tukey biweight location estimator (`u = (y_j - M) / (cval * MAD)`).
    Biweight { window: f64, cval: f64 },
    /// Sliding time-window median.
    Median { window: f64 },
    /// Sliding time-window symmetric trimmed mean (`proportion` in `[0.0, 0.5)`).
    TrimmedMean { window: f64, proportion: f64 },
    /// Local weighted polynomial regression of degree `0..=4` over a sliding time window.
    SavGol { window: f64, poly_order: usize },
    /// Uniform cubic B-spline with second-difference roughness penalty `lambda * D2^T D2`.
    PSpline { knot_spacing: f64, lambda: f64 },
    /// Exact `O(N)` state-space Matérn-3/2 Gaussian process posterior mean.
    GpMatern32 { amp: f64, length_scale: f64 },
}

/// Configuration for [`detrend`] and [`detrend_batch`].
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub method: Method,
    /// Split light curve into independent segments wherever `t[i] - t[i - 1] > break_tolerance`
    /// (disabled when `0.0` or `+inf`).
    pub break_tolerance: f64,
    /// Lower-tail outlier/transit masking threshold in Gaussian-consistent MAD units (`r < -sigma_lower * 1.4826 * MAD`).
    /// Use `f64::INFINITY` (or `max_iters: 0`) to disable.
    pub sigma_lower: f64,
    /// Upper-tail outlier/flare masking threshold in Gaussian-consistent MAD units (`r > sigma_upper * 1.4826 * MAD`).
    /// Use `f64::INFINITY` (or `max_iters: 0`) to disable.
    pub sigma_upper: f64,
    /// Maximum number of iterative masking passes after the initial trend fit.
    pub max_iters: usize,
    /// Minimum number of unmasked points required inside a window or segment to produce a trend value.
    pub min_points: usize,
    /// Duration (in the same time units as `t`) at each end of every segment left as `NaN` (`0.0` disables).
    pub edge_cutoff: f64,
}

/// Output of single-star detrending or CBV cotrending.
#[derive(Clone, Debug)]
pub struct DetrendResult {
    /// Estimated baseline trend on the same flux scale as `y` (`NaN` where unconstrained or edge-cut).
    pub trend: Vec<f64>,
    /// `y / trend` wherever `y` is finite and `trend` is finite and strictly positive; `NaN` otherwise.
    pub flattened: Vec<f64>,
    /// `true` for kept inliers, `false` for masked points (non-finite, invalid `dy`, transits, flares, outliers).
    pub mask: Vec<bool>,
    /// Dimensionless RMS of unmasked input points around their median before detrending (normalized by
    /// the median when positive, otherwise raw units).
    pub rms_before: f64,
    /// RMS of `flattened - 1.0` over unmasked points with finite flattened flux.
    pub rms_after: f64,
}

/// Orthonormal temporal basis vectors extracted by [`extract_cbvs`].
#[derive(Clone, Debug)]
pub struct CbvBasis {
    /// Right singular vectors (each of length `n_epochs`, unit L2 norm).
    pub vectors: Vec<Vec<f64>>,
    /// Corresponding singular values in descending order.
    pub singular_values: Vec<f64>,
}

/// Output of [`sysrem`].
#[derive(Clone, Debug)]
pub struct SysRemResult {
    /// Systematics-corrected flux matrix (`n_stars × n_epochs`), `NaN` at invalid entries.
    pub corrected: Vec<Vec<f64>>,
    /// Temporal basis vectors `a_k` (`n_components × n_epochs`).
    pub components_a: Vec<Vec<f64>>,
    /// Per-star coefficients `c_k` (`n_components × n_stars`).
    pub components_c: Vec<Vec<f64>>,
}

/// Validate options before running detrending.
fn validate_options(opt: &Options) -> Result<()> {
    match opt.method {
        Method::Biweight { window, cval } => {
            ensure!(window.is_finite() && window > 0.0, "biweight window must be finite and positive");
            ensure!(cval.is_finite() && cval > 0.0, "biweight cval must be finite and positive");
        }
        Method::Median { window } => {
            ensure!(window.is_finite() && window > 0.0, "median window must be finite and positive");
        }
        Method::TrimmedMean { window, proportion } => {
            ensure!(window.is_finite() && window > 0.0, "trimmed mean window must be finite and positive");
            ensure!(
                proportion.is_finite() && (0.0..0.5).contains(&proportion),
                "trimmed mean proportion must be in [0.0, 0.5)"
            );
        }
        Method::SavGol { window, poly_order } => {
            ensure!(window.is_finite() && window > 0.0, "SavGol window must be finite and positive");
            ensure!(poly_order <= 4, "SavGol poly_order must be <= 4");
        }
        Method::PSpline { knot_spacing, lambda } => {
            ensure!(knot_spacing.is_finite() && knot_spacing > 0.0, "PSpline knot_spacing must be finite and positive");
            ensure!(lambda.is_finite() && lambda >= 0.0, "PSpline lambda must be finite and non-negative");
        }
        Method::GpMatern32 { amp, length_scale } => {
            ensure!(amp.is_finite() && amp > 0.0, "GP amp must be finite and positive");
            ensure!(length_scale.is_finite() && length_scale > 0.0, "GP length_scale must be finite and positive");
        }
    }
    ensure!(!opt.break_tolerance.is_nan() && opt.break_tolerance >= 0.0, "break_tolerance must be non-negative");
    ensure!(!opt.sigma_lower.is_nan() && opt.sigma_lower >= 0.0, "sigma_lower must be non-negative");
    ensure!(!opt.sigma_upper.is_nan() && opt.sigma_upper >= 0.0, "sigma_upper must be non-negative");
    ensure!(opt.edge_cutoff.is_finite() && opt.edge_cutoff >= 0.0, "edge_cutoff must be finite and non-negative");
    Ok(())
}

/// Validate time/flux/error slice lengths and sorted finite timestamps.
fn validate_series(t: &[f64], y: &[f64], dy: Option<&[f64]>) -> Result<()> {
    ensure!(t.len() == y.len(), "t length ({}) != y length ({})", t.len(), y.len());
    if let Some(e) = dy {
        ensure!(e.len() == t.len(), "dy length ({}) != t length ({})", e.len(), t.len());
    }
    if t.len() == 1 {
        ensure!(t[0].is_finite(), "t contains non-finite value");
    } else if t.len() > 1 {
        ensure!(
            t.windows(2).all(|w| w[0].is_finite() && w[1].is_finite() && w[0] <= w[1]),
            "t must be finite and sorted in non-decreasing order"
        );
    }
    Ok(())
}

#[inline]
fn median_in_place(buf: &mut [f64]) -> f64 {
    let n = buf.len();
    debug_assert!(n > 0);
    let mid = n / 2;
    let hi = *buf.select_nth_unstable_by(mid, f64::total_cmp).1;
    if n % 2 == 1 {
        hi
    } else {
        let lo = buf[..mid].iter().copied().fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lo + hi)
    }
}

#[inline]
fn raw_mad(values: &[f64], center: f64, scratch: &mut Vec<f64>) -> f64 {
    scratch.clear();
    scratch.extend(values.iter().map(|&v| (v - center).abs()));
    median_in_place(scratch)
}

#[inline]
fn biweight_location(values: &mut [f64], cval: f64, scratch: &mut Vec<f64>) -> f64 {
    let med = median_in_place(values);
    let mad = raw_mad(values, med, scratch);
    let scale = cval * mad;
    if !(scale > 0.0 && scale.is_finite()) {
        return med;
    }
    let inv = 1.0 / scale;
    let (mut num, mut den) = (0.0, 0.0);
    for &v in values.iter() {
        let u = (v - med) * inv;
        if u.abs() < 1.0 {
            let t = 1.0 - u * u;
            let w = t * t;
            num += v * w;
            den += w;
        }
    }
    if den > 0.0 && num.is_finite() { num / den } else { med }
}

#[inline]
fn trimmed_mean(values: &mut [f64], proportion: f64) -> f64 {
    let n = values.len();
    let k = ((n as f64) * proportion).floor() as usize;
    let k = k.min((n.saturating_sub(1)) / 2);
    if k == 0 {
        return values.iter().sum::<f64>() / n as f64;
    }
    values.sort_unstable_by(f64::total_cmp);
    let slice = &values[k..n - k];
    slice.iter().sum::<f64>() / slice.len() as f64
}

/// Factor symmetric positive-definite `a` (`n × n`, row-major) into lower-triangular `L`.
fn cholesky_spd(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i * n + j];
            for m in 0..j {
                sum -= l[i * n + m] * l[j * n + m];
            }
            if i == j {
                if !(sum > 0.0 && sum.is_finite()) {
                    return None;
                }
                l[i * n + j] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    Some(l)
}

fn cholesky_solve(l: &[f64], n: usize, b: &[f64], x: &mut [f64]) {
    for i in 0..n {
        let mut sum = b[i];
        for m in 0..i {
            sum -= l[i * n + m] * x[m];
        }
        x[i] = sum / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut sum = x[i];
        for m in (i + 1)..n {
            sum -= l[m * n + i] * x[m];
        }
        x[i] = sum / l[i * n + i];
    }
}

/// Banded SPD Cholesky factorization with lower half-bandwidth `BW = 3`.
///
/// Entry `(i, j)` with `0 <= j <= i` and `i - j <= 3` lives at `buf[i * 4 + (i - j)]`.
fn banded_cholesky_bw3(a: &[f64], k: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; k * 4];
    for i in 0..k {
        let j0 = i.saturating_sub(3);
        for j in j0..=i {
            let mut sum = a[i * 4 + (i - j)];
            for m in j0..j {
                sum -= l[i * 4 + (i - m)] * l[j * 4 + (j - m)];
            }
            if i == j {
                if !(sum > 0.0 && sum.is_finite()) {
                    return None;
                }
                l[i * 4] = sum.sqrt();
            } else {
                l[i * 4 + (i - j)] = sum / l[j * 4];
            }
        }
    }
    Some(l)
}

fn banded_cholesky_solve_bw3(l: &[f64], k: usize, b: &[f64], x: &mut [f64]) {
    for i in 0..k {
        let mut sum = b[i];
        for m in i.saturating_sub(3)..i {
            sum -= l[i * 4 + (i - m)] * x[m];
        }
        x[i] = sum / l[i * 4];
    }
    for i in (0..k).rev() {
        let mut sum = x[i];
        let m_end = (i + 4).min(k);
        for m in (i + 1)..m_end {
            sum -= l[m * 4 + (m - i)] * x[m];
        }
        x[i] = sum / l[i * 4];
    }
}

/// Compute segment boundaries `[start, end)` splitting wherever `t[i] - t[i - 1] > break_tolerance`.
fn split_segments(t: &[f64], break_tolerance: f64) -> Vec<(usize, usize)> {
    let n = t.len();
    if n == 0 {
        return Vec::new();
    }
    if !(break_tolerance.is_finite() && break_tolerance > 0.0) {
        return vec![(0, n)];
    }
    let mut segs = Vec::new();
    let mut start = 0;
    for i in 1..n {
        if t[i] - t[i - 1] > break_tolerance {
            segs.push((start, i));
            start = i;
        }
    }
    segs.push((start, n));
    segs
}

/// Compute `(trend, flattened, mask, rms_before, rms_after)` summary RMS metrics over unmasked
/// points with finite flattened flux.
fn compute_summary_rms(y: &[f64], trend: &[f64], mask: &[bool]) -> (Vec<f64>, f64, f64) {
    let n = y.len();
    let mut flattened = vec![f64::NAN; n];
    let mut inlier_y = Vec::with_capacity(n);
    for i in 0..n {
        let ti = trend[i];
        let yi = y[i];
        if yi.is_finite() && ti.is_finite() && ti > 0.0 {
            flattened[i] = yi / ti;
        }
        if mask[i] && yi.is_finite() && flattened[i].is_finite() {
            inlier_y.push(yi);
        }
    }
    if inlier_y.is_empty() {
        return (flattened, f64::NAN, f64::NAN);
    }
    let med_y = median_in_place(&mut inlier_y);
    let (mut s_before, mut s_after, mut count) = (0.0, 0.0, 0usize);
    let normalize = med_y.is_finite() && med_y > 0.0;
    for i in 0..n {
        if mask[i] && y[i].is_finite() && flattened[i].is_finite() {
            let db = if normalize { y[i] / med_y - 1.0 } else { y[i] - med_y };
            let da = flattened[i] - 1.0;
            s_before += db * db;
            s_after += da * da;
            count += 1;
        }
    }
    let inv = 1.0 / count as f64;
    (flattened, (s_before * inv).sqrt(), (s_after * inv).sqrt())
}

/// Update `mask` in place for a segment via Gaussian-consistent asymmetric MAD clipping.
/// Returns `true` if `mask` changed.
#[allow(clippy::too_many_arguments)]
fn update_mask_segment(
    y: &[f64],
    trend: &[f64],
    valid: &[bool],
    mask: &mut [bool],
    sigma_lower: f64,
    sigma_upper: f64,
    min_keep: usize,
    scratch: &mut Vec<f64>,
) -> bool {
    let mut res_active = Vec::with_capacity(y.len());
    for i in 0..y.len() {
        if mask[i] && y[i].is_finite() && trend[i].is_finite() {
            res_active.push(y[i] - trend[i]);
        }
    }
    if res_active.is_empty() {
        return false;
    }
    let med_r = median_in_place(&mut res_active);
    let sigma_r = MAD_TO_SIGMA * raw_mad(&res_active, med_r, scratch);

    let (lo, hi) = if sigma_r > 0.0 && sigma_r.is_finite() {
        let lo = if sigma_lower.is_finite() { med_r - sigma_lower * sigma_r } else { f64::NEG_INFINITY };
        let hi = if sigma_upper.is_finite() { med_r + sigma_upper * sigma_r } else { f64::INFINITY };
        (lo, hi)
    } else {
        // On noiseless fits (MAD == 0), preserve exact-fit rounding residuals while still
        // rejecting genuine transits/flares.
        let scale = trend.iter().copied().filter(|v| v.is_finite()).map(f64::abs).fold(1.0, f64::max);
        let eps = 1e-12 * scale;
        let lo = if sigma_lower.is_finite() { med_r - eps } else { f64::NEG_INFINITY };
        let hi = if sigma_upper.is_finite() { med_r + eps } else { f64::INFINITY };
        (lo, hi)
    };

    let mut next = Vec::with_capacity(mask.len());
    let mut kept = 0usize;
    for i in 0..mask.len() {
        let keep = if !valid[i] {
            false
        } else if !trend[i].is_finite() {
            mask[i]
        } else {
            let r = y[i] - trend[i];
            r >= lo && r <= hi
        };
        kept += keep as usize;
        next.push(keep);
    }
    if kept < min_keep || next == mask {
        return false;
    }
    mask.copy_from_slice(&next);
    true
}

/// Evaluate sliding-window Biweight / Median / TrimmedMean / SavGol trend over one segment.
fn fit_sliding_segment(
    t: &[f64],
    y: &[f64],
    dy: Option<&[f64]>,
    mask: &[bool],
    method: Method,
    min_points: usize,
    out: &mut [f64],
) {
    let n = t.len();
    let window = match method {
        Method::Biweight { window, .. }
        | Method::Median { window }
        | Method::TrimmedMean { window, .. }
        | Method::SavGol { window, .. } => window,
        _ => unreachable!(),
    };
    let half_w = 0.5 * window;
    let min_pts = match method {
        Method::SavGol { poly_order, .. } => min_points.max(poly_order + 1),
        _ => min_points.max(1),
    };

    let mut vals = Vec::new();
    let mut scratch = Vec::new();
    let (mut lo, mut hi) = (0usize, 0usize);

    // Precompute SavGol normal-equation buffers outside loop to avoid repeated allocations.
    let mut ata = [0.0f64; 25];
    let mut atb = [0.0f64; 5];
    let mut xpow = [0.0f64; 9];
    let mut sol = [0.0f64; 5];

    for i in 0..n {
        let ti = t[i];
        let left = ti - half_w;
        let right = ti + half_w;
        while lo < n && t[lo] < left {
            lo += 1;
        }
        while hi < n && t[hi] <= right {
            hi += 1;
        }

        out[i] = match method {
            Method::Biweight { cval, .. } => {
                vals.clear();
                for j in lo..hi {
                    if mask[j] {
                        vals.push(y[j]);
                    }
                }
                if vals.len() < min_pts {
                    f64::NAN
                } else {
                    biweight_location(&mut vals, cval, &mut scratch)
                }
            }
            Method::Median { .. } => {
                vals.clear();
                for j in lo..hi {
                    if mask[j] {
                        vals.push(y[j]);
                    }
                }
                if vals.len() < min_pts {
                    f64::NAN
                } else {
                    median_in_place(&mut vals)
                }
            }
            Method::TrimmedMean { proportion, .. } => {
                vals.clear();
                for j in lo..hi {
                    if mask[j] {
                        vals.push(y[j]);
                    }
                }
                if vals.len() < min_pts {
                    f64::NAN
                } else {
                    trimmed_mean(&mut vals, proportion)
                }
            }
            Method::SavGol { poly_order, .. } => {
                let m = poly_order + 1;
                let mut count = 0usize;
                let mut w_sum = 0.0;
                for j in lo..hi {
                    if mask[j] {
                        count += 1;
                        w_sum += match dy {
                            Some(e) => 1.0 / (e[j] * e[j]),
                            None => 1.0,
                        };
                    }
                }
                if count < min_pts || !(w_sum > 0.0 && w_sum.is_finite()) {
                    f64::NAN
                } else {
                    let inv_w_mean = count as f64 / w_sum;
                    ata[..m * m].fill(0.0);
                    atb[..m].fill(0.0);
                    let mut x_sum = [0.0f64; 9];
                    x_sum[..2 * poly_order + 1].fill(0.0);
                    // Subtract local weighted mean flux (computed first) or simply fit shifted y
                    // relative to the first unmasked sample for conditioning at high flux baselines.
                    let mut y_ref = 0.0;
                    for j in lo..hi {
                        if mask[j] {
                            y_ref = y[j];
                            break;
                        }
                    }
                    for j in lo..hi {
                        if !mask[j] {
                            continue;
                        }
                        let w = match dy {
                            Some(e) => (1.0 / (e[j] * e[j])) * inv_w_mean,
                            None => 1.0,
                        };
                        let x = (t[j] - ti) / half_w;
                        let dy_j = y[j] - y_ref;
                        xpow[0] = 1.0;
                        for p in 1..=(2 * poly_order) {
                            xpow[p] = xpow[p - 1] * x;
                        }
                        for p in 0..=(2 * poly_order) {
                            x_sum[p] += w * xpow[p];
                        }
                        for r in 0..m {
                            atb[r] += w * xpow[r] * dy_j;
                        }
                    }
                    for r in 0..m {
                        for c in 0..m {
                            ata[r * m + c] = x_sum[r + c];
                        }
                    }
                    let solve = |mat: &[f64], out_sol: &mut [f64]| -> bool {
                        if let Some(l) = cholesky_spd(mat, m) {
                            cholesky_solve(&l, m, &atb[..m], &mut out_sol[..m]);
                            out_sol[0].is_finite()
                        } else {
                            false
                        }
                    };
                    if solve(&ata[..m * m], &mut sol) {
                        y_ref + sol[0]
                    } else {
                        // Ridge fallback strictly on higher-order terms preserves constant baseline.
                        let diag_scale = ata[0].max(1.0);
                        let mut fitted = f64::NAN;
                        for exp in [-12i32, -9, -6, -3] {
                            let ridge = 10f64.powi(exp) * diag_scale;
                            let mut reg = ata;
                            for r in 1..m {
                                reg[r * m + r] += ridge;
                            }
                            if solve(&reg[..m * m], &mut sol) {
                                fitted = y_ref + sol[0];
                                break;
                            }
                        }
                        fitted
                    }
                }
            }
            _ => unreachable!(),
        };
    }
}

/// Evaluate uniform cubic B-spline basis values on interval `u in [0, 1]`.
#[inline]
fn cubic_bspline_weights(u: f64) -> [f64; 4] {
    let u2 = u * u;
    let u3 = u2 * u;
    let om = 1.0 - u;
    [
        (om * om * om) / 6.0,
        (3.0 * u3 - 6.0 * u2 + 4.0) / 6.0,
        (-3.0 * u3 + 3.0 * u2 + 3.0 * u + 1.0) / 6.0,
        u3 / 6.0,
    ]
}

/// Evaluate penalized uniform cubic B-spline (`B^T W B + lambda * D2^T D2`) over one segment.
#[allow(clippy::too_many_arguments)]
fn fit_pspline_segment(
    t: &[f64],
    y: &[f64],
    dy: Option<&[f64]>,
    mask: &[bool],
    knot_spacing: f64,
    lambda: f64,
    min_points: usize,
    out: &mut [f64],
) -> Result<()> {
    let n = t.len();
    let mut active_y = Vec::new();
    let mut w_sum = 0.0;
    for i in 0..n {
        if mask[i] {
            active_y.push(y[i]);
            w_sum += match dy {
                Some(e) => 1.0 / (e[i] * e[i]),
                None => 1.0,
            };
        }
    }
    let min_pts = min_points.max(1);
    if active_y.len() < min_pts || !(w_sum > 0.0 && w_sum.is_finite()) {
        out.fill(f64::NAN);
        return Ok(());
    }
    let y_med = median_in_place(&mut active_y);
    let t_min = t[0];
    let t_max = t[n - 1];
    let span = t_max - t_min;
    if !(span > 0.0) {
        out.fill(y_med);
        return Ok(());
    }

    let n_int = (span / knot_spacing).ceil().max(1.0);
    ensure!(
        n_int <= MAX_PSPLINE_INTERVALS as f64,
        "too many P-spline knot intervals ({n_int}); increase knot_spacing"
    );
    let n_int = n_int as usize;
    let k = n_int + 3;
    let h = knot_spacing;
    let inv_w_mean = active_y.len() as f64 / w_sum;

    // Symmetric banded normal matrix (lower half-bandwidth = 3).
    let mut band = vec![0.0; k * 4];
    let mut rhs = vec![0.0; k];
    for i in 0..n {
        if !mask[i] {
            continue;
        }
        let s = ((t[i] - t_min) / h).floor().clamp(0.0, (n_int - 1) as f64) as usize;
        let u = ((t[i] - (t_min + s as f64 * h)) / h).clamp(0.0, 1.0);
        let b = cubic_bspline_weights(u);
        let w = match dy {
            Some(e) => (1.0 / (e[i] * e[i])) * inv_w_mean,
            None => 1.0,
        };
        let yi = y[i] - y_med;
        for a in 0..4 {
            let row = s + a;
            let wb = w * b[a];
            rhs[row] += wb * yi;
            for c in 0..=a {
                band[row * 4 + (a - c)] += wb * b[c];
            }
        }
    }

    // Add second-difference penalty lambda * D2^T D2.
    if lambda > 0.0 {
        for r in 0..k.saturating_sub(2) {
            band[r * 4] += lambda;
            band[(r + 1) * 4 + 1] -= 2.0 * lambda;
            band[(r + 1) * 4] += 4.0 * lambda;
            band[(r + 2) * 4 + 2] += lambda;
            band[(r + 2) * 4 + 1] -= 2.0 * lambda;
            band[(r + 2) * 4] += lambda;
        }
    }

    let mut coeffs = vec![0.0; k];
    let l = banded_cholesky_bw3(&band, k).or_else(|| {
        let diag_max = (0..k).map(|i| band[i * 4]).fold(1.0, f64::max);
        for exp in [-12i32, -9, -6, -3] {
            let ridge = 10f64.powi(exp) * diag_max;
            let mut reg = band.clone();
            for i in 0..k {
                reg[i * 4] += ridge;
            }
            if let Some(l) = banded_cholesky_bw3(&reg, k) {
                return Some(l);
            }
        }
        None
    });
    let Some(l) = l else {
        out.fill(f64::NAN);
        return Ok(());
    };
    banded_cholesky_solve_bw3(&l, k, &rhs, &mut coeffs);

    for i in 0..n {
        let s = ((t[i] - t_min) / h).floor().clamp(0.0, (n_int - 1) as f64) as usize;
        let u = ((t[i] - (t_min + s as f64 * h)) / h).clamp(0.0, 1.0);
        let b = cubic_bspline_weights(u);
        let val = b[0] * coeffs[s] + b[1] * coeffs[s + 1] + b[2] * coeffs[s + 2] + b[3] * coeffs[s + 3];
        out[i] = y_med + val;
    }
    Ok(())
}

/// Exact state-space transition matrix `Phi(dt)` and process noise covariance `Q(dt)` for the
/// Matérn-3/2 kernel `k(tau) = sigma2 * (1 + lambda * tau) * exp(-lambda * tau)`.
///
/// Uses cancellation-free positive power series for small `lambda * dt < 1.0` so `Q` retains full
/// double precision and remains strictly symmetric PSD even across tiny time steps.
#[inline]
fn matern32_transition_and_q(dt: f64, lambda: f64, sigma2: f64) -> ([f64; 4], [f64; 3]) {
    let z = lambda * dt;
    let lam2 = lambda * lambda;
    let e = (-z).exp();
    let phi = [e * (1.0 + z), e * dt, -e * lam2 * dt, e * (1.0 - z)];
    let e2 = (-2.0 * z).exp();

    let (q00, q11) = if z < 1.0 {
        // e^{2z} - (1 + 2z + 2z^2) = sum_{k=3}^inf (2z)^k / k! (strictly positive terms).
        let x = 2.0 * z;
        let mut term = x * x * x / 6.0;
        let mut tail = term;
        for k in 4..=64 {
            term *= x / k as f64;
            tail += term;
            if term <= 1e-17 * tail {
                break;
            }
        }
        (sigma2 * e2 * tail, lam2 * sigma2 * e2 * (4.0 * z + tail))
    } else {
        let two_z = 2.0 * z;
        let two_z2 = two_z * z;
        (
            sigma2 * (1.0 - e2 * (1.0 + two_z + two_z2)).max(0.0),
            lam2 * sigma2 * (1.0 - e2 * (1.0 - two_z + two_z2)).max(0.0),
        )
    };
    let q01 = 2.0 * lambda * sigma2 * z * z * e2;
    (phi, [q00, q01, q11])
}

/// Core exact `O(N)` Kalman filter + RTS smoother for a zero-mean Matérn-3/2 GP.
///
/// Entries where `mask` is `Some(m)` with `m[i] == false` skip the measurement update, producing
/// exact posterior predictions at masked timestamps conditioned solely on unmasked points.
fn gp_matern32_core(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    mask: Option<&[bool]>,
    amp: f64,
    length_scale: f64,
) -> (Vec<f64>, Vec<f64>, f64) {
    let n = t.len();
    let lambda = 3.0_f64.sqrt() / length_scale;
    let sigma2 = amp * amp;
    let lam2_sigma2 = lambda * lambda * sigma2;

    let mut m_pred = vec![[0.0; 2]; n];
    let mut p_pred = vec![[0.0; 3]; n]; // [p00, p01, p11]
    let mut m_filt = vec![[0.0; 2]; n];
    let mut p_filt = vec![[0.0; 3]; n];

    let mut log_lik = 0.0;
    for i in 0..n {
        if i == 0 {
            m_pred[0] = [0.0, 0.0];
            p_pred[0] = [sigma2, 0.0, lam2_sigma2];
        } else {
            let dt = t[i] - t[i - 1];
            if dt == 0.0 {
                m_pred[i] = m_filt[i - 1];
                p_pred[i] = p_filt[i - 1];
            } else {
                let (phi, q) = matern32_transition_and_q(dt, lambda, sigma2);
                let mf = m_filt[i - 1];
                let pf = p_filt[i - 1];
                m_pred[i] = [phi[0] * mf[0] + phi[1] * mf[1], phi[2] * mf[0] + phi[3] * mf[1]];
                // FP = Phi * P_filt
                let fp00 = phi[0] * pf[0] + phi[1] * pf[1];
                let fp01 = phi[0] * pf[1] + phi[1] * pf[2];
                let fp10 = phi[2] * pf[0] + phi[3] * pf[1];
                let fp11 = phi[2] * pf[1] + phi[3] * pf[2];
                let pp00 = fp00 * phi[0] + fp01 * phi[1] + q[0];
                let pp01 = fp00 * phi[2] + fp01 * phi[3] + q[1];
                let pp10 = fp10 * phi[0] + fp11 * phi[1] + q[1];
                let pp11 = fp10 * phi[2] + fp11 * phi[3] + q[2];
                p_pred[i] = [pp00.max(0.0), 0.5 * (pp01 + pp10), pp11.max(0.0)];
            }
        }

        let obs = mask.is_none_or(|m| m[i]);
        let mp = m_pred[i];
        let pp = p_pred[i];
        if obs {
            let r = dy[i] * dy[i];
            let v = y[i] - mp[0];
            let s = pp[0] + r;
            log_lik -= 0.5 * (LN_2PI + s.ln() + (v * v) / s);
            let k0 = pp[0] / s;
            let k1 = pp[1] / s;
            m_filt[i] = [mp[0] + k0 * v, mp[1] + k1 * v];
            // Joseph-stabilized covariance update preserves symmetry and PSD for tiny dy.
            let a00 = 1.0 - k0;
            let a10 = -k1;
            let pf00 = a00 * pp[0] * a00 + r * k0 * k0;
            let pf01 = a00 * pp[0] * a10 + a00 * pp[1] + r * k0 * k1;
            let pf11 = (a10 * pp[0] + pp[1]) * a10 + (a10 * pp[1] + pp[2]) + r * k1 * k1;
            p_filt[i] = [pf00.max(0.0), pf01, pf11.max(0.0)];
        } else {
            m_filt[i] = mp;
            p_filt[i] = pp;
        }
    }

    // Backward Rauch–Tung–Striebel smoother.
    let mut mean = vec![0.0; n];
    let mut var = vec![0.0; n];
    let mut ms = m_filt[n - 1];
    let mut ps = p_filt[n - 1];
    mean[n - 1] = ms[0];
    var[n - 1] = ps[0].max(0.0);

    for i in (0..n - 1).rev() {
        let dt = t[i + 1] - t[i];
        let pf = p_filt[i];
        let mf = m_filt[i];
        if dt == 0.0 || lambda * dt < 1e-15 {
            // Exact limit when dt == 0: Phi = I and P_pred[i + 1] == P_filt[i], so G = I.
            // ms and ps are already the smoothed state at index i.
        } else {
            let (phi, _) = matern32_transition_and_q(dt, lambda, sigma2);
            let pp = p_pred[i + 1];
            let det = pp[0] * pp[2] - pp[1] * pp[1];
            if det > 0.0 && det.is_finite() {
                // C = P_filt[i] * Phi^T
                let c00 = pf[0] * phi[0] + pf[1] * phi[1];
                let c01 = pf[0] * phi[2] + pf[1] * phi[3];
                let c10 = pf[1] * phi[0] + pf[2] * phi[1];
                let c11 = pf[1] * phi[2] + pf[2] * phi[3];
                let inv_det = 1.0 / det;
                // G = C * P_pred^{-1}
                let g00 = (c00 * pp[2] - c01 * pp[1]) * inv_det;
                let g01 = (-c00 * pp[1] + c01 * pp[0]) * inv_det;
                let g10 = (c10 * pp[2] - c11 * pp[1]) * inv_det;
                let g11 = (-c10 * pp[1] + c11 * pp[0]) * inv_det;

                let dm0 = ms[0] - m_pred[i + 1][0];
                let dm1 = ms[1] - m_pred[i + 1][1];
                ms = [mf[0] + g00 * dm0 + g01 * dm1, mf[1] + g10 * dm0 + g11 * dm1];

                let d00 = ps[0] - pp[0];
                let d01 = ps[1] - pp[1];
                let d11 = ps[2] - pp[2];
                // GD = G * D
                let gd00 = g00 * d00 + g01 * d01;
                let gd01 = g00 * d01 + g01 * d11;
                let gd10 = g10 * d00 + g11 * d01;
                let gd11 = g10 * d01 + g11 * d11;
                let ps00 = pf[0] + gd00 * g00 + gd01 * g01;
                let ps01 = pf[1] + gd00 * g10 + gd01 * g11;
                let ps10 = pf[1] + gd10 * g00 + gd11 * g01;
                let ps11 = pf[2] + gd10 * g10 + gd11 * g11;
                ps = [ps00.max(0.0), 0.5 * (ps01 + ps10), ps11.max(0.0)];
            } else {
                ms = mf;
                ps = pf;
            }
        }
        mean[i] = ms[0];
        var[i] = ps[0].max(0.0);
    }

    (mean, var, log_lik)
}

/// Exact `O(N)` zero-mean Matérn-3/2 Gaussian process regression via state-space Kalman filter and
/// Rauch–Tung–Striebel smoother.
///
/// Assumes a zero-mean prior (`y ~ GP(0, k + diag(dy^2))`) where
/// `k(tau) = amp^2 * (1 + sqrt(3) * tau / length_scale) * exp(-sqrt(3) * tau / length_scale)`.
/// Returns `(posterior_mean, posterior_var, marginal_log_likelihood)`.
/// Timestamps `t` must be finite and sorted in non-decreasing order (duplicate timestamps allowed);
/// all `dy` entries must be finite and strictly positive.
pub fn gp_matern32(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    amp: f64,
    length_scale: f64,
) -> Result<(Vec<f64>, Vec<f64>, f64)> {
    ensure!(!t.is_empty(), "gp_matern32 requires non-empty input");
    validate_series(t, y, Some(dy))?;
    ensure!(y.iter().all(|v| v.is_finite()), "y must be finite for gp_matern32");
    ensure!(
        dy.iter().all(|&e| e.is_finite() && e > 0.0),
        "dy must be finite and strictly positive for gp_matern32"
    );
    ensure!(amp.is_finite() && amp > 0.0, "amp must be finite and positive");
    ensure!(length_scale.is_finite() && length_scale > 0.0, "length_scale must be finite and positive");
    Ok(gp_matern32_core(t, y, dy, None, amp, length_scale))
}

/// Estimate white-noise amplitude from first differences of unmasked points when `dy` is absent.
fn estimate_white_noise(y: &[f64], mask: &[bool], amp: f64) -> f64 {
    let mut diffs = Vec::new();
    let mut prev: Option<f64> = None;
    for i in 0..y.len() {
        if !mask[i] {
            continue;
        }
        if let Some(p) = prev {
            diffs.push((y[i] - p).abs());
        }
        prev = Some(y[i]);
    }
    if diffs.is_empty() {
        return (1e-4 * amp).max(f64::EPSILON);
    }
    let sigma = MAD_TO_SIGMA * median_in_place(&mut diffs) / std::f64::consts::SQRT_2;
    if sigma > 0.0 && sigma.is_finite() { sigma } else { (1e-4 * amp).max(f64::EPSILON) }
}

/// Fit one segment with the GP Matérn-3/2 method, centering by the segment median before calling
/// the zero-mean GP core and adding it back afterwards.
#[allow(clippy::too_many_arguments)]
fn fit_gp_segment(
    t: &[f64],
    y: &[f64],
    dy: Option<&[f64]>,
    mask: &[bool],
    amp: f64,
    length_scale: f64,
    min_points: usize,
    out: &mut [f64],
) {
    let mut active_y = Vec::new();
    for i in 0..y.len() {
        if mask[i] {
            active_y.push(y[i]);
        }
    }
    if active_y.len() < min_points.max(1) {
        out.fill(f64::NAN);
        return;
    }
    let y_med = median_in_place(&mut active_y);
    let y_c: Vec<f64> = y.iter().map(|&v| if v.is_finite() { v - y_med } else { 0.0 }).collect();
    let dy_buf: Vec<f64> = match dy {
        Some(e) => e.iter().map(|&v| if v.is_finite() && v > 0.0 { v } else { 1.0 }).collect(),
        None => vec![estimate_white_noise(y, mask, amp); y.len()],
    };
    let (mean, _, _) = gp_matern32_core(t, &y_c, &dy_buf, Some(mask), amp, length_scale);
    for (o, m) in out.iter_mut().zip(mean) {
        *o = y_med + m;
    }
}

/// Detrend a single sorted light curve using the method and masking options in `opt`.
///
/// Non-finite flux values and non-finite or non-positive `dy` values are masked automatically.
/// Segments separated by gaps larger than `opt.break_tolerance` are fitted independently.
pub fn detrend(t: &[f64], y: &[f64], dy: Option<&[f64]>, opt: &Options) -> Result<DetrendResult> {
    validate_options(opt)?;
    validate_series(t, y, dy)?;
    let n = t.len();
    if n == 0 {
        return Ok(DetrendResult {
            trend: Vec::new(),
            flattened: Vec::new(),
            mask: Vec::new(),
            rms_before: f64::NAN,
            rms_after: f64::NAN,
        });
    }

    let valid: Vec<bool> = (0..n)
        .map(|i| y[i].is_finite() && dy.is_none_or(|e| e[i].is_finite() && e[i] > 0.0))
        .collect();
    let mut mask = valid.clone();
    let mut trend = vec![f64::NAN; n];
    let mut scratch = Vec::new();

    let segs = split_segments(t, opt.break_tolerance);
    for (a, b) in segs {
        let ts = &t[a..b];
        let ys = &y[a..b];
        let dys = dy.map(|e| &e[a..b]);
        let vs = &valid[a..b];
        let ms = &mut mask[a..b];
        let tr = &mut trend[a..b];
        let n_valid = vs.iter().filter(|&&v| v).count();
        let min_keep = opt.min_points.max(1).min(n_valid);

        let run_fit = |ms: &[bool], tr: &mut [f64]| -> Result<()> {
            match opt.method {
                Method::PSpline { knot_spacing, lambda } => {
                    fit_pspline_segment(ts, ys, dys, ms, knot_spacing, lambda, opt.min_points, tr)?;
                }
                Method::GpMatern32 { amp, length_scale } => {
                    fit_gp_segment(ts, ys, dys, ms, amp, length_scale, opt.min_points, tr);
                }
                _ => fit_sliding_segment(ts, ys, dys, ms, opt.method, opt.min_points, tr),
            }
            Ok(())
        };

        run_fit(ms, tr)?;
        for _ in 0..opt.max_iters {
            if !update_mask_segment(ys, tr, vs, ms, opt.sigma_lower, opt.sigma_upper, min_keep, &mut scratch) {
                break;
            }
            run_fit(ms, tr)?;
        }

        if opt.edge_cutoff > 0.0 {
            let t_start = ts[0];
            let t_end = ts[ts.len() - 1];
            for i in 0..ts.len() {
                if ts[i] - t_start < opt.edge_cutoff || t_end - ts[i] < opt.edge_cutoff {
                    tr[i] = f64::NAN;
                }
            }
        }
    }

    let (flattened, rms_before, rms_after) = compute_summary_rms(y, &trend, &mask);
    Ok(DetrendResult { trend, flattened, mask, rms_before, rms_after })
}

/// Detrend a packed batch of stars in parallel via Rayon.
///
/// `offsets` specifies star slice boundaries in CSR layout (`offsets[0] == 0`, strictly increasing,
/// and `*offsets.last().unwrap() == t.len()`). Star `s` uses `t[offsets[s]..offsets[s + 1]]`.
pub fn detrend_batch(
    t: &[f64],
    y: &[f64],
    dy: Option<&[f64]>,
    offsets: &[usize],
    opt: &Options,
) -> Result<Vec<DetrendResult>> {
    validate_options(opt)?;
    ensure!(t.len() == y.len(), "t length ({}) != y length ({})", t.len(), y.len());
    if let Some(e) = dy {
        ensure!(e.len() == t.len(), "dy length ({}) != t length ({})", e.len(), t.len());
    }
    ensure!(!offsets.is_empty(), "offsets must be non-empty");
    ensure!(offsets[0] == 0, "offsets must start at 0, got {}", offsets[0]);
    ensure!(
        *offsets.last().unwrap() == t.len(),
        "last offset ({}) must equal t.len() ({})",
        offsets.last().unwrap(),
        t.len()
    );
    ensure!(
        offsets.windows(2).all(|w| w[0] < w[1]),
        "offsets must be strictly increasing"
    );

    if offsets.len() == 1 {
        return Ok(Vec::new());
    }
    (0..offsets.len() - 1)
        .into_par_iter()
        .map(|s| {
            let (a, b) = (offsets[s], offsets[s + 1]);
            detrend(&t[a..b], &y[a..b], dy.map(|e| &e[a..b]), opt)
        })
        .collect()
}

/// Project `v` orthogonal to all previously extracted unit basis vectors using two passes of
/// modified Gram–Schmidt for numerical orthogonality.
fn orthogonalize_against(v: &mut [f64], basis: &[Vec<f64>]) {
    for _ in 0..2 {
        for b in basis {
            let dot: f64 = v.iter().zip(b).map(|(&x, &y)| x * y).sum();
            for (x, &y) in v.iter_mut().zip(b) {
                *x -= dot * y;
            }
        }
    }
}

#[inline]
fn l2_norm(v: &[f64]) -> f64 {
    v.iter().map(|&x| x * x).sum::<f64>().sqrt()
}

/// Extract up to `n_components` orthonormal temporal Cotrending Basis Vectors (CBVs) from an
/// ensemble flux matrix (`n_stars × n_epochs`) via deflated power iteration.
///
/// Each star with positive median flux is converted to relative fractional flux `f / med - 1.0`
/// (otherwise centered by its median); non-finite entries (and non-positive entries when normalizing
/// by a positive median) are filled with `0.0` after centering.
pub fn extract_cbvs(flux_matrix: &[Vec<f64>], n_components: usize) -> Result<CbvBasis> {
    ensure!(!flux_matrix.is_empty(), "flux_matrix must be non-empty");
    let n_stars = flux_matrix.len();
    let n_epochs = flux_matrix[0].len();
    ensure!(n_epochs > 0, "flux_matrix rows must be non-empty");
    for (s, row) in flux_matrix.iter().enumerate() {
        ensure!(
            row.len() == n_epochs,
            "flux_matrix row {s} length ({}) != expected ({n_epochs})",
            row.len()
        );
    }
    let k_max = n_components.min(n_stars).min(n_epochs);
    if k_max == 0 {
        return Ok(CbvBasis { vectors: Vec::new(), singular_values: Vec::new() });
    }

    // Center/normalize every star into row-major residual matrix M (n_stars × n_epochs).
    let mut m = vec![0.0; n_stars * n_epochs];
    let mut finite_vals = Vec::with_capacity(n_epochs);
    for (s, row) in flux_matrix.iter().enumerate() {
        finite_vals.clear();
        for &v in row {
            if v.is_finite() {
                finite_vals.push(v);
            }
        }
        if finite_vals.is_empty() {
            continue;
        }
        let med = median_in_place(&mut finite_vals);
        let positive = med > 0.0;
        let out_row = &mut m[s * n_epochs..(s + 1) * n_epochs];
        for (j, &v) in row.iter().enumerate() {
            if positive {
                if v.is_finite() && v > 0.0 {
                    out_row[j] = v / med - 1.0;
                }
            } else if v.is_finite() {
                out_row[j] = v - med;
            }
        }
    }

    let mut vectors: Vec<Vec<f64>> = Vec::with_capacity(k_max);
    let mut singular_values: Vec<f64> = Vec::with_capacity(k_max);
    let mut u = vec![0.0; n_stars];
    let mut v = vec![0.0; n_epochs];
    let mut w = vec![0.0; n_epochs];
    let mut ref_sigma = 0.0f64;

    for comp in 0..k_max {
        // Deterministic seed: highest-energy deflated row projected orthogonal to prior CBVs,
        // falling back to a deterministic sinusoidal vector if needed.
        let mut best_norm = 0.0;
        for s in 0..n_stars {
            let row = &m[s * n_epochs..(s + 1) * n_epochs];
            w.copy_from_slice(row);
            orthogonalize_against(&mut w, &vectors);
            let nrm = l2_norm(&w);
            if nrm > best_norm {
                best_norm = nrm;
                v.copy_from_slice(&w);
            }
        }
        if !(best_norm > 0.0 && best_norm.is_finite()) {
            for (j, val) in v.iter_mut().enumerate() {
                *val = ((j + 1) as f64 * (comp + 1) as f64 * std::f64::consts::GOLDEN_RATIO).sin();
            }
            orthogonalize_against(&mut v, &vectors);
            best_norm = l2_norm(&v);
            if !(best_norm > 0.0) {
                break;
            }
        }
        let inv = 1.0 / best_norm;
        for val in &mut v {
            *val *= inv;
        }

        for _ in 0..500 {
            // u = M * v
            for s in 0..n_stars {
                let row = &m[s * n_epochs..(s + 1) * n_epochs];
                u[s] = row.iter().zip(&v).map(|(&a, &b)| a * b).sum();
            }
            // w = M^T * u
            w.fill(0.0);
            for s in 0..n_stars {
                let us = u[s];
                if us == 0.0 {
                    continue;
                }
                let row = &m[s * n_epochs..(s + 1) * n_epochs];
                for (wj, &rij) in w.iter_mut().zip(row) {
                    *wj += us * rij;
                }
            }
            orthogonalize_against(&mut w, &vectors);
            let nrm = l2_norm(&w);
            if !(nrm > 0.0 && nrm.is_finite()) {
                break;
            }
            let inv_w = 1.0 / nrm;
            let mut dot = 0.0;
            for (vj, wj) in v.iter_mut().zip(&mut w) {
                *wj *= inv_w;
                dot += *vj * *wj;
                *vj = *wj;
            }
            if (1.0 - dot.abs()) < 1e-13 {
                break;
            }
        }

        // Compute exact u = M v and singular value for the converged vector.
        for s in 0..n_stars {
            let row = &m[s * n_epochs..(s + 1) * n_epochs];
            u[s] = row.iter().zip(&v).map(|(&a, &b)| a * b).sum();
        }
        let sigma = l2_norm(&u);
        if comp == 0 {
            ref_sigma = sigma;
        }
        if !(sigma > 0.0 && sigma.is_finite()) || (ref_sigma > 0.0 && sigma <= 1e-14 * ref_sigma) {
            break;
        }
        // Deflate: M <- M - u v^T (since u already equals M v = sigma * u_unit).
        for s in 0..n_stars {
            let us = u[s];
            let row = &mut m[s * n_epochs..(s + 1) * n_epochs];
            for (rij, &vj) in row.iter_mut().zip(&v) {
                *rij -= us * vj;
            }
        }
        // Fix deterministic sign convention (largest-magnitude entry positive).
        if let Some((_, &peak)) = v.iter().enumerate().max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
            && peak < 0.0
        {
            for val in &mut v {
                *val = -*val;
            }
        }
        vectors.push(v.clone());
        singular_values.push(sigma);
    }

    Ok(CbvBasis { vectors, singular_values })
}

/// Fit and remove Cotrending Basis Vectors from a single light curve using iterative lower-tail
/// (transit-preserving) masked ridge regression.
///
/// For stars with positive median flux, the model fits `trend = baseline * (1 + c0 + sum a_k v_k)`
/// so `trend` stays on the same flux scale as `y` and `flattened = y / trend` sits near `1.0`.
/// For non-positive baselines, it fits `trend = c0 + sum a_k v_k` additively.
/// The intercept `c0` is never penalized by `ridge`.
pub fn apply_cbvs(
    y: &[f64],
    dy: Option<&[f64]>,
    basis: &CbvBasis,
    ridge: f64,
    sigma_lower: f64,
    max_iters: usize,
) -> Result<DetrendResult> {
    let n = y.len();
    if let Some(e) = dy {
        ensure!(e.len() == n, "dy length ({}) != y length ({n})", e.len());
    }
    ensure!(ridge.is_finite() && ridge >= 0.0, "ridge must be finite and non-negative");
    ensure!(!sigma_lower.is_nan() && sigma_lower >= 0.0, "sigma_lower must be non-negative");
    for (k, v) in basis.vectors.iter().enumerate() {
        ensure!(v.len() == n, "CBV vector {k} length ({}) != y length ({n})", v.len());
        ensure!(v.iter().all(|x| x.is_finite()), "CBV vector {k} contains non-finite value");
    }
    if n == 0 {
        return Ok(DetrendResult {
            trend: Vec::new(),
            flattened: Vec::new(),
            mask: Vec::new(),
            rms_before: f64::NAN,
            rms_after: f64::NAN,
        });
    }

    let valid: Vec<bool> = (0..n)
        .map(|i| y[i].is_finite() && dy.is_none_or(|e| e[i].is_finite() && e[i] > 0.0))
        .collect();
    let mut init_y: Vec<f64> = (0..n).filter(|&i| valid[i]).map(|i| y[i]).collect();
    if init_y.is_empty() {
        return Ok(DetrendResult {
            trend: vec![f64::NAN; n],
            flattened: vec![f64::NAN; n],
            mask: vec![false; n],
            rms_before: f64::NAN,
            rms_after: f64::NAN,
        });
    }
    let baseline = median_in_place(&mut init_y);
    let multiplicative = baseline.is_finite() && baseline > 0.0;
    let z: Vec<f64> = y
        .iter()
        .map(|&yi| {
            if !yi.is_finite() {
                0.0
            } else if multiplicative {
                yi / baseline - 1.0
            } else {
                yi
            }
        })
        .collect();

    let k = basis.vectors.len();
    let p = k + 1;
    let mut mask = valid.clone();
    let mut trend = vec![f64::NAN; n];
    let mut ata = vec![0.0; p * p];
    let mut atb = vec![0.0; p];
    let mut beta = vec![0.0; p];
    let mut scratch = Vec::new();
    let n_valid = valid.iter().filter(|&&v| v).count();
    let min_keep = p.min(n_valid);

    let fit = |ms: &[bool], tr: &mut [f64], ata: &mut [f64], atb: &mut [f64], beta: &mut [f64]| {
        let mut count = 0usize;
        let mut w_sum = 0.0;
        for i in 0..n {
            if ms[i] {
                count += 1;
                w_sum += match dy {
                    Some(e) => 1.0 / (e[i] * e[i]),
                    None => 1.0,
                };
            }
        }
        if count == 0 || !(w_sum > 0.0 && w_sum.is_finite()) {
            tr.fill(f64::NAN);
            return;
        }
        let inv_w_mean = count as f64 / w_sum;
        ata.fill(0.0);
        atb.fill(0.0);
        for i in 0..n {
            if !ms[i] {
                continue;
            }
            let w = match dy {
                Some(e) => (1.0 / (e[i] * e[i])) * inv_w_mean,
                None => 1.0,
            };
            let zi = z[i];
            ata[0] += w;
            atb[0] += w * zi;
            for r in 0..k {
                let vr = basis.vectors[r][i];
                let wvr = w * vr;
                ata[(r + 1) * p] += wvr;
                ata[r + 1] += wvr;
                atb[r + 1] += wvr * zi;
                for c in 0..=r {
                    let val = wvr * basis.vectors[c][i];
                    ata[(r + 1) * p + (c + 1)] += val;
                    if r != c {
                        ata[(c + 1) * p + (r + 1)] += val;
                    }
                }
            }
        }
        for r in 1..p {
            ata[r * p + r] += ridge;
        }
        let l = cholesky_spd(ata, p).or_else(|| {
            let scale = ata[0].max(1.0);
            for exp in [-12i32, -9, -6, -3] {
                let eps = 10f64.powi(exp) * scale;
                let mut reg = ata.to_vec();
                for r in 1..p {
                    reg[r * p + r] += eps;
                }
                if let Some(l) = cholesky_spd(&reg, p) {
                    return Some(l);
                }
            }
            None
        });
        let Some(l) = l else {
            tr.fill(f64::NAN);
            return;
        };
        cholesky_solve(&l, p, atb, beta);
        for i in 0..n {
            let mut m_val = beta[0];
            for r in 0..k {
                m_val += beta[r + 1] * basis.vectors[r][i];
            }
            tr[i] = if multiplicative { baseline * (1.0 + m_val) } else { m_val };
        }
    };

    fit(&mask, &mut trend, &mut ata, &mut atb, &mut beta);
    for _ in 0..max_iters {
        if !update_mask_segment(
            y,
            &trend,
            &valid,
            &mut mask,
            sigma_lower,
            f64::INFINITY,
            min_keep,
            &mut scratch,
        ) {
            break;
        }
        fit(&mask, &mut trend, &mut ata, &mut atb, &mut beta);
    }

    let (flattened, rms_before, rms_after) = compute_summary_rms(y, &trend, &mask);
    Ok(DetrendResult { trend, flattened, mask, rms_before, rms_after })
}

/// Remove shared linear systematics across an ensemble of stars via SysRem (Tamuz et al. 2005).
///
/// Uses alternating inverse-variance weighted least squares to iteratively extract `n_components`
/// rank-1 modes `c_k[star] * a_k[epoch]`, respecting `NaN` fluxes and non-finite or non-positive
/// errors. Returns the corrected flux matrix (on the input flux scale, `NaN` where invalid) and
/// the extracted `(components_a, components_c)`.
pub fn sysrem(
    flux_matrix: &[Vec<f64>],
    err_matrix: &[Vec<f64>],
    n_components: usize,
    max_iters: usize,
) -> Result<SysRemResult> {
    ensure!(!flux_matrix.is_empty(), "flux_matrix must be non-empty");
    ensure!(
        flux_matrix.len() == err_matrix.len(),
        "flux_matrix star count ({}) != err_matrix star count ({})",
        flux_matrix.len(),
        err_matrix.len()
    );
    let n_stars = flux_matrix.len();
    let n_epochs = flux_matrix[0].len();
    ensure!(n_epochs > 0, "flux_matrix rows must be non-empty");
    for s in 0..n_stars {
        ensure!(
            flux_matrix[s].len() == n_epochs,
            "flux_matrix row {s} length ({}) != expected ({n_epochs})",
            flux_matrix[s].len()
        );
        ensure!(
            err_matrix[s].len() == n_epochs,
            "err_matrix row {s} length ({}) != expected ({n_epochs})",
            err_matrix[s].len()
        );
    }

    let mut corrected = vec![vec![f64::NAN; n_epochs]; n_stars];
    let mut r = vec![0.0; n_stars * n_epochs];
    let mut w = vec![0.0; n_stars * n_epochs];
    let mut valid_vals = Vec::with_capacity(n_epochs);

    for s in 0..n_stars {
        valid_vals.clear();
        for j in 0..n_epochs {
            let f = flux_matrix[s][j];
            let e = err_matrix[s][j];
            if f.is_finite() && e.is_finite() && e > 0.0 {
                valid_vals.push(f);
            }
        }
        if valid_vals.is_empty() {
            continue;
        }
        let med = median_in_place(&mut valid_vals);
        for j in 0..n_epochs {
            let f = flux_matrix[s][j];
            let e = err_matrix[s][j];
            if f.is_finite() && e.is_finite() && e > 0.0 {
                corrected[s][j] = f;
                r[s * n_epochs + j] = f - med;
                w[s * n_epochs + j] = 1.0 / (e * e);
            }
        }
    }

    let mut components_a = Vec::with_capacity(n_components);
    let mut components_c = Vec::with_capacity(n_components);

    for _ in 0..n_components {
        // Seed `a` from the 75th-percentile-energy star so a single star with a large transit
        // does not dominate initialization while still capturing opposite-signed systematics.
        let mut energies: Vec<(f64, usize)> = (0..n_stars)
            .map(|s| {
                let row_r = &r[s * n_epochs..(s + 1) * n_epochs];
                let row_w = &w[s * n_epochs..(s + 1) * n_epochs];
                let e: f64 = row_r.iter().zip(row_w).map(|(&ri, &wi)| wi * ri * ri).sum();
                (e, s)
            })
            .filter(|&(e, _)| e > 0.0 && e.is_finite())
            .collect();
        if energies.is_empty() {
            break;
        }
        energies.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let seed_star = energies[(energies.len() * 3) / 4].1;
        let mut a: Vec<f64> = (0..n_epochs)
            .map(|j| {
                let idx = seed_star * n_epochs + j;
                if w[idx] > 0.0 { r[idx] } else { 0.0 }
            })
            .collect();
        let a0 = l2_norm(&a);
        if a0 > 0.0 && a0.is_finite() {
            let inv = 1.0 / a0;
            for aj in &mut a {
                *aj *= inv;
            }
        } else {
            a.fill(1.0 / (n_epochs as f64).sqrt());
        }
        let mut c = vec![0.0; n_stars];
        let mut a_prev = vec![0.0; n_epochs];

        let project_c = |a: &[f64], c: &mut [f64]| {
            for (s, cs) in c.iter_mut().enumerate() {
                let base = s * n_epochs;
                let (mut num, mut den) = (0.0, 0.0);
                for (j, &aj) in a.iter().enumerate() {
                    let wij = w[base + j];
                    if wij == 0.0 {
                        continue;
                    }
                    let waj = wij * aj;
                    num += r[base + j] * waj;
                    den += aj * waj;
                }
                *cs = if den > 0.0 && den.is_finite() { num / den } else { 0.0 };
            }
        };

        for _ in 0..max_iters {
            a_prev.copy_from_slice(&a);
            // Update star coefficients c_i.
            project_c(&a, &mut c);
            // Update epoch basis a_j.
            for (j, aj) in a.iter_mut().enumerate() {
                let (mut num, mut den) = (0.0, 0.0);
                for (s, &cs) in c.iter().enumerate() {
                    let idx = s * n_epochs + j;
                    let wij = w[idx];
                    if wij == 0.0 {
                        continue;
                    }
                    let wcs = wij * cs;
                    num += r[idx] * wcs;
                    den += cs * wcs;
                }
                *aj = if den > 0.0 && den.is_finite() { num / den } else { 0.0 };
            }
            let norm_a = l2_norm(&a);
            if !(norm_a > 0.0 && norm_a.is_finite()) {
                c.fill(0.0);
                a.fill(0.0);
                break;
            }
            let inv_a = 1.0 / norm_a;
            for aj in &mut a {
                *aj *= inv_a;
            }
            for cs in &mut c {
                *cs *= norm_a;
            }
            let max_diff = a
                .iter()
                .zip(&a_prev)
                .map(|(&x, &y)| (x - y).abs())
                .fold(0.0f64, f64::max);
            let max_diff_neg = a
                .iter()
                .zip(&a_prev)
                .map(|(&x, &y)| (x + y).abs())
                .fold(0.0f64, f64::max);
            if max_diff.min(max_diff_neg) < 1e-12 {
                break;
            }
        }

        // Final c_i projection for exact optimality against converged a.
        if max_iters > 0 && l2_norm(&a) > 0.0 {
            project_c(&a, &mut c);
        }

        for s in 0..n_stars {
            let cs = c[s];
            let base = s * n_epochs;
            for j in 0..n_epochs {
                if w[base + j] > 0.0 {
                    let model = cs * a[j];
                    r[base + j] -= model;
                    corrected[s][j] -= model;
                }
            }
        }
        components_a.push(a);
        components_c.push(c);
    }

    Ok(SysRemResult { corrected, components_a, components_c })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg_rand(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    fn lcg_norm(seed: &mut u64) -> f64 {
        let u1 = lcg_rand(seed);
        let u2 = lcg_rand(seed);
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Reference brute-force O(N^3) dense Cholesky Matérn-3/2 GP for Level-1 verification.
    fn dense_gp_matern32(
        t: &[f64],
        y: &[f64],
        dy: &[f64],
        amp: f64,
        length_scale: f64,
    ) -> (Vec<f64>, Vec<f64>, f64) {
        let n = t.len();
        let lam = 3.0_f64.sqrt() / length_scale;
        let s2 = amp * amp;
        let mut k = vec![0.0; n * n];
        let mut k_star = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                let tau = (t[i] - t[j]).abs();
                let kij = s2 * (1.0 + lam * tau) * (-lam * tau).exp();
                k_star[i * n + j] = kij;
                k[i * n + j] = kij + if i == j { dy[i] * dy[i] } else { 0.0 };
            }
        }
        let l = cholesky_spd(&k, n).expect("dense covariance must be SPD");
        let log_det: f64 = 2.0 * (0..n).map(|i| l[i * n + i].ln()).sum::<f64>();
        let mut alpha = vec![0.0; n];
        cholesky_solve(&l, n, y, &mut alpha);
        let quad: f64 = y.iter().zip(&alpha).map(|(&a, &b)| a * b).sum();
        let log_lik = -0.5 * (quad + log_det + n as f64 * LN_2PI);

        let mut mean = vec![0.0; n];
        let mut var = vec![0.0; n];
        let mut v = vec![0.0; n];
        for i in 0..n {
            let col = &k_star[i * n..(i + 1) * n];
            mean[i] = col.iter().zip(&alpha).map(|(&a, &b)| a * b).sum();
            // Forward solve L v = k_*
            for r in 0..n {
                let mut sum = col[r];
                for c in 0..r {
                    sum -= l[r * n + c] * v[c];
                }
                v[r] = sum / l[r * n + r];
            }
            let v_norm2: f64 = v.iter().map(|&x| x * x).sum();
            var[i] = (k_star[i * n + i] - v_norm2).max(0.0);
        }
        (mean, var, log_lik)
    }

    #[test]
    fn savgol_and_pspline_reproduce_cubic() {
        let cubic = |x: f64| 1.0 + 0.02 * (x - 5.0) - 0.003 * (x - 5.0).powi(2) + 0.0004 * (x - 5.0).powi(3);
        let mut t: Vec<f64> = (0..120).map(|i| i as f64 * 0.1).collect();
        // Slightly perturb interior times to confirm irregular-cadence exactness.
        for (i, ti) in t.iter_mut().enumerate().skip(1).take(118) {
            *ti += 0.013 * (i as f64 * 1.7).sin();
        }
        t.sort_unstable_by(f64::total_cmp);
        let y: Vec<f64> = t.iter().map(|&ti| cubic(ti)).collect();

        let sg_opt = Options {
            method: Method::SavGol { window: 2.0, poly_order: 3 },
            break_tolerance: 0.0,
            sigma_lower: f64::INFINITY,
            sigma_upper: f64::INFINITY,
            max_iters: 0,
            min_points: 5,
            edge_cutoff: 0.0,
        };
        let sg = detrend(&t, &y, None, &sg_opt).unwrap();
        let max_sg_err = sg.trend.iter().zip(&y).map(|(&a, &b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(max_sg_err < 1e-11, "SavGol cubic max err = {max_sg_err:e}");

        let ps_exact_opt = Options { method: Method::PSpline { knot_spacing: 2.0, lambda: 0.0 }, ..sg_opt };
        let ps_exact = detrend(&t, &y, None, &ps_exact_opt).unwrap();
        let max_ps_exact = ps_exact.trend.iter().zip(&y).map(|(&a, &b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(max_ps_exact < 1e-11, "PSpline(lambda=0) cubic max err = {max_ps_exact:e}");

        let ps_smooth_opt = Options { method: Method::PSpline { knot_spacing: 1.5, lambda: 1e-3 }, ..sg_opt };
        let ps_smooth = detrend(&t, &y, None, &ps_smooth_opt).unwrap();
        let max_ps_smooth = ps_smooth.trend.iter().zip(&y).map(|(&a, &b)| (a - b).abs()).fold(0.0, f64::max);
        eprintln!("cubic max err: SavGol3={max_sg_err:e}, PSpline(0)={max_ps_exact:e}, PSpline(1e-3)={max_ps_smooth:e}");
        assert!(max_ps_smooth < 1e-3, "PSpline(lambda=1e-3) cubic max err = {max_ps_smooth:e}");
    }

    #[test]
    fn biweight_resists_transits_and_flares() {
        let n = 1200;
        let dt = 0.02;
        let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
        let depth = 0.015;
        let mut seed = 11u64;
        let mut y = Vec::with_capacity(n);
        let mut true_trend = Vec::with_capacity(n);
        for &ti in &t {
            let tr = 1.0 + 0.02 * (std::f64::consts::TAU * ti / 16.0).sin();
            true_trend.push(tr);
            let in_transit = ((ti - 2.0).rem_euclid(4.5)) < 0.16;
            let in_flare = (ti - 7.3).abs() < 0.05 || (ti - 16.8).abs() < 0.04;
            let mut flux = tr * (1.0 + 0.0005 * lcg_norm(&mut seed));
            if in_transit {
                flux -= tr * depth;
            }
            if in_flare {
                flux += tr * 0.08;
            }
            y.push(flux);
        }

        let opt = Options {
            method: Method::Biweight { window: 1.0, cval: 5.0 },
            break_tolerance: 0.0,
            sigma_lower: 3.0,
            sigma_upper: 3.0,
            max_iters: 0,
            min_points: 10,
            edge_cutoff: 0.5,
        };
        let res = detrend(&t, &y, None, &opt).unwrap();
        let in_transit_depths: Vec<f64> = t
            .iter()
            .zip(&res.flattened)
            .filter(|&(&ti, _)| ((ti - 2.0).rem_euclid(4.5)) < 0.16)
            .map(|(_, &f)| 1.0 - f)
            .collect();
        let mean_depth = in_transit_depths.iter().sum::<f64>() / in_transit_depths.len() as f64;
        let rel_distortion = (mean_depth - depth).abs() / depth;
        eprintln!("Biweight depth={mean_depth:.6} (rel={rel_distortion:.4}), rms={} -> {}", res.rms_before, res.rms_after);
        assert!(
            rel_distortion < 0.02,
            "transit depth distorted: got {mean_depth:.6}, want {depth:.6} (rel {rel_distortion:.4})"
        );
        // Evaluate out-of-transit/out-of-flare RMS since max_iters=0 keeps mask=true everywhere.
        let mut oot_sq = 0.0;
        let mut oot_n = 0usize;
        for (i, &ti) in t.iter().enumerate() {
            let in_transit = ((ti - 2.0).rem_euclid(4.5)) < 0.16;
            let in_flare = (ti - 7.3).abs() < 0.05 || (ti - 16.8).abs() < 0.04;
            if !in_transit && !in_flare && res.flattened[i].is_finite() {
                oot_sq += (res.flattened[i] - 1.0).powi(2);
                oot_n += 1;
            }
        }
        let oot_rms = (oot_sq / oot_n as f64).sqrt();
        eprintln!("Biweight OOT rms = {oot_rms:.6} (raw rms = {:.6})", res.rms_before);
        assert!(oot_rms < res.rms_before * 0.05, "oot rms {oot_rms} vs raw {}", res.rms_before);
    }

    #[test]
    fn median_and_trimmed_mean_work_with_outliers() {
        let t: Vec<f64> = (0..100).map(|i| i as f64 * 0.1).collect();
        let mut y = vec![2.0; 100];
        y[20] = 10.0;
        y[50] = 0.1;
        y[80] = 9.0;
        let base = Options {
            method: Method::Median { window: 1.0 },
            break_tolerance: 0.0,
            sigma_lower: f64::INFINITY,
            sigma_upper: f64::INFINITY,
            max_iters: 0,
            min_points: 3,
            edge_cutoff: 0.0,
        };
        let med = detrend(&t, &y, None, &base).unwrap();
        assert!(med.trend.iter().all(|&v| (v - 2.0).abs() < 1e-12));

        let tm = detrend(&t, &y, None, &Options { method: Method::TrimmedMean { window: 1.0, proportion: 0.2 }, ..base })
            .unwrap();
        assert!(tm.trend.iter().all(|&v| (v - 2.0).abs() < 1e-12));
    }

    #[test]
    fn gp_matern32_matches_dense_cholesky_exact() {
        let mut seed = 4242u64;
        let n = 60usize;
        let mut t = Vec::with_capacity(n);
        let mut cur = 0.0;
        for i in 0..n {
            if i == 25 {
                // Multi-day gap.
                cur += 7.5;
            } else if i == 40 {
                // Exact duplicate timestamp!
            } else {
                cur += 0.08 + 0.35 * lcg_rand(&mut seed);
            }
            t.push(cur);
        }
        let y: Vec<f64> = t
            .iter()
            .map(|&ti| 0.04 * (ti * 0.7).sin() + 0.01 * lcg_norm(&mut seed))
            .collect();
        let dy: Vec<f64> = (0..n).map(|_| 0.002 + 0.018 * lcg_rand(&mut seed)).collect();
        let (amp, ls) = (0.05, 1.8);

        let (m_fast, v_fast, ll_fast) = gp_matern32(&t, &y, &dy, amp, ls).unwrap();
        let (m_ref, v_ref, ll_ref) = dense_gp_matern32(&t, &y, &dy, amp, ls);

        let max_m = m_fast.iter().zip(&m_ref).map(|(&a, &b)| (a - b).abs()).fold(0.0, f64::max);
        let max_v = v_fast.iter().zip(&v_ref).map(|(&a, &b)| (a - b).abs()).fold(0.0, f64::max);
        let ll_diff = (ll_fast - ll_ref).abs();
        eprintln!("GP vs dense: max_mean={max_m:e}, max_var={max_v:e}, log_lik_diff={ll_diff:e}");
        assert!(max_m < 1e-10, "GP mean max diff = {max_m:e}");
        assert!(max_v < 1e-10, "GP var max diff = {max_v:e}");
        assert!(ll_diff < 1e-10, "GP log_lik diff = {ll_diff:e} (fast={ll_fast}, ref={ll_ref})");
    }

    #[test]
    fn cbvs_and_sysrem_remove_systematics_and_preserve_transit() {
        let n_stars = 40;
        let n_epochs = 200;
        let mut seed = 999u64;
        let t: Vec<f64> = (0..n_epochs).map(|i| i as f64 * 0.05).collect();
        let sys1: Vec<f64> = t.iter().map(|&ti| (std::f64::consts::TAU * ti / 6.5).sin()).collect();
        let sys2: Vec<f64> = t.iter().map(|&ti| ((ti - 5.0) / 5.0).powi(2) - 0.3).collect();

        let mut flux = vec![vec![0.0; n_epochs]; n_stars];
        let mut err = vec![vec![0.0; n_epochs]; n_stars];
        let transit_depth = 0.008;
        let transit_epochs = |j: usize| (40..46).contains(&j) || (130..136).contains(&j);

        for s in 0..n_stars {
            let a1 = 0.025 * (lcg_rand(&mut seed) * 2.0 - 1.0);
            let a2 = 0.015 * (lcg_rand(&mut seed) * 2.0 - 1.0);
            let base = 1.0 + 0.05 * lcg_rand(&mut seed);
            for j in 0..n_epochs {
                let mut f = base * (1.0 + a1 * sys1[j] + a2 * sys2[j]);
                if s == 0 && transit_epochs(j) {
                    f -= base * transit_depth;
                }
                flux[s][j] = f;
                err[s][j] = 0.0005;
            }
        }
        // Inject NaNs / invalid errors to confirm graceful masking.
        flux[3][17] = f64::NAN;
        flux[7][91] = f64::NAN;
        err[7][91] = -1.0;

        let basis = extract_cbvs(&flux, 2).unwrap();
        assert_eq!(basis.vectors.len(), 2);
        let cbv_res = apply_cbvs(&flux[0], Some(&err[0]), &basis, 1e-12, 3.0, 5).unwrap();
        assert!(
            cbv_res.rms_before / cbv_res.rms_after > 20.0,
            "CBV rms reduction only {:.1}x ({} -> {})",
            cbv_res.rms_before / cbv_res.rms_after,
            cbv_res.rms_before,
            cbv_res.rms_after
        );
        let oot_cbv_rms = (0..n_epochs)
            .filter(|&j| !transit_epochs(j))
            .map(|j| (cbv_res.flattened[j] - 1.0).powi(2))
            .sum::<f64>()
            / (n_epochs - 12) as f64;
        assert!(oot_cbv_rms.sqrt() < 1e-3, "CBV OOT rms = {:e}", oot_cbv_rms.sqrt());
        let cbv_depth = (40..46).chain(130..136).map(|j| 1.0 - cbv_res.flattened[j]).sum::<f64>() / 12.0;
        assert!((cbv_depth - transit_depth).abs() < 5e-4, "CBV depth {cbv_depth} vs {transit_depth}");

        let sr = sysrem(&flux, &err, 2, 100).unwrap();
        assert_eq!(sr.components_a.len(), 2);
        assert_eq!(sr.components_c.len(), 2);
        assert!(sr.corrected[3][17].is_nan());
        assert!(sr.corrected[7][91].is_nan());
        // Compare star 1 (clean, no transit) and star 0 (with transit).
        let star1_med = {
            let mut v = sr.corrected[1].clone();
            median_in_place(&mut v)
        };
        let raw1_med = {
            let mut v = flux[1].clone();
            median_in_place(&mut v)
        };
        let rms1_before = (flux[1].iter().map(|&x| (x / raw1_med - 1.0).powi(2)).sum::<f64>() / n_epochs as f64).sqrt();
        let rms1_after =
            (sr.corrected[1].iter().map(|&x| (x / star1_med - 1.0).powi(2)).sum::<f64>() / n_epochs as f64).sqrt();
        assert!(rms1_before / rms1_after > 20.0, "SysRem reduction only {:.1}x", rms1_before / rms1_after);
        assert!(rms1_after < 1e-3, "SysRem residual rms = {rms1_after:e}");

        let star0_oot_med = {
            let mut v: Vec<f64> = (0..n_epochs).filter(|&j| !transit_epochs(j)).map(|j| sr.corrected[0][j]).collect();
            median_in_place(&mut v)
        };
        let sr_depth = (40..46)
            .chain(130..136)
            .map(|j| 1.0 - sr.corrected[0][j] / star0_oot_med)
            .sum::<f64>()
            / 12.0;
        assert!((sr_depth - transit_depth).abs() < 8e-4, "SysRem depth {sr_depth} vs {transit_depth}");
    }

    #[test]
    fn break_tolerance_isolates_segments_and_edge_cutoff() {
        let mut t = Vec::new();
        let mut y = Vec::new();
        for i in 0..40 {
            t.push(i as f64 * 0.1);
            y.push(1.0);
        }
        for i in 0..40 {
            t.push(20.0 + i as f64 * 0.1);
            y.push(2.0);
        }
        let opt = Options {
            method: Method::Biweight { window: 5.0, cval: 5.0 },
            break_tolerance: 5.0,
            sigma_lower: 3.0,
            sigma_upper: 3.0,
            max_iters: 2,
            min_points: 3,
            edge_cutoff: 0.25,
        };
        let res = detrend(&t, &y, None, &opt).unwrap();
        assert!(res.trend[0].is_nan() && res.trend[39].is_nan());
        assert!(res.trend[40].is_nan() && res.trend[79].is_nan());
        for &val in &res.trend[5..35] {
            assert!((val - 1.0).abs() < 1e-12);
        }
        for &val in &res.trend[45..75] {
            assert!((val - 2.0).abs() < 1e-12);
        }
    }

    #[test]
    fn validation_rejects_bad_inputs() {
        let t = [0.0, 1.0, 2.0, 3.0];
        let y = [1.0, 1.0, 1.0, 1.0];
        let dy = [0.1, 0.1, 0.1, 0.1];
        let good = Options {
            method: Method::Median { window: 1.0 },
            break_tolerance: 0.0,
            sigma_lower: 3.0,
            sigma_upper: 3.0,
            max_iters: 2,
            min_points: 1,
            edge_cutoff: 0.0,
        };
        assert!(detrend(&[0.0, 2.0, 1.0, 3.0], &y, None, &good).is_err());
        assert!(detrend(&t, &y[..3], None, &good).is_err());
        assert!(detrend(&t, &y, Some(&dy[..3]), &good).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::Median { window: 0.0 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::Biweight { window: 1.0, cval: -1.0 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::TrimmedMean { window: 1.0, proportion: 0.5 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::SavGol { window: 1.0, poly_order: 5 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::PSpline { knot_spacing: 0.0, lambda: 1.0 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::PSpline { knot_spacing: 1.0, lambda: -0.1 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { method: Method::GpMatern32 { amp: 0.0, length_scale: 1.0 }, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { sigma_lower: -1.0, ..good }).is_err());
        assert!(detrend(&t, &y, None, &Options { edge_cutoff: -0.1, ..good }).is_err());
        assert!(gp_matern32(&t, &y, &[0.1, 0.0, 0.1, 0.1], 1.0, 1.0).is_err());
        assert!(gp_matern32(&t, &[1.0, f64::NAN, 1.0, 1.0], &dy, 1.0, 1.0).is_err());
        assert!(detrend_batch(&t, &y, None, &[0, 2, 2, 4], &good).is_err());
        assert!(detrend_batch(&t, &y, None, &[1, 4], &good).is_err());
        assert!(detrend_batch(&t, &y, None, &[0, 3], &good).is_err());
    }

    #[test]
    fn detrend_batch_matches_single() {
        let t = [0.0, 0.2, 0.4, 0.6, 0.8, 10.0, 10.2, 10.4, 10.6, 10.8, 11.0];
        let y = [1.0, 1.02, 0.99, 0.95, 1.01, 2.0, 2.04, 1.98, 2.01, 1.99, 2.02];
        let dy = [0.01; 11];
        let offsets = [0, 5, 11];
        let opt = Options {
            method: Method::Biweight { window: 0.6, cval: 5.0 },
            break_tolerance: 0.0,
            sigma_lower: 3.0,
            sigma_upper: 3.0,
            max_iters: 3,
            min_points: 2,
            edge_cutoff: 0.0,
        };
        let batch = detrend_batch(&t, &y, Some(&dy), &offsets, &opt).unwrap();
        assert_eq!(batch.len(), 2);
        for (s, res) in batch.iter().enumerate() {
            let (a, b) = (offsets[s], offsets[s + 1]);
            let single = detrend(&t[a..b], &y[a..b], Some(&dy[a..b]), &opt).unwrap();
            assert_eq!(res.trend, single.trend);
            assert_eq!(res.flattened, single.flattened);
            assert_eq!(res.mask, single.mask);
            assert_eq!(res.rms_before, single.rms_before);
            assert_eq!(res.rms_after, single.rms_after);
        }
    }
}
