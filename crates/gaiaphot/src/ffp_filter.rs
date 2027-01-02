//! Multi-scale Paczyński matched filter for short free-floating planet (FFP) microlensing
//! events, plus multi-band achromaticity and approximate angular source/Einstein radius checks.

use crate::lens;

/// Configuration for the multi-scale symmetric Paczyński matched filter ([`scan_ffp`]).
#[derive(Clone, Copy, Debug)]
pub struct FfpFilterOptions {
    /// Shortest Einstein timescale `t_E` in the log-spaced bank (same units as `t`, typically days).
    pub te_min: f64,
    /// Longest Einstein timescale `t_E` in the log-spaced bank.
    pub te_max: f64,
    /// Number of log-spaced `t_E` scales spanning `[te_min, te_max]`.
    pub n_scales: usize,
    /// Reference impact parameter `u_0` for the symmetric Paczyński template.
    pub u0_ref: f64,
    /// Minimum matched-filter SNR required to pass the pre-filter.
    pub min_snr: f64,
    /// Minimum number of observations supporting the best peak (`K(dt; t_E) >= 0.1 * K(0; t_E)`).
    pub min_points_in_event: usize,
    /// Maximum allowed number of distinct well-separated excursions at `best_te`.
    pub max_distinct_peaks: usize,
}

impl Default for FfpFilterOptions {
    fn default() -> Self {
        Self {
            te_min: 0.02,
            te_max: 100.0,
            n_scales: 24,
            u0_ref: 0.3,
            min_snr: 6.0,
            min_points_in_event: 4,
            max_distinct_peaks: 2,
        }
    }
}

/// Summary of the strongest Paczyński matched-filter excursion in a single-band light curve.
#[derive(Clone, Copy, Debug)]
pub struct FfpScan {
    /// Center time `t_0` of the best matched-filter response.
    pub best_t0: f64,
    /// Einstein timescale `t_E` of the best matched-filter response.
    pub best_te: f64,
    /// Peak matched-filter signal-to-noise ratio.
    pub best_snr: f64,
    /// Number of valid epochs inside the best peak core (`K(dt; best_te) >= 0.1 * K(0; best_te)`).
    pub n_in_event: usize,
    /// Number of well-separated peaks (`|dt| > 4 * best_te`) passing `snr > 0.5 * best_snr` and `snr >= 0.75 * min_snr`.
    pub n_distinct_peaks: usize,
    /// Whether the excursion clears SNR, point-count, and non-repetition cuts.
    pub passes_prefilter: bool,
}

impl FfpScan {
    fn empty() -> Self {
        Self {
            best_t0: f64::NAN,
            best_te: f64::NAN,
            best_snr: 0.0,
            n_in_event: 0,
            n_distinct_peaks: 0,
            passes_prefilter: false,
        }
    }
}

/// Configuration for multi-band achromaticity checking ([`check_achromaticity`]).
#[derive(Clone, Copy, Debug)]
pub struct AchromaticOptions {
    /// Half-width of the in-event window in units of `t_E` (`|t - t0| <= event_half_width_te * te`).
    pub event_half_width_te: f64,
    /// Maximum allowed spread across per-band amplitude scales `alpha_b` (or `|alpha_0 - 1|` for one band).
    pub max_ratio_diff: f64,
    /// Maximum allowed reduced chi-squared of the achromatic (`alpha_b = 1`) model inside the event window.
    pub max_band_chi2_red: f64,
    /// Maximum allowed deviation `|alpha_b - 1| / err_alpha_b` in any band.
    pub max_scale_sigma: f64,
}

impl Default for AchromaticOptions {
    fn default() -> Self {
        Self {
            event_half_width_te: 2.5,
            max_ratio_diff: 0.35,
            max_band_chi2_red: 3.0,
            max_scale_sigma: 4.0,
        }
    }
}

/// Per-band achromaticity diagnostics and approximate angular source / Einstein radius estimates.
#[derive(Clone, Debug)]
pub struct AchromaticReport {
    /// True when at least one band is evaluable and all achromaticity thresholds pass.
    pub is_achromatic: bool,
    /// Optimal excess-flux scale `alpha_b` per input band (`1.0` for ideal achromatic microlensing).
    pub band_scales: Vec<f64>,
    /// Formal 1-sigma uncertainty on `alpha_b` per band.
    pub band_scale_errs: Vec<f64>,
    /// Reduced chi-squared of the fixed `alpha_b = 1` achromatic model inside the event window.
    pub band_chi2_red: Vec<f64>,
    /// Spread across valid `alpha_b` values (`max - min` for `>= 2` bands, `|alpha_0 - 1|` for 1 band).
    pub max_ratio_diff: f64,
    /// Maximum `|alpha_b - 1| / err_alpha_b` across valid bands.
    pub max_scale_sigma: f64,
    /// Unextincted AB source color `-2.5 * log10(F_{S,blue} / F_{S,red})` when a recognized pair is present.
    pub source_color_ab: Option<f64>,
    /// Approximate angular source radius `theta_*` in microarcseconds, assuming calibrated `uJy` fluxes
    /// and negligible extinction (using the AB color-surface-brightness scaling in [`COLOR_RELATIONS`]).
    pub theta_star_uas: Option<f64>,
    /// Angular Einstein radius `theta_E = (theta_* / rho) * 1e-3` in milliarcseconds when `report.disc` has `rho > 0`.
    pub theta_e_mas: Option<f64>,
}

/// Approximate dwarf/giant color-surface-brightness relations calibrated for AB flux density in `uJy`:
/// `log10(2 * theta_* [mas]) = a0 + a1 * (m_blue - m_red) - 0.2 * m_red`, where
/// `m_AB = photdata::AB_UJY - 2.5 * log10(F_uJy)`.
///
/// Pairs are ordered by preference (Roman NIR first, then Gaia optical). These coefficients are
/// approximate unextincted scalings derived from Kervella et al. (2004) / Boyajian et al. (2014)
/// anchor points (G2V through M0V / K1III) converted to AB magnitudes; real Galactic bulge fields
/// require extinction correction (`E(B-V)`, `A_red`) and calibrated zero points before treating
/// `theta_star_uas` or `theta_e_mas` as precision measurements.
const COLOR_RELATIONS: [(&str, &str, f64, f64); 6] = [
    ("F087", "F146", 0.961, 0.320),
    ("F146", "F213", 1.150, 0.400),
    ("F087", "F213", 1.122, 0.227),
    ("BP", "RP", 0.700, 0.352),
    ("G", "RP", 0.707, 0.640),
    ("BP", "G", 0.688, 1.030),
];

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

/// Symmetric Paczyński excess magnification kernel `K(dt; te) = A(sqrt(u0^2 + (dt / te)^2)) - 1`.
#[inline]
fn kernel(dt: f64, te: f64, u0: f64) -> f64 {
    let u = u0.hypot(dt / te).max(1e-12);
    lens::point(u) - 1.0
}

/// Compute median flux of points outside `|t - t0| <= 3 * te`, falling back to `global_med` when fewer
/// than 5 outside points exist.
fn outside_baseline(
    y: &[f64],
    lo3: usize,
    hi3: usize,
    global_med: f64,
    scratch: &mut Vec<f64>,
) -> f64 {
    let n_out = lo3 + (y.len() - hi3);
    if n_out < 5 {
        return global_med;
    }
    scratch.clear();
    scratch.extend_from_slice(&y[..lo3]);
    scratch.extend_from_slice(&y[hi3..]);
    median_in_place(scratch)
}

/// Scan a single-band light curve with a log-spaced bank of symmetric Paczyński matched filters.
///
/// Invalid points (non-finite `t`/`y`/`dy` or `dy <= 0`) are ignored and unsorted curves are sorted
/// by time. Weights are scaled by the minimum positive error to prevent overflow or underflow at
/// arbitrary flux units. At each scale `t_E`, trial centers step at `0.25 * t_E` (jumping across
/// empty gaps with fewer than two points inside `±4 * t_E`).
pub fn scan_ffp(t: &[f64], y: &[f64], dy: &[f64], opt: &FfpFilterOptions) -> FfpScan {
    let raw_n = t.len().min(y.len()).min(dy.len());
    if raw_n < 2
        || opt.n_scales == 0
        || !(opt.te_min > 0.0 && opt.te_min.is_finite())
        || !(opt.te_max >= opt.te_min && opt.te_max.is_finite())
        || !(opt.u0_ref > 0.0 && opt.u0_ref.is_finite())
    {
        return FfpScan::empty();
    }

    let mut ts = Vec::with_capacity(raw_n);
    let mut ys = Vec::with_capacity(raw_n);
    let mut dys = Vec::with_capacity(raw_n);
    let mut sorted = true;
    let mut prev_t = f64::NEG_INFINITY;
    let mut min_err = f64::INFINITY;
    for i in 0..raw_n {
        let (ti, yi, ei) = (t[i], y[i], dy[i]);
        if ti.is_finite() && yi.is_finite() && ei.is_finite() && ei > 0.0 {
            if ti < prev_t {
                sorted = false;
            }
            prev_t = ti;
            min_err = min_err.min(ei);
            ts.push(ti);
            ys.push(yi);
            dys.push(ei);
        }
    }
    let n = ts.len();
    if n < 2 || !(min_err > 0.0 && min_err.is_finite()) {
        return FfpScan::empty();
    }
    if !sorted {
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_unstable_by(|&a, &b| ts[a].total_cmp(&ts[b]));
        let ts_s: Vec<f64> = order.iter().map(|&i| ts[i]).collect();
        let ys_s: Vec<f64> = order.iter().map(|&i| ys[i]).collect();
        let dys_s: Vec<f64> = order.iter().map(|&i| dys[i]).collect();
        ts = ts_s;
        ys = ys_s;
        dys = dys_s;
    }

    let ws: Vec<f64> = dys
        .iter()
        .map(|&e| {
            let rel = e / min_err;
            1.0 / (rel * rel)
        })
        .collect();

    let mut med_scratch = ys.clone();
    let global_med = median_in_place(&mut med_scratch);

    let t_first = ts[0];
    let t_last = ts[n - 1];
    let span = t_last - t_first;
    if !(span >= 0.0 && span.is_finite()) {
        return FfpScan::empty();
    }

    let mut best_t0 = f64::NAN;
    let mut best_te = f64::NAN;
    let mut best_snr = f64::NEG_INFINITY;
    let mut best_profile: Vec<(f64, f64)> = Vec::new();
    let mut cur_profile: Vec<(f64, f64)> = Vec::new();
    let exact_fast_gate = (0.3 * opt.min_snr).clamp(0.0, 2.0);

    for s in 0..opt.n_scales {
        let te = if opt.n_scales == 1 || opt.te_max == opt.te_min {
            opt.te_min
        } else {
            let frac = s as f64 / (opt.n_scales - 1) as f64;
            opt.te_min * (opt.te_max / opt.te_min).powf(frac)
        };
        let half4 = 4.0 * te;
        let half3 = 3.0 * te;
        let step = 0.25 * te;
        if !(step > 0.0 && step.is_finite()) {
            continue;
        }
        // Cap centers only on very long spans when points remain contiguous; sparse gaps jump automatically.
        let mut lo4 = 0usize;
        let mut hi4 = 0usize;
        let mut lo3 = 0usize;
        let mut hi3 = 0usize;
        let mut t0 = t_first;
        let mut scale_best = f64::NEG_INFINITY;
        let mut scale_best_t0 = f64::NAN;
        cur_profile.clear();

        while t0 <= t_last {
            let win4_lo = t0 - half4;
            let win4_hi = t0 + half4;
            while lo4 < n && ts[lo4] < win4_lo {
                lo4 += 1;
            }
            while hi4 < n && ts[hi4] <= win4_hi {
                hi4 += 1;
            }
            if hi4.saturating_sub(lo4) < 2 {
                if hi4 >= n {
                    break;
                }
                // Fewer than two points lie in this window; jump to the next point's leading edge.
                t0 = (ts[hi4] - half4).max(t0 + step);
                continue;
            }
            let win3_lo = t0 - half3;
            let win3_hi = t0 + half3;
            while lo3 < n && ts[lo3] < win3_lo {
                lo3 += 1;
            }
            while hi3 < n && ts[hi3] <= win3_hi {
                hi3 += 1;
            }

            // Two-pointer window accumulation using scaled weights:
            // SNR = sum(w_s * K * (y - f0)) / (min_err * sqrt(sum(w_s * K^2))).
            let mut skk = 0.0;
            let mut sky = 0.0;
            let mut sk = 0.0;
            for i in lo4..hi4 {
                let k = kernel(ts[i] - t0, te, opt.u0_ref);
                let wk = ws[i] * k;
                skk += wk * k;
                sk += wk;
                sky += wk * (ys[i] - global_med);
            }
            if skk > 0.0 && skk.is_finite() {
                let denom = min_err * skk.sqrt();
                let snr_fast = sky / denom;
                let large_frac = (hi3.saturating_sub(lo3)) * 10 >= n;
                let snr = if n <= 256 || large_frac || snr_fast >= exact_fast_gate {
                    let f0 = outside_baseline(&ys, lo3, hi3, global_med, &mut med_scratch);
                    let num = sky + sk * (global_med - f0);
                    num / denom
                } else {
                    snr_fast
                };
                if snr.is_finite() {
                    cur_profile.push((t0, snr));
                    if snr > scale_best {
                        scale_best = snr;
                        scale_best_t0 = t0;
                    }
                }
            }

            t0 += step;
        }

        if scale_best > best_snr {
            best_snr = scale_best;
            best_t0 = scale_best_t0;
            best_te = te;
            std::mem::swap(&mut best_profile, &mut cur_profile);
        }
    }

    if !best_snr.is_finite() || !best_t0.is_finite() || !(best_te > 0.0) {
        return FfpScan::empty();
    }

    // Count valid epochs inside the core of the best template (`K >= 0.1 * K_peak`).
    let k_thresh = 0.1 * kernel(0.0, best_te, opt.u0_ref);
    let n_in_event = ts.iter().filter(|&&ti| kernel(ti - best_t0, best_te, opt.u0_ref) >= k_thresh).count();

    // Greedy non-maximum suppression at `best_te` to count distinct well-separated excursions.
    let mut peaks: Vec<(f64, f64)> = best_profile
        .iter()
        .copied()
        .filter(|&(_, snr)| snr > 0.5 * best_snr && snr >= 0.75 * opt.min_snr)
        .collect();
    peaks.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));

    let sep = 4.0 * best_te;
    let mut accepted: Vec<f64> = Vec::new();
    for (pt0, _) in peaks {
        if accepted.iter().all(|&other| (pt0 - other).abs() > sep) {
            accepted.push(pt0);
        }
    }
    let n_distinct_peaks = accepted.len();

    let passes_prefilter = best_snr >= opt.min_snr
        && n_in_event >= opt.min_points_in_event
        && n_distinct_peaks <= opt.max_distinct_peaks;

    FfpScan {
        best_t0,
        best_te,
        best_snr,
        n_in_event,
        n_distinct_peaks,
        passes_prefilter,
    }
}

/// Check whether a multi-band microlensing fit is achromatic across bands and estimate approximate
/// unextincted source color, angular source radius `theta_*` (`uas`), and Einstein radius `theta_E` (`mas`).
///
/// Uses `report.disc.as_ref().unwrap_or(&report.point)` and fits the per-band amplitude scale
/// `alpha_b` in `f - (F_S + F_B) = alpha_b * F_S * (A(t) - 1)` within `|t - t0| <= event_half_width_te * te`.
/// True achromatic microlensing yields `alpha_b ≈ 1.0` in all bands, whereas chromatic flares diverge.
pub fn check_achromaticity(
    bands: &[lens::Band<'_>],
    band_names: &[&str],
    report: &lens::Report,
    opt: &AchromaticOptions,
) -> AchromaticReport {
    let fit = report.disc.as_ref().unwrap_or(&report.point);
    let rho = fit.rho.unwrap_or(0.0);
    let n_bands = bands.len();
    let mut band_scales = Vec::with_capacity(n_bands);
    let mut band_scale_errs = Vec::with_capacity(n_bands);
    let mut band_chi2_red = Vec::with_capacity(n_bands);
    let half_w = opt.event_half_width_te * fit.te;

    for (b_idx, band) in bands.iter().enumerate() {
        let fs = fit.source_flux.get(b_idx).copied().unwrap_or(0.0);
        let fb = fit.blend_flux.get(b_idx).copied().unwrap_or(0.0);
        let len = band.time.len().min(band.flux.len()).min(band.err.len());
        if !(fs > 0.0 && fs.is_finite() && fb.is_finite() && fit.t0.is_finite() && fit.te > 0.0 && fit.te.is_finite() && half_w > 0.0) {
            band_scales.push(f64::NAN);
            band_scale_errs.push(f64::NAN);
            band_chi2_red.push(f64::NAN);
            continue;
        }

        let mut min_err = f64::INFINITY;
        for i in 0..len {
            let (ti, fi, ei) = (band.time[i], band.flux[i], band.err[i]);
            if ti.is_finite() && fi.is_finite() && ei.is_finite() && ei > 0.0 && (ti - fit.t0).abs() <= half_w {
                min_err = min_err.min(ei);
            }
        }
        if !(min_err > 0.0 && min_err.is_finite()) {
            band_scales.push(f64::NAN);
            band_scale_errs.push(f64::NAN);
            band_chi2_red.push(f64::NAN);
            continue;
        }

        let mut smm = 0.0;
        let mut smr = 0.0;
        let mut chi2 = 0.0;
        let mut n_in = 0usize;
        for i in 0..len {
            let (ti, fi, ei) = (band.time[i], band.flux[i], band.err[i]);
            if !(ti.is_finite() && fi.is_finite() && ei.is_finite() && ei > 0.0 && (ti - fit.t0).abs() <= half_w) {
                continue;
            }
            let u = fit.u0.hypot((ti - fit.t0) / fit.te).max(1e-12);
            let m = fs * (lens::magnification(u, rho, 0.0) - 1.0);
            let r = fi - (fs + fb);
            if !(m.is_finite() && r.is_finite()) {
                continue;
            }
            let rel = ei / min_err;
            let w = 1.0 / (rel * rel);
            smm += w * m * m;
            smr += w * m * r;
            let z = (r - m) / ei;
            chi2 += z * z;
            n_in += 1;
        }

        if n_in == 0 || !(smm > 0.0 && smm.is_finite()) {
            band_scales.push(f64::NAN);
            band_scale_errs.push(f64::NAN);
            band_chi2_red.push(f64::NAN);
            continue;
        }
        let alpha = smr / smm;
        let alpha_err = min_err / smm.sqrt();
        band_scales.push(alpha);
        band_scale_errs.push(alpha_err);
        band_chi2_red.push(chi2 / n_in as f64);
    }

    let valid: Vec<usize> = (0..n_bands)
        .filter(|&i| band_scales[i].is_finite() && band_scale_errs[i] > 0.0 && band_scale_errs[i].is_finite() && band_chi2_red[i].is_finite())
        .collect();

    let (max_ratio_diff, max_scale_sigma, is_achromatic) = if valid.is_empty() {
        (f64::NAN, f64::NAN, false)
    } else {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let mut max_sigma = 0.0f64;
        let mut max_chi2 = 0.0f64;
        for &i in &valid {
            let a = band_scales[i];
            lo = lo.min(a);
            hi = hi.max(a);
            max_sigma = max_sigma.max((a - 1.0).abs() / band_scale_errs[i]);
            max_chi2 = max_chi2.max(band_chi2_red[i]);
        }
        let ratio_diff = if valid.len() >= 2 { hi - lo } else { (band_scales[valid[0]] - 1.0).abs() };
        let ok = ratio_diff <= opt.max_ratio_diff && max_chi2 <= opt.max_band_chi2_red && max_sigma <= opt.max_scale_sigma;
        (ratio_diff, max_sigma, ok)
    };

    let (source_color_ab, theta_star_uas) = estimate_source_radius(band_names, &fit.source_flux);
    let theta_e_mas = match (theta_star_uas, report.disc.as_ref().and_then(|d| d.rho)) {
        (Some(ts), Some(r)) if r > 0.0 && r.is_finite() => {
            let te_mas = (ts / r) * 1e-3;
            te_mas.is_finite().then_some(te_mas)
        }
        _ => None,
    };

    AchromaticReport {
        is_achromatic,
        band_scales,
        band_scale_errs,
        band_chi2_red,
        max_ratio_diff,
        max_scale_sigma,
        source_color_ab,
        theta_star_uas,
        theta_e_mas,
    }
}

fn estimate_source_radius(band_names: &[&str], source_flux: &[f64]) -> (Option<f64>, Option<f64>) {
    let find = |target: &str| -> Option<f64> {
        let idx = band_names.iter().position(|n| n.eq_ignore_ascii_case(target))?;
        let f = source_flux.get(idx).copied()?;
        (f > 0.0 && f.is_finite()).then_some(f)
    };
    for (blue, red, a0, a1) in COLOR_RELATIONS {
        if let (Some(fb), Some(fr)) = (find(blue), find(red)) {
            let color_ab = -2.5 * (fb / fr).log10();
            let m_red = photdata::AB_UJY - 2.5 * fr.log10();
            let log_theta_ld_mas = a0 + a1 * color_ab - 0.2 * m_red;
            let theta_star_uas = 500.0 * 10.0f64.powf(log_theta_ld_mas);
            return (
                color_ab.is_finite().then_some(color_ab),
                (theta_star_uas.is_finite() && theta_star_uas > 0.0).then_some(theta_star_uas),
            );
        }
    }
    (None, None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::TAU;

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

    #[test]
    fn scan_ffp_is_scale_invariant_and_handles_unsorted_inputs() {
        let mut rng = Rng::new(11);
        let dt = 12.1 / 1440.0;
        let t: Vec<f64> = (0..1200).map(|i| 100.0 + i as f64 * dt).collect();
        let (t0, te, u0) = (105.0, 0.08, 0.3);
        let y: Vec<f64> = t
            .iter()
            .map(|&ti| 100.0 + 1.5 * kernel(ti - t0, te, u0) + 0.5 * rng.normal())
            .collect();
        let dy = vec![0.5; t.len()];
        let opt = FfpFilterOptions::default();

        let base = scan_ffp(&t, &y, &dy, &opt);
        assert!(base.passes_prefilter, "base={base:?}");

        // Extreme flux scaling must produce identical SNR.
        for factor in [1e-12, 1e12] {
            let ys: Vec<f64> = y.iter().map(|v| v * factor).collect();
            let dys: Vec<f64> = dy.iter().map(|v| v * factor).collect();
            let scaled = scan_ffp(&t, &ys, &dys, &opt);
            assert!((scaled.best_snr - base.best_snr).abs() < 1e-9, "factor={factor} scaled={scaled:?} base={base:?}");
        }

        // Reversed input order with NaN entries must produce identical output.
        let mut tr: Vec<f64> = t.iter().rev().copied().collect();
        let mut yr: Vec<f64> = y.iter().rev().copied().collect();
        let mut dyr: Vec<f64> = dy.iter().rev().copied().collect();
        tr.push(104.0);
        yr.push(f64::NAN);
        dyr.push(0.5);
        tr.push(104.1);
        yr.push(100.0);
        dyr.push(0.0);
        let rev = scan_ffp(&tr, &yr, &dyr, &opt);
        assert!((rev.best_snr - base.best_snr).abs() < 1e-12);
        assert_eq!(rev.best_t0, base.best_t0);
        assert_eq!(rev.best_te, base.best_te);
        assert_eq!(rev.n_distinct_peaks, base.n_distinct_peaks);
    }

    #[test]
    fn angular_source_radius_matches_solar_anchor_at_8kpc() {
        // G2V star at 8 kpc: true theta_* ≈ 0.58 uas, F146_AB ≈ 19.24 (73.1 uJy), F087_AB ≈ 19.09 (84.0 uJy).
        let (color, theta_star) = estimate_source_radius(&["F087", "F146"], &[84.0, 73.1]);
        let color = color.unwrap();
        let theta_star = theta_star.unwrap();
        assert!((color - (-0.151)).abs() < 0.01, "color={color}");
        assert!((theta_star - 0.581).abs() < 0.03, "theta_star={theta_star}");
    }

    #[test]
    fn scan_ffp_empty_and_degenerate_inputs_do_not_panic() {
        let opt = FfpFilterOptions::default();
        assert!(!scan_ffp(&[], &[], &[], &opt).passes_prefilter);
        assert!(!scan_ffp(&[1.0], &[1.0], &[0.1], &opt).passes_prefilter);
        assert!(!scan_ffp(&[1.0, 2.0], &[1.0, 1.0], &[0.0, -1.0], &opt).passes_prefilter);
    }
}
