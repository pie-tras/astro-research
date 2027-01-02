//! Automated exoplanet transit vetting and iterative multi-planet search.

use anyhow::{Result, ensure};

use crate::bls;
use crate::detrend;
use crate::ffa;

use super::grid::{StellarParams, autoperiod, validate_stellar};
use super::tls::{
    TlsFit, TlsOptions, TransitCandidate, TransitTemplate, compute_sde, median_in_place, refine_tls,
};

/// Rejection reason bits stored in [`TransitVetReport::reasons`].
pub const ODD_EVEN_MISMATCH: u32 = 1 << 0;
pub const SECONDARY_ECLIPSE: u32 = 1 << 1;
pub const V_SHAPED: u32 = 1 << 2;
pub const CENTROID_SHIFT: u32 = 1 << 3;
pub const LOW_TRANSIT_COUNT: u32 = 1 << 4;

pub const REASON_NAMES: [(u32, &str); 5] = [
    (ODD_EVEN_MISMATCH, "odd_even_mismatch"),
    (SECONDARY_ECLIPSE, "secondary_eclipse"),
    (V_SHAPED, "v_shaped"),
    (CENTROID_SHIFT, "centroid_shift"),
    (LOW_TRANSIT_COUNT, "low_transit_count"),
];

/// Comma-separated names of set vetting rejection flags (empty string when `reasons == 0`).
pub fn reason_names(reasons: u32) -> String {
    REASON_NAMES
        .iter()
        .filter(|(bit, _)| reasons & bit != 0)
        .map(|(_, name)| *name)
        .collect::<Vec<_>>()
        .join(",")
}

/// Result of comparing odd- and even-numbered transit depths.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OddEvenReport {
    pub depth_odd: f64,
    pub err_odd: f64,
    pub depth_even: f64,
    pub err_even: f64,
    pub diff_sigma: f64,
    pub pass: bool,
}

/// Result of searching for a secondary eclipse at phase 0.5 (and optionally eccentric phases).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SecondaryReport {
    pub phase: f64,
    pub depth: f64,
    pub depth_err: f64,
    pub snr: f64,
    pub pass: bool,
}

/// Result of comparing a flat-bottomed U-shaped planet template against a grazing V-shaped triangle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShapeReport {
    /// Local transit-window weighted chi-squared of the U-shaped limb-darkened model.
    pub chi2_u: f64,
    /// Local transit-window weighted chi-squared of the V-shaped grazing triangle model.
    pub chi2_v: f64,
    /// `chi2_v - chi2_u` (positive favors a U-shaped planet; negative favors a V-shaped EB).
    pub delta_chi2_uv: f64,
    /// Best-fit trapezoidal flat-bottom fraction `T23 / T14` in `[0.0, 0.9]`.
    pub t23_over_t14: f64,
    pub is_v_shaped: bool,
    pub pass: bool,
}

/// Result of comparing in-transit versus out-of-transit astrometric centroid means.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CentroidReport {
    pub dx: f64,
    pub dy: f64,
    pub shift: f64,
    pub shift_err: f64,
    pub shift_sigma: f64,
    pub pass: bool,
}

/// Aggregated automated vetting outcome for a single refined candidate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransitVetReport {
    pub odd_even: OddEvenReport,
    pub secondary: SecondaryReport,
    pub shape: ShapeReport,
    pub centroid: Option<CentroidReport>,
    pub reasons: u32,
    pub pass: bool,
}

/// Thresholds controlling [`vet_candidate`].
#[derive(Clone, Copy, Debug)]
pub struct VetOptions {
    pub min_transits: usize,
    pub odd_even_max_sigma: f64,
    pub secondary_max_snr: f64,
    pub scan_eccentric: bool,
    pub centroid_max_sigma: f64,
}

impl Default for VetOptions {
    fn default() -> Self {
        Self {
            min_transits: 3,
            odd_even_max_sigma: 3.5,
            secondary_max_snr: 4.5,
            scan_eccentric: true,
            centroid_max_sigma: 3.5,
        }
    }
}

/// Configuration for [`search_multiplanet`].
#[derive(Clone, Copy, Debug)]
pub struct SearchOptions {
    /// Optional detrending configuration applied before the transit search.
    pub detrend: Option<detrend::Options>,
    /// Host-star parameters used for Keplerian `autoperiod` and limb-darkened TLS templates.
    pub stellar: StellarParams,
    /// Minimum required transit count for `autoperiod` (`p_max = baseline / min_transits`).
    pub min_transits: usize,
    /// Maximum number of planets extracted iteratively.
    pub max_planets: usize,
    /// Minimum periodogram SDE required to accept a candidate and continue iterating.
    pub min_sde: f64,
    /// Minimum red-noise-adjusted TLS SNR required to accept a candidate and continue iterating.
    pub min_snr: f64,
    /// Number of separated periodogram peaks forwarded to [`refine_tls`] per iteration.
    pub top_k: usize,
    /// Vetting thresholds applied to each refined candidate.
    pub vet_options: VetOptions,
    /// Force `bls::power_par` even when timestamps are regularly sampled.
    pub force_bls: bool,
}

impl Default for SearchOptions {
    fn default() -> Self {
        Self {
            detrend: None,
            stellar: StellarParams::default(),
            min_transits: 3,
            max_planets: 5,
            min_sde: 7.0,
            min_snr: 7.0,
            top_k: 5,
            vet_options: VetOptions::default(),
            force_bls: false,
        }
    }
}

/// A refined transit detection paired with its automated vetting report.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlanetCandidate {
    pub fit: TlsFit,
    pub vet: TransitVetReport,
}

#[inline]
fn wrapped_dt(ti: f64, t0: f64, period: f64) -> f64 {
    let half_p = 0.5 * period;
    (ti - t0 + half_p).rem_euclid(period) - half_p
}

/// Compare fitted transit depths between odd and even orbital epochs.
pub fn odd_even_test(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    fit: &TlsFit,
    max_sigma: f64,
) -> OddEvenReport {
    let n = t.len().min(y.len()).min(dy.len());
    if n == 0 || !(fit.period > 0.0 && fit.duration > 0.0) {
        return OddEvenReport {
            depth_odd: 0.0,
            err_odd: f64::NAN,
            depth_even: 0.0,
            err_even: f64::NAN,
            diff_sigma: 0.0,
            pass: true,
        };
    }

    let tmpl = TransitTemplate::new(fit.impact_param, fit.u1, fit.u2);
    let half_dur = 0.5 * fit.duration;
    let mut oot_vals = Vec::new();
    let mut all_vals = Vec::new();
    for i in 0..n {
        if !(t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0) {
            continue;
        }
        all_vals.push(y[i]);
        let dt_pri = wrapped_dt(t[i], fit.t0, fit.period).abs();
        let dt_sec = wrapped_dt(t[i], fit.t0 + 0.5 * fit.period, fit.period).abs();
        if dt_pri >= 0.6 * fit.duration && dt_sec >= 0.6 * fit.duration {
            oot_vals.push(y[i]);
        }
    }
    let baseline = if !oot_vals.is_empty() {
        median_in_place(&mut oot_vals)
    } else if !all_vals.is_empty() {
        median_in_place(&mut all_vals)
    } else {
        return OddEvenReport {
            depth_odd: 0.0,
            err_odd: f64::NAN,
            depth_even: 0.0,
            err_even: f64::NAN,
            diff_sigma: 0.0,
            pass: true,
        };
    };

    let (mut num_odd, mut den_odd) = (0.0, 0.0);
    let (mut num_even, mut den_even) = (0.0, 0.0);
    for i in 0..n {
        if !(t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0) {
            continue;
        }
        let dt = wrapped_dt(t[i], fit.t0, fit.period).abs();
        if dt >= half_dur {
            continue;
        }
        let g = tmpl.eval(dt / half_dur);
        if g <= 0.0 {
            continue;
        }
        let w = 1.0 / (dy[i] * dy[i]);
        let wg = w * g;
        let epoch = ((t[i] - fit.t0) / fit.period).round() as i64;
        if epoch.rem_euclid(2) == 1 {
            num_odd += wg * (baseline - y[i]);
            den_odd += wg * g;
        } else {
            num_even += wg * (baseline - y[i]);
            den_even += wg * g;
        }
    }

    if !(den_odd > 0.0 && den_even > 0.0) {
        let d_odd = if den_odd > 0.0 { num_odd / den_odd } else { 0.0 };
        let e_odd = if den_odd > 0.0 { (1.0 / den_odd).sqrt() } else { f64::NAN };
        let d_even = if den_even > 0.0 { num_even / den_even } else { 0.0 };
        let e_even = if den_even > 0.0 { (1.0 / den_even).sqrt() } else { f64::NAN };
        return OddEvenReport {
            depth_odd: d_odd,
            err_odd: e_odd,
            depth_even: d_even,
            err_even: e_even,
            diff_sigma: 0.0,
            pass: true,
        };
    }

    let depth_odd = num_odd / den_odd;
    let err_odd = (1.0 / den_odd).sqrt();
    let depth_even = num_even / den_even;
    let err_even = (1.0 / den_even).sqrt();
    let diff_err = (1.0 / den_odd + 1.0 / den_even).sqrt();
    let diff_sigma = (depth_odd - depth_even).abs() / diff_err;
    let pass = diff_sigma <= max_sigma;

    OddEvenReport { depth_odd, err_odd, depth_even, err_even, diff_sigma, pass }
}

/// Test for a secondary eclipse at orbital phase `0.5` and optionally across eccentric phases
/// in `[0.2, 0.8]` (excluding the primary transit window).
pub fn secondary_eclipse_test(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    fit: &TlsFit,
    scan_eccentric: bool,
    max_snr: f64,
) -> SecondaryReport {
    let n = t.len().min(y.len()).min(dy.len());
    if n == 0 || !(fit.period > 0.0 && fit.duration > 0.0) {
        return SecondaryReport { phase: 0.5, depth: 0.0, depth_err: f64::NAN, snr: 0.0, pass: true };
    }

    let tmpl = TransitTemplate::new(fit.impact_param, fit.u1, fit.u2);
    let half_dur = 0.5 * fit.duration;
    let mut oot_vals = Vec::new();
    let mut w_oot = 0.0;
    for i in 0..n {
        if !(t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0) {
            continue;
        }
        let dt_pri = wrapped_dt(t[i], fit.t0, fit.period).abs();
        let dt_sec = wrapped_dt(t[i], fit.t0 + 0.5 * fit.period, fit.period).abs();
        let out_pri = dt_pri >= 0.6 * fit.duration;
        if out_pri && (scan_eccentric || dt_sec >= 0.6 * fit.duration) {
            oot_vals.push(y[i]);
            w_oot += 1.0 / (dy[i] * dy[i]);
        }
    }
    if oot_vals.is_empty() {
        return SecondaryReport { phase: 0.5, depth: 0.0, depth_err: f64::NAN, snr: 0.0, pass: true };
    }
    let baseline = median_in_place(&mut oot_vals);

    let eval_phase = |phi: f64| -> (f64, f64, f64) {
        let t_sec = fit.t0 + phi * fit.period;
        let (mut num, mut den) = (0.0, 0.0);
        for i in 0..n {
            if !(t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0) {
                continue;
            }
            let dt = wrapped_dt(t[i], t_sec, fit.period).abs();
            if dt >= half_dur {
                continue;
            }
            let g = tmpl.eval(dt / half_dur);
            if g <= 0.0 {
                continue;
            }
            let wg = g / (dy[i] * dy[i]);
            num += wg * (baseline - y[i]);
            den += wg * g;
        }
        if !(den > 0.0 && den.is_finite()) {
            return (0.0, f64::NAN, 0.0);
        }
        let depth = num / den;
        let err = (1.0 / den + if w_oot > 0.0 { 1.0 / w_oot } else { 0.0 }).sqrt();
        let snr = depth / err;
        (depth, err, snr)
    };

    let (d0, e0, s0) = eval_phase(0.5);
    let mut best = SecondaryReport { phase: 0.5, depth: d0, depth_err: e0, snr: s0, pass: s0 <= max_snr };

    if scan_eccentric {
        let dphi = (0.25 * fit.duration / fit.period).clamp(0.005, 0.02);
        let excl = 1.5 * fit.duration;
        let mut phi: f64 = 0.2;
        while phi <= 0.8 + 1e-12 {
            let phi_c = phi.min(0.8);
            let dist_pri = phi_c.min(1.0 - phi_c) * fit.period;
            if dist_pri >= excl {
                let (d, e, s) = eval_phase(phi_c);
                if e.is_finite() && s > best.snr {
                    best = SecondaryReport {
                        phase: phi_c,
                        depth: d,
                        depth_err: e,
                        snr: s,
                        pass: s <= max_snr,
                    };
                }
            }
            phi += dphi;
        }
    }

    best
}

/// Weighted linear fit `y = c - d * g` inside a preselected window, returning `(chi2, depth)`.
fn fit_local_chi2<F>(pts: &[(f64, f64, f64)], half_dur: f64, profile: F) -> (f64, f64)
where
    F: Fn(f64) -> f64,
{
    let (mut sw, mut sy, mut sg, mut sgg, mut sgy) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for &(dt_abs, yi, w) in pts {
        let g = if dt_abs < half_dur { profile(dt_abs / half_dur) } else { 0.0 };
        sw += w;
        sy += w * yi;
        if g > 0.0 {
            let wg = w * g;
            sg += wg;
            sgg += wg * g;
            sgy += wg * yi;
        }
    }
    if !(sw > 0.0) {
        return (0.0, 0.0);
    }
    let mean_y = sy / sw;
    let denom = sw * sgg - sg * sg;
    let (c, d) = if denom > 0.0 && denom.is_finite() {
        let d = ((sg * sy - sw * sgy) / denom).max(0.0);
        let c = (sy + d * sg) / sw;
        (c, d)
    } else {
        (mean_y, 0.0)
    };
    let mut chi2 = 0.0;
    for &(dt_abs, yi, w) in pts {
        let g = if dt_abs < half_dur { profile(dt_abs / half_dur) } else { 0.0 };
        let res = yi - (c - d * g);
        chi2 += w * res * res;
    }
    (chi2, d)
}

/// Compare a flat-bottomed U-shaped limb-darkened transit against a grazing V-shaped triangle
/// and estimate the trapezoidal flat-bottom fraction `T23 / T14`.
pub fn shape_test(t: &[f64], y: &[f64], dy: &[f64], fit: &TlsFit) -> ShapeReport {
    let n = t.len().min(y.len()).min(dy.len());
    if n == 0 || !(fit.period > 0.0 && fit.duration > 0.0) {
        return ShapeReport {
            chi2_u: 0.0,
            chi2_v: 0.0,
            delta_chi2_uv: 0.0,
            t23_over_t14: 0.0,
            is_v_shaped: false,
            pass: true,
        };
    }

    let win = 1.6 * fit.duration;
    let mut pts = Vec::new();
    for i in 0..n {
        if !(t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0) {
            continue;
        }
        let dt_abs = wrapped_dt(t[i], fit.t0, fit.period).abs();
        if dt_abs <= win {
            pts.push((dt_abs, y[i], 1.0 / (dy[i] * dy[i])));
        }
    }
    if pts.len() < 3 {
        return ShapeReport {
            chi2_u: 0.0,
            chi2_v: 0.0,
            delta_chi2_uv: 0.0,
            t23_over_t14: 0.0,
            is_v_shaped: false,
            pass: true,
        };
    }

    // U-shaped planet templates (central / moderate impact parameter with host limb darkening).
    let u_templates = [
        TransitTemplate::new(0.0, fit.u1, fit.u2),
        TransitTemplate::new(0.3, fit.u1, fit.u2),
        TransitTemplate::new(0.5, fit.u1, fit.u2),
    ];
    let dur_scales = [0.85, 1.0, 1.15];

    let mut chi2_u = f64::INFINITY;
    for &ds in &dur_scales {
        let half_d = 0.5 * fit.duration * ds;
        for tmpl in &u_templates {
            let (c2, _) = fit_local_chi2(&pts, half_d, |u| tmpl.eval(u));
            if c2 < chi2_u {
                chi2_u = c2;
            }
        }
    }

    // Pure V-shaped grazing triangle (`g(u) = max(0, 1 - u)`).
    let mut chi2_v = f64::INFINITY;
    for &ds in &dur_scales {
        let half_d = 0.5 * fit.duration * ds;
        let (c2, _) = fit_local_chi2(&pts, half_d, |u| (1.0 - u).max(0.0));
        if c2 < chi2_v {
            chi2_v = c2;
        }
    }

    // Estimate flat-bottom duration ratio T23 / T14 via a trapezoidal grid scan.
    let mut best_trap_chi2 = f64::INFINITY;
    let mut t23_over_t14 = 0.0;
    for &ds in &dur_scales {
        let half_d = 0.5 * fit.duration * ds;
        for k in 0..=9 {
            let frac = k as f64 * 0.1;
            let (c2, _) = fit_local_chi2(&pts, half_d, |u| {
                if u <= frac {
                    1.0
                } else if u < 1.0 {
                    (1.0 - u) / (1.0 - frac)
                } else {
                    0.0
                }
            });
            if c2 < best_trap_chi2 {
                best_trap_chi2 = c2;
                t23_over_t14 = frac;
            }
        }
    }

    let delta_chi2_uv = chi2_v - chi2_u;
    let is_v_shaped = delta_chi2_uv < -4.0 && t23_over_t14 < 0.35;
    ShapeReport { chi2_u, chi2_v, delta_chi2_uv, t23_over_t14, is_v_shaped, pass: !is_v_shaped }
}

/// Compare in-transit and out-of-transit astrometric centroid means to flag blended EBs.
pub fn centroid_shift_test(
    t: &[f64],
    x: &[f64],
    y: &[f64],
    fit: &TlsFit,
    max_sigma: f64,
) -> CentroidReport {
    let n = t.len().min(x.len()).min(y.len());
    if n == 0 || !(fit.period > 0.0 && fit.duration > 0.0) {
        return CentroidReport {
            dx: 0.0,
            dy: 0.0,
            shift: 0.0,
            shift_err: f64::NAN,
            shift_sigma: 0.0,
            pass: true,
        };
    }

    let half_dur = 0.5 * fit.duration;
    let (mut xin, mut yin, mut xout, mut yout) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        if !(t[i].is_finite() && x[i].is_finite() && y[i].is_finite()) {
            continue;
        }
        if wrapped_dt(t[i], fit.t0, fit.period).abs() < half_dur {
            xin.push(x[i]);
            yin.push(y[i]);
        } else {
            xout.push(x[i]);
            yout.push(y[i]);
        }
    }
    if xin.len() < 2 || xout.len() < 2 {
        return CentroidReport {
            dx: 0.0,
            dy: 0.0,
            shift: 0.0,
            shift_err: f64::NAN,
            shift_sigma: 0.0,
            pass: true,
        };
    }

    let mean_var = |vals: &[f64]| -> (f64, f64) {
        let m = vals.iter().sum::<f64>() / vals.len() as f64;
        let v = vals.iter().map(|&val| (val - m).powi(2)).sum::<f64>() / (vals.len() - 1) as f64;
        (m, v / vals.len() as f64)
    };

    let (mx_in, vx_in) = mean_var(&xin);
    let (my_in, vy_in) = mean_var(&yin);
    let (mx_out, vx_out) = mean_var(&xout);
    let (my_out, vy_out) = mean_var(&yout);

    let dx = mx_in - mx_out;
    let dy = my_in - my_out;
    let shift = (dx * dx + dy * dy).sqrt();
    let var_dx = vx_in + vx_out;
    let var_dy = vy_in + vy_out;

    let shift_err = if shift > 0.0 {
        let ux = dx / shift;
        let uy = dy / shift;
        (ux * ux * var_dx + uy * uy * var_dy).sqrt()
    } else {
        (0.5 * (var_dx + var_dy)).sqrt()
    };

    let shift_sigma = if shift == 0.0 {
        0.0
    } else if shift_err > 0.0 && shift_err.is_finite() {
        shift / shift_err
    } else {
        f64::INFINITY
    };

    CentroidReport { dx, dy, shift, shift_err, shift_sigma, pass: shift_sigma <= max_sigma }
}

/// Run the full automated transit vetting battery on a refined [`TlsFit`].
pub fn vet_candidate(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    centroid_xy: Option<(&[f64], &[f64])>,
    fit: &TlsFit,
    opt: &VetOptions,
) -> TransitVetReport {
    let odd_even = odd_even_test(t, y, dy, fit, opt.odd_even_max_sigma);
    let secondary = secondary_eclipse_test(t, y, dy, fit, opt.scan_eccentric, opt.secondary_max_snr);
    let shape = shape_test(t, y, dy, fit);
    let centroid = centroid_xy.map(|(cx, cy)| centroid_shift_test(t, cx, cy, fit, opt.centroid_max_sigma));

    let mut reasons = 0u32;
    if !odd_even.pass {
        reasons |= ODD_EVEN_MISMATCH;
    }
    if !secondary.pass {
        reasons |= SECONDARY_ECLIPSE;
    }
    if !shape.pass {
        reasons |= V_SHAPED;
    }
    if centroid.is_some_and(|c| !c.pass) {
        reasons |= CENTROID_SHIFT;
    }
    if fit.n_transits < opt.min_transits {
        reasons |= LOW_TRANSIT_COUNT;
    }

    TransitVetReport { odd_even, secondary, shape, centroid, reasons, pass: reasons == 0 }
}

/// Return `Some(median_dt)` when timestamps lie on a (possibly gapped) regular cadence grid small
/// enough for `ffa::search_par`.
fn detect_regular_cadence(t: &[f64], baseline: f64) -> Option<f64> {
    if t.len() < 8 {
        return None;
    }
    let mut diffs: Vec<f64> = t.windows(2).map(|w| w[1] - w[0]).filter(|&d| d > 0.0).collect();
    if diffs.len() < 4 {
        return None;
    }
    let dt_med = median_in_place(&mut diffs);
    if !(dt_med.is_finite() && dt_med > 0.0) {
        return None;
    }
    let n_grid = (baseline / dt_med).round() as usize + 1;
    if n_grid > 200_000 {
        return None;
    }
    let on_grid = t
        .windows(2)
        .filter(|w| {
            let d = w[1] - w[0];
            if d <= 0.0 {
                return false;
            }
            let mult = (d / dt_med).round().max(1.0);
            ((d - mult * dt_med).abs() / dt_med) < 0.05
        })
        .count();
    if on_grid as f64 / (t.len() - 1) as f64 >= 0.8 { Some(dt_med) } else { None }
}

/// Run an iterative detrend -> FFA/BLS -> SDE -> TLS -> vet -> mask multi-planet search.
///
/// Stops when no remaining periodogram peak meets `opt.min_sde`, when the refined TLS candidate
/// falls below `opt.min_snr`, or when `opt.max_planets` candidates have been extracted. Confirmed
/// transit windows are masked out (`±1.5 * duration`) before each subsequent iteration.
pub fn search_multiplanet(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    centroid_xy: Option<(&[f64], &[f64])>,
    opt: &SearchOptions,
) -> Result<Vec<PlanetCandidate>> {
    ensure!(t.len() == y.len() && t.len() == dy.len(), "t, y, and dy must have equal length");
    ensure!(t.len() >= 10, "search_multiplanet requires at least 10 points");
    if let Some((cx, cy)) = centroid_xy {
        ensure!(cx.len() == t.len() && cy.len() == t.len(), "centroid arrays must match t length");
    }
    validate_stellar(&opt.stellar)?;
    ensure!(opt.min_transits >= 1, "min_transits must be >= 1");
    ensure!(opt.min_sde.is_finite() && opt.min_snr.is_finite(), "min_sde and min_snr must be finite");

    if opt.max_planets == 0 || opt.top_k == 0 {
        return Ok(Vec::new());
    }

    // Apply optional detrending and build clean working arrays.
    let (mut act_t, mut act_y, mut act_dy, mut act_cx, mut act_cy) = if let Some(dopt) = opt.detrend {
        let det = detrend::detrend(t, y, Some(dy), &dopt)?;
        let mut tc = Vec::with_capacity(t.len());
        let mut yc = Vec::with_capacity(t.len());
        let mut ec = Vec::with_capacity(t.len());
        let mut xc = centroid_xy.map(|_| Vec::with_capacity(t.len()));
        let mut ycc = centroid_xy.map(|_| Vec::with_capacity(t.len()));
        for i in 0..t.len() {
            if t[i].is_finite()
                && det.flattened[i].is_finite()
                && det.trend[i].is_finite()
                && det.trend[i] > 0.0
                && dy[i].is_finite()
                && dy[i] > 0.0
            {
                tc.push(t[i]);
                yc.push(det.flattened[i]);
                ec.push(dy[i] / det.trend[i]);
                if let (Some((x_in, y_in)), Some(xv), Some(yv)) = (centroid_xy, xc.as_mut(), ycc.as_mut()) {
                    xv.push(x_in[i]);
                    yv.push(y_in[i]);
                }
            }
        }
        (tc, yc, ec, xc, ycc)
    } else {
        let mut tc = Vec::with_capacity(t.len());
        let mut yc = Vec::with_capacity(t.len());
        let mut ec = Vec::with_capacity(t.len());
        let mut xc = centroid_xy.map(|_| Vec::with_capacity(t.len()));
        let mut ycc = centroid_xy.map(|_| Vec::with_capacity(t.len()));
        for i in 0..t.len() {
            if t[i].is_finite() && y[i].is_finite() && dy[i].is_finite() && dy[i] > 0.0 {
                tc.push(t[i]);
                yc.push(y[i]);
                ec.push(dy[i]);
                if let (Some((x_in, y_in)), Some(xv), Some(yv)) = (centroid_xy, xc.as_mut(), ycc.as_mut()) {
                    xv.push(x_in[i]);
                    yv.push(y_in[i]);
                }
            }
        }
        (tc, yc, ec, xc, ycc)
    };

    if act_t.len() < 10 {
        return Ok(Vec::new());
    }

    // Ensure ascending timestamp order for cadence detection.
    if act_t.windows(2).any(|w| w[0] > w[1]) {
        let mut idx: Vec<usize> = (0..act_t.len()).collect();
        idx.sort_unstable_by(|&a, &b| act_t[a].total_cmp(&act_t[b]));
        act_t = idx.iter().map(|&i| act_t[i]).collect();
        act_y = idx.iter().map(|&i| act_y[i]).collect();
        act_dy = idx.iter().map(|&i| act_dy[i]).collect();
        if let Some(xv) = act_cx.as_mut() {
            *xv = idx.iter().map(|&i| xv[i]).collect();
        }
        if let Some(yv) = act_cy.as_mut() {
            *yv = idx.iter().map(|&i| yv[i]).collect();
        }
    }

    let tls_opt = TlsOptions { u1: opt.stellar.u1, u2: opt.stellar.u2, ..TlsOptions::default() };
    let mut found = Vec::new();

    for _ in 0..opt.max_planets {
        if act_t.len() < 10 {
            break;
        }
        let Ok(grid) = autoperiod(&act_t, &opt.stellar, opt.min_transits, 1.5) else {
            break;
        };

        let regular_dt = if opt.force_bls {
            None
        } else {
            detect_regular_cadence(&act_t, grid.baseline)
        };

        let durs: Vec<f64> = grid
            .durations
            .iter()
            .copied()
            .filter(|&d| d > 0.0 && d < grid.p_min)
            .collect();
        if durs.is_empty() {
            break;
        }

        let bls_cfg = bls::Config {
            durations: &durs,
            oversample: 8,
            objective: bls::Objective::Snr,
            keep_last_bin: true,
            wrap: true,
        };

        let (periods, powers, bls_fits): (Vec<f64>, Vec<f64>, Option<Vec<bls::BoxFit>>) =
            if let Some(dt) = regular_dt
                && grid.p_min > 3.0 * dt
                && grid.p_max < grid.baseline - 2.0 * dt
            {
                let ffa_cfg = ffa::Config {
                    period_min: grid.p_min,
                    period_max: grid.p_max,
                    durations: &durs,
                    dt: Some(dt),
                    refine_top: opt.top_k,
                };
                match ffa::search_par(&act_t, &act_y, &act_dy, ffa_cfg) {
                    Ok(res) => (res.periods, res.snr, None),
                    Err(_) => {
                        let fits = bls::power_par(&act_t, &act_y, &act_dy, &grid.periods, bls_cfg)
                            .map_err(|e| anyhow::anyhow!("bls::power_par failed: {e}"))?;
                        let pw = fits.iter().map(|f| f.power).collect();
                        (grid.periods.clone(), pw, Some(fits))
                    }
                }
            } else {
                let fits = bls::power_par(&act_t, &act_y, &act_dy, &grid.periods, bls_cfg)
                    .map_err(|e| anyhow::anyhow!("bls::power_par failed: {e}"))?;
                let pw = fits.iter().map(|f| f.power).collect();
                (grid.periods.clone(), pw, Some(fits))
            };

        let (max_sde, sde_series) = compute_sde(&powers);
        if max_sde < opt.min_sde {
            break;
        }

        // Select top-K peaks separated by at least 1.5 frequency resolution elements.
        let mut order: Vec<usize> =
            (0..sde_series.len()).filter(|&i| powers[i].is_finite()).collect();
        order.sort_unstable_by(|&a, &b| sde_series[b].total_cmp(&sde_series[a]));

        let freq_sep = 1.5 / grid.baseline.max(1e-6);
        let mut peak_indices = Vec::with_capacity(opt.top_k);
        for idx in order {
            let f = 1.0 / periods[idx];
            if peak_indices.iter().all(|&j: &usize| (f - 1.0 / periods[j]).abs() > freq_sep) {
                peak_indices.push(idx);
                if peak_indices.len() == opt.top_k {
                    break;
                }
            }
        }
        if peak_indices.is_empty() {
            break;
        }

        let candidates: Vec<TransitCandidate> = if let Some(ref fits) = bls_fits {
            peak_indices
                .iter()
                .filter_map(|&idx| {
                    let f = fits[idx];
                    (f.transit_time.is_finite() && f.duration.is_finite() && f.duration > 0.0)
                        .then_some(TransitCandidate {
                            period: periods[idx],
                            t0: f.transit_time,
                            duration: f.duration,
                        })
                })
                .collect()
        } else {
            let peak_periods: Vec<f64> = peak_indices.iter().map(|&idx| periods[idx]).collect();
            let fits = bls::power(&act_t, &act_y, &act_dy, &peak_periods, bls_cfg)
                .map_err(|e| anyhow::anyhow!("bls::power peak lookup failed: {e}"))?;
            peak_periods
                .iter()
                .zip(fits)
                .filter_map(|(&p, f)| {
                    (f.transit_time.is_finite() && f.duration.is_finite() && f.duration > 0.0)
                        .then_some(TransitCandidate { period: p, t0: f.transit_time, duration: f.duration })
                })
                .collect()
        };
        if candidates.is_empty() {
            break;
        }

        let fit = refine_tls(&act_t, &act_y, &act_dy, &candidates, max_sde, &tls_opt)?;
        if fit.n_transits == 0 || fit.sde < opt.min_sde || fit.snr_red < opt.min_snr {
            break;
        }

        let c_ref = match (act_cx.as_deref(), act_cy.as_deref()) {
            (Some(xv), Some(yv)) => Some((xv, yv)),
            _ => None,
        };
        let vet = vet_candidate(&act_t, &act_y, &act_dy, c_ref, &fit, &opt.vet_options);
        found.push(PlanetCandidate { fit, vet });

        // Mask ±1.5 * duration around every transit of the confirmed candidate.
        let mask_half = 1.5 * fit.duration;
        let mut nt = Vec::with_capacity(act_t.len());
        let mut ny = Vec::with_capacity(act_y.len());
        let mut ndy = Vec::with_capacity(act_dy.len());
        let mut ncx = act_cx.as_ref().map(|v| Vec::with_capacity(v.len()));
        let mut ncy = act_cy.as_ref().map(|v| Vec::with_capacity(v.len()));
        for i in 0..act_t.len() {
            if wrapped_dt(act_t[i], fit.t0, fit.period).abs() > mask_half {
                nt.push(act_t[i]);
                ny.push(act_y[i]);
                ndy.push(act_dy[i]);
                if let (Some(xv), Some(nxv)) = (act_cx.as_ref(), ncx.as_mut()) {
                    nxv.push(xv[i]);
                }
                if let (Some(yv), Some(nyv)) = (act_cy.as_ref(), ncy.as_mut()) {
                    nyv.push(yv[i]);
                }
            }
        }
        if nt.len() == act_t.len() {
            break;
        }
        act_t = nt;
        act_y = ny;
        act_dy = ndy;
        act_cx = ncx;
        act_cy = ncy;
    }

    Ok(found)
}
