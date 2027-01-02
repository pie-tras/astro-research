//! Physically-motivated Keplerian period and duration grid construction for transit searches.

use anyhow::{Result, ensure};
use std::f64::consts::PI;

/// IAU 2015 nominal solar mass parameter `G * M_sun` in `m^3 s^-2`.
const GM_SUN: f64 = 1.327_124_4e20;
/// IAU 2015 nominal solar radius `R_sun` in `m`.
const R_SUN: f64 = 6.957e8;
/// Seconds in one Julian day.
const SEC_PER_DAY: f64 = 86_400.0;
/// Minimum semi-major axis in stellar radii (Roche limit proxy).
const ROCHE_A_OVER_R: f64 = 3.0;
/// Upper cap on auto-generated period count so downstream searches remain fast.
const MAX_AUTO_PERIODS: usize = 25_000;
/// Upper cap on auto-generated duration count.
const MAX_AUTO_DURATIONS: usize = 16;

/// Host-star mass, radius, and quadratic limb-darkening parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StellarParams {
    /// Stellar mass in solar masses (`M_sun`).
    pub mass_solar: f64,
    /// Stellar radius in solar radii (`R_sun`).
    pub radius_solar: f64,
    /// Linear quadratic limb-darkening coefficient `u1`.
    pub u1: f64,
    /// Quadratic limb-darkening coefficient `u2`.
    pub u2: f64,
}

impl Default for StellarParams {
    fn default() -> Self {
        Self { mass_solar: 1.0, radius_solar: 1.0, u1: 0.3, u2: 0.2 }
    }
}

/// Keplerian trial period and duration grids returned by [`autoperiod`].
#[derive(Clone, Debug)]
pub struct TransitGrid {
    /// Trial orbital periods in ascending order (days).
    pub periods: Vec<f64>,
    /// Trial transit durations spanning `[0.5 * T14_min, 2.0 * T14_max]` (clamped below `p_min`).
    pub durations: Vec<f64>,
    /// Expected central (`b = 0`) transit duration `T14` at each period in `periods` (days).
    pub t14_of_period: Vec<f64>,
    /// Shortest trial period (days).
    pub p_min: f64,
    /// Longest trial period (days).
    pub p_max: f64,
    /// Total time baseline `t_max - t_min` (days).
    pub baseline: f64,
}

/// Validate stellar mass, radius, and quadratic limb-darkening coefficients.
pub(crate) fn validate_stellar(stellar: &StellarParams) -> Result<()> {
    ensure!(
        stellar.mass_solar.is_finite() && stellar.mass_solar > 0.0,
        "stellar mass_solar must be finite and positive"
    );
    ensure!(
        stellar.radius_solar.is_finite() && stellar.radius_solar > 0.0,
        "stellar radius_solar must be finite and positive"
    );
    validate_limb_darkening(stellar.u1, stellar.u2)
}

/// Validate quadratic limb-darkening coefficients so disk flux is positive and `I(0) >= 0`.
pub(crate) fn validate_limb_darkening(u1: f64, u2: f64) -> Result<()> {
    ensure!(u1.is_finite() && u2.is_finite(), "limb-darkening coefficients must be finite");
    ensure!(u1 + u2 <= 1.0, "quadratic limb darkening requires u1 + u2 <= 1.0 (got {})", u1 + u2);
    let f0_norm = 1.0 - u1 / 3.0 - u2 / 6.0;
    ensure!(f0_norm > 0.0, "quadratic limb-darkening total flux must be positive");
    Ok(())
}

/// Scaled semi-major axis `a / R_*` for a circular Keplerian orbit of period `period_days`.
#[inline]
pub(crate) fn semi_major_axis_over_rstar(period_days: f64, stellar: &StellarParams) -> f64 {
    let p_sec = period_days * SEC_PER_DAY;
    let a_m = (GM_SUN * stellar.mass_solar * p_sec * p_sec / (4.0 * PI * PI)).cbrt();
    a_m / (stellar.radius_solar * R_SUN)
}

/// Keplerian orbital period (days) at a given scaled semi-major axis `a / R_*`.
#[inline]
fn period_at_a_over_rstar(a_over_r: f64, stellar: &StellarParams) -> f64 {
    let a_m = a_over_r * stellar.radius_solar * R_SUN;
    let p_sec = 2.0 * PI * (a_m * a_m * a_m / (GM_SUN * stellar.mass_solar)).sqrt();
    p_sec / SEC_PER_DAY
}

/// Exact circular Keplerian transit duration `T14` (days) in the small-planet (`R_p << R_*`) limit.
///
/// Uses `cos(i) = b / (a / R_*)` and `T14 = (P / pi) * asin(sqrt(1 - b^2) / ((a / R_*) * sin(i)))`.
/// Returns `0.0` for non-positive/non-finite inputs, `impact_param` outside `[0.0, 1.0)`, or orbits
/// inside the stellar radius (`a / R_* <= 1.0`).
pub fn transit_duration_days(period_days: f64, stellar: &StellarParams, impact_param: f64) -> f64 {
    if !(period_days.is_finite()
        && period_days > 0.0
        && stellar.mass_solar.is_finite()
        && stellar.mass_solar > 0.0
        && stellar.radius_solar.is_finite()
        && stellar.radius_solar > 0.0
        && impact_param.is_finite()
        && (0.0..1.0).contains(&impact_param))
    {
        return 0.0;
    }
    let a_over_r = semi_major_axis_over_rstar(period_days, stellar);
    if !(a_over_r.is_finite() && a_over_r > 1.0) {
        return 0.0;
    }
    let cos_i = impact_param / a_over_r;
    let sin_i = (1.0 - cos_i * cos_i).max(0.0).sqrt();
    if !(sin_i > 0.0) {
        return 0.0;
    }
    let arg = ((1.0 - impact_param * impact_param).max(0.0).sqrt() / (a_over_r * sin_i)).min(1.0);
    (period_days / PI) * arg.asin()
}

/// Compute the coherence-preserving adaptive frequency step at period `p`.
#[inline]
fn delta_freq(p: f64, stellar: &StellarParams, baseline: f64, oversample: f64) -> f64 {
    let t14 = transit_duration_days(p, stellar, 0.0);
    t14 / (oversample * PI * baseline * p)
}

/// Build an adaptive Keplerian period and duration grid from timestamps `t` (in days).
///
/// Sets `p_min` from the Roche limit (`a / R_* = 3.0`) and `p_max = baseline / min_transits`.
/// Frequencies are spaced adaptively with `df = T14(P) / (oversample * pi * baseline * P)`
/// (rescaled proportionally if the natural count would exceed `25_000` to keep searches fast).
pub fn autoperiod(
    t: &[f64],
    stellar: &StellarParams,
    min_transits: usize,
    oversample: f64,
) -> Result<TransitGrid> {
    ensure!(t.len() >= 2, "autoperiod requires at least 2 timestamps");
    ensure!(t.iter().all(|v| v.is_finite()), "timestamps must be finite");
    validate_stellar(stellar)?;
    ensure!(min_transits >= 1, "min_transits must be >= 1");
    ensure!(oversample.is_finite() && oversample > 0.0, "oversample must be finite and positive");

    let (t_min, t_max) =
        t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    let baseline = t_max - t_min;
    ensure!(baseline.is_finite() && baseline > 0.0, "time baseline must be positive");

    let p_min = period_at_a_over_rstar(ROCHE_A_OVER_R, stellar);
    let p_max = baseline / min_transits as f64;
    ensure!(
        p_min.is_finite() && p_max.is_finite() && p_max > p_min,
        "baseline ({baseline:.3} d) too short for min_transits={min_transits} and Roche p_min={p_min:.3} d"
    );

    let f_min = 1.0 / p_max;
    let f_max = 1.0 / p_min;

    // Estimate the natural adaptive step count via midpoint integration in frequency space so we
    // can rescale oversample cleanly if the count would exceed MAX_AUTO_PERIODS.
    const N_QUAD: usize = 256;
    let h = (f_max - f_min) / N_QUAD as f64;
    let mut natural_steps = 0.0;
    for i in 0..N_QUAD {
        let f_mid = f_min + (i as f64 + 0.5) * h;
        let p_mid = 1.0 / f_mid;
        let df = delta_freq(p_mid, stellar, baseline, oversample);
        if df > 0.0 && df.is_finite() {
            natural_steps += h / df;
        }
    }
    let eff_oversample = if natural_steps > (MAX_AUTO_PERIODS - 1) as f64 {
        oversample * ((MAX_AUTO_PERIODS - 1) as f64 / natural_steps)
    } else {
        oversample
    };

    // Walk descending in frequency (ascending in period) so periods are strictly ordered.
    let mut periods = Vec::with_capacity((natural_steps.ceil() as usize + 2).min(MAX_AUTO_PERIODS));
    let mut f = f_max;
    periods.push(p_min);
    while periods.len() + 1 < MAX_AUTO_PERIODS {
        let p = 1.0 / f;
        let df = delta_freq(p, stellar, baseline, eff_oversample);
        if !(df > 0.0 && df.is_finite()) {
            break;
        }
        let next_f = f - df;
        if next_f <= f_min {
            break;
        }
        periods.push(1.0 / next_f);
        f = next_f;
    }
    if periods.last().is_none_or(|&last| last < p_max * (1.0 - 1e-12)) {
        periods.push(p_max);
    }

    let t14_of_period: Vec<f64> =
        periods.iter().map(|&p| transit_duration_days(p, stellar, 0.0)).collect();

    let t14_min = t14_of_period[0];
    let t14_max = *t14_of_period.last().unwrap();
    let d_min = 0.5 * t14_min;
    // Keep durations strictly below p_min so both `bls::power_par` and `ffa::search_par` accept them.
    let d_max = (2.0 * t14_max).min(0.9 * p_min).max(d_min);
    let durations = if (d_max - d_min).abs() <= f64::EPSILON * d_max.max(1.0) {
        vec![d_min]
    } else {
        let ratio_step = 1.25_f64;
        let n_dur = (((d_max / d_min).ln() / ratio_step.ln()).ceil() as usize + 1)
            .clamp(5, MAX_AUTO_DURATIONS);
        let log_lo = d_min.ln();
        let log_hi = d_max.ln();
        (0..n_dur)
            .map(|i| {
                let frac = i as f64 / (n_dur - 1) as f64;
                (log_lo + frac * (log_hi - log_lo)).exp()
            })
            .collect()
    };

    Ok(TransitGrid { periods, durations, t14_of_period, p_min, p_max, baseline })
}
