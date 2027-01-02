//! Quadratic limb-darkened Transit Least Squares (TLS) refinement, Pont+ (2006) red-noise
//! estimation, and detrended Signal Detection Efficiency (SDE).

use anyhow::{Result, ensure};
use std::f64::consts::PI;
use std::sync::OnceLock;

use super::grid::validate_limb_darkening;

/// Scale factor converting raw MAD (`median(|x - median(x)|)`) to Gaussian-equivalent sigma.
pub(crate) const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;
/// Default impact-parameter grid for the precomputed normalized TLS template bank.
pub const DEFAULT_IMPACT_PARAMS: [f64; 6] = [0.0, 0.25, 0.5, 0.7, 0.85, 0.95];
/// Default duration scale factors scanned during TLS refinement.
pub const DEFAULT_DURATION_FACTORS: [f64; 5] = [0.75, 0.9, 1.0, 1.15, 1.3];
/// Number of half-chord samples in each precomputed symmetric transit template.
const TEMPLATE_SAMPLES: usize = 256;
/// Reference planet-to-star radius ratio used when building normalized TLS shape templates.
const TEMPLATE_P_REF: f64 = 0.1;
/// Order of the Gauss-Legendre rule used for radial occultation integration.
const GL_ORDER: usize = 32;

/// Precomputed Gauss-Legendre nodes/weights transformed onto `r_norm in (0, 1)` via cosine mapping
/// `r(t) = (1 - cos(t)) / 2`, eliminating square-root endpoint singularities at both contact
/// boundaries and the stellar limb `r = 1`.
struct CosineGlRule {
    rn: [f64; GL_ORDER],
    wn: [f64; GL_ORDER],
}

fn cosine_gl_rule() -> &'static CosineGlRule {
    static RULE: OnceLock<CosineGlRule> = OnceLock::new();
    RULE.get_or_init(|| {
        let mut rn = [0.0; GL_ORDER];
        let mut wn = [0.0; GL_ORDER];
        let half = GL_ORDER / 2;
        let n_f = GL_ORDER as f64;
        let mut xs = [0.0; GL_ORDER];
        let mut ws = [0.0; GL_ORDER];

        for i in 0..half {
            // Standard asymptotic initial guess for the i-th root of P_n(x) on (-1, 1).
            let mut x = (PI * (i as f64 + 0.75) / (n_f + 0.5)).cos();
            let mut dp = 0.0;
            for _ in 0..16 {
                let mut p0 = 1.0;
                let mut p1 = x;
                for k in 2..=GL_ORDER {
                    let kf = k as f64;
                    let p2 = ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf;
                    p0 = p1;
                    p1 = p2;
                }
                dp = n_f * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-15 {
                    break;
                }
            }
            let w = 2.0 / ((1.0 - x * x) * dp * dp);
            xs[i] = -x;
            ws[i] = w;
            xs[GL_ORDER - 1 - i] = x;
            ws[GL_ORDER - 1 - i] = w;
        }

        for k in 0..GL_ORDER {
            let t = 0.5 * PI * (xs[k] + 1.0);
            rn[k] = 0.5 * (1.0 - t.cos());
            wn[k] = ws[k] * 0.25 * PI * t.sin();
        }
        CosineGlRule { rn, wn }
    })
}

/// High-accuracy quadratic limb-darkened transit flux ratio (Mandel & Agol 2002 geometry).
///
/// Returns `1.0` out of transit (`z >= 1 + p`) and values in `[0.0, 1.0)` in transit, with
/// exact analytic handling of concentric fully-occulted disks and cosine-mapped 32-point
/// Gauss-Legendre radial integration over partially occulted stellar rings. Free of `NaN` at all
/// contact points `z = |1 ± p|` and `z = p`.
pub fn mandel_agol_quad(z: f64, p: f64, u1: f64, u2: f64) -> f64 {
    if !(z.is_finite() && p.is_finite() && u1.is_finite() && u2.is_finite()) {
        return 1.0;
    }
    if p <= 0.0 {
        return 1.0;
    }
    let z = z.abs();
    if z >= 1.0 + p {
        return 1.0;
    }
    if p >= 1.0 + z {
        return 0.0;
    }
    let f0 = PI * (1.0 - u1 / 3.0 - u2 / 6.0);
    if !(f0 > 0.0 && f0.is_finite()) {
        return 1.0;
    }

    // I(mu) = c0 + c1 * mu + c2 * mu^2, where mu = sqrt(1 - r^2).
    let c0 = 1.0 - u1 - u2;
    let c1 = u1 + 2.0 * u2;
    let c2 = -u2;

    let mut blocked = 0.0;

    // Exact analytic integral for the completely occulted inner disk [0, min(1, p - z)].
    if z < p {
        let rc = (p - z).min(1.0);
        let mu_c = (1.0 - rc * rc).max(0.0).sqrt();
        let mu_c2 = mu_c * mu_c;
        let mu_c3 = mu_c2 * mu_c;
        let mu_c4 = mu_c2 * mu_c2;
        blocked += 2.0
            * PI
            * (0.5 * c0 * (1.0 - mu_c2)
                + (c1 / 3.0) * (1.0 - mu_c3)
                + 0.25 * c2 * (1.0 - mu_c4));
    }

    // Cosine-mapped Gauss-Legendre integral across the partially occulted annulus [a, b].
    let a = (z - p).abs();
    let b = (z + p).min(1.0);
    if b > a && z > 0.0 {
        let rule = cosine_gl_rule();
        let span = b - a;
        let z2 = z * z;
        let p2 = p * p;
        let inv_2z = 0.5 / z;
        let mut ring_sum = 0.0;
        for k in 0..GL_ORDER {
            let r = a + span * rule.rn[k];
            let r2 = r * r;
            let cos_theta = ((r2 + z2 - p2) * inv_2z / r).clamp(-1.0, 1.0);
            let theta = cos_theta.acos();
            let mu = (1.0 - r2).max(0.0).sqrt();
            let intensity = c0 + mu * (c1 + mu * c2);
            ring_sum += rule.wn[k] * (2.0 * r * theta * intensity);
        }
        blocked += span * ring_sum;
    }

    (1.0 - blocked / f0).clamp(0.0, 1.0)
}

/// Precomputed symmetric unit-depth transit template (`g(0) = 1.0`, `g(1) = 0.0`) on `[0, 1]`.
#[derive(Clone, Debug)]
pub(crate) struct TransitTemplate {
    pub impact_param: f64,
    values: Vec<f64>,
}

impl TransitTemplate {
    /// Build a normalized template for impact parameter `b` and limb darkening `(u1, u2)`.
    pub(crate) fn new(impact_param: f64, u1: f64, u2: f64) -> Self {
        let p = TEMPLATE_P_REF;
        let z_contact = 1.0 + p;
        let chord_sq = (z_contact * z_contact - impact_param * impact_param).max(0.0);
        let f_mid = mandel_agol_quad(impact_param, p, u1, u2);
        let depth_ref = 1.0 - f_mid;
        let mut values = vec![0.0; TEMPLATE_SAMPLES];
        if depth_ref > 0.0 {
            let inv_depth = 1.0 / depth_ref;
            for (i, slot) in values.iter_mut().enumerate() {
                let x = i as f64 / (TEMPLATE_SAMPLES - 1) as f64;
                let z = (impact_param * impact_param + x * x * chord_sq).sqrt();
                *slot = ((1.0 - mandel_agol_quad(z, p, u1, u2)) * inv_depth).clamp(0.0, 1.0);
            }
            values[0] = 1.0;
            values[TEMPLATE_SAMPLES - 1] = 0.0;
        }
        Self { impact_param, values }
    }

    /// Linearly interpolate the normalized dip profile at dimensionless chord coordinate `u = |dt| / (T14 / 2)`.
    #[inline]
    pub(crate) fn eval(&self, u_abs: f64) -> f64 {
        if !(u_abs < 1.0) {
            return 0.0;
        }
        let pos = u_abs * (TEMPLATE_SAMPLES - 1) as f64;
        let idx = pos as usize;
        if idx + 1 >= TEMPLATE_SAMPLES {
            return 0.0;
        }
        let frac = pos - idx as f64;
        self.values[idx] + frac * (self.values[idx + 1] - self.values[idx])
    }
}

/// Build the normalized template bank over `impact_params`.
pub(crate) fn build_template_bank(
    impact_params: &[f64],
    u1: f64,
    u2: f64,
) -> Vec<TransitTemplate> {
    impact_params.iter().map(|&b| TransitTemplate::new(b, u1, u2)).collect()
}

/// Pont, Zucker & Queloz (2006) binned white- and red-noise summary.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RedNoise {
    /// Per-point white-noise RMS estimated from residuals.
    pub sigma_w: f64,
    /// Correlated red-noise amplitude on the transit-duration timescale (`>= 0.0`).
    pub sigma_r: f64,
    /// Combined per-transit-depth uncertainty across `n_transits`.
    pub effective_err: f64,
}

#[inline]
pub(crate) fn median_in_place(buf: &mut [f64]) -> f64 {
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
pub(crate) fn mad_sigma(values: &[f64]) -> f64 {
    if values.is_empty() {
        return 0.0;
    }
    let mut buf = values.to_vec();
    let med = median_in_place(&mut buf);
    for v in &mut buf {
        *v = (*v - med).abs();
    }
    MAD_TO_SIGMA * median_in_place(&mut buf)
}

/// Estimate white and duration-timescale correlated red noise following Pont et al. (2006).
///
/// Compares the observed variance of duration-width binned residual means against the white-noise
/// expectation `sigma_w^2 * mean(1 / M_b)`, clamping `sigma_r >= 0.0`.
pub fn red_noise_stats(
    t: &[f64],
    resid: &[f64],
    dy: &[f64],
    duration: f64,
    n_transits: usize,
) -> RedNoise {
    let n = t.len().min(resid.len()).min(dy.len());
    let mut pts: Vec<(f64, f64)> = Vec::with_capacity(n);
    for i in 0..n {
        if t[i].is_finite() && resid[i].is_finite() {
            pts.push((t[i], resid[i]));
        }
    }
    if pts.len() < 2 {
        let sigma_dy = dy
            .iter()
            .copied()
            .filter(|e| e.is_finite() && *e > 0.0)
            .fold((0.0, 0usize), |(s, c), e| (s + e * e, c + 1));
        let sw = if sigma_dy.1 > 0 { (sigma_dy.0 / sigma_dy.1 as f64).sqrt() } else { 0.0 };
        let nt = n_transits.max(1) as f64;
        return RedNoise { sigma_w: sw, sigma_r: 0.0, effective_err: sw / nt.sqrt() };
    }

    pts.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let mean_r = pts.iter().map(|p| p.1).sum::<f64>() / pts.len() as f64;
    let var_w = pts.iter().map(|p| (p.1 - mean_r).powi(2)).sum::<f64>() / (pts.len() - 1) as f64;
    let sigma_w = var_w.sqrt();

    let n_tr = n_transits.max(1) as f64;
    if !(duration.is_finite() && duration > 0.0) {
        return RedNoise { sigma_w, sigma_r: 0.0, effective_err: sigma_w / n_tr.sqrt() };
    }

    // Partition into contiguous non-overlapping bins of width `duration`.
    let t0 = pts[0].0;
    let mut raw_bins: Vec<(f64, usize)> = Vec::new();
    let mut cur_idx = 0usize;
    let mut cur_sum = 0.0;
    let mut cur_cnt = 0usize;
    for &(ti, ri) in &pts {
        let b_idx = ((ti - t0) / duration).floor().max(0.0) as usize;
        if cur_cnt == 0 {
            cur_idx = b_idx;
        } else if b_idx != cur_idx {
            raw_bins.push((cur_sum / cur_cnt as f64, cur_cnt));
            cur_idx = b_idx;
            cur_sum = 0.0;
            cur_cnt = 0;
        }
        cur_sum += ri;
        cur_cnt += 1;
    }
    if cur_cnt > 0 {
        raw_bins.push((cur_sum / cur_cnt as f64, cur_cnt));
    }

    // Keep bins with >= 2 points and at least half the median occupancy so tiny gap-edge bins do
    // not dominate the red-noise variance estimate.
    let mut counts: Vec<f64> =
        raw_bins.iter().filter(|b| b.1 >= 2).map(|b| b.1 as f64).collect();
    if counts.len() < 2 {
        return RedNoise { sigma_w, sigma_r: 0.0, effective_err: sigma_w / n_tr.sqrt() };
    }
    let m_med = median_in_place(&mut counts);
    let m_cut = (0.5 * m_med).max(2.0);
    let bins: Vec<(f64, usize)> =
        raw_bins.into_iter().filter(|b| b.1 as f64 >= m_cut).collect();
    if bins.len() < 2 {
        return RedNoise { sigma_w, sigma_r: 0.0, effective_err: sigma_w / n_tr.sqrt() };
    }

    let k = bins.len() as f64;
    let mean_bin = bins.iter().map(|b| b.0).sum::<f64>() / k;
    let var_bin = bins.iter().map(|b| (b.0 - mean_bin).powi(2)).sum::<f64>() / (k - 1.0);
    let mean_inv_m = bins.iter().map(|b| 1.0 / b.1 as f64).sum::<f64>() / k;
    let m_avg = bins.iter().map(|b| b.1 as f64).sum::<f64>() / k;

    let white_expected_var = var_w * mean_inv_m;
    let sigma_r = (var_bin - white_expected_var).max(0.0).sqrt();
    let effective_err = (var_w / (n_tr * m_avg) + (sigma_r * sigma_r) / n_tr).sqrt();

    RedNoise { sigma_w, sigma_r, effective_err }
}

/// Detrend a periodogram with a local running median (global median for short arrays) and scale by
/// `1.4826 * MAD` to produce the Signal Detection Efficiency `(max_sde, sde_series)`.
pub fn compute_sde(powers: &[f64]) -> (f64, Vec<f64>) {
    let n = powers.len();
    if n == 0 {
        return (0.0, Vec::new());
    }

    let finite_vals: Vec<f64> = powers.iter().copied().filter(|v| v.is_finite()).collect();
    if finite_vals.is_empty() {
        return (0.0, vec![0.0; n]);
    }

    let mut baseline = vec![0.0; n];
    if n < 64 {
        let mut buf = finite_vals.clone();
        let med = median_in_place(&mut buf);
        baseline.fill(med);
    } else {
        // Evaluate local running medians at <= 128 evenly spaced anchors and linearly interpolate
        // so large periodograms remain sub-millisecond while still removing smooth baseline drift.
        let mut win = (n / 12).clamp(25, 201);
        if win.is_multiple_of(2) {
            win += 1;
        }
        let half = win / 2;
        let n_anchors = n.clamp(2, 128);
        let mut anchors: Vec<(usize, f64)> = Vec::with_capacity(n_anchors);
        let mut scratch = Vec::with_capacity(win);
        let mut global_buf = finite_vals.clone();
        let global_med = median_in_place(&mut global_buf);

        for a in 0..n_anchors {
            let idx = (a * (n - 1)) / (n_anchors - 1);
            let lo = idx.saturating_sub(half);
            let hi = (idx + half + 1).min(n);
            scratch.clear();
            scratch.extend(powers[lo..hi].iter().copied().filter(|v| v.is_finite()));
            let med = if scratch.is_empty() {
                global_med
            } else {
                median_in_place(&mut scratch)
            };
            anchors.push((idx, med));
        }

        for seg in anchors.windows(2) {
            let (i0, v0) = seg[0];
            let (i1, v1) = seg[1];
            let span = (i1 - i0) as f64;
            for (k, slot) in baseline.iter_mut().enumerate().take(i1 + 1).skip(i0) {
                let frac = if span > 0.0 { (k - i0) as f64 / span } else { 0.0 };
                *slot = v0 + frac * (v1 - v0);
            }
        }
    }

    let mut detrended = Vec::with_capacity(finite_vals.len());
    for (i, &p) in powers.iter().enumerate() {
        if p.is_finite() {
            detrended.push(p - baseline[i]);
        }
    }
    let scale = mad_sigma(&detrended);
    if !(scale > 0.0 && scale.is_finite()) {
        return (0.0, vec![0.0; n]);
    }

    let inv_scale = 1.0 / scale;
    let mut sde = vec![0.0; n];
    let mut max_sde = f64::NEG_INFINITY;
    for i in 0..n {
        if powers[i].is_finite() {
            let v = (powers[i] - baseline[i]) * inv_scale;
            sde[i] = v;
            if v > max_sde {
                max_sde = v;
            }
        }
    }
    if !max_sde.is_finite() {
        max_sde = 0.0;
    }
    (max_sde, sde)
}

/// Coarse transit candidate passed to [`refine_tls`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TransitCandidate {
    /// Trial orbital period (days).
    pub period: f64,
    /// Trial mid-transit epoch (same time frame as `t`).
    pub t0: f64,
    /// Trial total transit duration `T14` (days).
    pub duration: f64,
}

/// Configuration for [`refine_tls`].
#[derive(Clone, Copy, Debug)]
pub struct TlsOptions {
    /// Linear quadratic limb-darkening coefficient `u1`.
    pub u1: f64,
    /// Quadratic limb-darkening coefficient `u2`.
    pub u2: f64,
    /// Impact-parameter grid for the precomputed template bank (`[0, 1)`).
    pub impact_params: [f64; 6],
    /// Number of period samples per coordinate refinement pass.
    pub period_refine_steps: usize,
    /// Number of `t0` samples per coordinate refinement pass.
    pub t0_refine_steps: usize,
    /// Duration multipliers around candidate `duration`.
    pub duration_factors: [f64; 5],
}

impl Default for TlsOptions {
    fn default() -> Self {
        Self {
            u1: 0.3,
            u2: 0.2,
            impact_params: DEFAULT_IMPACT_PARAMS,
            period_refine_steps: 21,
            t0_refine_steps: 21,
            duration_factors: DEFAULT_DURATION_FACTORS,
        }
    }
}

/// Refined Transit Least Squares solution and noise significance summary.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TlsFit {
    /// Best-fit orbital period (days).
    pub period: f64,
    /// Best-fit mid-transit epoch canonicalized to `[t_min, t_min + period)`.
    pub t0: f64,
    /// Best-fit total transit duration `T14` (days).
    pub duration: f64,
    /// Best-fit mid-transit flux drop amplitude (positive for a dip).
    pub depth: f64,
    /// White-noise 1-sigma depth uncertainty (marginalized over baseline level).
    pub depth_err: f64,
    /// Best-fit template impact parameter `b`.
    pub impact_param: f64,
    /// Linear limb-darkening coefficient used.
    pub u1: f64,
    /// Quadratic limb-darkening coefficient used.
    pub u2: f64,
    /// Improvement in weighted chi-squared over a flat constant baseline.
    pub delta_chi2: f64,
    /// White-noise transit SNR (`depth / depth_err = sqrt(delta_chi2)`).
    pub snr_white: f64,
    /// Red-noise-adjusted SNR incorporating Pont+ (2006) `sigma_r` and residual chi-squared scaling.
    pub snr_red: f64,
    /// Periodogram Signal Detection Efficiency passed into refinement.
    pub sde: f64,
    /// Pont+ (2006) residual noise statistics.
    pub red_noise: RedNoise,
    /// Number of distinct transit epochs containing at least one in-transit sample.
    pub n_transits: usize,
    /// Total number of samples falling inside the transit window (`g > 0`).
    pub n_in_transit: usize,
}

/// Analytical 2-parameter weighted linear fit (`y = c - d * g`) for a single template placement.
///
/// Uses weighted-mean-centered residuals `r = y - y_mean` so `sum(w * r) = 0`, simplifying
/// `d = -s_w * s_gr / (s_w * s_gg - s_g^2)` and reducing identically to BLS for a box template.
#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_template_fit(
    t: &[f64],
    r: &[f64],
    ivar: &[f64],
    s_w: f64,
    period: f64,
    t0: f64,
    duration: f64,
    tmpl: &TransitTemplate,
) -> (f64, f64, f64, f64) {
    let half_dur = 0.5 * duration;
    let half_p = 0.5 * period;
    let inv_half_dur = 1.0 / half_dur;
    let inv_p = 1.0 / period;

    let mut s_g = 0.0;
    let mut s_gg = 0.0;
    let mut s_gr = 0.0;

    for i in 0..t.len() {
        let phase = (t[i] - t0 + half_p) * inv_p;
        let dt = ((phase - phase.floor()) * period - half_p).abs();
        if dt < half_dur {
            let g = tmpl.eval(dt * inv_half_dur);
            if g > 0.0 {
                let wg = ivar[i] * g;
                s_g += wg;
                s_gg += wg * g;
                s_gr += wg * r[i];
            }
        }
    }

    let denom = s_w * s_gg - s_g * s_g;
    if !(denom > 0.0 && denom.is_finite()) {
        return (0.0, f64::NAN, 0.0, 0.0);
    }
    let depth = -(s_w * s_gr) / denom;
    if !(depth > 0.0 && depth.is_finite()) {
        return (0.0, f64::NAN, 0.0, s_g);
    }
    let depth_err = (s_w / denom).sqrt();
    let delta_chi2 = (depth * depth * denom) / s_w;
    (depth, depth_err, delta_chi2, s_g)
}

/// Anchor an epoch `t0` near the middle of `[t_min, t_max]` so period and epoch scans decouple.
#[inline]
fn anchor_epoch(t0: f64, period: f64, t_mid: f64) -> f64 {
    t0 + ((t_mid - t0) / period).round() * period
}

/// Canonicalize an epoch into `[t_min, t_min + period)`.
#[inline]
pub(crate) fn canonical_t0(t0: f64, period: f64, t_min: f64) -> f64 {
    t_min + (t0 - t_min).rem_euclid(period)
}

/// Refine coarse transit candidates with quadratic limb-darkened Mandel-Agol templates.
///
/// Maximizes `delta_chi2` over `(period, t0, duration, impact_param)` using anchored coordinate
/// refinement, computes exact white- and red-noise-adjusted SNRs (Pont et al. 2006), and counts
/// distinct observed transit epochs.
pub fn refine_tls(
    t: &[f64],
    y: &[f64],
    dy: &[f64],
    candidates: &[TransitCandidate],
    sde: f64,
    opt: &TlsOptions,
) -> Result<TlsFit> {
    ensure!(t.len() >= 3, "refine_tls requires at least 3 data points");
    ensure!(
        t.len() == y.len() && t.len() == dy.len(),
        "t ({}), y ({}), and dy ({}) must have equal length",
        t.len(),
        y.len(),
        dy.len()
    );
    ensure!(
        t.iter().chain(y).all(|v| v.is_finite()) && dy.iter().all(|&e| e.is_finite() && e > 0.0),
        "t and y must be finite, and dy finite and positive"
    );
    ensure!(!candidates.is_empty(), "candidates must be non-empty");
    validate_limb_darkening(opt.u1, opt.u2)?;
    ensure!(
        opt.impact_params.iter().all(|&b| b.is_finite() && (0.0..1.0).contains(&b)),
        "impact_params must all lie in [0.0, 1.0)"
    );
    ensure!(
        opt.duration_factors.iter().all(|&f| f.is_finite() && f > 0.0),
        "duration_factors must be finite and positive"
    );

    let bank = build_template_bank(&opt.impact_params, opt.u1, opt.u2);
    let ivar: Vec<f64> = dy.iter().map(|&e| 1.0 / (e * e)).collect();
    let s_w: f64 = ivar.iter().sum();
    ensure!(s_w > 0.0 && s_w.is_finite(), "total inverse-variance weight must be finite and positive");
    let y_mean = y.iter().zip(&ivar).map(|(&yi, &w)| yi * w).sum::<f64>() / s_w;
    let r: Vec<f64> = y.iter().map(|&yi| yi - y_mean).collect();

    let (t_min, t_max) =
        t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    let baseline = t_max - t_min;
    ensure!(baseline > 0.0 && baseline.is_finite(), "time baseline must be positive");
    let t_mid = 0.5 * (t_min + t_max);

    let p_steps = opt.period_refine_steps.max(1);
    let t0_steps = opt.t0_refine_steps.max(1);
    let polish_factors = [0.92, 0.96, 1.0, 1.04, 1.08];

    // Track (delta_chi2, period, t0, duration, tmpl_idx).
    let mut global_best: Option<(f64, f64, f64, f64, usize)> = None;

    for cand in candidates {
        if !(cand.period.is_finite()
            && cand.period > 0.0
            && cand.t0.is_finite()
            && cand.duration.is_finite()
            && cand.duration > 0.0
            && cand.duration < cand.period)
        {
            continue;
        }

        let mut best_p = cand.period;
        let mut best_t0 = anchor_epoch(cand.t0, best_p, t_mid);
        let mut best_d = cand.duration;
        let mut best_b = 0usize;
        let mut best_dchi2 = f64::NEG_INFINITY;

        // Initial shape/duration selection at candidate (P, t0).
        for &fac in &opt.duration_factors {
            let d = (cand.duration * fac).clamp(1e-6, 0.95 * best_p);
            for (bi, tmpl) in bank.iter().enumerate() {
                let (_, _, dc2, _) = eval_template_fit(t, &r, &ivar, s_w, best_p, best_t0, d, tmpl);
                if dc2 > best_dchi2 {
                    best_dchi2 = dc2;
                    best_d = d;
                    best_b = bi;
                }
            }
        }

        let mut dp_half = (cand.period * cand.period / baseline.max(cand.period)).max(1e-4 * cand.period);
        let mut dt0_half = 0.35 * best_d;

        // Three-pass anchored coordinate refinement (period -> t0 -> (duration, impact_param)).
        for pass in 0..3 {
            if p_steps > 1 {
                let p_lo = (best_p - dp_half).max(1.05 * best_d);
                let p_hi = best_p + dp_half;
                let mut next_p = best_p;
                for k in 0..p_steps {
                    let frac = k as f64 / (p_steps - 1) as f64;
                    let p = p_lo + frac * (p_hi - p_lo);
                    let (_, _, dc2, _) =
                        eval_template_fit(t, &r, &ivar, s_w, p, best_t0, best_d, &bank[best_b]);
                    if dc2 > best_dchi2 {
                        best_dchi2 = dc2;
                        next_p = p;
                    }
                }
                best_p = next_p;
                best_t0 = anchor_epoch(best_t0, best_p, t_mid);
            }

            if t0_steps > 1 {
                let mut next_t0 = best_t0;
                for k in 0..t0_steps {
                    let frac = k as f64 / (t0_steps - 1) as f64;
                    let t0 = best_t0 + (2.0 * frac - 1.0) * dt0_half;
                    let (_, _, dc2, _) =
                        eval_template_fit(t, &r, &ivar, s_w, best_p, t0, best_d, &bank[best_b]);
                    if dc2 > best_dchi2 {
                        best_dchi2 = dc2;
                        next_t0 = t0;
                    }
                }
                best_t0 = next_t0;
            }

            if pass == 0 {
                for &fac in &opt.duration_factors {
                    let d = (cand.duration * fac).clamp(1e-6, 0.95 * best_p);
                    for (bi, tmpl) in bank.iter().enumerate() {
                        let (_, _, dc2, _) =
                            eval_template_fit(t, &r, &ivar, s_w, best_p, best_t0, d, tmpl);
                        if dc2 > best_dchi2 {
                            best_dchi2 = dc2;
                            best_d = d;
                            best_b = bi;
                        }
                    }
                }
            } else if pass == 1 {
                let d_base = best_d;
                for &fac in &polish_factors {
                    let d = (d_base * fac).clamp(1e-6, 0.95 * best_p);
                    for (bi, tmpl) in bank.iter().enumerate() {
                        let (_, _, dc2, _) =
                            eval_template_fit(t, &r, &ivar, s_w, best_p, best_t0, d, tmpl);
                        if dc2 > best_dchi2 {
                            best_dchi2 = dc2;
                            best_d = d;
                            best_b = bi;
                        }
                    }
                }
            }

            dp_half *= 0.25;
            dt0_half *= 0.35;
        }

        if global_best.is_none_or(|g| best_dchi2 > g.0) {
            global_best = Some((best_dchi2, best_p, best_t0, best_d, best_b));
        }
    }

    let Some((_, best_p, best_t0_raw, best_d, best_b)) = global_best else {
        anyhow::bail!("no valid transit candidate provided to refine_tls");
    };

    let best_t0 = canonical_t0(best_t0_raw, best_p, t_min);
    let tmpl = &bank[best_b];
    let (depth, depth_err, delta_chi2, s_g) =
        eval_template_fit(t, &r, &ivar, s_w, best_p, best_t0, best_d, tmpl);

    if !(delta_chi2 > 0.0 && depth > 0.0) {
        let red_noise = red_noise_stats(t, &r, dy, best_d, 0);
        return Ok(TlsFit {
            period: best_p,
            t0: best_t0,
            duration: best_d,
            depth: 0.0,
            depth_err: f64::NAN,
            impact_param: tmpl.impact_param,
            u1: opt.u1,
            u2: opt.u2,
            delta_chi2: 0.0,
            snr_white: 0.0,
            snr_red: 0.0,
            sde,
            red_noise,
            n_transits: 0,
            n_in_transit: 0,
        });
    }

    let c_hat = y_mean + depth * s_g / s_w;
    let half_dur = 0.5 * best_d;
    let half_p = 0.5 * best_p;
    let mut resid = Vec::with_capacity(t.len());
    let mut norm_resid = Vec::with_capacity(t.len());
    let mut epochs = Vec::new();
    let mut n_in_transit = 0usize;
    for i in 0..t.len() {
        let dt_signed = (t[i] - best_t0 + half_p).rem_euclid(best_p) - half_p;
        let g = if dt_signed.abs() < half_dur {
            tmpl.eval(dt_signed.abs() / half_dur)
        } else {
            0.0
        };
        if g > 0.0 {
            n_in_transit += 1;
            let k = ((t[i] - best_t0) / best_p).round() as i64;
            epochs.push(k);
        }
        let ri = y[i] - (c_hat - depth * g);
        resid.push(ri);
        norm_resid.push(ri / dy[i]);
    }
    epochs.sort_unstable();
    epochs.dedup();
    let n_transits = epochs.len();

    let red_noise = red_noise_stats(t, &resid, dy, best_d, n_transits);
    let sigma_norm = mad_sigma(&norm_resid);
    let white_var_scale = (sigma_norm * sigma_norm).max(1.0);
    let snr_white = delta_chi2.sqrt();
    let snr_red = if n_transits == 0 {
        0.0
    } else {
        let denom2 = depth_err * depth_err * white_var_scale
            + (red_noise.sigma_r * red_noise.sigma_r) / n_transits as f64;
        if denom2 > 0.0 && denom2.is_finite() { depth / denom2.sqrt() } else { 0.0 }
    };

    Ok(TlsFit {
        period: best_p,
        t0: best_t0,
        duration: best_d,
        depth,
        depth_err,
        impact_param: tmpl.impact_param,
        u1: opt.u1,
        u2: opt.u2,
        delta_chi2,
        snr_white,
        snr_red,
        sde,
        red_noise,
        n_transits,
        n_in_transit,
    })
}
