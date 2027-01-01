//! Second-stage screening for anomalous microlensing: binary / planetary caustics,
//! localized substructure, and time-varying-mass (truncated) lenses, separated from
//! single-peak flares, multi-peak complex flares, and variable stars.
//!
//! Runs after [`crate::lens::classify`] only on isolated brightenings whose baseline
//! outside the event is quiet, so quiet stars and periodic variables incur essentially
//! zero extra work. All flux amplitudes are solved analytically per band via active-set
//! non-negative / constrained weighted least squares while nonlinear shape parameters
//! are optimized with bounded Nelder-Mead on thinned curves and polished on all points.

use crate::lens::{self, Band, Data, Report, Verdict};
use rayon::prelude::*;

/// Maximum physical flare rise-to-decay ratio. Real TESS 2-min flares and MOA-II
/// novae/flares called `flare` stay below ~3.8; allowing `rise = 10..20` lets a
/// backwards slow-rise/sharp-drop curve (truncated lens or fold-caustic exit) pass
/// as a flare.
pub const DEFAULT_MAX_FLARE_RISE: f64 = 3.5;

/// Physical magnification of a point lens whose mass drops smoothly from 1 to `f_rem`:
/// `m(t) = f_rem + (1 - f_rem) / (1 + exp((t - t_drop) / tau_drop))`,
/// scaling `u_eff(t) = hypot((t - t0) / te, u0) / sqrt(m(t))`.
pub fn mass_drop_magnification(
    t: f64,
    t0: f64,
    te: f64,
    u0: f64,
    t_drop: f64,
    tau_drop: f64,
    f_rem: f64,
) -> f64 {
    let arg = ((t - t_drop) / tau_drop.max(1e-9)).clamp(-60.0, 60.0);
    let m = f_rem + (1.0 - f_rem) / (1.0 + arg.exp());
    if m <= 1e-8 {
        return 1.0;
    }
    let u = ((t - t0) / te).hypot(u0) / m.sqrt();
    lens::point(u.max(1e-12))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AnomalousVerdict {
    /// No significant brightening, or too few points in the event.
    Nothing,
    /// Significant variation outside the main event (periodic or irregular variable).
    Variable,
    /// Clean single-lens Paczynski (PSPL or FSPL) event with no significant anomaly.
    SingleLens,
    /// Isolated brightening on a quiet baseline with binary/planetary caustic or
    /// localized substructure on a Paczynski envelope that beats single and double flares.
    AnomalousLens,
    /// Isolated brightening whose smooth Paczynski rise drops sharply / truncates
    /// (time-varying lens mass), beating single lens and physical single/double flares.
    MassDropLens,
    /// Single physical stellar flare (`rise <= max_flare_rise`).
    Flare,
    /// Multi-peak / complex stellar flare better described by two overlapping physical flares.
    MultiFlare,
    /// Ambiguous between lensing and flaring, half-seen, or at parameter limits.
    Unclear,
    /// Isolated quiet-baseline event that misfits all templates without preferring lensing.
    OtherAnomaly,
}

impl AnomalousVerdict {
    pub fn name(self) -> &'static str {
        match self {
            Self::Nothing => "nothing",
            Self::Variable => "variable",
            Self::SingleLens => "single_lens",
            Self::AnomalousLens => "anomalous_lens",
            Self::MassDropLens => "mass_drop_lens",
            Self::Flare => "flare",
            Self::MultiFlare => "multi_flare",
            Self::Unclear => "unclear",
            Self::OtherAnomaly => "other_anomaly",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub base: lens::Options,
    /// BIC improvement over single-lens required to flag an event as anomalous or mass-drop.
    pub anomaly_margin: f64,
    /// Upper bound on physical stellar flare rise-to-decay ratio.
    pub max_flare_rise: f64,
    /// Maximum remnant mass fraction `f_rem` to classify an event as `MassDropLens`.
    pub max_f_rem: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            base: lens::Options::default(),
            anomaly_margin: 25.0,
            max_flare_rise: DEFAULT_MAX_FLARE_RISE,
            max_f_rem: 0.75,
        }
    }
}

#[derive(Clone, Debug)]
pub struct MassDropFit {
    pub t0: f64,
    pub te: f64,
    pub u0: f64,
    pub t_drop: f64,
    pub tau_drop: f64,
    pub f_rem: f64,
    pub chi2: f64,
}

#[derive(Clone, Debug)]
pub struct CausticFit {
    pub t0: f64,
    pub te: f64,
    pub u0: f64,
    pub t1: f64,
    pub w1: f64,
    pub t2: Option<f64>,
    pub w2: Option<f64>,
    pub chi2: f64,
    /// True when the winning anomalous-lens shape used the double-horn + trough model.
    pub double_horn: bool,
}

#[derive(Clone, Debug)]
pub struct DoubleFlareFit {
    pub peak1: f64,
    pub width1: f64,
    pub rise1: f64,
    pub peak2: f64,
    pub width2: f64,
    pub rise2: f64,
    pub chi2: f64,
}

#[derive(Clone, Debug)]
pub struct AnomalousReport {
    pub verdict: AnomalousVerdict,
    pub base: Report,
    pub quiet_outside: bool,
    pub physical_flare_chi2: f64,
    pub double_flare: Option<DoubleFlareFit>,
    pub mass_drop: Option<MassDropFit>,
    pub caustic: Option<CausticFit>,
    pub lens_bic: f64,
    pub flare_bic: f64,
    pub mass_drop_bic: f64,
    pub caustic_bic: f64,
    /// `flare_bic - min(mass_drop_bic, caustic_bic)`: positive favours anomalous lensing over single/double flares.
    pub anomaly_preference: f64,
    /// `lens_bic - min(mass_drop_bic, caustic_bic)`: positive favours anomalous lensing over single-lens PSPL/FSPL.
    pub anomaly_gain: f64,
}

// ---- Linear algebra & Nelder-Mead helpers ----

fn solve_small<const M: usize>(mut a: [[f64; M]; M], mut b: [f64; M], k: usize) -> Option<[f64; M]> {
    for i in 0..k {
        let mut p = i;
        let mut best = a[i][i].abs();
        for (r, row) in a.iter().enumerate().take(k).skip(i + 1) {
            if row[i].abs() > best {
                best = row[i].abs();
                p = r;
            }
        }
        if !best.is_finite() || best < 1e-24 {
            return None;
        }
        a.swap(i, p);
        b.swap(i, p);
        let piv = a[i][i];
        for r in 0..k {
            if r != i {
                let f = a[r][i] / piv;
                for c in i..k {
                    a[r][c] -= f * a[i][c];
                }
                b[r] -= f * b[i];
            }
        }
    }
    let mut x = [0.0; M];
    for i in 0..k {
        x[i] = b[i] / a[i][i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

/// Active-set constrained linear least squares over up to 5 columns per band:
/// column 0 is the free constant baseline `fb`, columns `1..m` are basis shapes,
/// with `nonneg_mask` bit `j` requiring coefficient `c[j] >= 0`.
/// If `host_blend_check` is true, enforces `fb >= least_blend * c[1]` (non-negative blend
/// on the Paczynski host when `least_blend` is finite) and `c[1] > 0` check via returned coeffs.
fn solve_basis_band<const M: usize>(
    f: &[f64],
    w: &[f64],
    basis: &[[f64; M]],
    m: usize,
    nonneg_mask: u8,
    least_blend: f64,
) -> (f64, [f64; M]) {
    let mut ata = [[0.0; M]; M];
    let mut atf = [0.0; M];
    for i in 0..f.len() {
        let q = w[i] * w[i];
        let y = f[i];
        let row = &basis[i];
        for r in 0..m {
            let qr = q * row[r];
            atf[r] += qr * y;
            for c in r..m {
                ata[r][c] += qr * row[c];
            }
        }
    }
    for r in 0..m {
        for c in 0..r {
            ata[r][c] = ata[c][r];
        }
        // Tiny relative ridge prevents singular matrices when two bumps overlap identically.
        ata[r][r] += 1e-12 * ata[r][r].max(1.0);
    }

    // Enumerate active subsets of non-negative columns (at most 4 constrained cols => <= 16 masks).
    let mut best_chi2 = f64::INFINITY;
    let mut best_c = [0.0; M];
    let n_var = m - 1;
    let max_mask = 1u8 << n_var;
    for subset in 0..max_mask {
        // Columns not in nonneg_mask are always active.
        let active_mask = (subset & nonneg_mask) | (!nonneg_mask & (max_mask - 1));
        if (subset & !nonneg_mask) != 0 {
            continue;
        }
        let mut idx = [0usize; M];
        idx[0] = 0;
        let mut k = 1;
        for j in 0..n_var {
            if (active_mask >> j) & 1 != 0 {
                idx[k] = j + 1;
                k += 1;
            }
        }
        let mut sub_a = [[0.0; M]; M];
        let mut sub_b = [0.0; M];
        for r in 0..k {
            sub_b[r] = atf[idx[r]];
            for c in 0..k {
                sub_a[r][c] = ata[idx[r]][idx[c]];
            }
        }
        let Some(sol) = solve_small(sub_a, sub_b, k) else { continue };
        let mut coeffs = [0.0; M];
        let mut ok = true;
        for r in 0..k {
            let col = idx[r];
            coeffs[col] = sol[r];
            if col > 0 && ((nonneg_mask >> (col - 1)) & 1 != 0) && sol[r] < -1e-12 {
                ok = false;
                break;
            }
        }
        if !ok {
            continue;
        }
        // Check physical blend constraint on the Paczynski host (col 1):
        // Note basis[:, 1] is `A - 1` (excess), so baseline outside event is `fb + fs = c[0]`!
        // Thus non-negative blend (`fb >= least_blend * fs` where `fb_old = c[0] - fs`) means
        // `c[0] >= (1 + least_blend) * c[1]` -> for `max_source = 1`, `c[1] <= c[0]`.
        if least_blend.is_finite() && coeffs[1] > 0.0 && coeffs[0] < (1.0 + least_blend) * coeffs[1] {
            // Re-solve on the boundary c[0] = (1 + least_blend) * c[1] by merging col 0 & col 1.
            let alpha = 1.0 + least_blend;
            // New columns: [alpha * b0 + b1, remaining active cols >= 2]
            let mut m_a = [[0.0; M]; M];
            let mut m_b = [0.0; M];
            let mut rem = [0usize; M];
            let mut km = 1;
            for &col in idx.iter().take(k) {
                if col >= 2 {
                    rem[km] = col;
                    km += 1;
                }
            }
            m_b[0] = alpha * atf[0] + atf[1];
            m_a[0][0] = alpha * alpha * ata[0][0] + 2.0 * alpha * ata[0][1] + ata[1][1];
            for r in 1..km {
                let cr = rem[r];
                m_b[r] = atf[cr];
                let v = alpha * ata[0][cr] + ata[1][cr];
                m_a[0][r] = v;
                m_a[r][0] = v;
                for c in 1..km {
                    m_a[r][c] = ata[cr][rem[c]];
                }
            }
            let Some(msol) = solve_small(m_a, m_b, km) else { continue };
            if msol[0] < -1e-12 {
                continue;
            }
            coeffs = [0.0; M];
            coeffs[1] = msol[0].max(0.0);
            coeffs[0] = alpha * coeffs[1];
            for r in 1..km {
                let col = rem[r];
                if ((nonneg_mask >> (col - 1)) & 1 != 0) && msol[r] < -1e-12 {
                    ok = false;
                    break;
                }
                coeffs[col] = msol[r];
            }
            if !ok {
                continue;
            }
        }
        // Compute exact chi2 via direct sum (avoids catastrophic cancellation in ff - c^T atf).
        let mut chi2 = 0.0;
        for i in 0..f.len() {
            let mut pred = 0.0;
            for c in 0..m {
                pred += coeffs[c] * basis[i][c];
            }
            let r = w[i] * (f[i] - pred);
            chi2 += r * r;
        }
        if chi2 < best_chi2 {
            best_chi2 = chi2;
            best_c = coeffs;
        }
    }
    (best_chi2, best_c)
}

/// Bounded Nelder-Mead simplex optimizer for `K` nonlinear shape parameters.
fn nelder_mead<const K: usize>(
    start: [f64; K],
    step: [f64; K],
    max_evals: usize,
    mut f: impl FnMut(&[f64; K]) -> f64,
) -> (f64, [f64; K]) {
    let mut pts = vec![start; K + 1];
    let mut vals = vec![f64::INFINITY; K + 1];
    vals[0] = f(&pts[0]);
    for i in 0..K {
        pts[i + 1][i] += step[i];
        vals[i + 1] = f(&pts[i + 1]);
    }
    let mut evals = K + 1;
    let mut order: Vec<usize> = (0..=K).collect();

    while evals < max_evals {
        order.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
        let best = order[0];
        let second = order[K - 1];
        let worst = order[K];
        if (vals[worst] - vals[best]).abs() <= 1e-4 * vals[best].abs().max(1.0) {
            break;
        }
        let mut cen = [0.0; K];
        for &idx in &order[..K] {
            for j in 0..K {
                cen[j] += pts[idx][j];
            }
        }
        for c in &mut cen {
            *c /= K as f64;
        }
        let refl: [f64; K] = std::array::from_fn(|j| cen[j] + (cen[j] - pts[worst][j]));
        let f_refl = f(&refl);
        evals += 1;
        if f_refl < vals[best] {
            let expd: [f64; K] = std::array::from_fn(|j| cen[j] + 2.0 * (refl[j] - cen[j]));
            let f_expd = f(&expd);
            evals += 1;
            if f_expd < f_refl {
                pts[worst] = expd;
                vals[worst] = f_expd;
            } else {
                pts[worst] = refl;
                vals[worst] = f_refl;
            }
        } else if f_refl < vals[second] {
            pts[worst] = refl;
            vals[worst] = f_refl;
        } else {
            let outside = f_refl < vals[worst];
            let cont: [f64; K] = if outside {
                std::array::from_fn(|j| cen[j] + 0.5 * (refl[j] - cen[j]))
            } else {
                std::array::from_fn(|j| cen[j] + 0.5 * (pts[worst][j] - cen[j]))
            };
            let f_cont = f(&cont);
            evals += 1;
            if (outside && f_cont <= f_refl) || (!outside && f_cont < vals[worst]) {
                pts[worst] = cont;
                vals[worst] = f_cont;
            } else {
                for &idx in &order[1..] {
                    for j in 0..K {
                        pts[idx][j] = pts[best][j] + 0.5 * (pts[idx][j] - pts[best][j]);
                    }
                    vals[idx] = f(&pts[idx]);
                    evals += 1;
                }
            }
        }
    }
    order.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
    (vals[order[0]], pts[order[0]])
}

fn sigmoid(x: f64) -> f64 {
    1.0 / (1.0 + (-x.clamp(-60.0, 60.0)).exp())
}

fn eval_flare_shape(t: f64, peak: f64, width: f64, rise: f64) -> f64 {
    let x = (t - peak) / width;
    let y = if x < 0.0 { x / rise } else { x };
    lens::flare(y)
}

// ---- Residual & peak discovery inside the event window ----

fn find_event_features(
    d: &Data,
    best: &lens::Fit,
    gamma: f64,
    span: f64,
    ev_box: Option<(f64, f64)>,
) -> (Vec<(f64, f64)>, Vec<f64>) {
    let (t0, te, u0, rho) = (best.t0, best.te, best.u0, best.rho);
    // Evaluate best single-lens shape and residuals inside the actual event window.
    let shape: Vec<f64> = d
        .t
        .iter()
        .map(|&t| {
            let u = ((t - t0) / te).hypot(u0);
            match rho {
                Some(r) => lens::magnification(u, r, gamma),
                None => lens::point(u.max(1e-12)),
            }
        })
        .collect();
    let mut fluxes = Vec::new();
    lens::solve(d, &shape, true, &mut fluxes);

    let (win_lo, win_hi, scan_te) = match ev_box {
        Some((ep_mid, ep_span)) if te > 0.35 * span || te > 3.0 * ep_span => {
            (ep_mid - 0.8 * ep_span, ep_mid + 0.8 * ep_span, (0.45 * ep_span).max(1e-4))
        }
        Some((ep_mid, ep_span)) => (
            (t0 - 3.5 * te).min(ep_mid - 0.7 * ep_span),
            (t0 + 3.5 * te).max(ep_mid + 0.7 * ep_span),
            te.max(0.45 * ep_span).min(0.4 * span),
        ),
        None => {
            let ste = te.min(0.35 * span);
            (t0 - 3.5 * ste, t0 + 3.5 * ste, ste)
        }
    };
    let mut ev_t = Vec::new();
    let mut ev_res = Vec::new();
    let mut ev_ex = Vec::new();
    let mut ev_w = Vec::new();
    for (b, &[fs, fb]) in d.bands.windows(2).zip(&fluxes) {
        let base_level = fb + fs;
        for i in b[0]..b[1] {
            if d.t[i] >= win_lo && d.t[i] <= win_hi {
                ev_t.push(d.t[i]);
                ev_res.push(d.f[i] - (fb + fs * shape[i]));
                ev_ex.push(d.f[i] - base_level);
                ev_w.push(d.w[i]);
            }
        }
    }
    if ev_t.len() < 4 {
        return (vec![(t0, 0.1 * scan_te)], vec![t0 - 0.3 * scan_te, t0 + 0.3 * scan_te]);
    }
    // Sort by time across bands for multi-scale residual scanning.
    let mut perm: Vec<usize> = (0..ev_t.len()).collect();
    perm.sort_by(|&a, &b| ev_t[a].total_cmp(&ev_t[b]));
    let ts: Vec<f64> = perm.iter().map(|&i| ev_t[i]).collect();
    let res: Vec<f64> = perm.iter().map(|&i| ev_res[i]).collect();
    let ex: Vec<f64> = perm.iter().map(|&i| ev_ex[i]).collect();
    let ws: Vec<f64> = perm.iter().map(|&i| ev_w[i]).collect();

    // Prefix sums of residual and excess for fast O(N) multi-width box search.
    let mut sw = vec![0.0; ts.len() + 1];
    let mut sr = vec![0.0; ts.len() + 1];
    let mut sx = vec![0.0; ts.len() + 1];
    for i in 0..ts.len() {
        let q = ws[i] * ws[i];
        sw[i + 1] = sw[i] + q;
        sr[i + 1] = sr[i] + q * res[i];
        sx[i + 1] = sx[i] + q * ex[i];
    }

    let mut res_boxes: Vec<(f64, f64, f64)> = Vec::new();
    let mut ex_boxes: Vec<(f64, f64, f64)> = Vec::new();
    for frac in [0.015, 0.04, 0.10, 0.25] {
        let width = (frac * scan_te).max(1e-4);
        let mut lo = 0;
        for hi in 0..ts.len() {
            while ts[hi] - ts[lo] > width {
                lo += 1;
            }
            if hi > lo {
                let wsum = sw[hi + 1] - sw[lo];
                if wsum > 0.0 {
                    let mid = 0.5 * (ts[lo] + ts[hi]);
                    let snr_r = (sr[hi + 1] - sr[lo]).abs() / wsum.sqrt();
                    res_boxes.push((snr_r, mid, width));
                    let snr_x = (sx[hi + 1] - sx[lo]) / wsum.sqrt();
                    ex_boxes.push((snr_x, mid, width));
                }
            }
        }
    }
    res_boxes.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut res_peaks: Vec<(f64, f64)> = Vec::new();
    for &(_, mid, width) in &res_boxes {
        if res_peaks.iter().all(|&(pm, pw)| (mid - pm).abs() > (0.5 * (width + pw)).max(0.06 * scan_te)) {
            res_peaks.push((mid, width));
            if res_peaks.len() >= 3 {
                break;
            }
        }
    }
    if res_peaks.is_empty() {
        res_peaks.push((t0, 0.1 * scan_te));
    }

    // Two best separated positive-excess peaks (for double-horn caustic / wide binary seeding).
    ex_boxes.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut flux_peaks: Vec<f64> = Vec::new();
    for &(_, mid, width) in &ex_boxes {
        if flux_peaks.iter().all(|&pm| (mid - pm).abs() > width.max(0.10 * scan_te)) {
            flux_peaks.push(mid);
            if flux_peaks.len() >= 3 {
                break;
            }
        }
    }
    (res_peaks, flux_peaks)
}

/// Time interval `[lo_t, hi_t]` containing all >4-sigma excursions from each band's median.
fn deviant_extent(d: &Data) -> Option<(f64, f64)> {
    let mut dev_times = Vec::new();
    for b in d.bands.windows(2) {
        let mut vals: Vec<f64> = d.f[b[0]..b[1]].to_vec();
        if vals.len() < 10 {
            continue;
        }
        vals.sort_by(f64::total_cmp);
        let med = vals[vals.len() / 2];
        let mut devs: Vec<f64> = (b[0]..b[1]).map(|i| (d.f[i] - med).abs() * d.w[i]).collect();
        devs.sort_by(f64::total_cmp);
        let scale = (1.4826 * devs[devs.len() / 2]).max(1.0);
        for i in b[0]..b[1] {
            if (d.f[i] - med).abs() * d.w[i] > 4.0 * scale {
                dev_times.push(d.t[i]);
            }
        }
    }
    if dev_times.len() < 3 {
        return None;
    }
    dev_times.sort_by(f64::total_cmp);
    // Trim at most one stray 4-sigma noise point at each end when there are >= 10 deviant points.
    if dev_times.len() >= 10 {
        Some((dev_times[1], dev_times[dev_times.len() - 2]))
    } else {
        Some((dev_times[0], *dev_times.last().unwrap()))
    }
}

/// Check whether all significant excursions lie inside a single contiguous brightening episode
/// covering at most 38% of the time span, with a genuinely quiet baseline outside that window.
///
/// Rescues double-horned or wide binary caustics where the single-lens fit locked onto one
/// sharp spike and therefore counted the second spike of the same event in `base.elsewhere`.
/// Returns `(ep_mid, ep_span, out_unit)` when rescued.
fn localized_episode(d: &Data, span: f64, elsewhere_limit: f64) -> Option<(f64, f64, f64)> {
    if d.t.len() < 30 || !span.is_finite() || span <= 0.0 {
        return None;
    }
    let (lo_t, hi_t) = deviant_extent(d)?;
    let ep_span = hi_t - lo_t;
    if ep_span > 0.38 * span {
        return None;
    }
    let pad = (0.08 * ep_span).max(0.01 * span);
    let (win_lo, win_hi) = (lo_t - pad, hi_t + pad);

    // Measure outside weighted baseline, outside variance, net brightening, and quietness outside [win_lo, win_hi].
    let mut outside_n = 0usize;
    let mut outside_chi2 = 0.0;
    let mut max_run = 0.0f64;
    let mut max_pos_snr = 0.0f64;
    let mut max_neg_snr = 0.0f64;
    for b in d.bands.windows(2) {
        let (mut sw, mut sf) = (0.0, 0.0);
        for i in b[0]..b[1] {
            if d.t[i] < win_lo || d.t[i] > win_hi {
                let q = d.w[i] * d.w[i];
                sw += q;
                sf += q * d.f[i];
            }
        }
        if sw <= 0.0 {
            continue;
        }
        let out_mean = sf / sw;
        let mut times = Vec::new();
        let mut sums = vec![[0.0; 2]];
        for i in b[0]..b[1] {
            let r = d.f[i] - out_mean;
            if d.t[i] < win_lo || d.t[i] > win_hi {
                let q = d.w[i] * d.w[i];
                outside_n += 1;
                outside_chi2 += q * r * r;
                let last = sums[times.len()];
                sums.push([last[0] + q, last[1] + q * r]);
                times.push(d.t[i]);
            } else {
                let snr = r * d.w[i];
                max_pos_snr = max_pos_snr.max(snr);
                max_neg_snr = max_neg_snr.max(-snr);
            }
        }
        let mut width = ep_span.max(0.02 * span);
        for _ in 0..4 {
            let mut lo = 0;
            for hi in 0..times.len() {
                while times[hi] - times[lo] > width {
                    lo += 1;
                }
                if hi >= lo + 2 {
                    let q = (sums[hi + 1][1] - sums[lo][1]) / (sums[hi + 1][0] - sums[lo][0]).sqrt();
                    max_run = max_run.max(q.abs());
                }
            }
            width *= 0.5;
        }
    }
    if outside_n < 20 || (outside_n as f64) < 0.45 * d.t.len() as f64 {
        return None;
    }
    // Microlensing is strictly a brightening relative to baseline; do not rescue deep dip episodes.
    if max_pos_snr <= 1.5 * max_neg_snr {
        return None;
    }
    let out_unit = (outside_chi2 / outside_n as f64).max(1.0);
    if max_run / out_unit.sqrt() <= elsewhere_limit {
        Some((0.5 * (lo_t + hi_t), ep_span.max(0.02 * span), out_unit))
    } else {
        None
    }
}

// ---- Model 1: Physical single flare (rise <= max_flare_rise) & Double physical flare ----

fn fit_physical_flare(d: &Data, base: &Report, span: f64, max_rise: f64) -> (f64, [f64; 3]) {
    let ln_max_r = max_rise.ln();
    let ln_w_lo = (1e-6 * span).ln();
    let ln_w_hi = (5.0 * span).ln();
    let eval = |data: &Data, p: &[f64; 3]| -> f64 {
        let peak = p[0];
        let width = p[1].clamp(ln_w_lo, ln_w_hi).exp();
        let rise = p[2].clamp(-5.0, ln_max_r).exp();
        let shape: Vec<f64> = data.t.iter().map(|&t| eval_flare_shape(t, peak, width, rise)).collect();
        let mut fl = Vec::new();
        lens::solve(data, &shape, false, &mut fl)
    };

    if base.flare.rise <= max_rise {
        let p = [base.flare.peak, base.flare.width.ln(), base.flare.rise.ln()];
        return (base.flare.chi2, p);
    }

    let w_thin = base.flare.width.min(0.15 * span).max(1e-4);
    let thin = d.thin(base.flare.peak, w_thin);
    let mut best = (f64::INFINITY, [base.flare.peak, base.flare.width.ln(), 0.0]);
    for &shift in &[-0.5, 0.0, 0.5] {
        for &r in &[-1.0, 0.0, ln_max_r * 0.9] {
            let start = [base.flare.peak + shift * base.flare.width, base.flare.width.ln(), r];
            let step = [0.25 * base.flare.width.max(1e-3), 0.4, 0.4];
            let cand = nelder_mead(start, step, 140, |p| eval(&thin, p));
            if cand.0 < best.0 {
                best = cand;
            }
        }
    }
    let (_, p) = nelder_mead(best.1, [0.05 * best.1[1].exp(), 0.1, 0.1], 80, |p| eval(d, p));
    let p_clamped = [p[0], p[1].clamp(ln_w_lo, ln_w_hi), p[2].clamp(-5.0, ln_max_r)];
    (eval(d, &p_clamped), p_clamped)
}

fn fit_double_flare(
    d: &Data,
    thin: &Data,
    phys_flare: [f64; 3],
    res_peaks: &[(f64, f64)],
    flux_peaks: &[f64],
    span: f64,
    max_rise: f64,
) -> DoubleFlareFit {
    // Physical multi-peak stellar flares have fast-to-moderate rises (rise <= 1.8); capping rise
    // prevents a second component from turning backwards to impersonate a slow-rise/cliff-drop caustic exit.
    let ln_max_r = max_rise.min(1.8).ln();
    let ln_w_lo = (1e-6 * span).ln();
    let ln_w_hi = (5.0 * span).ln();
    let eval = |data: &Data, p: &[f64; 6]| -> f64 {
        let (p1, w1, r1) = (p[0], p[1].clamp(ln_w_lo, ln_w_hi).exp(), p[2].clamp(-5.0, ln_max_r).exp());
        let (p2, w2, r2) = (p[3], p[4].clamp(ln_w_lo, ln_w_hi).exp(), p[5].clamp(-5.0, ln_max_r).exp());
        let mut chi2 = data.lost;
        let mut basis = Vec::new();
        for b in data.bands.windows(2) {
            basis.clear();
            for &t in &data.t[b[0]..b[1]] {
                basis.push([1.0, eval_flare_shape(t, p1, w1, r1), eval_flare_shape(t, p2, w2, r2)]);
            }
            let (c, _) = solve_basis_band(&data.f[b[0]..b[1]], &data.w[b[0]..b[1]], &basis, 3, 0b11, f64::NEG_INFINITY);
            chi2 += c;
        }
        chi2
    };

    let w0 = phys_flare[1].exp().clamp(1e-4, 0.35 * span);
    let r0 = phys_flare[2].clamp(-5.0, ln_max_r);
    let mut starts: Vec<[f64; 6]> = Vec::new();
    for &(rp, rw) in res_peaks.iter().take(2) {
        let w2 = rw.clamp(1e-4, 0.35 * span);
        starts.push([phys_flare[0], w0.ln(), r0, rp, w2.ln(), -0.5]);
    }
    if flux_peaks.len() >= 2 {
        let (a, b) = (flux_peaks[0].min(flux_peaks[1]), flux_peaks[0].max(flux_peaks[1]));
        let w = (0.35 * (b - a)).clamp(1e-4, 0.35 * span);
        starts.push([a, w.ln(), -0.5, b, w.ln(), -0.5]);
    }
    starts.push([phys_flare[0] - 0.5 * w0, (0.6 * w0).ln(), -0.5, phys_flare[0] + 0.8 * w0, (0.6 * w0).ln(), -0.5]);

    let mut best = (f64::INFINITY, starts[0]);
    for s in starts {
        let w_s1 = s[1].exp().max(1e-4);
        let w_s2 = s[4].exp().max(1e-4);
        let step = [0.25 * w_s1, 0.35, 0.4, 0.25 * w_s2, 0.35, 0.4];
        let cand = nelder_mead(s, step, 220, |p| eval(thin, p));
        if cand.0 < best.0 {
            best = cand;
        }
    }
    let w_b1 = best.1[1].exp().max(1e-4);
    let w_b2 = best.1[4].exp().max(1e-4);
    let (_, p) = nelder_mead(best.1, [0.06 * w_b1, 0.12, 0.15, 0.06 * w_b2, 0.12, 0.15], 120, |p| eval(d, p));
    let pc = [
        p[0],
        p[1].clamp(ln_w_lo, ln_w_hi),
        p[2].clamp(-5.0, ln_max_r),
        p[3],
        p[4].clamp(ln_w_lo, ln_w_hi),
        p[5].clamp(-5.0, ln_max_r),
    ];
    let chi2 = eval(d, &pc);
    DoubleFlareFit {
        peak1: pc[0],
        width1: pc[1].exp(),
        rise1: pc[2].exp(),
        peak2: pc[3],
        width2: pc[4].exp(),
        rise2: pc[5].exp(),
        chi2,
    }
}

// ---- Model 2: Time-varying-mass / truncated microlensing ----

fn fit_mass_drop(d: &Data, thin: &Data, base: &Report, span: f64, ev_box: Option<(f64, f64)>) -> MassDropFit {
    let best_b = base.best();
    let t0_b = best_b.t0;
    let te_b = best_b.te.clamp(1e-4, 0.5 * span);
    let u0_b = best_b.u0.clamp(0.01, 1.8);
    let ln_te_lo = (1e-6 * span).ln();
    let ln_te_hi = (5.0 * span).ln();

    // Parameters: [t0, ln(te), u0^2, (t_drop - t0)/te, ln(tau_drop / te), logit(f_rem)]
    let decode = |p: &[f64; 6]| -> (f64, f64, f64, f64, f64, f64) {
        let t0 = p[0];
        let te = p[1].clamp(ln_te_lo, ln_te_hi).exp();
        let u0 = p[2].clamp(1e-6, 4.0).sqrt();
        let t_drop = t0 + p[3].clamp(-1.5, 2.0) * te;
        let tau_drop = p[4].clamp(-5.5, -0.7).exp() * te;
        let f_rem = 0.98 * sigmoid(p[5].clamp(-8.0, 4.0));
        (t0, te, u0, t_drop, tau_drop, f_rem)
    };

    let eval = |data: &Data, p: &[f64; 6]| -> f64 {
        let (t0, te, u0, t_drop, tau_drop, f_rem) = decode(p);
        let shape: Vec<f64> = data
            .t
            .iter()
            .map(|&t| mass_drop_magnification(t, t0, te, u0, t_drop, tau_drop, f_rem))
            .collect();
        let mut fl = Vec::new();
        lens::solve(data, &shape, true, &mut fl)
    };

    let mut starts: Vec<[f64; 6]> = Vec::new();
    // Seed both near PSPL t0 and shifted slightly later (since early truncation pulls apparent peak left).
    for &(dt0_frac, drop_off) in &[(0.0, 0.25), (0.25, 0.0), (0.0, -0.15), (0.4, -0.25)] {
        for &(ln_tau, logit_f) in &[(-3.2, -3.5), (-2.0, -1.2)] {
            starts.push([t0_b + dt0_frac * te_b, te_b.ln(), u0_b * u0_b, drop_off, ln_tau, logit_f]);
        }
    }
    if let Some((ep_mid, ep_span)) = ev_box {
        let te_e = (0.35 * ep_span).clamp(1e-4, 0.5 * span);
        starts.push([ep_mid, te_e.ln(), 0.12, 0.1, -3.0, -3.5]);
        starts.push([ep_mid + 0.2 * te_e, te_e.ln(), 0.12, -0.1, -2.5, -2.0]);
    }
    // Also seed near a reversed-flare peak if the flare fit had a slow rise.
    if base.flare.rise > 2.0 {
        let te_f = (0.6 * base.flare.width * base.flare.rise).clamp(1e-4, 0.5 * span);
        starts.push([base.flare.peak, te_f.ln(), 0.09, 0.05, -3.0, -3.5]);
        starts.push([base.flare.peak + 0.2 * te_f, te_f.ln(), 0.09, -0.15, -3.5, -4.0]);
    }

    let mut scored: Vec<(f64, [f64; 6])> = starts.into_iter().map(|s| (eval(thin, &s), s)).collect();
    scored.sort_by(|a, b| a.0.total_cmp(&b.0));
    scored.truncate(4);

    let mut best = (f64::INFINITY, scored[0].1);
    for (_, s) in scored {
        let te_s = s[1].clamp(ln_te_lo, ln_te_hi).exp();
        let step = [0.25 * te_s, 0.35, 0.2 * s[2].max(0.05), 0.3, 0.5, 1.0];
        let cand = nelder_mead(s, step, 240, |p| eval(thin, p));
        if cand.0 < best.0 {
            best = cand;
        }
    }
    let te_best = best.1[1].clamp(ln_te_lo, ln_te_hi).exp();
    let (_, p) = nelder_mead(best.1, [0.06 * te_best, 0.1, 0.05 * best.1[2].max(0.04), 0.08, 0.2, 0.4], 140, |p| {
        eval(d, p)
    });
    let chi2 = eval(d, &p);
    let (t0, te, u0, t_drop, tau_drop, f_rem) = decode(&p);
    MassDropFit { t0, te, u0, t_drop, tau_drop, f_rem, chi2 }
}

// ---- Model 3: Paczynski envelope + localized anomaly (single bump/dip OR double-horn fold caustic) ----

/// Fit `PSPL + 1 localized Gaussian bump/dip` (5 nonlinear + 1 linear amp per band)
/// and `PSPL + double-horn fold caustic + U-trough` (7 nonlinear + 3 non-negative linear amps per band),
/// returning whichever wins in BIC.
#[allow(clippy::too_many_arguments)]
fn fit_caustic_models(
    d: &Data,
    thin: &Data,
    base: &Report,
    res_peaks: &[(f64, f64)],
    flux_peaks: &[f64],
    span: f64,
    unit: f64,
    ev_box: Option<(f64, f64)>,
) -> (CausticFit, f64) {
    let n = d.t.len() as f64;
    let n_bands = d.bands.len().saturating_sub(1);
    let best_b = base.best();
    let (t0_b, te_b, u0_b) = match ev_box {
        Some((ep_mid, ep_span)) if best_b.te > 0.35 * span => {
            (ep_mid, (0.35 * ep_span).clamp(1e-4, 0.35 * span), 0.35)
        }
        _ => (best_b.t0, best_b.te.clamp(1e-4, 0.5 * span), best_b.u0.clamp(0.01, 1.8)),
    };
    let ln_te_lo = (1e-6 * span).ln();
    let ln_te_hi = (5.0 * span).ln();

    // Estimate median cadence inside the event so anomaly widths cannot collapse onto 1 noisy point.
    let mut dts: Vec<f64> = d.t.windows(2).map(|w| w[1] - w[0]).filter(|&x| x > 0.0).collect();
    dts.sort_by(f64::total_cmp);
    let dt_min = dts.get(dts.len() / 4).copied().unwrap_or(1e-4).max(1e-5);

    // ---- 3a: PSPL + 1 localized bump/dip (planetary / single caustic spike) ----
    // Params: [t0, ln(te), u0^2, (t1 - t0)/te, ln(w1 / te)]
    // Constrain w1 <= 0.30 * te so a negative dip on a wing cannot mimic a flare's steep rise.
    let eval_one = |data: &Data, p: &[f64; 5]| -> f64 {
        let t0 = p[0];
        let te = p[1].clamp(ln_te_lo, ln_te_hi).exp();
        let u0 = p[2].clamp(1e-6, 4.0).sqrt();
        let t1 = t0 + p[3].clamp(-2.0, 2.0) * te;
        let w1 = (p[4].clamp(-4.5, 0.30f64.ln()).exp() * te).max(1.5 * dt_min);
        let mut chi2 = data.lost;
        let mut basis = Vec::new();
        for (b, &least) in data.bands.windows(2).zip(&data.least_blend) {
            basis.clear();
            let mut max_ex = 0.0f64;
            for &t in &data.t[b[0]..b[1]] {
                let a = lens::point(((t - t0) / te).hypot(u0).max(1e-12)) - 1.0;
                max_ex = max_ex.max(a);
                let g = (-0.5 * ((t - t1) / w1).powi(2)).exp();
                basis.push([1.0, a, g]);
            }
            // Col 1 (Paczynski host) non-negative; Col 2 (localized perturbation) signed.
            let (mut c, coeffs) = solve_basis_band(&data.f[b[0]..b[1]], &data.w[b[0]..b[1]], &basis, 3, 0b01, least);
            // Physical lensing floor: model must stay >= baseline (A >= 1) and Paczynski host must carry real flux.
            let host_peak = coeffs[1] * max_ex;
            if coeffs[2] < 0.0 {
                // Reject negative perturbations that push total flux below baseline or exceed 92% of local host excess.
                let host_at_t1 = coeffs[1] * (lens::point(((t1 - t0) / te).hypot(u0).max(1e-12)) - 1.0);
                if -coeffs[2] > 0.92 * host_at_t1 || w1 > 0.25 * te {
                    // Fall back to non-negative bump.
                    let (c_pos, co_pos) = solve_basis_band(&data.f[b[0]..b[1]], &data.w[b[0]..b[1]], &basis, 3, 0b11, least);
                    c = c_pos;
                    if co_pos[1] * max_ex < 0.06 * (co_pos[1] * max_ex + co_pos[2].max(0.0)) {
                        c += 1e6;
                    }
                }
            } else if host_peak < 0.06 * (host_peak + coeffs[2].abs()) {
                // Prevent dummy zero-host fits where a lone Gaussian replaces the Paczynski envelope.
                c += 1e6;
            }
            chi2 += c;
        }
        chi2
    };

    let mut starts1: Vec<[f64; 5]> = Vec::new();
    for &(rp, rw) in res_peaks.iter().take(3) {
        let off = ((rp - t0_b) / te_b).clamp(-1.8, 1.8);
        let lw = (rw / te_b).clamp(0.015, 0.25).ln();
        starts1.push([t0_b, te_b.ln(), u0_b * u0_b, off, lw]);
    }
    if let Some((ep_mid, ep_span)) = ev_box {
        let te_e = (0.35 * ep_span).clamp(1e-4, 0.35 * span);
        for &(rp, rw) in res_peaks.iter().take(2) {
            let off = ((rp - ep_mid) / te_e).clamp(-1.8, 1.8);
            let lw = (rw / te_e).clamp(0.015, 0.25).ln();
            starts1.push([ep_mid, te_e.ln(), 0.12, off, lw]);
        }
    }
    starts1.push([t0_b, te_b.ln(), u0_b * u0_b, 0.0, -2.5f64]);

    let mut best1 = (f64::INFINITY, starts1[0]);
    for s in starts1 {
        let te_s = s[1].clamp(ln_te_lo, ln_te_hi).exp();
        let step = [0.2 * te_s, 0.3, 0.2 * s[2].max(0.05), 0.25, 0.5];
        let cand = nelder_mead(s, step, 180, |p| eval_one(thin, p));
        if cand.0 < best1.0 {
            best1 = cand;
        }
    }
    let te1_b = best1.1[1].clamp(ln_te_lo, ln_te_hi).exp();
    let (_, p1) = nelder_mead(best1.1, [0.05 * te1_b, 0.1, 0.05 * best1.1[2].max(0.04), 0.08, 0.2], 100, |p| {
        eval_one(d, p)
    });
    let chi2_one = eval_one(d, &p1);
    let te1 = p1[1].clamp(ln_te_lo, ln_te_hi).exp();
    let u0_1 = p1[2].clamp(1e-6, 4.0).sqrt();
    let t1_1 = p1[0] + p1[3].clamp(-2.0, 2.0) * te1;
    let w1_1 = (p1[4].clamp(-4.5, 0.30f64.ln()).exp() * te1).max(1.5 * dt_min);
    let k_one = 5 + n_bands;
    let bic_one = chi2_one / unit + k_one as f64 * n.ln();

    // ---- 3b: PSPL + Double-horn fold-caustic crossing + elevated U-trough ----
    // Params: [t0, ln(te), u0^2, (t_mid - t0)/te, ln(half_sep / te), ln(w1 / te), ln(w2 / te)]
    // Entry horn has steep outer rise + 1/sqrt(dt) inner fold decay; exit horn has 1/sqrt(dt) inner
    // fold rise + steep outer cliff drop (opposite parity from a double stellar flare).
    // All 4 shape amplitudes [fs, c_horn1, c_horn2, c_trough] are strictly NON-NEGATIVE.
    let eval_two = |data: &Data, p: &[f64; 7]| -> f64 {
        let t0 = p[0];
        let te = p[1].clamp(ln_te_lo, ln_te_hi).exp();
        let u0 = p[2].clamp(1e-6, 4.0).sqrt();
        let t_mid = t0 + p[3].clamp(-1.8, 1.8) * te;
        let half_sep = (p[4].clamp(-3.5, 0.7).exp() * te).max(2.0 * dt_min);
        let t1 = t_mid - half_sep;
        let t2 = t_mid + half_sep;
        let w1 = (p[5].clamp(-4.8, 0.28f64.ln()).exp() * te).max(1.5 * dt_min);
        let w2 = (p[6].clamp(-4.8, 0.28f64.ln()).exp() * te).max(1.5 * dt_min);
        let mut chi2 = data.lost;
        let mut basis = Vec::new();
        for (b, &least) in data.bands.windows(2).zip(&data.least_blend) {
            basis.clear();
            let mut max_ex = 0.0f64;
            for &t in &data.t[b[0]..b[1]] {
                let a = lens::point(((t - t0) / te).hypot(u0).max(1e-12)) - 1.0;
                max_ex = max_ex.max(a);
                let s_in = sigmoid((t - t1) / (0.6 * w1));
                let s_out = sigmoid((t2 - t) / (0.6 * w2));
                let h1 = if t < t1 {
                    (-0.5 * ((t - t1) / (0.6 * w1)).powi(2)).exp()
                } else {
                    (1.0 + (t - t1) / w1).powf(-0.5) * s_out
                };
                let h2 = if t > t2 {
                    (-0.5 * ((t - t2) / (0.6 * w2)).powi(2)).exp()
                } else {
                    (1.0 + (t2 - t) / w2).powf(-0.5) * s_in
                };
                let trough = s_in * s_out;
                basis.push([1.0, a, h1, h2, trough]);
            }
            let (mut c, coeffs) = solve_basis_band(&data.f[b[0]..b[1]], &data.w[b[0]..b[1]], &basis, 5, 0b1111, least);
            // Require Paczynski wings to carry at least 2.5% of total peak excess (rejects zero-host flares
            // while allowing high-magnification caustic crossings over modest wings).
            let host_peak = coeffs[1] * max_ex;
            let extra_peak = coeffs[2] + coeffs[3] + coeffs[4];
            if host_peak < 0.025 * (host_peak + extra_peak) {
                c += 1e6;
            }
            chi2 += c;
        }
        chi2
    };

    let mut starts2: Vec<[f64; 7]> = Vec::new();
    if flux_peaks.len() >= 2 {
        let (a, b) = (flux_peaks[0].min(flux_peaks[1]), flux_peaks[0].max(flux_peaks[1]));
        let mid_off = ((0.5 * (a + b) - t0_b) / te_b).clamp(-1.5, 1.5);
        let hsep = (0.5 * (b - a) / te_b).clamp(0.04, 1.8).ln();
        starts2.push([t0_b, te_b.ln(), u0_b * u0_b, mid_off, hsep, -2.5, -2.5]);
    }
    if res_peaks.len() >= 2 {
        let (a, b) = (res_peaks[0].0.min(res_peaks[1].0), res_peaks[0].0.max(res_peaks[1].0));
        let mid_off = ((0.5 * (a + b) - t0_b) / te_b).clamp(-1.5, 1.5);
        let hsep = (0.5 * (b - a) / te_b).clamp(0.04, 1.8).ln();
        starts2.push([t0_b, te_b.ln(), u0_b * u0_b, mid_off, hsep, -2.6, -2.6]);
    }
    if let Some((ep_mid, ep_span)) = ev_box {
        let te_e = (0.35 * ep_span).clamp(1e-4, 0.35 * span);
        if flux_peaks.len() >= 2 {
            let (a, b) = (flux_peaks[0].min(flux_peaks[1]), flux_peaks[0].max(flux_peaks[1]));
            let mid_off = ((0.5 * (a + b) - ep_mid) / te_e).clamp(-1.5, 1.5);
            let hsep = (0.5 * (b - a) / te_e).clamp(0.04, 1.8).ln();
            starts2.push([ep_mid, te_e.ln(), 0.12, mid_off, hsep, -2.6, -2.6]);
        }
        starts2.push([ep_mid, te_e.ln(), 0.12, 0.0, 0.6f64.ln(), -2.5, -2.5]);
        starts2.push([ep_mid, te_e.ln(), 0.25, 0.0, 1.0f64.ln(), -2.5, -2.5]);
    }
    starts2.push([t0_b, te_b.ln(), u0_b * u0_b, 0.0, -1.0f64, -2.5, -2.5]);

    let mut best2 = (f64::INFINITY, starts2[0]);
    for s in starts2 {
        let te_s = s[1].clamp(ln_te_lo, ln_te_hi).exp();
        let step = [0.2 * te_s, 0.3, 0.2 * s[2].max(0.05), 0.25, 0.45, 0.5, 0.5];
        let cand = nelder_mead(s, step, 220, |p| eval_two(thin, p));
        if cand.0 < best2.0 {
            best2 = cand;
        }
    }
    let te2_b = best2.1[1].clamp(ln_te_lo, ln_te_hi).exp();
    let (_, p2) = nelder_mead(
        best2.1,
        [0.05 * te2_b, 0.1, 0.05 * best2.1[2].max(0.04), 0.08, 0.15, 0.2, 0.2],
        120,
        |p| eval_two(d, p),
    );
    let chi2_two = eval_two(d, &p2);
    let te2 = p2[1].clamp(ln_te_lo, ln_te_hi).exp();
    let u0_2 = p2[2].clamp(1e-6, 4.0).sqrt();
    let t_mid2 = p2[0] + p2[3].clamp(-1.8, 1.8) * te2;
    let hsep2 = (p2[4].clamp(-3.5, 0.7).exp() * te2).max(2.0 * dt_min);
    let w1_2 = (p2[5].clamp(-4.8, 0.28f64.ln()).exp() * te2).max(1.5 * dt_min);
    let w2_2 = (p2[6].clamp(-4.8, 0.28f64.ln()).exp() * te2).max(1.5 * dt_min);
    let k_two = 7 + 3 * n_bands;
    let bic_two = chi2_two / unit + k_two as f64 * n.ln();

    if bic_two < bic_one {
        (
            CausticFit {
                t0: p2[0],
                te: te2,
                u0: u0_2,
                t1: t_mid2 - hsep2,
                w1: w1_2,
                t2: Some(t_mid2 + hsep2),
                w2: Some(w2_2),
                chi2: chi2_two,
                double_horn: true,
            },
            bic_two,
        )
    } else {
        (
            CausticFit {
                t0: p1[0],
                te: te1,
                u0: u0_1,
                t1: t1_1,
                w1: w1_1,
                t2: None,
                w2: None,
                chi2: chi2_one,
                double_horn: false,
            },
            bic_one,
        )
    }
}

/// Run single-lens baseline plus second-stage anomalous microlensing screening on one star.
pub fn classify(bands: &[Band], opt: Options) -> Option<AnomalousReport> {
    let base = lens::classify(bands, opt.base)?;
    let n = base.point.n as f64;
    let mut unit = base.noise.max(1.0);
    let bic_with = |chi2: f64, k: usize, u: f64| chi2 / u + k as f64 * n.ln();

    let best_lens_chi2 = base.disc.as_ref().map_or(base.point.chi2, |d| d.chi2.min(base.point.chi2));
    let mut lens_bic = base.disc.as_ref().map_or(f64::INFINITY, |d| bic_with(d.chi2, 4, unit)).min(bic_with(base.point.chi2, 3, unit));
    let improvement = (base.chi2_constant - best_lens_chi2.min(base.flare.chi2)) / unit;
    let elsewhere_limit = (opt.base.max_elsewhere * improvement.sqrt()).max(7.0);
    let quiet_outside = base.elsewhere <= elsewhere_limit;

    // Fast path: nothing skips second-stage optimization completely.
    if base.verdict == Verdict::Nothing {
        let flare_bic = bic_with(base.flare.chi2, 3, unit);
        return Some(AnomalousReport {
            verdict: AnomalousVerdict::Nothing,
            base,
            quiet_outside,
            physical_flare_chi2: f64::NAN,
            double_flare: None,
            mass_drop: None,
            caustic: None,
            lens_bic,
            flare_bic,
            mass_drop_bic: f64::INFINITY,
            caustic_bic: f64::INFINITY,
            anomaly_preference: 0.0,
            anomaly_gain: 0.0,
        });
    }

    // If baseline `elsewhere` fired, check whether all excursions sit inside one compact brightening
    // episode (e.g., a wide double-horned binary caustic whose second horn landed outside the 1-spike fit).
    let mut ep_hint: Option<(f64, f64)> = None;
    let d_pre = if !quiet_outside {
        let d = Data::new(bands, opt.base.max_source);
        let (first, last) = d.t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &t| (a.0.min(t), a.1.max(t)));
        let span = (last - first).max(1e-6);
        if let Some((ep_mid, ep_span, out_unit)) = localized_episode(&d, span, elsewhere_limit) {
            ep_hint = Some((ep_mid, ep_span));
            unit = out_unit;
            lens_bic = base
                .disc
                .as_ref()
                .map_or(f64::INFINITY, |df| bic_with(df.chi2, 4, unit))
                .min(bic_with(base.point.chi2, 3, unit));
            Some((d, first, last, span))
        } else {
            let flare_bic = bic_with(base.flare.chi2, 3, unit);
            return Some(AnomalousReport {
                verdict: AnomalousVerdict::Variable,
                base,
                quiet_outside: false,
                physical_flare_chi2: f64::NAN,
                double_flare: None,
                mass_drop: None,
                caustic: None,
                lens_bic,
                flare_bic,
                mass_drop_bic: f64::INFINITY,
                caustic_bic: f64::INFINITY,
                anomaly_preference: 0.0,
                anomaly_gain: 0.0,
            });
        }
    } else {
        None
    };

    // Fast path for clean ordinary fast-rise flares (rise <= 1.5, low misfit, strongly beats lens).
    if ep_hint.is_none()
        && base.verdict == Verdict::Flare
        && base.flare.rise <= opt.max_flare_rise.min(1.5)
        && base.misfit <= 1.8
        && base.preference < -25.0
    {
        let flare_bic = bic_with(base.flare.chi2, 3, unit);
        return Some(AnomalousReport {
            verdict: AnomalousVerdict::Flare,
            physical_flare_chi2: base.flare.chi2,
            base,
            quiet_outside: true,
            double_flare: None,
            mass_drop: None,
            caustic: None,
            lens_bic,
            flare_bic,
            mass_drop_bic: f64::INFINITY,
            caustic_bic: f64::INFINITY,
            anomaly_preference: flare_bic - lens_bic,
            anomaly_gain: 0.0,
        });
    }

    let (d, first, last, span) = d_pre.unwrap_or_else(|| {
        let d = Data::new(bands, opt.base.max_source);
        let (first, last) = d.t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &t| (a.0.min(t), a.1.max(t)));
        let span = (last - first).max(1e-6);
        (d, first, last, span)
    });
    let n_bands = d.bands.len().saturating_sub(1);
    let bic = |chi2: f64, k: usize| bic_with(chi2, k, unit);

    // Compact event bounding box prevents diverged single-lens `te` (> span) from smearing caustic spikes.
    let ev_box = ep_hint.or_else(|| {
        let (lo_t, hi_t) = deviant_extent(&d)?;
        let s = hi_t - lo_t;
        if s <= 0.45 * span {
            Some((0.5 * (lo_t + hi_t), s.max(0.01 * span)))
        } else {
            None
        }
    });

    let best_single = base.best();
    let thin_center = ev_box.map_or(best_single.t0, |(m, _)| if best_single.te > 0.35 * span { m } else { best_single.t0 });
    let thin_width = match ev_box {
        Some((_, ep_span)) => (0.25 * ep_span).min(best_single.te).max(0.002 * span),
        None => best_single.te.min(0.15 * span).max(base.flare.width.min(0.15 * span)),
    };
    let thin = d.thin(thin_center, thin_width);
    let (res_peaks, flux_peaks) = find_event_features(&d, best_single, opt.base.gamma, span, ev_box);

    let (phys_flare_chi2, phys_flare_p) = fit_physical_flare(&d, &base, span, opt.max_flare_rise);
    let phys_flare_bic = bic(phys_flare_chi2, 3);

    let double_flare = fit_double_flare(&d, &thin, phys_flare_p, &res_peaks, &flux_peaks, span, opt.max_flare_rise);
    let double_flare_bic = bic(double_flare.chi2, 6 + n_bands);
    let flare_bic = phys_flare_bic.min(double_flare_bic);

    let mass_drop = fit_mass_drop(&d, &thin, &base, span, ev_box);
    let mass_drop_bic = bic(mass_drop.chi2, 6);

    let (caustic, caustic_bic) = fit_caustic_models(&d, &thin, &base, &res_peaks, &flux_peaks, span, unit, ev_box);

    let best_anom_bic = mass_drop_bic.min(caustic_bic);
    let anomaly_preference = flare_bic - best_anom_bic;
    let anomaly_gain = lens_bic - best_anom_bic;

    let whole = match ep_hint {
        Some((ep_mid, ep_span)) => {
            ep_mid - 0.5 * ep_span > first + 0.01 * span && ep_mid + 0.5 * ep_span < last - 0.01 * span
        }
        None => base.whole,
    };

    // Decision logic: compare all competing physical families honestly in BIC.
    let single_flare_wins = phys_flare_bic + opt.base.margin < lens_bic
        && phys_flare_bic + opt.base.margin < best_anom_bic
        && phys_flare_bic <= double_flare_bic + opt.base.margin;
    let multi_flare_wins = double_flare_bic + opt.base.margin < phys_flare_bic
        && double_flare_bic + opt.base.margin < lens_bic
        && double_flare_bic + opt.base.margin < best_anom_bic;

    let mass_drop_valid = mass_drop.f_rem <= opt.max_f_rem
        && mass_drop_bic + opt.anomaly_margin < lens_bic
        && mass_drop_bic + opt.base.margin < flare_bic
        && mass_drop_bic <= caustic_bic + opt.base.margin;

    let caustic_valid = caustic_bic + opt.anomaly_margin < lens_bic
        && caustic_bic + opt.base.margin < flare_bic;

    let verdict = if mass_drop_valid && mass_drop_bic <= caustic_bic {
        if !whole { AnomalousVerdict::Unclear } else { AnomalousVerdict::MassDropLens }
    } else if caustic_valid {
        if !whole { AnomalousVerdict::Unclear } else { AnomalousVerdict::AnomalousLens }
    } else if mass_drop_valid {
        if !whole { AnomalousVerdict::Unclear } else { AnomalousVerdict::MassDropLens }
    } else if multi_flare_wins {
        AnomalousVerdict::MultiFlare
    } else if single_flare_wins && base.misfit <= opt.base.max_misfit && ep_hint.is_none() {
        AnomalousVerdict::Flare
    } else if ep_hint.is_none() && base.verdict == Verdict::Lens && lens_bic + opt.base.margin < flare_bic {
        AnomalousVerdict::SingleLens
    } else if base.misfit > opt.base.max_misfit || ep_hint.is_some() {
        // High-SNR complex event whose baseline is quiet: check if lensing still beats flares clearly.
        if best_anom_bic + opt.base.margin < flare_bic && best_anom_bic < lens_bic {
            if !whole {
                AnomalousVerdict::Unclear
            } else if mass_drop_bic < caustic_bic && mass_drop.f_rem <= opt.max_f_rem {
                AnomalousVerdict::MassDropLens
            } else {
                AnomalousVerdict::AnomalousLens
            }
        } else if double_flare_bic + opt.base.margin < best_anom_bic.min(lens_bic) {
            AnomalousVerdict::MultiFlare
        } else {
            AnomalousVerdict::OtherAnomaly
        }
    } else if phys_flare_bic + opt.base.margin < lens_bic.min(best_anom_bic) {
        AnomalousVerdict::Flare
    } else {
        AnomalousVerdict::Unclear
    };

    Some(AnomalousReport {
        verdict,
        base,
        quiet_outside: true,
        physical_flare_chi2: phys_flare_chi2,
        double_flare: Some(double_flare),
        mass_drop: Some(mass_drop),
        caustic: Some(caustic),
        lens_bic,
        flare_bic,
        mass_drop_bic,
        caustic_bic,
        anomaly_preference,
        anomaly_gain,
    })
}

/// Classify many stars in parallel.
pub fn classify_all(stars: &[Vec<Band>], opt: Options) -> Vec<Option<AnomalousReport>> {
    stars.par_iter().map(|b| classify(b, opt)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_curve(n: usize, dt: f64, shape: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
        let f = t
            .iter()
            .enumerate()
            .map(|(i, &ti)| 100.0 * shape(ti) + 50.0 + ((i * 7919) % 101) as f64 / 45.0 - 1.11)
            .collect();
        (t, f, vec![1.0; n])
    }

    #[test]
    fn mass_drop_limits_match_pspl_and_baseline() {
        let a_full = mass_drop_magnification(1.0, 0.0, 1.0, 0.3, 0.2, 0.05, 1.0);
        let a_ps = lens::point(1.0f64.hypot(0.3));
        assert!((a_full - a_ps).abs() < 1e-14);
        let a_late = mass_drop_magnification(2.0, 0.0, 1.0, 0.3, 0.0, 0.02, 0.0);
        assert!((a_late - 1.0).abs() < 1e-12);
    }

    #[test]
    fn classifies_mass_drop_lens_and_not_as_flare() {
        let (t, f, e) = make_curve(2500, 0.02, |ti| mass_drop_magnification(ti, 25.0, 2.0, 0.2, 25.3, 0.12, 0.05));
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, AnomalousVerdict::MassDropLens, "{r:?}");
        let md = r.mass_drop.as_ref().unwrap();
        assert!(md.f_rem < 0.25 && (md.t_drop - 25.3).abs() < 0.3, "{md:?}");
    }

    #[test]
    fn classifies_caustic_substructure_as_anomalous_lens() {
        let (t, f, e) = make_curve(2500, 0.02, |ti| {
            let ps = lens::point(((ti - 25.0) / 3.0).hypot(0.35));
            let h1 = 1.8 * (-0.5 * ((ti - 24.1) / 0.12).powi(2)).exp();
            let h2 = 1.6 * (-0.5 * ((ti - 25.8) / 0.12).powi(2)).exp();
            let tr = 0.7 * sigmoid((ti - 24.1) / 0.12) * sigmoid((25.8 - ti) / 0.12);
            ps + h1 + h2 + tr
        });
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, AnomalousVerdict::AnomalousLens, "{r:?}");
    }

    #[test]
    fn rescues_wide_double_horned_caustic_from_elsewhere() {
        // Two sharp caustic horns separated by 4.5 days over a broader host: single-lens fit
        // snaps onto one horn and flags the other in `base.elsewhere`, yet the episode is compact.
        let (t, f, e) = make_curve(3600, 0.02, |ti| {
            let ps = lens::point(((ti - 36.0) / 4.0).hypot(0.6));
            let h1 = 3.5 * (-0.5 * ((ti - 33.8) / 0.15).powi(2)).exp();
            let h2 = 2.8 * (-0.5 * ((ti - 38.2) / 0.15).powi(2)).exp();
            let tr = 0.6 * sigmoid((ti - 33.8) / 0.15) * sigmoid((38.2 - ti) / 0.15);
            ps + h1 + h2 + tr
        });
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert!(r.quiet_outside, "{r:?}");
        assert_eq!(r.verdict, AnomalousVerdict::AnomalousLens, "{r:?}");
    }

    #[test]
    fn classifies_double_flare_as_multi_flare_not_lens() {
        let (t, f, e) = make_curve(2500, 0.01, |ti| {
            1.0 + 3.0 * eval_flare_shape(ti, 12.0, 0.15, 0.3) + 2.2 * eval_flare_shape(ti, 12.45, 0.18, 0.4)
        });
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, AnomalousVerdict::MultiFlare, "{r:?}");
    }

    #[test]
    fn keeps_clean_single_lens_as_single_lens() {
        let (t, f, e) = make_curve(2500, 0.02, |ti| lens::point(((ti - 25.0) / 2.0).hypot(0.3)));
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, AnomalousVerdict::SingleLens, "{r:?}");
    }

    #[test]
    fn rejects_periodic_variable_as_variable() {
        // 3.5 cycles over 50 d: one cycle exceeds min_improvement, and elsewhere catches the others.
        let (t, f, e) = make_curve(2500, 0.02, |ti| {
            let phase = (2.0 * std::f64::consts::PI * ti / 14.0).sin().max(0.0).powi(4);
            1.0 + 0.8 * phase
        });
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, AnomalousVerdict::Variable, "{r:?}");
    }
}
