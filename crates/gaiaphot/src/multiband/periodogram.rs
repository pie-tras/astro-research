//! Multi-harmonic GLS, multi-band Lomb–Scargle (VanderPlas & Ivezić 2015),
//! flux-space periodograms, spectral window functions, and cadence alias flagging.

use crate::ls::{Grid, turns};
use crate::simd::sincos_turns;
use anyhow::{Result, bail};
use rayon::prelude::*;

/// Maximum number of Fourier harmonics supported by [`gls_harmonic`] and [`flux_periodogram`].
pub const MAX_HARMONICS: usize = 5;
/// Maximum number of per-band residual harmonics supported by [`multiband_ls`].
pub const MAX_BAND_HARMONICS: usize = 2;

const RIDGE_FALLBACK: f64 = 1e-12;
const PAR_CHUNK: usize = 64;
const MAX_STACK_DIM: usize = 2 * MAX_HARMONICS + 1;

/// Standard cadence alias frequencies (cycles per day).
const STANDARD_ALIASES: &[(&str, f64)] = &[
    ("solar_day", 1.000_000),
    ("sidereal_day", 1.002_738),
    ("gaia_spin_2cd", 2.0),
    ("gaia_spin_4cd", 4.0),
    ("gaia_spin_8cd", 8.0),
    ("gaia_spin_12cd", 12.0),
];

/// A single photometric band time series for [`MultiBandCurve`].
#[derive(Clone, Copy, Debug)]
pub struct BandSeries<'a> {
    pub name: &'a str,
    pub time: &'a [f64],
    pub flux: &'a [f64],
    pub err: &'a [f64],
}

/// Collection of photometric bands sharing a physical period.
#[derive(Clone, Debug)]
pub struct MultiBandCurve<'a> {
    pub bands: Vec<BandSeries<'a>>,
}

/// Options controlling the regularized multi-band Lomb–Scargle model.
#[derive(Clone, Copy, Debug)]
pub struct MultiBandOptions {
    /// Shared base Fourier harmonic count (`1..=5`).
    pub nterms_base: usize,
    /// Per-band residual Fourier harmonic count (`0..=2`).
    pub nterms_band: usize,
    /// L2 Tikhonov penalty on shared base harmonic coefficients (`>= 0`).
    pub reg_base: f64,
    /// L2 Tikhonov penalty on per-band residual harmonic coefficients (`>= 0`).
    pub reg_band: f64,
}

impl Default for MultiBandOptions {
    fn default() -> Self {
        Self { nterms_base: 1, nterms_band: 1, reg_base: 0.0, reg_band: 1e-6 }
    }
}

/// Parameters controlling [`check_aliases`].
#[derive(Clone, Copy, Debug)]
pub struct AliasOptions {
    /// Frequency proximity tolerance in cycles per time unit (days).
    pub tol_df: f64,
    /// Upper frequency bound when scanning the spectral window function `W(f)`.
    pub max_window_freq: f64,
    /// Grid oversampling factor for the spectral window function `W(f)`.
    pub window_samples_per_peak: f64,
    /// Minimum window power `W(f)` considered a significant cadence peak.
    pub min_window_power: f64,
    /// Whether to compare `f_peak` against standard solar/sidereal/Gaia spin frequencies.
    pub check_standard_aliases: bool,
}

impl Default for AliasOptions {
    fn default() -> Self {
        Self {
            tol_df: 0.01,
            max_window_freq: 15.0,
            window_samples_per_peak: 5.0,
            min_window_power: 0.25,
            check_standard_aliases: true,
        }
    }
}

/// Result of checking a candidate peak frequency against known and empirical cadence aliases.
#[derive(Clone, Debug, PartialEq)]
pub struct AliasReport {
    pub is_alias: bool,
    pub window_power_at_peak: f64,
    pub matched_aliases: Vec<String>,
}

struct PreparedSingle {
    t: Vec<f64>,
    w: Vec<f64>,
    wr: Vec<f64>,
    yy: f64,
}

fn validate_grid(grid: Grid) -> Result<()> {
    if grid.n == 0 {
        bail!("frequency grid must be non-empty");
    }
    if !grid.f0.is_finite() || !grid.df.is_finite() || grid.df < 0.0 {
        bail!("frequency grid parameters must be finite with df >= 0");
    }
    Ok(())
}

fn validate_single_and_prepare(t: &[f64], y: &[f64], dy: &[f64], nterms: usize) -> Result<PreparedSingle> {
    if nterms == 0 || nterms > MAX_HARMONICS {
        bail!("nterms must be in 1..={MAX_HARMONICS}, got {nterms}");
    }
    if t.len() != y.len() || t.len() != dy.len() {
        bail!("mismatched input lengths: t={}, y={}, dy={}", t.len(), y.len(), dy.len());
    }
    if t.is_empty() {
        bail!("input time series must be non-empty");
    }
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut sw = 0.0;
    for i in 0..t.len() {
        if !t[i].is_finite() {
            bail!("non-finite timestamp at index {i}");
        }
        if !y[i].is_finite() {
            bail!("non-finite value at index {i}");
        }
        if !dy[i].is_finite() || dy[i] <= 0.0 {
            bail!("invalid uncertainty {} at index {i}: must be finite and > 0", dy[i]);
        }
        lo = lo.min(t[i]);
        hi = hi.max(t[i]);
        sw += 1.0 / (dy[i] * dy[i]);
    }
    if !sw.is_finite() || sw <= 0.0 {
        bail!("sum of inverse-variance weights is not finite and positive");
    }
    let t_mid = 0.5 * (lo + hi);
    let inv_sw = 1.0 / sw;
    let mut w = Vec::with_capacity(t.len());
    let mut mean = 0.0;
    for (&yi, &ei) in y.iter().zip(dy) {
        let wi = (1.0 / (ei * ei)) * inv_sw;
        w.push(wi);
        mean += wi * yi;
    }
    let mut tc = Vec::with_capacity(t.len());
    let mut wr = Vec::with_capacity(t.len());
    let mut yy = 0.0;
    let is_constant = y.iter().all(|&yi| yi == y[0]);
    for ((&ti, &yi), &wi) in t.iter().zip(y).zip(&w) {
        let ri = if is_constant { 0.0 } else { yi - mean };
        tc.push(ti - t_mid);
        wr.push(wi * ri);
        yy += wi * ri * ri;
    }
    Ok(PreparedSingle { t: tc, w, wr, yy })
}

/// Factor symmetric positive-definite matrix `a` (stored lower-triangular in row-major `d×d`)
/// into lower-triangular `l` and solve `A x = b` via forward/back substitution.
/// Returns `Some(dot(b, x))` if SPD (all pivots `> tol`), or `None` if rank-deficient.
fn cholesky_solve_into(a: &[f64], l: &mut [f64], b: &[f64], x: &mut [f64], d: usize, tol: f64) -> Option<f64> {
    for r in 0..d {
        let row = r * d;
        for c in 0..=r {
            let mut sum = a[row + c];
            let crow = c * d;
            for k in 0..c {
                sum -= l[row + k] * l[crow + k];
            }
            if r == c {
                if !sum.is_finite() || sum <= tol {
                    return None;
                }
                l[row + c] = sum.sqrt();
            } else {
                l[row + c] = sum / l[crow + c];
            }
        }
    }
    // Forward substitution: L z = b (stored temporarily in x).
    for r in 0..d {
        let row = r * d;
        let mut sum = b[r];
        for k in 0..r {
            sum -= l[row + k] * x[k];
        }
        x[r] = sum / l[row + r];
    }
    // Backward substitution: L^T x = z.
    for r in (0..d).rev() {
        let mut sum = x[r];
        for k in (r + 1)..d {
            sum -= l[k * d + r] * x[k];
        }
        x[r] = sum / l[r * d + r];
    }
    let mut btx = 0.0;
    for r in 0..d {
        btx += b[r] * x[r];
    }
    Some(btx)
}

#[inline]
fn eval_harmonics(f: f64, tc: f64, nterms: usize, cos_buf: &mut [f64], sin_buf: &mut [f64]) {
    let (s1, c1) = sincos_turns::<false>(turns::<true>(f, tc));
    cos_buf[0] = c1;
    sin_buf[0] = s1;
    for m in 1..nterms {
        let cp = cos_buf[m - 1];
        let sp = sin_buf[m - 1];
        cos_buf[m] = cp * c1 - sp * s1;
        sin_buf[m] = sp * c1 + cp * s1;
    }
}

fn gls_harmonic_at(p: &PreparedSingle, f: f64, nterms: usize) -> f64 {
    if p.yy <= 0.0 || !p.yy.is_finite() {
        return 0.0;
    }
    let d = 2 * nterms + 1;
    let mut a = [0.0f64; MAX_STACK_DIM * MAX_STACK_DIM];
    let mut b = [0.0f64; MAX_STACK_DIM];
    let mut phi = [0.0f64; MAX_STACK_DIM];
    let mut cs = [0.0f64; MAX_HARMONICS];
    let mut sn = [0.0f64; MAX_HARMONICS];
    phi[0] = 1.0;

    for i in 0..p.t.len() {
        let wi = p.w[i];
        let wri = p.wr[i];
        eval_harmonics(f, p.t[i], nterms, &mut cs, &mut sn);
        for m in 0..nterms {
            phi[1 + 2 * m] = cs[m];
            phi[2 + 2 * m] = sn[m];
        }
        for r in 0..d {
            let pr = phi[r];
            let wpr = wi * pr;
            b[r] += wri * pr;
            let row = r * d;
            for c in 0..=r {
                a[row + c] += wpr * phi[c];
            }
        }
    }

    let mut l = [0.0f64; MAX_STACK_DIM * MAX_STACK_DIM];
    let mut x = [0.0f64; MAX_STACK_DIM];
    if let Some(btx) = cholesky_solve_into(&a[..d * d], &mut l[..d * d], &b[..d], &mut x[..d], d, RIDGE_FALLBACK) {
        return (btx / p.yy).clamp(0.0, 1.0);
    }

    // Rank-deficient normal matrix: retry with a tiny ridge on the harmonic terms (leaving intercept unpenalized).
    for r in 1..d {
        a[r * d + r] += RIDGE_FALLBACK;
    }
    if let Some(btx) = cholesky_solve_into(&a[..d * d], &mut l[..d * d], &b[..d], &mut x[..d], d, 0.0) {
        let mut ridge_quad = 0.0;
        for &xj in &x[1..d] {
            ridge_quad += RIDGE_FALLBACK * xj * xj;
        }
        return ((btx + ridge_quad) / p.yy).clamp(0.0, 1.0);
    }
    // Extreme degenerate fallback: add ridge to intercept too.
    a[0] += RIDGE_FALLBACK;
    if let Some(btx) = cholesky_solve_into(&a[..d * d], &mut l[..d * d], &b[..d], &mut x[..d], d, 0.0) {
        let mut ridge_quad = 0.0;
        for &xj in &x[..d] {
            ridge_quad += RIDGE_FALLBACK * xj * xj;
        }
        return ((btx + ridge_quad) / p.yy).clamp(0.0, 1.0);
    }
    0.0
}

/// Multi-harmonic floating-mean (generalized) Lomb–Scargle periodogram on a single thread.
///
/// Fits `y(t) = c_0 + sum_{m=1..=nterms} [a_m cos(2π m f t) + b_m sin(2π m f t)]` with
/// inverse-variance weights using SPD Cholesky on the `(2K+1)×(2K+1)` normal equations
/// (time centered at `t_mid`, weights normalized to sum to 1, `1e-12` ridge fallback when
/// rank-deficient). Returns standard normalized power in `[0, 1]`.
///
/// When `nterms == 1`, matches [`crate::ls::power_par`] to `< 1e-11` on non-degenerate grids.
pub fn gls_harmonic(t: &[f64], y: &[f64], dy: &[f64], grid: Grid, nterms: usize) -> Result<Vec<f64>> {
    validate_grid(grid)?;
    let p = validate_single_and_prepare(t, y, dy, nterms)?;
    if p.yy <= 0.0 || !p.yy.is_finite() {
        return Ok(vec![0.0; grid.n]);
    }
    Ok((0..grid.n).map(|i| gls_harmonic_at(&p, grid.freq(i), nterms)).collect())
}

/// Rayon-parallel version of [`gls_harmonic`].
pub fn gls_harmonic_par(t: &[f64], y: &[f64], dy: &[f64], grid: Grid, nterms: usize) -> Result<Vec<f64>> {
    validate_grid(grid)?;
    let p = validate_single_and_prepare(t, y, dy, nterms)?;
    if p.yy <= 0.0 || !p.yy.is_finite() {
        return Ok(vec![0.0; grid.n]);
    }
    let mut out = vec![0.0; grid.n];
    out.par_chunks_mut(PAR_CHUNK).enumerate().for_each(|(c, chunk)| {
        let start = c * PAR_CHUNK;
        for (k, slot) in chunk.iter_mut().enumerate() {
            *slot = gls_harmonic_at(&p, grid.freq(start + k), nterms);
        }
    });
    Ok(out)
}

/// Flux-space multi-harmonic GLS periodogram accepting arbitrary finite fluxes
/// (including zero and negative difference fluxes) without magnitude conversion.
pub fn flux_periodogram(t: &[f64], flux: &[f64], err: &[f64], grid: Grid, nterms: usize) -> Result<Vec<f64>> {
    gls_harmonic(t, flux, err, grid, nterms)
}

/// Rayon-parallel version of [`flux_periodogram`].
pub fn flux_periodogram_par(t: &[f64], flux: &[f64], err: &[f64], grid: Grid, nterms: usize) -> Result<Vec<f64>> {
    gls_harmonic_par(t, flux, err, grid, nterms)
}

struct PreparedMultiBand {
    n_bands: usize,
    t: Vec<f64>,
    w: Vec<f64>,
    wr: Vec<f64>,
    band_idx: Vec<usize>,
    chi2_0: f64,
}

fn prepare_multiband(curve: &MultiBandCurve<'_>, opt: MultiBandOptions) -> Result<PreparedMultiBand> {
    if opt.nterms_base == 0 || opt.nterms_base > MAX_HARMONICS {
        bail!("nterms_base must be in 1..={MAX_HARMONICS}, got {}", opt.nterms_base);
    }
    if opt.nterms_band > MAX_BAND_HARMONICS {
        bail!("nterms_band must be in 0..={MAX_BAND_HARMONICS}, got {}", opt.nterms_band);
    }
    if !opt.reg_base.is_finite() || opt.reg_base < 0.0 {
        bail!("reg_base must be finite and >= 0, got {}", opt.reg_base);
    }
    if !opt.reg_band.is_finite() || opt.reg_band < 0.0 {
        bail!("reg_band must be finite and >= 0, got {}", opt.reg_band);
    }
    if curve.bands.is_empty() {
        bail!("MultiBandCurve must contain at least one band");
    }

    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut total_w = 0.0;
    let mut raw_bands: Vec<(Vec<f64>, Vec<f64>, Vec<f64>)> = Vec::with_capacity(curve.bands.len());

    for (bi, band) in curve.bands.iter().enumerate() {
        if band.time.len() != band.flux.len() || band.time.len() != band.err.len() {
            bail!(
                "band {bi} ({}) has mismatched lengths: time={}, flux={}, err={}",
                band.name,
                band.time.len(),
                band.flux.len(),
                band.err.len()
            );
        }
        let mut bt = Vec::new();
        let mut bf = Vec::new();
        let mut bw = Vec::new();
        for i in 0..band.time.len() {
            let ti = band.time[i];
            let fi = band.flux[i];
            let ei = band.err[i];
            if ti.is_finite() && fi.is_finite() && ei.is_finite() && ei > 0.0 {
                let wi = 1.0 / (ei * ei);
                if wi.is_finite() && wi > 0.0 {
                    lo = lo.min(ti);
                    hi = hi.max(ti);
                    total_w += wi;
                    bt.push(ti);
                    bf.push(fi);
                    bw.push(wi);
                }
            }
        }
        if !bt.is_empty() {
            raw_bands.push((bt, bf, bw));
        }
    }

    if raw_bands.is_empty() || !total_w.is_finite() || total_w <= 0.0 {
        bail!("no usable finite observations with positive errors across bands");
    }

    let n_bands = raw_bands.len();
    let total_pts: usize = raw_bands.iter().map(|(bt, _, _)| bt.len()).sum();
    let t_mid = 0.5 * (lo + hi);
    let inv_total_w = 1.0 / total_w;

    let mut t = Vec::with_capacity(total_pts);
    let mut w = Vec::with_capacity(total_pts);
    let mut wr = Vec::with_capacity(total_pts);
    let mut band_idx = Vec::with_capacity(total_pts);
    let mut chi2_0 = 0.0;

    for (bi, (bt, bf, bw)) in raw_bands.into_iter().enumerate() {
        let mut sum_w = 0.0;
        let mut sum_wf = 0.0;
        for (&fi, &wi) in bf.iter().zip(&bw) {
            let wn = wi * inv_total_w;
            sum_w += wn;
            sum_wf += wn * fi;
        }
        let mu_b = sum_wf / sum_w;
        let is_const_band = bf.iter().all(|&fi| fi == bf[0]);
        for ((&ti, &fi), &wi) in bt.iter().zip(&bf).zip(&bw) {
            let wn = wi * inv_total_w;
            let r = if is_const_band { 0.0 } else { fi - mu_b };
            t.push(ti - t_mid);
            w.push(wn);
            wr.push(wn * r);
            band_idx.push(bi);
            chi2_0 += wn * r * r;
        }
    }

    Ok(PreparedMultiBand { n_bands, t, w, wr, band_idx, chi2_0 })
}

struct MultiBandScratch {
    a: Vec<f64>,
    l: Vec<f64>,
    b: Vec<f64>,
    x: Vec<f64>,
    reg: Vec<f64>,
    active_idx: Vec<usize>,
    active_val: Vec<f64>,
}

impl MultiBandScratch {
    fn new(p: &PreparedMultiBand, opt: MultiBandOptions) -> Self {
        let n_base = 2 * opt.nterms_base;
        let n_band_h = 2 * opt.nterms_band;
        let d = p.n_bands + n_base + p.n_bands * n_band_h;
        let mut reg = vec![0.0; d];
        for r in &mut reg[p.n_bands..p.n_bands + n_base] {
            *r = opt.reg_base;
        }
        for r in &mut reg[p.n_bands + n_base..] {
            *r = opt.reg_band;
        }
        let n_active = 1 + n_base + n_band_h;
        Self {
            a: vec![0.0; d * d],
            l: vec![0.0; d * d],
            b: vec![0.0; d],
            x: vec![0.0; d],
            reg,
            active_idx: vec![0; n_active],
            active_val: vec![0.0; n_active],
        }
    }
}

fn multiband_ls_at(p: &PreparedMultiBand, opt: MultiBandOptions, f: f64, ws: &mut MultiBandScratch) -> f64 {
    if p.chi2_0 <= 0.0 || !p.chi2_0.is_finite() {
        return 0.0;
    }
    let nb = p.n_bands;
    let n_base_terms = opt.nterms_base;
    let n_band_terms = opt.nterms_band;
    let max_terms = n_base_terms.max(n_band_terms);
    let d = ws.b.len();
    let base_off = nb;
    let band_off = nb + 2 * n_base_terms;
    let band_stride = 2 * n_band_terms;

    ws.a.fill(0.0);
    ws.b.fill(0.0);
    let mut cs = [0.0f64; MAX_HARMONICS];
    let mut sn = [0.0f64; MAX_HARMONICS];

    for i in 0..p.t.len() {
        let bi = p.band_idx[i];
        let wi = p.w[i];
        let wri = p.wr[i];
        eval_harmonics(f, p.t[i], max_terms, &mut cs, &mut sn);

        let mut k = 0;
        ws.active_idx[k] = bi;
        ws.active_val[k] = 1.0;
        k += 1;
        for m in 0..n_base_terms {
            ws.active_idx[k] = base_off + 2 * m;
            ws.active_val[k] = cs[m];
            k += 1;
            ws.active_idx[k] = base_off + 2 * m + 1;
            ws.active_val[k] = sn[m];
            k += 1;
        }
        let b_start = band_off + bi * band_stride;
        for m in 0..n_band_terms {
            ws.active_idx[k] = b_start + 2 * m;
            ws.active_val[k] = cs[m];
            k += 1;
            ws.active_idx[k] = b_start + 2 * m + 1;
            ws.active_val[k] = sn[m];
            k += 1;
        }

        // Accumulate lower triangle only; active indices are strictly increasing.
        for r in 0..k {
            let ir = ws.active_idx[r];
            let vr = ws.active_val[r];
            let wvr = wi * vr;
            ws.b[ir] += wri * vr;
            let row = ir * d;
            for c in 0..=r {
                let ic = ws.active_idx[c];
                ws.a[row + ic] += wvr * ws.active_val[c];
            }
        }
    }

    for r in 0..d {
        ws.a[r * d + r] += ws.reg[r];
    }

    if let Some(btx) = cholesky_solve_into(&ws.a, &mut ws.l, &ws.b, &mut ws.x, d, RIDGE_FALLBACK) {
        let mut reg_quad = 0.0;
        for r in nb..d {
            reg_quad += ws.reg[r] * ws.x[r] * ws.x[r];
        }
        return ((btx + reg_quad) / p.chi2_0).clamp(0.0, 1.0);
    }

    // Rank-deficient fallback: add a tiny extra ridge on all harmonic terms without mutating `ws.reg`.
    for r in nb..d {
        ws.a[r * d + r] += RIDGE_FALLBACK;
    }
    if let Some(btx) = cholesky_solve_into(&ws.a, &mut ws.l, &ws.b, &mut ws.x, d, 0.0) {
        let mut reg_quad = 0.0;
        for r in nb..d {
            reg_quad += (ws.reg[r] + RIDGE_FALLBACK) * ws.x[r] * ws.x[r];
        }
        ((btx + reg_quad) / p.chi2_0).clamp(0.0, 1.0)
    } else {
        0.0
    }
}

/// Multi-band Lomb–Scargle periodogram (VanderPlas & Ivezić 2015) with shared base harmonics,
/// unregularized per-band zero-point offsets, and L2-regularized per-band residual harmonics.
///
/// Each band's weighted mean is subtracted prior to fitting so arbitrary zero-point offsets do
/// not bias power. Returns `P(f) = 1 - chi2(f) / chi2_band_means` clamped to `[0, 1]`.
pub fn multiband_ls(curve: &MultiBandCurve<'_>, grid: Grid, opt: MultiBandOptions) -> Result<Vec<f64>> {
    validate_grid(grid)?;
    let p = prepare_multiband(curve, opt)?;
    if p.chi2_0 <= 0.0 || !p.chi2_0.is_finite() {
        return Ok(vec![0.0; grid.n]);
    }
    let mut ws = MultiBandScratch::new(&p, opt);
    Ok((0..grid.n).map(|i| multiband_ls_at(&p, opt, grid.freq(i), &mut ws)).collect())
}

/// Rayon-parallel version of [`multiband_ls`].
pub fn multiband_ls_par(curve: &MultiBandCurve<'_>, grid: Grid, opt: MultiBandOptions) -> Result<Vec<f64>> {
    validate_grid(grid)?;
    let p = prepare_multiband(curve, opt)?;
    if p.chi2_0 <= 0.0 || !p.chi2_0.is_finite() {
        return Ok(vec![0.0; grid.n]);
    }
    let mut out = vec![0.0; grid.n];
    out.par_chunks_mut(PAR_CHUNK)
        .enumerate()
        .for_each_init(|| MultiBandScratch::new(&p, opt), |ws, (c, chunk)| {
            let start = c * PAR_CHUNK;
            for (k, slot) in chunk.iter_mut().enumerate() {
                *slot = multiband_ls_at(&p, opt, grid.freq(start + k), ws);
            }
        });
    Ok(out)
}

fn prepare_window(t: &[f64], dy: Option<&[f64]>) -> (Vec<f64>, Vec<f64>) {
    if let Some(err) = dy {
        assert_eq!(t.len(), err.len(), "dy length must match t");
    }
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut sw = 0.0;
    let mut tc = Vec::new();
    let mut w = Vec::new();

    for i in 0..t.len() {
        let ti = t[i];
        if !ti.is_finite() {
            continue;
        }
        let wi = match dy {
            Some(err) => {
                let ei = err[i];
                if !ei.is_finite() || ei <= 0.0 {
                    continue;
                }
                1.0 / (ei * ei)
            }
            None => 1.0,
        };
        if !wi.is_finite() || wi <= 0.0 {
            continue;
        }
        lo = lo.min(ti);
        hi = hi.max(ti);
        sw += wi;
        tc.push(ti);
        w.push(wi);
    }
    if tc.is_empty() || !sw.is_finite() || sw <= 0.0 {
        return (Vec::new(), Vec::new());
    }
    let t_mid = 0.5 * (lo + hi);
    let inv_sw = 1.0 / sw;
    for ti in &mut tc {
        *ti -= t_mid;
    }
    for wi in &mut w {
        *wi *= inv_sw;
    }
    (tc, w)
}

#[inline]
fn window_power_at(tc: &[f64], w: &[f64], f: f64) -> f64 {
    if tc.is_empty() || !f.is_finite() {
        return 0.0;
    }
    let mut re = 0.0;
    let mut im = 0.0;
    for (&ti, &wi) in tc.iter().zip(w) {
        let (s, c) = sincos_turns::<false>(turns::<true>(f, ti));
        re += wi * c;
        im -= wi * s;
    }
    (re * re + im * im).clamp(0.0, 1.0)
}

/// Largest window power within `tol` of `f`. The steps are a tenth of a peak's width.
fn window_peak_near(tc: &[f64], w: &[f64], f: f64, tol: f64) -> f64 {
    let (lo, hi) = tc.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &t| (a.min(t), b.max(t)));
    let steps = (10.0 * tol * (hi - lo)).ceil().clamp(1.0, 1e5) as i64;
    (-steps..=steps).map(|k| window_power_at(tc, w, f + tol * k as f64 / steps as f64)).fold(0.0, f64::max)
}

/// Exact weighted spectral window function:
/// `W(f) = |sum w_j exp(-2π i f t_j)|^2 / (sum w_j)^2`.
///
/// Uses uniform weights when `dy` is `None`, and inverse-variance weights `1 / dy^2` otherwise.
/// Non-finite times and non-finite/non-positive errors are ignored.
pub fn window_function(t: &[f64], dy: Option<&[f64]>, grid: Grid) -> Vec<f64> {
    let (tc, w) = prepare_window(t, dy);
    if tc.is_empty() || grid.n == 0 {
        return vec![0.0; grid.n];
    }
    (0..grid.n).map(|i| window_power_at(&tc, &w, grid.freq(i))).collect()
}

/// Check a candidate peak frequency `f_peak` against:
/// 1. the window power `W(f_peak)` directly,
/// 2. standard cadence frequencies (1.000 c/d solar day, 1.002738 c/d sidereal day,
///    and Gaia 6-h spin harmonics 2, 4, 8, 12 c/d) when `check_standard_aliases` is enabled. They count only if the
///    data's own window has a peak there (`W >= min_window_power` within `tol_df`): a telescope that observes around
///    the clock has no daily alias,
/// 3. top local maxima of the data's spectral window function `W(f)`, and
/// 4. beat frequencies `|f_peak ± f_win|` landing on another significant window peak.
///
/// This finds peaks made by the cadence alone. It cannot tell a true frequency `f` from its aliases `f ± f_win`: with one
/// observation a night, a signal at 0.3 c/d also peaks at 1.3 and 0.7 c/d, and none of the three is flagged. To decide
/// between them, compare the fits.
pub fn check_aliases(f_peak: f64, t: &[f64], dy: Option<&[f64]>, opt: &AliasOptions) -> AliasReport {
    let (tc, w) = prepare_window(t, dy);
    if tc.is_empty() || !f_peak.is_finite() {
        return AliasReport { is_alias: false, window_power_at_peak: 0.0, matched_aliases: Vec::new() };
    }
    let window_power_at_peak = window_power_at(&tc, &w, f_peak);
    let mut matched_aliases = Vec::new();
    let f_abs = f_peak.abs();

    if window_power_at_peak >= opt.min_window_power {
        matched_aliases.push(format!("window_peak({f_abs:.5}cd,W={window_power_at_peak:.3})"));
    }

    if opt.check_standard_aliases {
        for &(name, f_std) in STANDARD_ALIASES {
            if (f_abs - f_std).abs() <= opt.tol_df && window_peak_near(&tc, &w, f_std, opt.tol_df) >= opt.min_window_power {
                matched_aliases.push(format!("{name}({f_std:.6}cd)"));
            }
        }
    }

    if tc.len() >= 2 && opt.max_window_freq > 0.0 && opt.window_samples_per_peak > 0.0 {
        let grid = Grid::auto(&tc, opt.window_samples_per_peak, opt.max_window_freq);
        if grid.n >= 3 {
            let wf: Vec<f64> = (0..grid.n).map(|i| window_power_at(&tc, &w, grid.freq(i))).collect();
            // Skip the DC main lobe starting at f ~ 0 so genuine long-period sampling isn't reported as an alias peak.
            let mut start = 0usize;
            while start < wf.len() && wf[start] >= 0.5 * opt.min_window_power {
                start += 1;
            }
            let mut peaks: Vec<(f64, f64)> = Vec::new();
            let lo_idx = start.max(1);
            for i in lo_idx..wf.len().saturating_sub(1) {
                let wi = wf[i];
                if wi >= opt.min_window_power && wi >= wf[i - 1] && wi >= wf[i + 1] {
                    peaks.push((grid.freq(i), wi));
                }
            }
            peaks.sort_by(|a, b| b.1.total_cmp(&a.1));
            peaks.truncate(10);

            for &(f_win, w_win) in &peaks {
                if (f_abs - f_win).abs() <= opt.tol_df {
                    matched_aliases.push(format!("window_max({f_win:.5}cd,W={w_win:.3})"));
                }
                // Guard beat tests away from DC so very-low-frequency astrophysical signals do not match |f_win - f_peak| ~ f_win.
                if f_abs > 2.0 * opt.tol_df {
                    for (sign, f_beat) in [("-", (f_abs - f_win).abs()), ("+", f_abs + f_win)] {
                        if f_beat > 2.0 * opt.tol_df && f_beat <= opt.max_window_freq {
                            let w_beat = window_power_at(&tc, &w, f_beat);
                            if w_beat >= opt.min_window_power {
                                matched_aliases.push(format!(
                                    "beat(|f{sign}{f_win:.5}|={f_beat:.5}cd,W={w_beat:.3})"
                                ));
                            }
                        }
                    }
                }
            }
        }
    }

    AliasReport { is_alias: !matched_aliases.is_empty(), window_power_at_peak, matched_aliases }
}
