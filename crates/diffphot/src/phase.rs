//! Reference for undersampled, dithered images, without resampling any of them.
//!
//! Each image is shifted by whole pixels only, which leaves a sub-pixel offset (fx, fy) that is common to the frame.
//! Over many dithered frames, each pixel's value is a smooth function of that offset, which a polynomial in (fx, fy)
//! fitted to the pixel's own history describes. The reference for a frame is the polynomial at the frame's offset.

use crate::linalg::{cholesky, cholesky_body, solve_factored_body};
use gaiaphot::dispatch;
use gaiaphot::simd::fma;
use rayon::prelude::*;

/// Largest supported number of polynomial terms (degree 5).
pub const MAX_TERMS: usize = 21;

pub fn terms(degree: usize) -> usize {
    (degree + 1) * (degree + 2) / 2
}

/// fxⁱ fyʲ for i + j <= degree. The first term is 1, so the first coefficient is the image at zero offset.
pub fn basis(fx: f64, fy: f64, degree: usize) -> Vec<f64> {
    let mut b = Vec::with_capacity(terms(degree));
    for d in 0..=degree {
        for j in 0..=d {
            b.push(fx.powi((d - j) as i32) * fy.powi(j as i32));
        }
    }
    b
}

/// Degree the frames can support: at least 8 frames per term, or 5 for the second degree, and offsets that vary. A straight
/// line does not follow a star over a whole pixel, so the second degree is worth having early: in 35 bulge images it
/// brought back more artificial lensing events than the first or the third.
pub fn auto_degree(offsets: &[(f64, f64)]) -> usize {
    let n = offsets.len() as f64;
    let (mx, my) = (offsets.iter().map(|o| o.0).sum::<f64>() / n, offsets.iter().map(|o| o.1).sum::<f64>() / n);
    let var = |f: &dyn Fn(f64, f64) -> f64| offsets.iter().map(|o| f(o.0 - mx, o.1 - my)).sum::<f64>() / n;
    let (xx, yy, xy) = (var(&|x, _| x * x), var(&|_, y| y * y), var(&|x, y| x * y));
    // Spread along the direction that varies least, which need not be an axis: dithers along a diagonal are a line too.
    let spread = (0.5 * (xx + yy) - (0.5 * (xx - yy)).hypot(xy)).max(0.0).sqrt();
    let limit = if spread < 0.005 { 0 } else if spread < 0.15 { 1 } else { 4 };
    (0..=limit).rev().find(|&d| offsets.len() >= if d == 2 { 5 } else { 8 } * terms(d)).unwrap_or(0)
}

pub struct Fit {
    n: usize,
    k: usize,
    /// Basis values, frame by term.
    b: Vec<f64>,
    /// Term by frame, double precision, for branch-free SIMD `Bᵀ y`.
    bt64: Vec<f64>,
    /// Precomputed pseudoinverse `(Bᵀ B)⁻¹ Bᵀ` (term by frame) when all frames are usable.
    pinv: Option<Vec<f64>>,
    /// Term by frame, single precision, for prediction.
    bt: Vec<f32>,
    /// Normal matrix of all frames, and its factor.
    gram: Vec<f64>,
    pub clip: f32,
}

#[derive(Default)]
pub struct Work {
    model: Vec<f32>,
    /// IEEE-754 bit patterns of non-negative `|residual|`, ordered identically to `f32::total_cmp`.
    dev: Vec<u32>,
    good: Vec<bool>,
    ym: Vec<f64>,
    /// Scratch buffer for sorting `(residual, frame_index)` during trimmed-seed outlier rescue.
    order: Vec<(f32, usize)>,
}

impl Fit {
    pub fn new(offsets: &[(f64, f64)], degree: usize) -> Fit {
        let (n, k) = (offsets.len(), terms(degree));
        let b: Vec<f64> = offsets.iter().flat_map(|&(x, y)| basis(x, y, degree)).collect();
        let bt64: Vec<f64> = (0..k).flat_map(|t| b.iter().skip(t).step_by(k).copied()).collect();
        let bt: Vec<f32> = bt64.iter().map(|&v| v as f32).collect();
        let mut gram = vec![0.0; k * k];
        b.chunks(k).for_each(|r| add_outer::<false>(&mut gram, r, 1.0));
        let mut f = gram.clone();
        let pinv = cholesky(&mut f, k).then(|| {
            let mut p = vec![0.0f64; k * n];
            let mut col = vec![0.0f64; k];
            for e in 0..n {
                col.copy_from_slice(&b[e * k..(e + 1) * k]);
                solve_factored_body::<false>(&f, k, &mut col);
                for t in 0..k {
                    p[t * n + e] = col[t];
                }
            }
            p
        });
        Fit { n, k, b, bt64, pinv, bt, gram, clip: 4.5 }
    }

    pub fn terms_count(&self) -> usize {
        self.k
    }

    pub fn frames(&self) -> usize {
        self.n
    }

    /// Fit one pixel's values over the frames, ignoring NaN and clipping outliers beyond `clip` times the larger of
    /// the scatter and `floor`. Leaves the residuals in `out` and returns the reference value at zero offset.
    pub fn pixel(&self, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32]) -> f32 {
        let mut r = f32::NAN;
        fit_one_dispatch(self, y, floor, w, out, &mut r);
        r
    }

    /// Like [`Fit::pixel`], and writes all fitted polynomial coefficients into `coefs[..k]`.
    pub fn pixel_coefs(&self, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32], coefs: &mut [f32]) -> f32 {
        let mut r = f32::NAN;
        fit_one_coefs_dispatch(self, y, floor, w, out, coefs, &mut r);
        r
    }

    /// Fit a contiguous batch of pixels (`vals` and `out_res` have shape `[npix, n]`) under a single SIMD dispatch.
    pub fn fit_batch(&self, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32]) {
        fit_batch_dispatch(self, vals, floors, w, out_ref, out_res);
    }

    /// Fit a batch of pixels and also write term-major coefficients `[k, npix]` into `out_coefs`.
    pub fn fit_batch_coefs(&self, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32], out_coefs: &mut [f32]) {
        fit_batch_coefs_dispatch(self, vals, floors, w, out_ref, out_res, out_coefs);
    }

    /// Like [`Fit::pixel`], but leaves the model's value in `out` for every frame, also those that are NaN in `y`.
    pub fn model(&self, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32]) -> Option<f32> {
        let c = self.pixel(y, floor, w, out);
        if !c.is_finite() {
            return None;
        }
        out.copy_from_slice(&w.model);
        Some(c)
    }
}

#[inline(always)]
fn fma32<const FMA: bool>(a: f32, b: f32, c: f32) -> f32 {
    if FMA { a.mul_add(b, c) } else { a * b + c }
}

#[inline(always)]
fn add_outer<const FMA: bool>(g: &mut [f64], r: &[f64], w: f64) {
    let k = r.len();
    for i in 0..k {
        let wi = w * r[i];
        let row = &mut g[i * k..i * k + i + 1];
        for (gij, &rj) in row.iter_mut().zip(&r[..=i]) {
            *gij = fma::<FMA>(wi, rj, *gij);
        }
    }
}

#[inline(always)]
fn sum_f64(x: &[f64]) -> f64 {
    let n = x.len();
    let k = n / 8 * 8;
    let mut s = [0.0f64; 8];
    for c in x[..k].as_chunks::<8>().0 {
        for i in 0..8 {
            s[i] += c[i];
        }
    }
    let mut acc = (s[0] + s[1]) + (s[2] + s[3]) + ((s[4] + s[5]) + (s[6] + s[7]));
    for &v in &x[k..] {
        acc += v;
    }
    acc
}

/// Four-row batched dot products `r_m · x`, loading each 8-lane chunk of `x` once.
#[inline(always)]
fn dots4<const FMA: bool>(x: &[f64], rows: [&[f64]; 4]) -> [f64; 4] {
    let n = x.len();
    let k = n / 8 * 8;
    let mut s = [[0.0f64; 8]; 4];
    let xc = x[..k].as_chunks::<8>().0;
    let r0 = rows[0][..k].as_chunks::<8>().0;
    let r1 = rows[1][..k].as_chunks::<8>().0;
    let r2 = rows[2][..k].as_chunks::<8>().0;
    let r3 = rows[3][..k].as_chunks::<8>().0;
    for idx in 0..xc.len() {
        let xv = &xc[idx];
        let a = &r0[idx];
        let b = &r1[idx];
        let c = &r2[idx];
        let d = &r3[idx];
        for l in 0..8 {
            let xvl = xv[l];
            s[0][l] = fma::<FMA>(a[l], xvl, s[0][l]);
            s[1][l] = fma::<FMA>(b[l], xvl, s[1][l]);
            s[2][l] = fma::<FMA>(c[l], xvl, s[2][l]);
            s[3][l] = fma::<FMA>(d[l], xvl, s[3][l]);
        }
    }
    let mut out = [0.0f64; 4];
    for m in 0..4 {
        let sm = &s[m];
        let mut acc = (sm[0] + sm[1]) + (sm[2] + sm[3]) + ((sm[4] + sm[5]) + (sm[6] + sm[7]));
        for (&rv, &xv) in rows[m][k..].iter().zip(&x[k..]) {
            acc = fma::<FMA>(rv, xv, acc);
        }
        out[m] = acc;
    }
    out
}

#[inline(always)]
fn dot1<const FMA: bool>(x: &[f64], r: &[f64]) -> f64 {
    let n = x.len();
    let k = n / 8 * 8;
    let mut s = [0.0f64; 8];
    for (xv, rv) in x[..k].as_chunks::<8>().0.iter().zip(r[..k].as_chunks::<8>().0) {
        for l in 0..8 {
            s[l] = fma::<FMA>(rv[l], xv[l], s[l]);
        }
    }
    let mut acc = (s[0] + s[1]) + (s[2] + s[3]) + ((s[4] + s[5]) + (s[6] + s[7]));
    for (&rv, &xv) in r[k..].iter().zip(&x[k..]) {
        acc = fma::<FMA>(rv, xv, acc);
    }
    acc
}

#[inline(always)]
fn matvec_rows<const FMA: bool>(mat: &[f64], x: &[f64], k: usize, start: usize, out: &mut [f64]) {
    let n = x.len();
    let mut t = start;
    while t + 4 <= k {
        let d = dots4::<FMA>(
            x,
            [&mat[t * n..][..n], &mat[(t + 1) * n..][..n], &mat[(t + 2) * n..][..n], &mat[(t + 3) * n..][..n]],
        );
        out[t..t + 4].copy_from_slice(&d);
        t += 4;
    }
    while t < k {
        out[t] = dot1::<FMA>(x, &mat[t * n..][..n]);
        t += 1;
    }
}

/// Evaluate `model = B c`, `out = y - model`, keeping 16-lane accumulators in SIMD registers across all terms,
/// and return the maximum `|out[i]|` over finite `y[i]`.
#[inline(always)]
fn predict_body<const FMA: bool>(bt: &[f32], c: &[f64], model: &mut [f32], y: &[f32], out: &mut [f32]) -> f32 {
    let n = model.len();
    let k = c.len();
    let mut cf = [0.0f32; MAX_TERMS];
    for (o, &v) in cf[..k].iter_mut().zip(c) {
        *o = v as f32;
    }
    let c0 = cf[0];
    let mut max_v = [0.0f32; 16];
    let whole = n / 16 * 16;
    let mut i = 0;
    while i < whole {
        let mut m = [c0; 16];
        for t in 1..k {
            let ct = cf[t];
            let b: &[f32; 16] = bt[t * n + i..][..16].try_into().unwrap();
            for l in 0..16 {
                m[l] = fma32::<FMA>(b[l], ct, m[l]);
            }
        }
        let ys: &[f32; 16] = y[i..][..16].try_into().unwrap();
        let ms: &mut [f32; 16] = (&mut model[i..][..16]).try_into().unwrap();
        let os: &mut [f32; 16] = (&mut out[i..][..16]).try_into().unwrap();
        for l in 0..16 {
            ms[l] = m[l];
            let r = ys[l] - m[l];
            os[l] = r;
            // `max` ignores NaN in the second operand, so NaN frames do not spoil `max_v`.
            let ra = r.abs();
            if ra > max_v[l] {
                max_v[l] = ra;
            }
        }
        i += 16;
    }
    let mut max_abs = 0.0f32;
    for &v in &max_v {
        if v > max_abs {
            max_abs = v;
        }
    }
    for j in whole..n {
        let mut m = c0;
        for t in 1..k {
            m = fma32::<FMA>(bt[t * n + j], cf[t], m);
        }
        model[j] = m;
        let r = y[j] - m;
        out[j] = r;
        let ra = r.abs();
        if ra > max_abs {
            max_abs = ra;
        }
    }
    max_abs
}

#[inline(always)]
fn solve_normal<const FMA: bool>(
    fit: &Fit, good: &[bool], ym: &[f64], kept: usize, coef: &mut [f64],
) -> bool {
    let (n, k) = (fit.n, fit.k);
    if let (true, Some(pinv)) = (kept == n, &fit.pinv) {
        matvec_rows::<FMA>(pinv, ym, k, 0, &mut coef[..k]);
        return true;
    }
    // Term 0 of the dither-phase basis is identically 1.
    coef[0] = sum_f64(ym);
    matvec_rows::<FMA>(&fit.bt64, ym, k, 1, &mut coef[..k]);
    let mut g = [0f64; MAX_TERMS * MAX_TERMS];
    let g = &mut g[..k * k];
    if kept * 2 >= n {
        g.copy_from_slice(&fit.gram);
        for (i, r) in fit.b.chunks_exact(k).enumerate() {
            if !good[i] {
                add_outer::<FMA>(g, r, -1.0);
            }
        }
    } else {
        // Heavy clipping: rebuild from good epochs instead of downdating to avoid cancellation.
        g.fill(0.0);
        for (i, r) in fit.b.chunks_exact(k).enumerate() {
            if good[i] {
                add_outer::<FMA>(g, r, 1.0);
            }
        }
    }
    let ok = cholesky_body::<FMA>(g, k);
    if ok {
        solve_factored_body::<FMA>(g, k, &mut coef[..k]);
    }
    ok
}

#[inline(always)]
fn mad_good(out: &[f32], good: &[bool], kept: usize, n: usize, dev: &mut Vec<u32>) -> f32 {
    dev.clear();
    if kept == n {
        dev.extend(out.iter().map(|r| r.abs().to_bits()));
    } else {
        dev.extend(out.iter().zip(good).filter(|(_, g)| **g).map(|(r, _)| r.abs().to_bits()));
    }
    let m = dev.len() / 2;
    f32::from_bits(*dev.select_nth_unstable(m).1)
}

/// Share of the dropped frames that must have another dropped frame right before or after them.
const FOLLOWING: f64 = 0.6;

/// Whether the dropped frames look like an event, which covers frames that follow each other. Where the polynomial
/// misses one of the dither positions that the telescope cycles through, the dropped frames alternate with kept ones,
/// and leaving them out would give a steady star a step for as long as that pattern lasts. Expects frames in time order.
fn drops_follow_each_other(good: &[bool], y: &[f32]) -> bool {
    let (mut dropped, mut following) = (0usize, 0usize);
    // Whether the last finite frame was dropped, and whether it already counts as following.
    let (mut last, mut last_counted) = (false, false);
    for (&g, _) in good.iter().zip(y).filter(|(_, v)| v.is_finite()) {
        let follows = !g && last;
        dropped += usize::from(!g);
        following += usize::from(follows) + usize::from(follows && !last_counted);
        (last, last_counted) = (!g, follows);
    }
    following as f64 >= FOLLOWING * dropped as f64
}

#[inline(always)]
fn fit_pixel_core<const FMA: bool>(
    fit: &Fit, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32],
) -> Option<[f64; MAX_TERMS]> {
    let (n, k) = (fit.n, fit.k);
    w.good.resize(n, false);
    w.ym.resize(n, 0.0);
    w.model.resize(n, 0.0);
    let mut kept = 0usize;
    for i in 0..n {
        let v = y[i];
        let ok = v.is_finite();
        w.good[i] = ok;
        w.ym[i] = if ok { v as f64 } else { 0.0 };
        kept += usize::from(ok);
    }
    let n_finite = kept;
    let floor_limit = fit.clip * floor;
    let mut coef = [0f64; MAX_TERMS];
    let mut fast_exit = false;
    let mut last_mad = 0.0f32;
    let mut have_mad = false;
    for round in 0..4 {
        if kept < k + 3 {
            out.fill(f32::NAN);
            return None;
        }
        if !solve_normal::<FMA>(fit, &w.good, &w.ym, kept, &mut coef) {
            out.fill(f32::NAN);
            return None;
        }
        let max_abs = predict_body::<FMA>(&fit.bt, &coef[..k], &mut w.model, y, out);
        if round == 3 {
            have_mad = false;
            break;
        }
        // Since `limit = clip * max(1.4826 * mad, floor) >= floor_limit`, if every finite frame is already
        // in `w.good` and within `floor_limit`, the clipping mask cannot change; skip MAD completely.
        if kept == n_finite && max_abs <= floor_limit && coef[0].is_finite() {
            fast_exit = true;
            break;
        }
        last_mad = mad_good(out, &w.good, kept, n, &mut w.dev);
        have_mad = true;
        let limit = fit.clip * (1.4826 * last_mad).max(floor);
        let mut changed = false;
        kept = 0;
        for i in 0..n {
            let yv = y[i];
            let keep = yv.is_finite() && out[i].abs() <= limit;
            changed |= keep != w.good[i];
            w.good[i] = keep;
            w.ym[i] = if keep { yv as f64 } else { 0.0 };
            kept += usize::from(keep);
        }
        if !changed {
            break;
        }
    }
    if fast_exit || !coef[0].is_finite() {
        return Some(coef);
    }

    // When a deep, multi-frame eclipse or flare falls inside one repeating dither locus, round-0 OLS
    // bends into the event and inflates MAD enough to mask sigma-clipping (leaving a baseline step on
    // other visits to the same dither locus). If standard clipping still leaves scatter well above the
    // noise floor, test two one-sided trimmed seeds (dropping the lowest or highest third of residuals)
    // and adopt a seed only if it retains >= 55% of finite frames, cuts inlier MAD by > 15%, and the
    // dropped frames follow each other in time (`drops_follow_each_other`).
    let mad_std = if have_mad { last_mad } else { mad_good(out, &w.good, kept, n, &mut w.dev) };
    if 1.4826 * mad_std <= 1.5 * floor || n_finite < 2 * (k + 3) {
        return Some(coef);
    }

    w.order.clear();
    for (i, (&yv, &rv)) in y.iter().zip(out.iter()).enumerate() {
        if yv.is_finite() && rv.is_finite() {
            w.order.push((rv, i));
        }
    }
    let nf = w.order.len();
    if nf < 2 * (k + 3) {
        return Some(coef);
    }
    w.order.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let drop = (nf / 3).max(1);
    let min_keep = (k + 3).max((nf * 55).div_ceil(100));
    let mut best_coef = coef;
    let mut best_mad = mad_std;
    let seeds = [(drop, nf), (0, nf - drop)];
    let mut s_coef = [0f64; MAX_TERMS];
    for (lo, hi) in seeds {
        if hi - lo < min_keep {
            continue;
        }
        w.good.fill(false);
        w.ym.fill(0.0);
        for &(_, idx) in &w.order[lo..hi] {
            w.good[idx] = true;
            w.ym[idx] = y[idx] as f64;
        }
        let mut s_kept = hi - lo;
        let mut ok = true;
        let mut s_mad = f32::INFINITY;
        for round in 0..4 {
            if !solve_normal::<FMA>(fit, &w.good, &w.ym, s_kept, &mut s_coef) || !s_coef[0].is_finite() {
                ok = false;
                break;
            }
            predict_body::<FMA>(&fit.bt, &s_coef[..k], &mut w.model, y, out);
            s_mad = mad_good(out, &w.good, s_kept, n, &mut w.dev);
            if round == 3 {
                break;
            }
            let limit = fit.clip * (1.4826 * s_mad).max(floor);
            let mut changed = false;
            s_kept = 0;
            for i in 0..n {
                let yv = y[i];
                let keep = yv.is_finite() && out[i].abs() <= limit;
                changed |= keep != w.good[i];
                w.good[i] = keep;
                w.ym[i] = if keep { yv as f64 } else { 0.0 };
                s_kept += usize::from(keep);
            }
            if s_kept < min_keep {
                ok = false;
                break;
            }
            if !changed {
                break;
            }
        }
        if ok && s_kept >= min_keep && s_mad < 0.85 * best_mad && drops_follow_each_other(&w.good, y) {
            best_coef = s_coef;
            best_mad = s_mad;
        }
    }
    predict_body::<FMA>(&fit.bt, &best_coef[..k], &mut w.model, y, out);
    Some(best_coef)
}

dispatch! {
    fn fit_one_dispatch(fit: &Fit, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32], out_ref: &mut f32) => fit_one_body
}
#[inline(always)]
fn fit_one_body<const FMA: bool>(fit: &Fit, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32], out_ref: &mut f32) {
    *out_ref = fit_pixel_core::<FMA>(fit, y, floor, w, out).map_or(f32::NAN, |c| c[0] as f32);
}

dispatch! {
    fn fit_one_coefs_dispatch(fit: &Fit, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32], coefs: &mut [f32], out_ref: &mut f32) => fit_one_coefs_body
}
#[inline(always)]
fn fit_one_coefs_body<const FMA: bool>(
    fit: &Fit, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32], coefs: &mut [f32], out_ref: &mut f32,
) {
    match fit_pixel_core::<FMA>(fit, y, floor, w, out) {
        Some(c) => {
            for (o, &v) in coefs[..fit.k].iter_mut().zip(&c[..fit.k]) {
                *o = v as f32;
            }
            *out_ref = c[0] as f32;
        }
        None => {
            coefs[..fit.k].fill(f32::NAN);
            *out_ref = f32::NAN;
        }
    }
}

dispatch! {
    fn fit_batch_dispatch(fit: &Fit, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32]) => fit_batch_body
}
#[inline(always)]
fn fit_batch_body<const FMA: bool>(
    fit: &Fit, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32],
) {
    let n = fit.n;
    for p in 0..floors.len() {
        let y = &vals[p * n..(p + 1) * n];
        let o = &mut out_res[p * n..(p + 1) * n];
        out_ref[p] = fit_pixel_core::<FMA>(fit, y, floors[p], w, o).map_or(f32::NAN, |c| c[0] as f32);
    }
}

dispatch! {
    fn fit_batch_coefs_dispatch(
        fit: &Fit, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32], out_coefs: &mut [f32],
    ) => fit_batch_coefs_body
}
#[inline(always)]
fn fit_batch_coefs_body<const FMA: bool>(
    fit: &Fit, vals: &[f32], floors: &[f32], w: &mut Work, out_ref: &mut [f32], out_res: &mut [f32], out_coefs: &mut [f32],
) {
    let (n, k, npix) = (fit.n, fit.k, floors.len());
    for p in 0..npix {
        let y = &vals[p * n..(p + 1) * n];
        let o = &mut out_res[p * n..(p + 1) * n];
        match fit_pixel_core::<FMA>(fit, y, floors[p], w, o) {
            Some(c) => {
                out_ref[p] = c[0] as f32;
                for t in 0..k {
                    out_coefs[t * npix + p] = c[t] as f32;
                }
            }
            None => {
                out_ref[p] = f32::NAN;
                for t in 0..k {
                    out_coefs[t * npix + p] = f32::NAN;
                }
            }
        }
    }
}

/// Evaluate a persisted term-major `[k, ny, nx]` dither-phase model against an unshifted `sci` frame at whole-pixel
/// `shift`, writing `diff[y, x] = sci[y + dy, x + dx] - sum_t basis[t] * coefs[t, y, x]` into `out_diff`. The basis may
/// change slowly over the frame; `basis` is asked for it in the middle of every cell of 128 x 128 pixels.
pub fn eval_frame(coefs: &[f32], nx: usize, ny: usize, shift: (i32, i32), basis: &(impl Fn(f64, f64) -> Vec<f32> + Sync), sci: &[f32], out_diff: &mut [f32]) {
    let npix = nx * ny;
    const CELL: usize = 128;
    let middle = |i: usize| ((i / CELL) * CELL + CELL / 2) as f64;
    let cells: Vec<Vec<Vec<f32>>> = (0..ny).step_by(CELL).map(|y| (0..nx).step_by(CELL).map(|x| basis(middle(x), middle(y))).collect()).collect();
    assert_eq!(coefs.len(), cells[0][0].len() * npix);
    assert_eq!(sci.len(), npix);
    assert_eq!(out_diff.len(), npix);
    let (dx, dy) = (shift.0 as i64, shift.1 as i64);
    out_diff.par_chunks_mut(nx).enumerate().for_each(|(y, diff_row)| {
        let sy = y as i64 + dy;
        if sy < 0 || sy >= ny as i64 {
            diff_row.fill(f32::NAN);
            return;
        }
        for ((i, part), basis) in diff_row.chunks_mut(CELL).enumerate().zip(&cells[y / CELL]) {
            eval_row_dispatch(coefs, npix, y * nx + i * CELL, basis, &sci[sy as usize * nx..][..nx], (i * CELL) as i64 + dx, part);
        }
    });
}

dispatch! {
    fn eval_row_dispatch(coefs: &[f32], npix: usize, row_off: usize, basis: &[f32], sci_row: &[f32], dx: i64, out_diff: &mut [f32]) => eval_row_body
}

#[inline(always)]
fn eval_row_body<const FMA: bool>(
    coefs: &[f32], npix: usize, row_off: usize, basis: &[f32], sci_row: &[f32], dx: i64, out_diff: &mut [f32],
) {
    let nx = out_diff.len();
    let b0 = basis[0];
    let c0 = &coefs[row_off..row_off + nx];
    if b0 == 1.0 {
        out_diff.copy_from_slice(c0);
    } else {
        for (o, &c) in out_diff.iter_mut().zip(c0) {
            *o = b0 * c;
        }
    }
    for (t, &bt) in basis.iter().enumerate().skip(1) {
        let ct = &coefs[t * npix + row_off..][..nx];
        for (o, &c) in out_diff.iter_mut().zip(ct) {
            *o = fma32::<FMA>(bt, c, *o);
        }
    }
    let a = (-dx).clamp(0, nx as i64) as usize;
    let b = (sci_row.len() as i64 - dx).clamp(0, nx as i64) as usize;
    out_diff[..a].fill(f32::NAN);
    if a < b {
        let src = &sci_row[(a as i64 + dx) as usize..][..b - a];
        for (o, &s) in out_diff[a..b].iter_mut().zip(src) {
            *o = s - *o;
        }
    }
    out_diff[b..].fill(f32::NAN);
}

/// Evaluate a persisted term-major `[k, ny, nx]` dither-phase model only over `[x0..x0 + w, y0..y0 + h]`,
/// writing shifted `out_sci`, `out_diff`, and `out_sigma` stamps without allocating a full frame.
#[allow(clippy::too_many_arguments)]
pub fn eval_box(
    coefs: &[f32], nx: usize, ny: usize, shift: (i32, i32), basis: &[f32], sci: &[f32], sigma: &[f32],
    x0: usize, y0: usize, w: usize, h: usize, out_sci: &mut [f32], out_diff: &mut [f32], out_sigma: &mut [f32],
) {
    assert!(x0 + w <= nx && y0 + h <= ny);
    assert_eq!(out_sci.len(), w * h);
    assert_eq!(out_diff.len(), w * h);
    assert_eq!(out_sigma.len(), w * h);
    eval_box_dispatch(coefs, nx, ny, shift, basis, sci, sigma, x0, y0, w, h, out_sci, out_diff, out_sigma);
}

dispatch! {
    #[allow(clippy::too_many_arguments)]
    fn eval_box_dispatch(
        coefs: &[f32], nx: usize, ny: usize, shift: (i32, i32), basis: &[f32], sci: &[f32], sigma: &[f32],
        x0: usize, y0: usize, w: usize, h: usize, out_sci: &mut [f32], out_diff: &mut [f32], out_sigma: &mut [f32],
    ) => eval_box_body
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn eval_box_body<const FMA: bool>(
    coefs: &[f32], nx: usize, ny: usize, shift: (i32, i32), basis: &[f32], sci: &[f32], sigma: &[f32],
    x0: usize, y0: usize, w: usize, h: usize, out_sci: &mut [f32], out_diff: &mut [f32], out_sigma: &mut [f32],
) {
    let npix = nx * ny;
    let (dx, dy) = (shift.0 as i64, shift.1 as i64);
    let b0 = basis[0];
    for j in 0..h {
        let y = y0 + j;
        let sy = y as i64 + dy;
        let dst_s = &mut out_sci[j * w..(j + 1) * w];
        let dst_d = &mut out_diff[j * w..(j + 1) * w];
        let dst_e = &mut out_sigma[j * w..(j + 1) * w];
        if sy < 0 || sy >= ny as i64 {
            dst_s.fill(f32::NAN);
            dst_d.fill(f32::NAN);
            dst_e.fill(0.0);
            continue;
        }
        let row_off = y * nx + x0;
        let c0 = &coefs[row_off..row_off + w];
        if b0 == 1.0 {
            dst_d.copy_from_slice(c0);
        } else {
            for (o, &c) in dst_d.iter_mut().zip(c0) {
                *o = b0 * c;
            }
        }
        for (t, &bt) in basis.iter().enumerate().skip(1) {
            let ct = &coefs[t * npix + row_off..][..w];
            for (o, &c) in dst_d.iter_mut().zip(ct) {
                *o = fma32::<FMA>(bt, c, *o);
            }
        }
        let srow = &sci[sy as usize * nx..][..nx];
        let erow = &sigma[sy as usize * nx..][..nx];
        for i in 0..w {
            let sx = (x0 + i) as i64 + dx;
            if sx >= 0 && sx < nx as i64 {
                let s = srow[sx as usize];
                dst_s[i] = s;
                dst_d[i] = s - dst_d[i];
                dst_e[i] = erow[sx as usize];
            } else {
                dst_s[i] = f32::NAN;
                dst_d[i] = f32::NAN;
                dst_e[i] = 0.0;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dithers_along_any_line_get_no_slope() {
        let line = |a: f64, b: f64| (0..200).map(|i| (i as f64 * 0.618).fract() - 0.5).map(|t| (a * t, b * t)).collect::<Vec<_>>();
        assert_eq!([line(1.0, 0.0), line(0.0, 1.0), line(0.7, 0.7), line(0.7, -0.7)].map(|o| auto_degree(&o)), [0; 4]);
        let square: Vec<_> = (0..200).map(|i| ((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.755).fract() - 0.5)).collect();
        assert_eq!(auto_degree(&square), 4);
    }

    #[test]
    fn removes_phase_dependence_and_keeps_a_flash() {
        let off: Vec<(f64, f64)> = (0..90).map(|i| ((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.414).fract() - 0.5)).collect();
        assert_eq!(auto_degree(&off), 3);
        let f = Fit::new(&off, 3);
        let mut y: Vec<f32> = off.iter().map(|(x, y)| (100.0 + 20.0 * x - 7.0 * y * y + 3.0 * x * x * y) as f32).collect();
        y[40] += 50.0;
        y[7] = f32::NAN;
        let mut out = vec![0.0; 90];
        let c = f.pixel(&y, 0.1, &mut Work::default(), &mut out);
        assert!((c - 100.0).abs() < 1e-3);
        assert!((out[40] - 50.0).abs() < 1e-2 && out[7].is_nan() && out[3].abs() < 1e-3);
    }

    #[test]
    fn heavy_clipping_rebuilds_gram_accurately() {
        let off: Vec<(f64, f64)> = (0..120).map(|i| ((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.414).fract() - 0.5)).collect();
        let f = Fit::new(&off, 2);
        let mut y: Vec<f32> = off.iter().map(|(x, y)| (50.0 - 12.0 * x + 9.0 * y + 4.0 * x * y) as f32).collect();
        // Mask >65% of epochs so `kept < n / 2` exercises the Gram rebuild path.
        y[..80].fill(f32::NAN);
        let mut out = vec![0.0; 120];
        let mut coefs = vec![0.0; terms(2)];
        let c = f.pixel_coefs(&y, 0.05, &mut Work::default(), &mut out, &mut coefs);
        assert!((c - 50.0).abs() < 1e-3, "got {c}");
        assert!((coefs[0] - 50.0).abs() < 1e-3);
        assert!((coefs[1] + 12.0).abs() < 1e-2);
        assert!((coefs[2] - 9.0).abs() < 1e-2);
        assert!(out[80..].iter().all(|r| r.abs() < 1e-3));
    }

    #[test]
    fn heavy_outlier_clipping_matches_direct_fit() {
        let off: Vec<(f64, f64)> = (0..120).map(|i| ((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.414).fract() - 0.5)).collect();
        let deg = 2;
        let f = Fit::new(&off, deg);
        let mut y: Vec<f32> = off.iter().map(|(x, y)| (30.0 + 7.5 * x - 4.2 * y + 2.1 * x * x - 1.3 * x * y + 0.9 * y * y) as f32).collect();
        // Force `kept < n / 2` via a mix of NaNs and extreme outliers that round-0 clips out.
        y[..50].fill(f32::NAN);
        for v in &mut y[50..65] {
            *v += 5000.0;
        }
        let mut out = vec![0.0; 120];
        let mut coefs = vec![0.0; terms(deg)];
        let c = f.pixel_coefs(&y, 0.05, &mut Work::default(), &mut out, &mut coefs);

        let direct_off: Vec<(f64, f64)> = off[65..].to_vec();
        let direct_y: Vec<f32> = y[65..].to_vec();
        let direct_fit = Fit::new(&direct_off, deg);
        let mut direct_out = vec![0.0; direct_y.len()];
        let mut direct_coefs = vec![0.0; terms(deg)];
        let dc = direct_fit.pixel_coefs(&direct_y, 0.05, &mut Work::default(), &mut direct_out, &mut direct_coefs);

        assert!((c - dc).abs() < 1e-4, "c={c} dc={dc}");
        for (a, b) in coefs.iter().zip(&direct_coefs) {
            assert!((a - b).abs() < 1e-4, "coef mismatch: {coefs:?} vs {direct_coefs:?}");
        }
    }

    #[test]
    fn eval_frame_and_eval_box_match_fit_batch_coefs() {
        let (nx, ny) = (24, 20);
        let npix = nx * ny;
        let off: Vec<(f64, f64)> = (0..120).map(|i| ((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.755).fract() - 0.5)).collect();
        let deg = 3;
        let k = terms(deg);
        let fit = Fit::new(&off, deg);
        let mut vals = vec![0f32; npix * off.len()];
        for p in 0..npix {
            let (px, py) = ((p % nx) as f64, (p / nx) as f64);
            for (e, &(fx, fy)) in off.iter().enumerate() {
                vals[p * off.len() + e] = (10.0 + px * 0.5 + py * 0.3 + (2.0 + 0.1 * px) * fx - 1.5 * fy * fy + 0.8 * fx * fy * fx) as f32;
            }
        }
        let floors = vec![0.01f32; npix];
        let mut out_ref = vec![0f32; npix];
        let mut out_res = vec![0f32; npix * off.len()];
        let mut coefs = vec![0f32; k * npix];
        fit.fit_batch_coefs(&vals, &floors, &mut Work::default(), &mut out_ref, &mut out_res, &mut coefs);

        // Evaluate frame 17 with a non-zero integer shift and verify exact agreement with `eval_box`.
        let e = 17;
        let shift = (2, -1);
        let b: Vec<f32> = basis(off[e].0, off[e].1, deg).into_iter().map(|v| v as f32).collect();
        let mut sci = vec![f32::NAN; npix];
        let mut sigma = vec![1.5f32; npix];
        for y in 0..ny {
            for x in 0..nx {
                let (sx, sy) = (x as i64 + shift.0 as i64, y as i64 + shift.1 as i64);
                if sx >= 0 && sx < nx as i64 && sy >= 0 && sy < ny as i64 {
                    sci[sy as usize * nx + sx as usize] = vals[(y * nx + x) * off.len() + e];
                    sigma[sy as usize * nx + sx as usize] = 1.0 + (x as f32) * 0.01;
                }
            }
        }
        // Plant a +7.5 transient at reference pixel (10, 8) -> detector (12, 7).
        sci[7 * nx + 12] += 7.5;

        let mut diff = vec![0f32; npix];
        eval_frame(&coefs, nx, ny, shift, &|_, _| b.clone(), &sci, &mut diff);
        assert!((diff[8 * nx + 10] - 7.5).abs() < 1e-3, "got {}", diff[8 * nx + 10]);
        assert!(diff[8 * nx + 11].abs() < 1e-3, "got {}", diff[8 * nx + 11]);
        assert!(diff[0].is_nan(), "y=0 with dy=-1 must be NaN");

        let (x0, y0, w, h) = (6, 4, 9, 9);
        let (mut bsci, mut bdiff, mut bsig) = (vec![0f32; w * h], vec![0f32; w * h], vec![0f32; w * h]);
        eval_box(&coefs, nx, ny, shift, &b, &sci, &sigma, x0, y0, w, h, &mut bsci, &mut bdiff, &mut bsig);
        for j in 0..h {
            for i in 0..w {
                let full = diff[(y0 + j) * nx + (x0 + i)];
                let sub = bdiff[j * w + i];
                if full.is_nan() {
                    assert!(sub.is_nan());
                } else {
                    assert!((full - sub).abs() < 1e-5, "{full} vs {sub}");
                }
            }
        }
        assert!((bdiff[4 * w + 4] - 7.5).abs() < 1e-3);
        assert!((bsig[4 * w + 4] - 1.10).abs() < 1e-5);
    }

    #[test]
    fn clustered_eclipse_in_repeating_dither_locus_has_no_baseline_step() {
        // Reproduce a 3-observation cadence where obs 1 (0..54) and obs 3 (108..162) share the same
        // negative-fx dither strip while obs 2 (54..108) spans the full pixel. A deep multi-frame
        // eclipse or flare inside obs 1 must not drag the degree-4 surface down and induce a step on obs 3.
        let mut off = Vec::with_capacity(162);
        for i in 0..54 {
            let fx = -0.45 + 0.49 * ((i as f64 * 0.618).fract());
            let fy = ((i as f64 * 0.755).fract()) - 0.5;
            off.push((fx, fy));
        }
        for i in 0..54 {
            let fx = ((i as f64 * 0.414).fract()) - 0.5;
            let fy = ((i as f64 * 0.331).fract()) - 0.5;
            off.push((fx, fy));
        }
        for i in 0..54 {
            let fx = -0.45 + 0.49 * ((i as f64 * 0.618).fract());
            let fy = ((i as f64 * 0.755).fract()) - 0.5;
            off.push((fx, fy));
        }
        assert_eq!(auto_degree(&off), 4);
        let fit = Fit::new(&off, 4);

        let clean: Vec<f32> = off
            .iter()
            .enumerate()
            .map(|(i, &(fx, fy))| {
                let psf = 100.0 + 18.0 * fx - 14.0 * fy - 30.0 * fx * fx + 10.0 * fx * fy - 22.0 * fy * fy;
                // Deterministic pseudo-noise around ~0.35 counts.
                let noise = 0.4 * ((i as f64 * 12.9898).sin() * 43758.5453).fract() - 0.2;
                (psf + noise) as f32
            })
            .collect();

        // Case 1: 35-frame -25% eclipse concentrated in obs 1 (frames 10..45).
        let mut y_ecl = clean.clone();
        for v in &mut y_ecl[10..45] {
            *v *= 0.75;
        }
        let mut out = vec![0f32; 162];
        let c = fit.pixel(&y_ecl, 0.5, &mut Work::default(), &mut out);
        assert!((c - 100.0).abs() < 0.3, "reference biased: {c}");
        let mean = |s: &[f32]| s.iter().sum::<f32>() / s.len() as f32;
        let step_obs3_vs_obs2 = (mean(&out[108..162]) - mean(&out[54..108])).abs();
        assert!(step_obs3_vs_obs2 < 0.2, "baseline step obs3-obs2 too large: {step_obs3_vs_obs2}");
        let eclipse_bias = mean(&out[10..45]) - mean(&(10..45).map(|i| y_ecl[i] - clean[i]).collect::<Vec<_>>());
        assert!(eclipse_bias.abs() < 0.5, "eclipse depth attenuated: {eclipse_bias}");

        // Case 2: 35-frame +30% flare concentrated in obs 1 (frames 10..45).
        let mut y_flare = clean.clone();
        for v in &mut y_flare[10..45] {
            *v *= 1.30;
        }
        let c_fl = fit.pixel(&y_flare, 0.5, &mut Work::default(), &mut out);
        assert!((c_fl - 100.0).abs() < 0.3, "flare reference biased: {c_fl}");
        let flare_step = (mean(&out[108..162]) - mean(&out[54..108])).abs();
        assert!(flare_step < 0.2, "flare baseline step obs3-obs2 too large: {flare_step}");
    }

    #[test]
    fn dither_position_the_model_misses_is_not_taken_for_an_event() {
        // Obs 2 (54..108) cycles through three dither positions. One of them (every third frame) falls on a feature of
        // the pixel response that the polynomial cannot follow. Nothing changes in time.
        let spots = [(0.05, -0.05), (0.05, -0.38), (-0.25, 0.25)];
        let walk = |i: usize, k: f64| 0.12 * ((i as f64 * k).fract() - 0.5);
        let off: Vec<(f64, f64)> = (0..162)
            .map(|i| match i / 54 {
                1 => (spots[i % 3].0 + walk(i, 0.618), spots[i % 3].1 + walk(i, 0.755)),
                _ => ([0.2, 0.3, 0.42][i % 3] + walk(i, 0.618), ((i % 54) as f64 * 0.755).fract() - 0.5),
            })
            .collect();
        let fit = Fit::new(&off, 4);
        let y: Vec<f32> = off
            .iter()
            .enumerate()
            .map(|(i, &(fx, fy))| {
                let feature = if i / 54 == 1 && i % 3 == 0 { 12.0 } else { 0.0 };
                (100.0 + 18.0 * fx - 14.0 * fy + feature + 0.4 * ((i as f64 * 12.9898).sin() * 43758.5453).fract()) as f32
            })
            .collect();
        let mut out = vec![0f32; 162];
        fit.pixel(&y, 0.2, &mut Work::default(), &mut out);
        let spot: Vec<f32> = (54..108).filter(|i| i % 3 == 0).map(|i| out[i]).collect();
        let mean = spot.iter().sum::<f32>() / spot.len() as f32;
        assert!(mean.abs() < 5.0, "one dither position was dropped as if it were an event: {mean}");
    }

    #[test]
    fn dropped_frames_must_follow_each_other() {
        let y = [1.0f32; 30];
        let good = |f: &dyn Fn(usize) -> bool| (0..30).map(|i| !f(i)).collect::<Vec<bool>>();
        assert!(drops_follow_each_other(&good(&|_| false), &y));
        assert!(drops_follow_each_other(&good(&|i| (5..15).contains(&i)), &y));
        assert!(drops_follow_each_other(&good(&|i| (5..15).contains(&i) || i == 20 || i == 25), &y));
        assert!(!drops_follow_each_other(&good(&|i| i % 3 == 2), &y));
        // A masked frame inside an event does not split it.
        let mut masked = y;
        masked[6] = f32::NAN;
        assert!(drops_follow_each_other(&good(&|i| i == 5 || i == 7), &masked));
    }

    #[test]
    fn underestimated_noise_floor_does_not_overclip() {
        let off: Vec<(f64, f64)> = (0..160)
            .map(|i| (((i as f64 * 0.618).fract()) - 0.5, ((i as f64 * 0.755).fract()) - 0.5))
            .collect();
        let fit = Fit::new(&off, 4);
        // True scatter (~1.5) is 3x the supplied floor (0.5), with no true outliers.
        let y: Vec<f32> = off
            .iter()
            .enumerate()
            .map(|(i, &(fx, fy))| {
                let s = 100.0 + 12.0 * fx - 8.0 * fy - 15.0 * fx * fx;
                let u1 = ((i as f64 * 12.9898 + 1.0).sin() * 43758.5453).fract().clamp(1e-6, 1.0 - 1e-6);
                let u2 = ((i as f64 * 78.233 + 2.0).sin() * 24634.6345).fract();
                let g = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
                (s + 1.5 * g) as f32
            })
            .collect();
        let mut out = vec![0f32; off.len()];
        let c = fit.pixel(&y, 0.5, &mut Work::default(), &mut out);
        assert!((c - 100.0).abs() < 0.6, "noisy reference drifted: {c}");
        let mean_res = out.iter().sum::<f32>() / out.len() as f32;
        assert!(mean_res.abs() < 0.3, "mean residual drifted: {mean_res}");
    }
}
