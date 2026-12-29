//! One-dimensional type-1 non-uniform FFT with real strengths:
//! `F[k] = Σ_j c_j · exp(2πi (f0 + k·df) t_j)` for `0 <= k < n`.
//!
//! Each strength is spread over `W` points of an oversampled grid with a Kaiser-Bessel window, the
//! grid is transformed, and the window's own transform is divided out. With the oversampling of at
//! least 1.5 used here the error is about 1e-12 of Σ|c_j|.

use crate::dispatch;
use crate::ls::turns;
use crate::simd::{exp_small, fma, sincos_turns};
use rustfft::{Fft, FftPlanner, num_complex::Complex};
use std::f64::consts::PI;
use std::sync::Arc;

#[allow(non_camel_case_types)]
pub type c64 = Complex<f64>;

/// Width of the spreading window in grid points.
const W: usize = 16;
/// Terms of the series of the Bessel function I0, enough for the largest `beta` in use.
const TERMS: usize = 56;

#[derive(Default)]
pub struct Nufft {
    planner: Option<FftPlanner<f64>>,
    plan: Option<Arc<dyn Fft<f64>>>,
    grid: Vec<c64>,
    scratch: Vec<c64>,
    out: Vec<c64>,
    /// Cached deconvolution factors for `(deconv_n, deconv_m)`.
    deconv_n: usize,
    deconv_m: usize,
    deconv: Vec<f64>,
}

/// Smallest `2^a·{1, 3, 5, 9, 15}` that is at least `n`.
fn good_size(n: usize) -> usize {
    [1, 3, 5, 9, 15].into_iter().map(|m| n.div_ceil(m).next_power_of_two() * m).min().unwrap_or(1)
}

#[inline(always)]
fn window_body<const FMA: bool>(coef: &[f64; TERMS], frac: f64, out: &mut [f64; W]) {
    // I0(beta·sqrt(u)) is a power series in u with positive terms, so it needs no branches.
    let mut u = [0.0; W];
    let mut acc = [0.0; W];
    for (i, u) in u.iter_mut().enumerate() {
        let z = (i as f64 - (W / 2 - 1) as f64 - frac) * (2.0 / W as f64);
        *u = (1.0 - z * z).max(0.0);
    }
    for &c in coef.iter().rev() {
        for i in 0..W {
            acc[i] = fma::<FMA>(acc[i], u[i], c);
        }
    }
    *out = acc;
}

#[inline(always)]
fn spread_body<const FMA: bool>(t: &[f64], c: &[f64], centre: f64, df: f64, coef: &[f64; TERMS], grid: &mut [c64]) {
    let m = grid.len();
    let mut win = [0.0; W];
    for (&t, &c) in t.iter().zip(c) {
        let (s0, c0) = sincos_turns::<FMA>(turns::<FMA>(centre, t));
        let (re, im) = (c * c0, c * s0);
        let x = turns::<FMA>(df, t);
        let x = (if x < 0.0 { x + 1.0 } else { x }) * m as f64;
        let base = x.floor();
        window_body::<FMA>(coef, x - base, &mut win);
        // The first of the W grid points, wrapped into range.
        let start = (base as usize + m - (W / 2 - 1)) % m;
        if start + W <= m {
            for (g, &w) in grid[start..start + W].iter_mut().zip(&win) {
                g.re = fma::<FMA>(re, w, g.re);
                g.im = fma::<FMA>(im, w, g.im);
            }
        } else {
            for (i, &w) in win.iter().enumerate() {
                let g = &mut grid[(start + i) % m];
                g.re = fma::<FMA>(re, w, g.re);
                g.im = fma::<FMA>(im, w, g.im);
            }
        }
    }
}

dispatch! {
    fn spread(t: &[f64], c: &[f64], centre: f64, df: f64, coef: &[f64; TERMS], grid: &mut [c64]) => spread_body
}

/// Spread two strength vectors at the same timestamps and grid frequency in one pass,
/// sharing both `sincos_turns` and the Kaiser-Bessel window evaluation.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn spread_pair_body<const FMA: bool>(
    t: &[f64],
    c1: &[f64],
    c2: &[f64],
    centre: f64,
    df: f64,
    coef: &[f64; TERMS],
    grid1: &mut [c64],
    grid2: &mut [c64],
) {
    let m = grid1.len();
    assert_eq!(grid2.len(), m);
    let mut win = [0.0; W];
    for ((&t, &v1), &v2) in t.iter().zip(c1).zip(c2) {
        let (s0, c0) = sincos_turns::<FMA>(turns::<FMA>(centre, t));
        let (re1, im1) = (v1 * c0, v1 * s0);
        let (re2, im2) = (v2 * c0, v2 * s0);
        let x = turns::<FMA>(df, t);
        let x = (if x < 0.0 { x + 1.0 } else { x }) * m as f64;
        let base = x.floor();
        window_body::<FMA>(coef, x - base, &mut win);
        let start = (base as usize + m - (W / 2 - 1)) % m;
        if start + W <= m {
            for ((g1, g2), &w) in grid1[start..start + W].iter_mut().zip(&mut grid2[start..start + W]).zip(&win) {
                g1.re = fma::<FMA>(re1, w, g1.re);
                g1.im = fma::<FMA>(im1, w, g1.im);
                g2.re = fma::<FMA>(re2, w, g2.re);
                g2.im = fma::<FMA>(im2, w, g2.im);
            }
        } else {
            for (i, &w) in win.iter().enumerate() {
                let idx = (start + i) % m;
                let g1 = &mut grid1[idx];
                g1.re = fma::<FMA>(re1, w, g1.re);
                g1.im = fma::<FMA>(im1, w, g1.im);
                let g2 = &mut grid2[idx];
                g2.re = fma::<FMA>(re2, w, g2.re);
                g2.im = fma::<FMA>(im2, w, g2.im);
            }
        }
    }
}

dispatch! {
    #[allow(clippy::too_many_arguments)]
    fn spread_pair(
        t: &[f64],
        c1: &[f64],
        c2: &[f64],
        centre: f64,
        df: f64,
        coef: &[f64; TERMS],
        grid1: &mut [c64],
        grid2: &mut [c64],
    ) => spread_pair_body
}

#[inline(always)]
fn deconv_weights_body<const FMA: bool>(beta: f64, step: f64, first: f64, out: &mut [f64]) {
    for (i, o) in out.iter_mut().enumerate() {
        // Transform of the window: W·sinh(r)/r with r = sqrt(beta² - (π W k / M)²).
        let xi = step * (first + i as f64);
        let r = (beta * beta - xi * xi).sqrt();
        let e = exp_small::<FMA>(r);
        *o = 2.0 * r * e / (W as f64 * (e * e - 1.0));
    }
}

dispatch! {
    fn deconv_weights(beta: f64, step: f64, first: f64, out: &mut [f64]) => deconv_weights_body
}

#[inline(always)]
fn apply_deconv_body<const FMA: bool>(src: &[c64], g: &[f64], out: &mut [c64]) {
    let n = out.len();
    let (src, g) = (&src[..n], &g[..n]);
    for i in 0..n {
        out[i].re = src[i].re * g[i];
        out[i].im = src[i].im * g[i];
    }
}

dispatch! {
    fn apply_deconv(src: &[c64], g: &[f64], out: &mut [c64]) => apply_deconv_body
}

fn setup(n: usize) -> (usize, f64, [f64; TERMS]) {
    let m = good_size((n + n / 2).max(2 * W));
    let sigma = m as f64 / n as f64;
    let w = W as f64;
    // Beatty et al. 2005, eq. 5.
    let beta = PI * ((w / sigma * (sigma - 0.5)).powi(2) - 0.8).sqrt();
    let mut coef = [1.0; TERMS];
    for k in 1..TERMS {
        coef[k] = coef[k - 1] * (0.5 * beta / k as f64).powi(2);
    }
    (m, beta, coef)
}

impl Nufft {
    fn ensure_plan(&mut self, m: usize) {
        if self.plan.as_ref().is_none_or(|p| p.len() != m) {
            let p = self.planner.get_or_insert_with(FftPlanner::new).plan_fft_inverse(m);
            self.scratch.resize(p.get_inplace_scratch_len(), c64::default());
            self.plan = Some(p);
        }
    }

    fn ensure_deconv(&mut self, n: usize, m: usize, beta: f64) {
        if self.deconv_n == n && self.deconv_m == m {
            return;
        }
        self.deconv.resize(n, 0.0);
        let h = n / 2;
        let step = PI * W as f64 / m as f64;
        let (neg, pos) = self.deconv.split_at_mut(h);
        deconv_weights(beta, step, -(h as f64), neg);
        deconv_weights(beta, step, 0.0, pos);
        self.deconv_n = n;
        self.deconv_m = m;
    }

    pub fn run(&mut self, t: &[f64], c: &[f64], f0: f64, df: f64, n: usize) {
        let (m, beta, coef) = setup(n);
        self.ensure_plan(m);
        self.ensure_deconv(n, m, beta);
        self.grid.clear();
        self.grid.resize(m, c64::default());
        // Shift so that the wanted modes are -h..n-h, where the window's transform is largest.
        let h = n / 2;
        spread(t, c, f0 + df * h as f64, df, &coef, &mut self.grid);
        self.plan.as_ref().expect("planned above").process_with_scratch(&mut self.grid, &mut self.scratch);
        self.out.resize(n, c64::default());
        let (neg, pos) = self.out.split_at_mut(h);
        apply_deconv(&self.grid[m - h..], &self.deconv[..h], neg);
        apply_deconv(&self.grid[..n - h], &self.deconv[h..], pos);
    }

    /// Run the three NUFFTs needed by floating-mean Lomb-Scargle: `(wy, w)` at `(f0, df)` with one
    /// shared Kaiser-Bessel spreading pass, and `w` at `(2 f0, 2 df)`, sharing one FFT plan and one
    /// cached deconvolution table across all three grids. Returns `(grid_y, grid_w, grid_w2, deconv)`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn run_gls_triple<'a>(
        a: &'a mut Nufft,
        b: &'a mut Nufft,
        c: &'a mut Nufft,
        t: &[f64],
        wy: &[f64],
        w: &[f64],
        f0: f64,
        df: f64,
        n: usize,
        parallel: bool,
    ) -> (&'a [c64], &'a [c64], &'a [c64], &'a [f64]) {
        let (m, beta, coef) = setup(n);
        a.ensure_plan(m);
        a.ensure_deconv(n, m, beta);
        let plan = a.plan.as_ref().expect("planned above").clone();
        let scratch_len = plan.get_inplace_scratch_len();
        let h = n / 2;
        let centre = f0 + df * h as f64;
        if parallel {
            rayon::join(
                || {
                    a.grid.clear();
                    a.grid.resize(m, c64::default());
                    b.grid.clear();
                    b.grid.resize(m, c64::default());
                    b.scratch.resize(scratch_len, c64::default());
                    spread_pair(t, wy, w, centre, df, &coef, &mut a.grid, &mut b.grid);
                    rayon::join(
                        || plan.process_with_scratch(&mut a.grid, &mut a.scratch),
                        || plan.process_with_scratch(&mut b.grid, &mut b.scratch),
                    );
                },
                || {
                    c.grid.clear();
                    c.grid.resize(m, c64::default());
                    c.scratch.resize(scratch_len, c64::default());
                    spread(t, w, 2.0 * centre, 2.0 * df, &coef, &mut c.grid);
                    plan.process_with_scratch(&mut c.grid, &mut c.scratch);
                },
            );
        } else {
            a.grid.clear();
            a.grid.resize(m, c64::default());
            b.grid.clear();
            b.grid.resize(m, c64::default());
            c.grid.clear();
            c.grid.resize(m, c64::default());
            b.scratch.resize(scratch_len, c64::default());
            c.scratch.resize(scratch_len, c64::default());
            spread_pair(t, wy, w, centre, df, &coef, &mut a.grid, &mut b.grid);
            spread(t, w, 2.0 * centre, 2.0 * df, &coef, &mut c.grid);
            plan.process_with_scratch(&mut a.grid, &mut a.scratch);
            plan.process_with_scratch(&mut b.grid, &mut b.scratch);
            plan.process_with_scratch(&mut c.grid, &mut c.scratch);
        }
        (&a.grid, &b.grid, &c.grid, &a.deconv)
    }

    pub fn output(&self) -> &[c64] {
        &self.out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_direct_sum() {
        let t: Vec<f64> = (0..200).map(|i| (i as f64 * 7.31).sin() * 1000.0).collect();
        let c: Vec<f64> = (0..200).map(|i| (i as f64 * 3.17).cos()).collect();
        let norm: f64 = c.iter().map(|c| c.abs()).sum();
        let mut plan = Nufft::default();
        for n in [1, 2, 37, 1000, 1366, 40_001] {
            let (f0, df) = (0.0003, 1.0 / 2000.0 / 3.0);
            plan.run(&t, &c, f0, df, n);
            assert_eq!(plan.output().len(), n);
            for k in (0..n).step_by(n / 50 + 1) {
                let (mut re, mut im) = (0.0, 0.0);
                for (t, c) in t.iter().zip(&c) {
                    let (s, co) = (2.0 * PI * turns::<false>(f0 + k as f64 * df, *t)).sin_cos();
                    (re, im) = (re + c * co, im + c * s);
                }
                let o = plan.output()[k];
                assert!((o.re - re).hypot(o.im - im) < 1e-11 * norm, "{n} {k}: {o} {re} {im}");
            }
        }
    }

    #[test]
    fn gls_triple_matches_independent_runs() {
        let t: Vec<f64> = (0..320).map(|i| i as f64 * 4.3 + (i as f64 * 1.1).sin()).collect();
        let wy: Vec<f64> = (0..320).map(|i| (i as f64 * 0.73).sin() * 0.01).collect();
        let w: Vec<f64> = (0..320).map(|i| 1.0 / 320.0 * (0.8 + 0.4 * (i as f64 * 0.3).cos())).collect();
        let (f0, df, n) = (0.0002, 1.0 / 1400.0 / 5.0, 5000);
        let (mut ra, mut rb, mut rc) = (Nufft::default(), Nufft::default(), Nufft::default());
        ra.run(&t, &wy, f0, df, n);
        rb.run(&t, &w, f0, df, n);
        rc.run(&t, &w, 2.0 * f0, 2.0 * df, n);
        for par in [false, true] {
            let (mut a, mut b, mut c) = (Nufft::default(), Nufft::default(), Nufft::default());
            let (gy, gw, gw2, g) = Nufft::run_gls_triple(&mut a, &mut b, &mut c, &t, &wy, &w, f0, df, n, par);
            let (h, m) = (n / 2, gy.len());
            let at = |grid: &[c64], k: usize| {
                let v = if k < h { grid[m - h + k] } else { grid[k - h] };
                c64::new(v.re * g[k], v.im * g[k])
            };
            for k in (0..n).step_by(17) {
                assert!((at(gy, k) - ra.output()[k]).norm() < 1e-14);
                assert!((at(gw, k) - rb.output()[k]).norm() < 1e-14);
                assert!((at(gw2, k) - rc.output()[k]).norm() < 1e-14);
            }
        }
    }
}
