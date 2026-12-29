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
}

/// Smallest `2^a·{1, 3, 9}` that is at least `n`.
fn good_size(n: usize) -> usize {
    [1, 3, 9].into_iter().map(|m| n.div_ceil(m).next_power_of_two() * m).min().unwrap_or(1)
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
            for (g, w) in grid[start..start + W].iter_mut().zip(&win) {
                g.re += re * w;
                g.im += im * w;
            }
        } else {
            for (i, w) in win.iter().enumerate() {
                let g = &mut grid[(start + i) % m];
                g.re += re * w;
                g.im += im * w;
            }
        }
    }
}

dispatch! {
    fn spread(t: &[f64], c: &[f64], centre: f64, df: f64, coef: &[f64; TERMS], grid: &mut [c64]) => spread_body
}

#[inline(always)]
fn deconvolve_body<const FMA: bool>(beta: f64, step: f64, first: f64, src: &[c64], out: &mut [c64]) {
    let n = out.len();
    let src = &src[..n];
    for i in 0..n {
        // Transform of the window: W·sinh(r)/r with r = sqrt(beta² - (π W k / M)²).
        let xi = step * (first + i as f64);
        let r = (beta * beta - xi * xi).sqrt();
        let e = exp_small::<FMA>(r);
        let g = 2.0 * r * e / (W as f64 * (e * e - 1.0));
        out[i].re = src[i].re * g;
        out[i].im = src[i].im * g;
    }
}

dispatch! {
    fn deconvolve(beta: f64, step: f64, first: f64, src: &[c64], out: &mut [c64]) => deconvolve_body
}

impl Nufft {
    pub fn run(&mut self, t: &[f64], c: &[f64], f0: f64, df: f64, n: usize) {
        let m = good_size((n + n / 2).max(2 * W));
        let sigma = m as f64 / n as f64;
        let w = W as f64;
        // Beatty et al. 2005, eq. 5.
        let beta = PI * ((w / sigma * (sigma - 0.5)).powi(2) - 0.8).sqrt();
        let mut coef = [1.0; TERMS];
        for k in 1..TERMS {
            coef[k] = coef[k - 1] * (0.5 * beta / k as f64).powi(2);
        }

        if self.plan.as_ref().is_none_or(|p| p.len() != m) {
            let p = self.planner.get_or_insert_with(FftPlanner::new).plan_fft_inverse(m);
            self.scratch.resize(p.get_inplace_scratch_len(), c64::default());
            self.plan = Some(p);
        }
        self.grid.clear();
        self.grid.resize(m, c64::default());
        // Shift so that the wanted modes are -h..n-h, where the window's transform is largest.
        let h = n / 2;
        spread(t, c, f0 + df * h as f64, df, &coef, &mut self.grid);
        self.plan.as_ref().expect("planned above").process_with_scratch(&mut self.grid, &mut self.scratch);
        self.out.resize(n, c64::default());
        let step = PI * w / m as f64;
        let (neg, pos) = self.out.split_at_mut(h);
        deconvolve(beta, step, -(h as f64), &self.grid[m - h..], neg);
        deconvolve(beta, step, 0.0, &self.grid[..n - h], pos);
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
}
