//! Floating-mean (generalised) Lomb-Scargle periodogram, "standard" normalisation: the same
//! quantity as `astropy.timeseries.LombScargle(t, y, dy).power(f)`.
//!
//! The six trigonometric sums per frequency are computed in one of two ways, whichever is cheaper:
//! * directly, for sparse light curves such as Gaia's, which is exact to rounding;
//! * with a non-uniform FFT (`nufft.rs`) once there are more than about [`NUFFT_FROM`] epochs,
//!   accurate to about 1e-11.

use crate::dispatch;
use crate::nufft::{Nufft, c64};
use crate::simd::{fma, sincos_turns};
use rayon::prelude::*;

/// Evenly spaced frequencies `f0 + i·df`, `i < n`, in cycles per time unit.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Grid {
    pub f0: f64,
    pub df: f64,
    pub n: usize,
}

impl Grid {
    /// The grid of astropy's `autofrequency(samples_per_peak, maximum_frequency=fmax)`.
    pub fn auto(t: &[f64], samples_per_peak: f64, fmax: f64) -> Grid {
        let (lo, hi) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        let df = 1.0 / (hi - lo) / samples_per_peak;
        if !df.is_finite() || fmax < 0.5 * df {
            return Grid { f0: 0.0, df: 0.0, n: 0 };
        }
        let f0 = 0.5 * df;
        Grid { f0, df, n: 1 + ((fmax - f0) / df).round_ties_even() as usize }
    }

    pub fn freq(&self, i: usize) -> f64 {
        self.f0 + self.df * i as f64
    }
}

/// Epoch count from which the non-uniform FFT is faster than direct sums (measured, single thread).
pub const NUFFT_FROM: usize = 90;

/// Frequencies per block of direct sums, built from `COARSE × FINE` angle additions, so every
/// phase is two exact evaluations and one rotation away from the truth.
const FINE: usize = 32;
const COARSE: usize = 8;
const BLOCK: usize = FINE * COARSE;

/// A light curve reduced to centred times, normalised weights and weighted residuals.
#[derive(Default)]
pub struct Prepared {
    pub(crate) t: Vec<f64>,
    pub(crate) w: Vec<f64>,
    pub(crate) wy: Vec<f64>,
    pub(crate) yy: f64,
}

impl Prepared {
    pub fn new(t: &[f64], y: &[f64], dy: &[f64]) -> Prepared {
        let mut p = Prepared::default();
        p.fill(t, y, dy);
        p
    }

    /// Populate this buffer from `(t, y, dy)`, reusing its existing allocations.
    pub fn fill(&mut self, t: &[f64], y: &[f64], dy: &[f64]) {
        let n = t.len();
        assert!(y.len() == n && dy.len() == n);
        self.w.clear();
        self.w.extend(dy.iter().map(|e| 1.0 / (e * e)));
        let sw: f64 = self.w.iter().sum();
        self.w.iter_mut().for_each(|w| *w /= sw);
        let mean: f64 = self.w.iter().zip(y).map(|(w, y)| w * y).sum();
        // The power does not depend on the time origin; mid-range keeps the phases small.
        let (lo, hi) = t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)));
        let mid = 0.5 * (lo + hi);
        self.t.clear();
        self.t.extend(t.iter().map(|&ti| ti - mid));
        self.wy.clear();
        self.wy.extend(self.w.iter().zip(y).map(|(&w, &y)| w * (y - mean)));
        self.yy = self.wy.iter().zip(y).map(|(&wy, &y)| wy * (y - mean)).sum();
    }
}

/// Exact floating-mean Lomb-Scargle power at a single frequency `f`.
pub fn power_at(p: &Prepared, f: f64) -> f64 {
    let (mut yc, mut ys, mut cm, mut sm, mut cc, mut cs) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for ((&t, &w), &wy) in p.t.iter().zip(&p.w).zip(&p.wy) {
        let (s, c) = sincos_turns::<false>(turns::<true>(f, t));
        let wc = w * c;
        yc += wy * c;
        ys += wy * s;
        cm += wc;
        sm += w * s;
        cc += wc * c;
        cs += wc * s;
    }
    gls(p.yy, yc, ys, cm, sm, cc, cs)
}

/// `f·t` modulo one turn, in [-0.5, 0.5].
#[inline(always)]
pub(crate) fn turns<const FMA: bool>(f: f64, t: f64) -> f64 {
    let p = f * t;
    const SHIFT: f64 = 6755399441055744.0;
    let frac = p - ((p + SHIFT) - SHIFT);
    // With FMA the rounding error of f·t is recovered as well.
    if FMA { frac + f.mul_add(t, -p) } else { frac }
}

/// Zechmeister & Kürster 2009, eqs. 5-15. Same value as the time-shifted form astropy uses.
/// `yc, ys` are the sums of wy·cos, wy·sin; `c, s` of w·cos, w·sin; `cc, cs` of w·cos², w·cos·sin.
#[inline(always)]
fn gls(yy: f64, yc: f64, ys: f64, c: f64, s: f64, cc: f64, cs: f64) -> f64 {
    let ccv = cc - c * c;
    let ssv = (1.0 - cc) - s * s;
    let csv = cs - c * s;
    let det = ccv * ssv - csv * csv;
    // With evenly spaced epochs, a sine at a multiple of half the sampling rate is the same at each of them, or
    // alternates. It then cannot be told from a constant or has no phase, and this would divide rounding by rounding.
    if det > 1e-12 { (ssv * yc * yc + ccv * ys * ys - 2.0 * csv * yc * ys) / (yy * det) } else { 0.0 }
}

/// `(cos, sin)` of the fine steps `0..FINE` of `df` for every epoch, reusing `out`.
fn fill_fine_table(p: &Prepared, df: f64, out: &mut Vec<[[f64; FINE]; 2]>) {
    out.clear();
    out.extend(p.t.iter().map(|&t| {
        let mut r = [[0.0; FINE]; 2];
        for k in 0..FINE {
            (r[1][k], r[0][k]) = sincos_turns::<false>(turns::<false>(df * k as f64, t));
        }
        r
    }));
}

#[inline(always)]
fn block_body<const FMA: bool>(p: &Prepared, fine: &[[[f64; FINE]; 2]], f0: f64, df: f64, out: &mut [f64; BLOCK]) {
    let n = p.t.len();
    assert!(p.w.len() == n && p.wy.len() == n && fine.len() == n);
    for (j, out) in out.as_chunks_mut::<FINE>().0.iter_mut().enumerate() {
        let f = f0 + df * (j * FINE) as f64;
        let [mut yc, mut ys, mut cm, mut sm, mut cc, mut cs] = [[0.0f64; FINE]; 6];
        // Two epochs at a time, to halve the traffic on the accumulators.
        let mut i = 0;
        while i < n {
            // An odd last epoch is paired with itself at zero weight.
            let i2 = if i + 1 < n { i + 1 } else { i };
            let live = if i + 1 < n { 1.0 } else { 0.0 };
            let (w1, v1, w2, v2) = (p.w[i], p.wy[i], p.w[i2] * live, p.wy[i2] * live);
            let (sa, ca) = sincos_turns::<FMA>(turns::<FMA>(f, p.t[i]));
            let (sb, cb) = sincos_turns::<FMA>(turns::<FMA>(f, p.t[i2]));
            let ([c1, s1], [c2, s2]) = (&fine[i], &fine[i2]);
            for k in 0..FINE {
                let c = fma::<FMA>(ca, c1[k], -(sa * s1[k]));
                let s = fma::<FMA>(sa, c1[k], ca * s1[k]);
                let d = fma::<FMA>(cb, c2[k], -(sb * s2[k]));
                let r = fma::<FMA>(sb, c2[k], cb * s2[k]);
                let (wc, wd) = (w1 * c, w2 * d);
                yc[k] = fma::<FMA>(v2, d, fma::<FMA>(v1, c, yc[k]));
                ys[k] = fma::<FMA>(v2, r, fma::<FMA>(v1, s, ys[k]));
                cm[k] += wc + wd;
                sm[k] = fma::<FMA>(w2, r, fma::<FMA>(w1, s, sm[k]));
                cc[k] = fma::<FMA>(wd, d, fma::<FMA>(wc, c, cc[k]));
                cs[k] = fma::<FMA>(wd, r, fma::<FMA>(wc, s, cs[k]));
            }
            i += 2;
        }
        for k in 0..FINE {
            out[k] = gls(p.yy, yc[k], ys[k], cm[k], sm[k], cc[k], cs[k]);
        }
    }
}

dispatch! {
    fn block(p: &Prepared, fine: &[[[f64; FINE]; 2]], f0: f64, df: f64, out: &mut [f64; BLOCK]) => block_body
}

/// Direct sums for grid points `first..first + out.len()`.
fn direct(p: &Prepared, fine: &[[[f64; FINE]; 2]], grid: Grid, first: usize, out: &mut [f64]) {
    let (blocks, tail) = out.as_chunks_mut::<BLOCK>();
    let done = blocks.len() * BLOCK;
    for (b, o) in blocks.iter_mut().enumerate() {
        block(p, fine, grid.freq(first + b * BLOCK), grid.df, o);
    }
    if !tail.is_empty() {
        let mut o = [0.0; BLOCK];
        block(p, fine, grid.freq(first + done), grid.df, &mut o);
        tail.copy_from_slice(&o[..tail.len()]);
    }
}

/// Fuse NUFFT deconvolution (`* g[i]`) with GLS power evaluation, avoiding three `Vec<c64>` buffers.
#[inline(always)]
fn combine_deconv_body<const FMA: bool>(yy: f64, y: &[c64], w: &[c64], w2: &[c64], g: &[f64], out: &mut [f64]) {
    let n = out.len();
    let (y, w, w2, g) = (&y[..n], &w[..n], &w2[..n], &g[..n]);
    for i in 0..n {
        let s = g[i];
        let (yc, ys) = (y[i].re * s, y[i].im * s);
        let (cm, sm) = (w[i].re * s, w[i].im * s);
        let (c2, s2) = (w2[i].re * s, w2[i].im * s);
        out[i] = gls(yy, yc, ys, cm, sm, 0.5 * (1.0 + c2), 0.5 * s2);
    }
}

dispatch! {
    fn combine_deconv(yy: f64, y: &[c64], w: &[c64], w2: &[c64], g: &[f64], out: &mut [f64]) => combine_deconv_body
}

/// FFT plans and buffers, reused from one light curve to the next.
#[derive(Default)]
pub struct Workspace {
    nufft: [Nufft; 3],
    fine: Vec<[[f64; FINE]; 2]>,
}

/// Power at every grid frequency, on the calling thread.
pub fn power_into(p: &Prepared, grid: Grid, ws: &mut Workspace, out: &mut [f64]) {
    assert_eq!(out.len(), grid.n);
    if grid.n == 0 {
    } else if p.t.len() < NUFFT_FROM {
        fill_fine_table(p, grid.df, &mut ws.fine);
        direct(p, &ws.fine, grid, 0, out);
    } else {
        let [a, b, c] = &mut ws.nufft;
        let (gy, gw, gw2, g) = Nufft::run_gls_triple(a, b, c, &p.t, &p.wy, &p.w, grid.f0, grid.df, grid.n, false);
        let h = grid.n / 2;
        let m = gy.len();
        let (neg, pos) = out.split_at_mut(h);
        combine_deconv(p.yy, &gy[m - h..], &gw[m - h..], &gw2[m - h..], &g[..h], neg);
        combine_deconv(p.yy, &gy[..grid.n - h], &gw[..grid.n - h], &gw2[..grid.n - h], &g[h..], pos);
    }
}

/// Power at every grid frequency, with one light curve split over the rayon pool.
pub fn power_par(p: &Prepared, grid: Grid, ws: &mut Workspace) -> Vec<f64> {
    let mut out = vec![0.0; grid.n];
    if out.is_empty() {
        return out;
    }
    const CHUNK: usize = 16 * BLOCK;
    // The direct sums use every core while the three FFTs use at most three.
    if p.t.len() < NUFFT_FROM * rayon::current_num_threads().div_ceil(3) {
        fill_fine_table(p, grid.df, &mut ws.fine);
        let fine = &ws.fine;
        out.par_chunks_mut(CHUNK).enumerate().for_each(|(c, o)| direct(p, fine, grid, c * CHUNK, o));
    } else {
        let [a, b, c] = &mut ws.nufft;
        let (gy, gw, gw2, g) = Nufft::run_gls_triple(a, b, c, &p.t, &p.wy, &p.w, grid.f0, grid.df, grid.n, true);
        let h = grid.n / 2;
        let m = gy.len();
        let (neg, pos) = out.split_at_mut(h);
        rayon::join(
            || {
                neg.par_chunks_mut(CHUNK).enumerate().for_each(|(c, o)| {
                    let s = c * CHUNK;
                    let r = m - h + s..m - h + s + o.len();
                    combine_deconv(p.yy, &gy[r.clone()], &gw[r.clone()], &gw2[r], &g[s..s + o.len()], o);
                });
            },
            || {
                pos.par_chunks_mut(CHUNK).enumerate().for_each(|(c, o)| {
                    let s = c * CHUNK;
                    let r = s..s + o.len();
                    combine_deconv(p.yy, &gy[r.clone()], &gw[r.clone()], &gw2[r], &g[h + s..h + s + o.len()], o);
                });
            },
        );
    }
    out
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Peak {
    pub freq: f64,
    pub power: f64,
    /// Baluev (2008) false-alarm probability, as `LombScargle.false_alarm_probability`.
    pub fap: f64,
}

pub fn best_peak(t: &[f64], dy: &[f64], grid: Grid, power: &[f64]) -> Peak {
    let (mut i, mut z) = (0, f64::NAN);
    for (k, &p) in power.iter().enumerate() {
        if p > z || (z.is_nan() && !p.is_nan()) {
            (i, z) = (k, p);
        }
    }
    if z.is_nan() {
        return Peak { freq: f64::NAN, power: f64::NAN, fap: f64::NAN };
    }
    Peak { freq: grid.freq(i), power: z, fap: fap_baluev(z, grid.freq(grid.n - 1), t, dy) }
}

pub fn fap_baluev(z: f64, fmax: f64, t: &[f64], dy: &[f64]) -> f64 {
    let n = t.len() as f64;
    // Rounding can put the power of a perfect sine just outside 0 to 1.
    let z = z.clamp(0.0, 1.0);
    let (nh, nk) = (n - 1.0, n - 3.0);
    let sw: f64 = dy.iter().map(|e| 1.0 / (e * e)).sum();
    let avg = |f: &dyn Fn(f64) -> f64| t.iter().zip(dy).map(|(&t, e)| f(t) / (e * e)).sum::<f64>() / sw;
    let mean = avg(&|t| t);
    let var = avg(&|t| (t - mean) * (t - mean));
    let w = fmax * (4.0 * std::f64::consts::PI * var).sqrt();
    let gamma = (2.0 / nh).sqrt() * (libm::lgamma(nh / 2.0) - libm::lgamma((nh - 1.0) / 2.0)).exp();
    let tau = gamma * w * (1.0 - z).powf(0.5 * (nk - 1.0)) * (0.5 * nh * z).sqrt();
    -(-tau).exp_m1() + (1.0 - z).powf(0.5 * nk) * (-tau).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn even_cadence_and_perfect_sine() {
        // Half and all of the sampling rate fall on the grid: f = 4 and 8 per day.
        for n in [64usize, 640] {
            let t: Vec<f64> = (0..n).map(|i| i as f64 * 0.125).collect();
            let y: Vec<f64> = t.iter().map(|t| 10.0 + (std::f64::consts::TAU * 1.5 * t).sin()).collect();
            let dy = vec![0.01; n];
            let grid = Grid { f0: 0.5, df: 0.125, n: 70 };
            let p = Prepared::new(&t, &y, &dy);
            let mut out = vec![0.0; grid.n];
            power_into(&p, grid, &mut Workspace::default(), &mut out);
            assert!(out.iter().all(|z| (0.0..1.0 + 1e-6).contains(z)), "n {n}: {out:?}");
            assert_eq!([out[28], out[60]], [0.0; 2]);
            let b = best_peak(&t, &dy, grid, &out);
            assert!(b.power > 0.999_999 && (0.0..=1.0).contains(&b.fap), "{b:?}");
            assert!((1..5).any(|k| [8.0 * k as f64 + 1.5, 8.0 * k as f64 - 1.5].contains(&b.freq)) || b.freq == 1.5);
        }
        let p = Prepared::new(&[0.0; 100], &[1.0; 100], &[1.0; 100]);
        assert!(power_par(&p, Grid { f0: 0.0, df: 0.0, n: 0 }, &mut Workspace::default()).is_empty());
        assert!((0.0..=1.0).contains(&fap_baluev(1.0 + 1e-12, 5.0, &[0.0, 1.0, 2.0, 3.0, 4.5, 6.0], &[1.0; 6])));
    }

    /// Least-squares definition of the power, with no shared code.
    fn brute(t: &[f64], y: &[f64], dy: &[f64], f: f64) -> f64 {
        let mut a = [[0.0; 4]; 3];
        let (mut sw, mut swy, mut swyy) = (0.0, 0.0, 0.0);
        for i in 0..t.len() {
            let w = 1.0 / (dy[i] * dy[i]);
            let (s, c) = (std::f64::consts::TAU * (f * t[i]).fract()).sin_cos();
            let row = [1.0, c, s, y[i]];
            for r in 0..3 {
                for k in 0..4 {
                    a[r][k] += w * row[r] * row[k];
                }
            }
            sw += w;
            swy += w * y[i];
            swyy += w * y[i] * y[i];
        }
        let rhs = [a[0][3], a[1][3], a[2][3]];
        for p in 0..3 {
            for r in 0..3 {
                if r != p {
                    let m = a[r][p] / a[p][p];
                    for k in 0..4 {
                        a[r][k] -= m * a[p][k];
                    }
                }
            }
        }
        let explained: f64 = (0..3).map(|r| a[r][3] / a[r][r] * rhs[r]).sum();
        (explained - swy * swy / sw) / (swyy - swy * swy / sw)
    }

    #[test]
    fn matches_least_squares() {
        // Odd and even counts on the direct path, then the FFT path.
        for n in [7, 53, 54, NUFFT_FROM + 1, 700] {
            check_least_squares(n);
        }
    }

    fn check_least_squares(n: usize) {
        let t: Vec<f64> = (0..n).map(|i| i as f64 * 37.0 + 11.0 * (i as f64 * 1.7).sin()).collect();
        let y: Vec<f64> = t.iter().map(|t| 15.0 + 0.2 * (t * 1.234).sin() + 0.03 * (t * 91.7).cos()).collect();
        let dy: Vec<f64> = (0..n).map(|i| 0.01 + 0.002 * (i % 5) as f64).collect();
        let g = Grid::auto(&t, 5.0, 3.0);
        let p = Prepared::new(&t, &y, &dy);
        let mut out = vec![0.0; g.n];
        let mut ws = Workspace::default();
        power_into(&p, g, &mut ws, &mut out);
        assert!(out.iter().zip(power_par(&p, g, &mut ws)).all(|(a, b)| (a - b).abs() < 1e-9));
        for i in (10..g.n).step_by(g.n / 200 + 1) {
            let b = brute(&t, &y, &dy, g.freq(i));
            assert!((out[i] - b).abs() < 1e-9, "{n} {i}: {} {b}", out[i]);
        }
        let best = best_peak(&t, &dy, g, &out);
        // Seven points fit many frequencies equally well.
        assert!(n < 50 || (best.freq - 1.234 / std::f64::consts::TAU).abs() < g.df);
    }

    #[test]
    fn degenerate_input_does_not_panic() {
        let g = Grid::auto(&[5.0], 5.0, 1.0);
        assert_eq!(g.n, 0);
        let p = Prepared::new(&[], &[], &[]);
        power_into(&p, g, &mut Workspace::default(), &mut []);
        assert!(best_peak(&[], &[], g, &[]).freq.is_nan());
    }
}
