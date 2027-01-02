//! Match a reference to an image with a different point spread function (Alard & Lupton 1998, with the pixel basis
//! of Bramich 2008): fit `image = kernel * reference + background`, with a kernel that varies over the field.

use crate::fits::Image;
use crate::linalg::{cholesky, solve_factored};
use gaiaphot::dispatch;
use rayon::prelude::*;

#[derive(Debug, Clone, Copy)]
pub struct Options {
    /// The kernel is (2 half + 1) pixels wide.
    pub half: usize,
    /// Stamps are (2 stamp + 1) pixels wide.
    pub stamp: usize,
    /// Degree of the variation over the field.
    pub degree: usize,
}

impl Default for Options {
    fn default() -> Options {
        Options { half: 5, stamp: 12, degree: 2 }
    }
}

/// Field terms at a position scaled to -1..1.
fn field(x: f64, y: f64, nx: usize, ny: usize, degree: usize) -> Vec<f64> {
    crate::phase::basis(2.0 * x / nx as f64 - 1.0, 2.0 * y / ny as f64 - 1.0, degree)
}

/// Normal equations of one stamp, for the kernel pixels and a constant.
struct Stamp {
    x: usize,
    y: usize,
    gram: Vec<f64>,
    rhs: Vec<f64>,
    /// Weighted sum of squares, and pixels.
    yy: f64,
    n: f64,
}

pub struct Solution {
    opt: Options,
    nx: usize,
    ny: usize,
    /// Field term by (kernel pixel, then background).
    coef: Vec<f64>,
    /// Stamps used and offered.
    pub stamps: (usize, usize),
    pub chi2: f64,
}

/// Fit the kernel on stamps centred at `at`. `sigma` is the image's error. None if too few stamps are usable.
pub fn fit(image: &Image, sigma: &[f32], reference: &Image, at: &[(usize, usize)], opt: Options) -> Option<Solution> {
    let (nx, ny) = (image.nx, image.ny);
    assert!(reference.nx == nx && reference.ny == ny && sigma.len() == nx * ny);
    let terms = crate::phase::terms(opt.degree);
    let m = (2 * opt.half + 1).pow(2) + 1;
    let mut stamps: Vec<Stamp> = at.par_iter().filter_map(|&(x, y)| stamp(image, sigma, reference, x, y, opt)).collect();
    let offered = stamps.len();
    loop {

        if stamps.len() < 3 * terms {
            return None;
        }
        let n = m * terms;
        // Lower triangle of sum over stamps of (field ⊗ fieldᵀ) ⊗ gram, by block rows.
        let f: Vec<Vec<f64>> = stamps.iter().map(|s| field(s.x as f64, s.y as f64, nx, ny, opt.degree)).collect();
        let mut a = vec![0.0; n * n];
        let mut b = vec![0.0; n];
        a.par_chunks_mut(n).zip(&mut b).enumerate().for_each(|(row, (a, b))| {
            let (t, i) = (row / m, row % m);
            for (s, f) in stamps.iter().zip(&f) {
                *b += f[t] * s.rhs[i];
                for u in 0..=t {
                    let w = f[t] * f[u];
                    a[u * m..][..m].iter_mut().zip(&s.gram[i * m..][..m]).for_each(|(a, g)| *a += w * g);
                }
            }
        });
        let a_backup = a.clone();
        if !cholesky(&mut a, n) {
            let mut a_ridge = a_backup;
            let max_diag = (0..n).map(|i| a_ridge[i * n + i].abs()).fold(0.0f64, f64::max);
            if !(max_diag > 0.0 && max_diag.is_finite()) {
                return None;
            }
            let ridge = 1e-12 * max_diag;
            for i in 0..n {
                a_ridge[i * n + i] += ridge;
            }
            if !cholesky(&mut a_ridge, n) {
                return None;
            }
            a = a_ridge;
        }
        solve_factored(&a, n, &mut b);
        // Chi-squared of each stamp from its own normal equations.
        let chi: Vec<f64> = stamps
            .par_iter()
            .zip(&f)
            .map(|(s, f)| {
                let k = combine(&b, f, m);
                let quad: f64 = s.gram.chunks_exact(m).zip(&k).map(|(r, v)| v * r.iter().zip(&k).map(|(g, k)| g * k).sum::<f64>()).sum();
                (s.yy - 2.0 * s.rhs.iter().zip(&k).map(|(r, k)| r * k).sum::<f64>() + quad) / s.n
            })
            .collect();
        let mut sorted = chi.clone();
        sorted.sort_unstable_by(f64::total_cmp);
        let median = sorted[sorted.len() / 2];
        let mut dev: Vec<f64> = chi.iter().map(|c| (c - median).abs()).collect();
        dev.sort_unstable_by(f64::total_cmp);
        let limit = median + 5.0 * (1.4826 * dev[dev.len() / 2]).max(0.1 * median);
        if chi.iter().all(|&c| c <= limit) || stamps.len() < offered / 2 {
            return Some(Solution { opt, nx, ny, coef: b, stamps: (stamps.len(), offered), chi2: median });
        }
        let mut it = chi.iter();
        stamps.retain(|_| *it.next().unwrap() <= limit);
    }
}

fn combine(coef: &[f64], f: &[f64], m: usize) -> Vec<f64> {
    let mut k = vec![0.0; m];
    for (c, f) in coef.chunks_exact(m).zip(f) {
        k.iter_mut().zip(c).for_each(|(k, c)| *k += f * c);
    }
    k
}

fn stamp(image: &Image, sigma: &[f32], reference: &Image, x: usize, y: usize, opt: Options) -> Option<Stamp> {
    let (nx, ny, h, r) = (image.nx, image.ny, opt.half, opt.stamp);
    let reach = h + r;
    if x < reach || y < reach || x + reach >= nx || y + reach >= ny {
        return None;
    }
    let side = 2 * h + 1;
    let m = side * side + 1;
    let n = (2 * r + 1) * (2 * r + 1);
    // Design matrix by unknown, so the products run along contiguous rows. The kernel value at (u, v) multiplies
    // the reference at (x - u, y - v).
    let mut d = vec![0f32; m * n];
    let mut b = Vec::with_capacity(n);
    let mut w = Vec::with_capacity(n);
    for j in y - r..=y + r {
        for i in x - r..=x + r {
            let (v, s) = (image.data[j * nx + i], sigma[j * nx + i]);
            if !(v.is_finite() && s > 0.0) {
                return None;
            }
            w.push(1.0 / s);
            b.push(v / s);
        }
    }
    for k in 0..m - 1 {
        let (u, v) = (k % side, k / side);
        let row = &mut d[k * n..][..n];
        for (o, j) in row.chunks_exact_mut(2 * r + 1).zip(y - r..) {
            o.copy_from_slice(&reference.data[(j + h - v) * nx + x - r + h - u..][..2 * r + 1]);
        }
        if row.iter().any(|v| !v.is_finite()) {
            return None;
        }
        row.iter_mut().zip(&w).for_each(|(v, w)| *v *= w);
    }
    d[(m - 1) * n..].copy_from_slice(&w);
    let (mut gram, mut rhs) = (vec![0.0; m * m], vec![0.0; m]);
    products(&d, &b, n, &mut gram, &mut rhs);
    for i in 0..m {
        for j in 0..i {
            gram[j * m + i] = gram[i * m + j];
        }
    }
    let yy = b.iter().map(|&v| (v as f64).powi(2)).sum();
    Some(Stamp { x, y, gram, rhs, yy, n: n as f64 })
}

dispatch! {
    /// Lower triangle of D Dᵀ, and D b.
    fn products(d: &[f32], b: &[f32], n: usize, gram: &mut [f64], rhs: &mut [f64]) => products_body
}

#[inline(always)]
fn products_body<const FMA: bool>(d: &[f32], b: &[f32], n: usize, gram: &mut [f64], rhs: &mut [f64]) {
    let m = rhs.len();
    for i in 0..m {
        let r = &d[i * n..][..n];
        rhs[i] = dots::<FMA, 1>(r, [b])[0];
        // Four products at a time share the loads of one row.
        let mut j = 0;
        while j + 4 <= i + 1 {
            let q = dots::<FMA, 4>(r, std::array::from_fn(|k| &d[(j + k) * n..][..n]));
            gram[i * m + j..][..4].copy_from_slice(&q);
            j += 4;
        }
        while j <= i {
            gram[i * m + j] = dots::<FMA, 1>(r, [&d[j * n..][..n]])[0];
            j += 1;
        }
    }
}

/// Products of one row with several, summed in double precision over short single-precision runs.
#[inline(always)]
fn dots<const FMA: bool, const K: usize>(a: &[f32], b: [&[f32]; K]) -> [f64; K] {
    const LANES: usize = 16;
    const RUN: usize = 128;
    let n = a.len();
    let mut out = [0f64; K];
    let mut at = 0;
    while at < n {
        let len = RUN.min(n - at);
        let mut s = [[0f32; LANES]; K];
        let whole = len / LANES * LANES;
        let mut i = 0;
        while i < whole {
            let x: &[f32; LANES] = a[at + i..][..LANES].try_into().unwrap();
            for k in 0..K {
                let y: &[f32; LANES] = b[k][at + i..][..LANES].try_into().unwrap();
                for l in 0..LANES {
                    s[k][l] = if FMA { x[l].mul_add(y[l], s[k][l]) } else { x[l] * y[l] + s[k][l] };
                }
            }
            i += LANES;
        }
        for k in 0..K {
            for &v in &s[k] {
                out[k] += v as f64;
            }
            for i in at + whole..at + len {
                out[k] += a[i] as f64 * b[k][i] as f64;
            }
        }
        at += len;
    }
    out
}

/// Pixels that share one kernel when it is applied.
const CELL: usize = 32;

impl Solution {
    /// The kernel at a position, row-major, and the background there.
    pub fn kernel(&self, x: f64, y: f64) -> (Vec<f64>, f64) {
        let m = (2 * self.opt.half + 1).pow(2) + 1;
        let mut k = combine(&self.coef, &field(x, y, self.nx, self.ny, self.opt.degree), m);
        let b = k.pop().unwrap();
        (k, b)
    }

    /// Photometric scale of the image relative to the reference at a position.
    pub fn scale(&self, x: f64, y: f64) -> f64 {
        self.kernel(x, y).0.iter().sum()
    }

    /// The image minus the matched reference, in the reference's flux units, and the image's error on that scale.
    pub fn subtract(&self, image: &Image, sigma: &[f32], reference: &Image) -> (Image, Vec<f32>) {
        self.subtract_inner(image, sigma, reference, None)
    }

    /// Like [`Solution::subtract`], additionally propagating reference pixel noise as `sum(k^2) * ref_sigma^2`.
    pub fn subtract_with_ref_sigma(&self, image: &Image, sigma: &[f32], reference: &Image, ref_sigma: &[f32]) -> (Image, Vec<f32>) {
        assert_eq!(ref_sigma.len(), self.nx * self.ny);
        self.subtract_inner(image, sigma, reference, Some(ref_sigma))
    }

    fn subtract_inner(&self, image: &Image, sigma: &[f32], reference: &Image, ref_sigma: Option<&[f32]>) -> (Image, Vec<f32>) {
        let (nx, h) = (self.nx, self.opt.half);
        let mut out = Image::new(nx, self.ny, f32::NAN);
        let mut err = vec![f32::NAN; nx * self.ny];
        out.data.par_chunks_mut(nx * CELL).zip(err.par_chunks_mut(nx * CELL)).enumerate().for_each(|(row, (out, err))| {
            let y0 = row * CELL;
            let rows = out.len() / nx;
            for x0 in (0..nx).step_by(CELL) {
                let cols = CELL.min(nx - x0);
                let (k, b) = self.kernel(x0 as f64 + cols as f64 / 2.0, y0 as f64 + rows as f64 / 2.0);
                let scale = k.iter().sum::<f64>();
                if !(scale > 0.0 && scale.is_finite()) {
                    continue;
                }
                let k2_sum = k.iter().map(|v| v * v).sum::<f64>();
                let k: Vec<f32> = k.iter().rev().map(|&v| v as f32).collect();
                for j in 0..rows {
                    let y = y0 + j;
                    let mut model = [b as f32; CELL];
                    if y < h || y + h >= self.ny {
                        continue;
                    }
                    let (a, z) = (x0.max(h), (x0 + cols).min(nx - h));
                    if a >= z {
                        continue;
                    }
                    let m = &mut model[a - x0..z - x0];
                    convolve_row(&reference.data, nx, a, y, h, &k, m);
                    for (x, m) in (a..z).zip(m.iter()) {
                        let idx = y * nx + x;
                        out[j * nx + x] = (image.data[idx] - m) / scale as f32;
                        let s = sigma[idx] as f64;
                        err[j * nx + x] = match ref_sigma {
                            Some(rs) => {
                                let r = rs[idx] as f64;
                                let ref_var = if r.is_finite() && r > 0.0 { k2_sum * r * r } else { 0.0 };
                                ((s * s + ref_var).sqrt() / scale) as f32
                            }
                            None => sigma[idx] / scale as f32,
                        };
                    }
                }
            }
        });
        (out, err)
    }
}

dispatch! {
    /// Add the correlation of `data` with the (2h + 1)² kernel `k` to `out`, for the pixels from `(x, y)` on.
    fn convolve_row(data: &[f32], nx: usize, x: usize, y: usize, h: usize, k: &[f32], out: &mut [f32]) => convolve_body
}

#[inline(always)]
fn convolve_body<const FMA: bool>(data: &[f32], nx: usize, x: usize, y: usize, h: usize, k: &[f32], out: &mut [f32]) {
    let side = 2 * h + 1;
    let n = out.len();
    for (j, k) in k.chunks_exact(side).enumerate() {
        let row = &data[(y + j - h) * nx + x - h..][..n + 2 * h];
        for (i, &k) in k.iter().enumerate() {
            let r = &row[i..][..n];
            for (o, r) in out.iter_mut().zip(r) {
                *o = if FMA { k.mul_add(*r, *o) } else { *o + k * r };
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recovers_a_known_kernel() {
        let (nx, ny) = (300, 300);
        let mut r = Image::new(nx, ny, 10.0);
        let mut at = Vec::new();
        let mut seed = 1u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as f64 / (1u64 << 31) as f64
        };
        for i in 0..64 {
            let (x, y) = (30.0 + (i % 8) as f64 * 33.0 + rnd(), 30.0 + (i / 8) as f64 * 33.0 + rnd());
            at.push((x as usize, y as usize));
            for (j, px) in r.data.iter_mut().enumerate() {
                let d = ((j % nx) as f64 - x).powi(2) + ((j / nx) as f64 - y).powi(2);
                if d < 200.0 {
                    *px += (1000.0 * (-d / 2.0).exp()) as f32;
                }
            }
        }
        for v in &mut r.data {
            *v += rnd() as f32;
        }
        // Image = 1.5 x half the reference here and half one pixel to the right, plus 3.
        let mut im = Image::new(nx, ny, f32::NAN);
        for y in 0..ny {
            for x in 1..nx {
                im.data[y * nx + x] = 0.75 * (r.data[y * nx + x] + r.data[y * nx + x - 1]) + 3.0;
            }
        }
        let sigma = vec![1.0; nx * ny];
        let s = fit(&im, &sigma, &r, &at, Options { half: 2, stamp: 8, degree: 1 }).unwrap();
        let (k, _) = s.kernel(150.0, 150.0);
        assert!((k[12] - 0.75).abs() < 1e-3 && (k[13] - 0.75).abs() < 1e-3, "{k:?}");
        let (d, e0) = s.subtract(&im, &sigma, &r);
        let worst = d.data.iter().filter(|v| v.is_finite()).fold(0f32, |a, v| a.max(v.abs()));
        assert!(worst < 0.02, "{worst}");

        let ref_sigma = vec![2.0f32; nx * ny];
        let (_, e1) = s.subtract_with_ref_sigma(&im, &sigma, &r, &ref_sigma);
        let idx = 150 * nx + 150;
        let (kc, _) = s.kernel(144.0, 144.0);
        let expected = ((1.0f64 + kc.iter().map(|v| v * v).sum::<f64>() * 4.0).sqrt() / kc.iter().sum::<f64>()) as f32;
        assert!((e1[idx] - expected).abs() < 0.02, "got {} expected {expected} (no_ref={})", e1[idx], e0[idx]);
        assert!(e1[idx] > e0[idx]);
    }

    #[test]
    fn non_positive_scale_leaves_nan() {
        let opt = Options { half: 0, stamp: 1, degree: 0 };
        let sol = Solution { opt, nx: 16, ny: 16, coef: vec![0.0, 0.0], stamps: (1, 1), chi2: 1.0 };
        let img = Image::new(16, 16, 5.0);
        let sigma = vec![1.0; 256];
        let (d, e) = sol.subtract(&img, &sigma, &img);
        assert!(d.data.iter().all(|v| v.is_nan()));
        assert!(e.iter().all(|v| v.is_nan()));
    }
}
