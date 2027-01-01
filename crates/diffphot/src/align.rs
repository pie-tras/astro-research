//! Where each Roman image really points, measured on its own stars.
//!
//! The positions in the image headers are off by up to about 0.1 pixel, a little differently in each corner. That is
//! enough to leave 1% of a bright star in the difference image. The phase model knows how every pixel changes when the
//! image moves, so what the images still differ by gives the error of each position: a shift and its slope over the field.

use crate::linalg::solve_spd;
use crate::phase::{self, MAX_TERMS};
use half::f16;
use half::slice::HalfFloatSliceExt;
use rayon::prelude::*;

/// Sub-pixel offset of an image from the reference grid, which may change linearly over the field.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct Offset {
    /// Offset in the middle of the field.
    pub mid: (f64, f64),
    /// Change of the x and then the y offset over half the field, along x and along y.
    pub slope: [f64; 4],
    /// Middle of the field and half its size, pixels.
    half: (f64, f64),
}

impl Offset {
    pub fn new(mid: (f64, f64), nx: usize, ny: usize) -> Offset {
        Offset { mid, slope: [0.0; 4], half: (nx as f64 / 2.0, ny as f64 / 2.0) }
    }

    fn uv(&self, x: f64, y: f64) -> (f64, f64) {
        if self.half.0 > 0.0 && self.half.1 > 0.0 { (x / self.half.0 - 1.0, y / self.half.1 - 1.0) } else { (0.0, 0.0) }
    }

    pub fn at(&self, x: f64, y: f64) -> (f64, f64) {
        let ((u, v), s) = (self.uv(x, y), &self.slope);
        (self.mid.0 + s[0] * u + s[1] * v, self.mid.1 + s[2] * u + s[3] * v)
    }

    /// Reference position to the image's position, both on the reference grid.
    pub fn place(&self, x: f64, y: f64) -> (f64, f64) {
        let o = self.at(x, y);
        (x + o.0, y + o.1)
    }

    /// Basis of the phase model at a place, in single precision.
    pub fn basis(&self, x: f64, y: f64, degree: usize) -> Vec<f32> {
        let o = self.at(x, y);
        phase::basis(o.0, o.1, degree).into_iter().map(|v| v as f32).collect()
    }

    /// Shift and slope for x, then for y, in the order of [`Normal`].
    fn terms(&self) -> [f64; 6] {
        [self.mid.0, self.slope[0], self.slope[1], self.mid.1, self.slope[2], self.slope[3]]
    }

    /// What was added to `start` to get here.
    fn since(&self, start: &Offset) -> [f64; 6] {
        let (a, b) = (self.terms(), start.terms());
        std::array::from_fn(|i| a[i] - b[i])
    }

    /// The offset after one more step, or `start` again if that leads further away than header positions are ever wrong.
    fn step(&self, d: &[f64; 6], start: &Offset) -> Offset {
        let mut next = *self;
        next.add(d);
        let far = next.since(start).iter().enumerate().any(|(i, d)| d.abs() > if i % 3 == 0 { LIMIT.0 } else { LIMIT.1 });
        if far { *start } else { next }
    }

    fn add(&mut self, d: &[f64; 6]) {
        self.mid.0 += d[0];
        self.mid.1 += d[3];
        for (s, d) in self.slope.iter_mut().zip([d[1], d[2], d[4], d[5]]) {
            *s += d;
        }
    }
}

/// Pixels used: every `ROWS`-th row, in pieces of `PIECE` pixels that share one offset.
const ROWS: usize = 24;
const PIECE: usize = 256;
/// Errors of the header positions to expect, pixels: for the shift and for its slope.
const PRIOR: (f64, f64) = (0.1, 0.05);
/// Largest corrections to believe, pixels: of the shift and of its slope.
const LIMIT: (f64, f64) = (0.5, 0.25);
/// Stop when no image moves by more than this, pixels.
const DONE: f64 = 0.002;
/// Residuals beyond this many errors are something else, such as a cosmic ray or a variable star.
const CLIP: f32 = 5.0;
/// Share of a pixel's light that the model may get wrong for reasons other than the position.
const MODEL: f32 = 0.01;

/// Sums for the least-squares step of one image: 6 x 6 matrix and right side.
#[derive(Clone)]
struct Normal([f64; 36], [f64; 6]);

impl Normal {
    fn new() -> Normal {
        Normal([0.0; 36], [0.0; 6])
    }

    fn push(&mut self, slope: (f64, f64), uv: (f64, f64), r: f64, w: f64) {
        let t = [slope.0, slope.0 * uv.0, slope.0 * uv.1, slope.1, slope.1 * uv.0, slope.1 * uv.1];
        for i in 0..6 {
            self.1[i] += w * t[i] * r;
            for j in 0..6 {
                self.0[i * 6 + j] += w * t[i] * t[j];
            }
        }
    }

    fn merge(mut self, o: &Normal) -> Normal {
        self.0.iter_mut().zip(&o.0).for_each(|(a, b)| *a += b);
        self.1.iter_mut().zip(&o.1).for_each(|(a, b)| *a += b);
        self
    }

    /// The next step of an image that has moved by `gone` already. All steps together are held back to the sizes
    /// expected, which matters where the image has too few stars to tell.
    fn solve(mut self, gone: [f64; 6]) -> [f64; 6] {
        for (i, gone) in gone.iter().enumerate() {
            let w = if i % 3 == 0 { PRIOR.0 } else { PRIOR.1 }.powi(-2);
            self.0[i * 7] += w;
            self.1[i] -= w * gone;
        }
        if solve_spd(&mut self.0, 6, &mut self.1) && self.1.iter().all(|v| v.is_finite()) { self.1 } else { [0.0; 6] }
    }
}

/// Slopes of each basis function along x and along y.
fn slopes(o: (f64, f64), degree: usize) -> ([f32; MAX_TERMS], [f32; MAX_TERMS]) {
    let (mut gx, mut gy) = ([0f32; MAX_TERMS], [0f32; MAX_TERMS]);
    let mut t = 0;
    for d in 0..=degree {
        for j in 0..=d {
            let i = d - j;
            if i > 0 {
                gx[t] = (i as f64 * o.0.powi(i as i32 - 1) * o.1.powi(j as i32)) as f32;
            }
            if j > 0 {
                gy[t] = (j as f64 * o.0.powi(i as i32) * o.1.powi(j as i32 - 1)) as f32;
            }
            t += 1;
        }
    }
    (gx, gy)
}

fn dot(a: &[f32], b: &[f32]) -> f32 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Take out of the corrections what the images can't tell: a shift that all share, and one that is proportional to the
/// offset itself. Both only give the same phase model other coefficients, and the header is the better guide to them.
fn keep_scale(offsets: &mut [Offset], start: &[Offset]) {
    let n = offsets.len() as f64;
    let mean = |v: &dyn Fn(usize) -> [f64; 6]| (0..offsets.len()).map(v).fold([0.0; 6], |a, b| std::array::from_fn(|i| a[i] + b[i] / n));
    let (o, moved) = (mean(&|e| offsets[e].terms()), mean(&|e| offsets[e].since(&start[e])));
    // Least squares of the corrections in the middle of the field on the offsets there.
    let (mut xx, mut xy, mut yy, mut r) = (0.0, 0.0, 0.0, [0.0; 4]);
    for (a, b) in offsets.iter().zip(start) {
        let (x, y, d) = (a.mid.0 - o[0], a.mid.1 - o[3], a.since(b));
        (xx, xy, yy) = (xx + x * x, xy + x * y, yy + y * y);
        r.iter_mut().zip([x * (d[0] - moved[0]), y * (d[0] - moved[0]), x * (d[3] - moved[3]), y * (d[3] - moved[3])]).for_each(|(r, v)| *r += v);
    }
    let det = xx * yy - xy * xy;
    let b = if det > 1e-9 * xx * yy { [(r[0] * yy - r[1] * xy) / det, (r[1] * xx - r[0] * xy) / det, (r[2] * yy - r[3] * xy) / det, (r[3] * xx - r[2] * xy) / det] } else { [0.0; 4] };
    for v in offsets {
        let t = v.terms();
        let d: [f64; 6] = std::array::from_fn(|i| {
            let (x, y) = (t[i % 3] - o[i % 3], t[3 + i % 3] - o[3 + i % 3]);
            let row = if i < 3 { [b[0], b[1]] } else { [b[2], b[3]] };
            -(moved[i] + row[0] * x + row[1] * y)
        });
        v.add(&d);
    }
}

fn pieces(nx: usize, ny: usize) -> Vec<(usize, usize, usize)> {
    (ROWS / 2..ny).step_by(ROWS).flat_map(|y| (0..nx).step_by(PIECE).map(move |x| (x, y, PIECE.min(nx - x)))).collect()
}

/// Improve the offsets of a set of images that share one phase model, which is fitted again after each step.
/// `sci` and `sig` are on the reference grid. Returns the largest correction made in
/// any corner of an image, in pixels.
pub fn refine(sci: &[&[f16]], sig: &[&[f16]], nx: usize, ny: usize, offsets: &mut [Offset], degree: usize) -> f64 {
    let n = offsets.len();
    if degree == 0 || n < phase::terms(degree) + 3 {
        return 0.0;
    }
    let k = phase::terms(degree);
    let before = offsets.to_vec();
    for _ in 0..8 {
        let now = &*offsets;
        let sums = pieces(nx, ny)
            .into_par_iter()
            .fold(
                || (vec![Normal::new(); n], phase::Work::default(), vec![0f32; PIECE * n], vec![0f32; PIECE * n], vec![0f32; n], vec![0f32; PIECE]),
                |(mut sums, mut w, mut val, mut err, mut res, mut line), (x0, y, len)| {
                    let (xm, ym) = (x0 as f64 + len as f64 / 2.0, y as f64);
                    let at: Vec<(f64, f64)> = now.iter().map(|o| o.at(xm, ym)).collect();
                    let g: Vec<_> = at.iter().map(|&o| slopes(o, degree)).collect();
                    let fit = phase::Fit::new(&at, degree);
                    for e in 0..n {
                        for (plane, table) in [(sci[e], &mut val), (sig[e], &mut err)] {
                            plane[y * nx + x0..][..len].convert_to_f32_slice(&mut line[..len]);
                            line[..len].iter().enumerate().for_each(|(p, v)| table[p * n + e] = *v);
                        }
                    }
                    for p in 0..len {
                        let (y, s) = (&val[p * n..(p + 1) * n], &err[p * n..(p + 1) * n]);
                        let (sum, good) = s.iter().filter(|s| **s > 0.0 && s.is_finite()).fold((0.0, 0), |a, s| (a.0 + s, a.1 + 1));
                        let mut c = [0f32; MAX_TERMS];
                        let top = fit.pixel_coefs(y, sum / good.max(1) as f32, &mut w, &mut res, &mut c[..k]);
                        if !top.is_finite() {
                            continue;
                        }
                        let floor = MODEL * top.abs();
                        for e in 0..n {
                            // A pixel without an error is masked, which the floor would hide.
                            let known = s[e] > 0.0 && s[e].is_finite();
                            let s = s[e].hypot(floor);
                            if known && res[e].is_finite() && res[e].abs() < CLIP * s {
                                let m = (dot(&g[e].0[..k], &c[..k]) as f64, dot(&g[e].1[..k], &c[..k]) as f64);
                                sums[e].push(m, now[e].uv((x0 + p) as f64, ym), res[e] as f64, (s as f64).powi(-2));
                            }
                        }
                    }
                    (sums, w, val, err, res, line)
                },
            )
            .map(|s| s.0)
            .reduce(|| vec![Normal::new(); n], |a, b| a.into_iter().zip(&b).map(|(a, b)| a.merge(b)).collect());
        let steps: Vec<[f64; 6]> = sums.into_iter().enumerate().map(|(e, s)| s.solve(offsets[e].since(&before[e]))).collect();
        offsets.iter_mut().enumerate().for_each(|(e, o)| *o = o.step(&steps[e], &before[e]));
        if steps.iter().flatten().all(|d| d.abs() < DONE) {
            break;
        }
    }
    keep_scale(offsets, &before);
    let corners = [(0.0, 0.0), (nx as f64, 0.0), (0.0, ny as f64), (nx as f64, ny as f64)];
    let moved = |a: &Offset, b: &Offset| corners.iter().map(|&(x, y)| (a.at(x, y), b.at(x, y))).map(|(a, b)| (a.0 - b.0).hypot(a.1 - b.1)).fold(0.0, f64::max);
    before.iter().zip(offsets.iter()).map(|(a, b)| moved(a, b)).fold(0.0, f64::max)
}

/// The offset of one image against a saved phase model (`coefs`, term by pixel). `sci` and `sigma` are as read, not yet
/// shifted.
#[allow(clippy::too_many_arguments)]
pub fn locate(coefs: &[f32], nx: usize, ny: usize, degree: usize, sci: &[f32], sigma: &[f32], shift: (i32, i32), start: Offset) -> Offset {
    if degree == 0 {
        return start;
    }
    let (k, npix, mut offset) = (phase::terms(degree), nx * ny, start);
    for _ in 0..6 {
        let sum = pieces(nx, ny)
            .into_par_iter()
            .fold(Normal::new, |mut sum, (x0, y, len)| {
                let sy = y as i64 + shift.1 as i64;
                if sy < 0 || sy >= ny as i64 {
                    return sum;
                }
                let at = offset.at(x0 as f64 + len as f64 / 2.0, y as f64);
                let (b, g) = (phase::basis(at.0, at.1, degree), slopes(at, degree));
                let mut c = [0f32; MAX_TERMS];
                for x in x0..x0 + len {
                    let sx = x as i64 + shift.0 as i64;
                    if sx < 0 || sx >= nx as i64 {
                        continue;
                    }
                    let i = sy as usize * nx + sx as usize;
                    (0..k).for_each(|t| c[t] = coefs[t * npix + y * nx + x]);
                    let r = sci[i] - b.iter().zip(&c).map(|(b, c)| *b as f32 * c).sum::<f32>();
                    let known = sigma[i] > 0.0 && sigma[i].is_finite();
                    let s = sigma[i].hypot(MODEL * c[0].abs());
                    if known && r.is_finite() && r.abs() < CLIP * s {
                        let m = (dot(&g.0[..k], &c[..k]) as f64, dot(&g.1[..k], &c[..k]) as f64);
                        sum.push(m, offset.uv(x as f64, y as f64), r as f64, (s as f64).powi(-2));
                    }
                }
                sum
            })
            .reduce(Normal::new, |a, b| a.merge(&b));
        let d = sum.solve(offset.since(&start));
        offset = offset.step(&d, &start);
        if d.iter().all(|d| d.abs() < DONE) {
            break;
        }
    }
    offset
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A field of round stars as an image sees it whose pixels sit `o` away from the reference grid.
    fn field(nx: usize, ny: usize, o: &Offset) -> Vec<f32> {
        let mut out = vec![10f32; nx * ny];
        for i in 0..(nx * ny / 60) {
            let (x, y) = ((i as f64 * 0.754877).fract() * nx as f64, (i as f64 * 0.569840).fract() * ny as f64);
            let (a, b) = o.place(x, y);
            for j in (b as i64 - 5).max(0)..(b as i64 + 6).min(ny as i64) {
                for l in (a as i64 - 5).max(0)..(a as i64 + 6).min(nx as i64) {
                    let r2 = (l as f64 - a).powi(2) + (j as f64 - b).powi(2);
                    out[j as usize * nx + l as usize] += (200.0 * (-r2 / (2.0 * 0.8f64.powi(2))).exp()) as f32;
                }
            }
        }
        out
    }

    #[test]
    fn finds_wrong_positions() {
        let (nx, ny, n) = (512, 480, 60);
        let frac = |i: usize, a: f64| (i as f64 * a).fract() - 0.5;
        let header: Vec<Offset> = (0..n).map(|i| Offset::new((frac(i, 0.618), frac(i, 0.414)), nx, ny)).collect();
        let truth: Vec<Offset> = header
            .iter()
            .enumerate()
            .map(|(i, o)| {
                let mut t = *o;
                t.add(&[0.1 * frac(i, 0.317), 0.05 * frac(i, 0.77), 0.0, 0.1 * frac(i, 0.913), 0.0, 0.05 * frac(i, 0.23)]);
                t
            })
            .collect();
        let sci: Vec<Vec<f32>> = truth.iter().map(|t| field(nx, ny, t)).collect();
        let half = |v: &[f32]| v.iter().map(|v| f16::from_f32(*v)).collect::<Vec<_>>();
        let (sh, eh): (Vec<_>, Vec<_>) = sci.iter().map(|s| (half(s), half(&vec![1.0; nx * ny]))).unzip();
        let refs = |v: &[Vec<f16>]| v.iter().map(|v| unsafe { std::slice::from_raw_parts(v.as_ptr(), v.len()) }).collect::<Vec<&[f16]>>();
        let mut got = header.clone();
        // What all images share, and what is linear in the offset, only redefines the model. Take that out.
        let typical = |a: &[Offset]| {
            let sum: f32 = [(20.0, 20.0), (490.0, 30.0), (250.0, 240.0), (30.0, 460.0)]
                .iter()
                .flat_map(|&(x, y)| {
                    let t: Vec<(f64, f64)> = truth.iter().map(|t| t.at(x, y)).collect();
                    let fit = phase::Fit::new(&t, 1);
                    [0, 1].map(|axis| {
                        let d: Vec<f32> = a.iter().zip(&t).map(|(a, t)| [a.at(x, y).0 - t.0, a.at(x, y).1 - t.1][axis] as f32).collect();
                        let mut r = vec![0f32; n];
                        fit.pixel(&d, 1.0, &mut phase::Work::default(), &mut r);
                        r.iter().map(|v| v * v).sum::<f32>() / n as f32
                    })
                })
                .sum();
            (sum / 8.0).sqrt()
        };
        refine(&refs(&sh), &refs(&eh), nx, ny, &mut got, 3);
        let (before, after) = (typical(&header), typical(&got));
        assert!(before > 0.025 && after < 0.3 * before, "{before} {after}");
        // Nor may the images drift away together, or stretch the grid.
        let moved: Vec<[f64; 6]> = got.iter().zip(&header).map(|(a, b)| a.since(b)).collect();
        for axis in [0, 3] {
            let sum = |w: &dyn Fn(usize) -> f64| (0..n).map(|e| w(e) * moved[e][axis]).sum::<f64>() / n as f64;
            for v in [sum(&|_| 1.0), sum(&|e| got[e].mid.0), sum(&|e| got[e].mid.1)] {
                assert!(v.abs() < 1e-3, "{v}");
            }
        }
    }

    #[test]
    fn takes_out_a_common_shift_and_stretch() {
        let start: Vec<Offset> = (0..30).map(|i| Offset { slope: [0.01, 0.0, -0.02, 0.01], ..Offset::new(((i as f64 * 0.618).fract() - 0.5, (i as f64 * 0.414).fract() - 0.5), 100, 100) }).collect();
        let mut v = start.clone();
        for o in &mut v {
            let t = o.terms();
            o.add(&std::array::from_fn(|i| if i < 3 { 0.05 * t[i] + 0.02 * t[i + 3] + 0.03 } else { -0.04 * t[i] + 0.01 }));
        }
        keep_scale(&mut v, &start);
        assert!(v.iter().zip(&start).all(|(a, b)| a.since(b).iter().all(|d| d.abs() < 1e-9)));
    }

    #[test]
    fn a_step_too_far_goes_back() {
        let start = Offset::new((0.2, 0.1), 100, 100);
        let near = start.step(&[0.3, 0.0, 0.0, 0.0, 0.0, 0.0], &start);
        assert_eq!(near.mid, (0.5, 0.1));
        assert_eq!(near.step(&[0.3, 0.0, 0.0, 0.0, 0.0, 0.0], &start), start);
    }

    #[test]
    fn an_empty_field_keeps_the_header_position() {
        let (nx, ny) = (256, 240);
        let start = Offset::new((0.2, -0.3), nx, ny);
        let coefs = [vec![10f32; nx * ny], vec![0f32; 2 * nx * ny]].concat();
        assert_eq!(locate(&coefs, nx, ny, 1, &vec![10.0; nx * ny], &vec![1.0; nx * ny], (0, 0), start), start);
    }
}
