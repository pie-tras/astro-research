//! Reference for undersampled, dithered images, without resampling any of them.
//!
//! Each image is shifted by whole pixels only, which leaves a sub-pixel offset (fx, fy) that is common to the frame.
//! Over many dithered frames, each pixel's value is a smooth function of that offset, which a polynomial in (fx, fy)
//! fitted to the pixel's own history describes. The reference for a frame is the polynomial at the frame's offset.

use crate::linalg::{cholesky, solve_factored};
use gaiaphot::dispatch;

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

/// Degree the frames can support: at least 8 frames per term, and offsets that vary.
pub fn auto_degree(offsets: &[(f64, f64)]) -> usize {
    let n = offsets.len() as f64;
    let (mx, my) = (offsets.iter().map(|o| o.0).sum::<f64>() / n, offsets.iter().map(|o| o.1).sum::<f64>() / n);
    let var = |f: &dyn Fn(f64, f64) -> f64| offsets.iter().map(|o| f(o.0 - mx, o.1 - my)).sum::<f64>() / n;
    let (xx, yy, xy) = (var(&|x, _| x * x), var(&|_, y| y * y), var(&|x, y| x * y));
    // Spread along the direction that varies least, which need not be an axis: dithers along a diagonal are a line too.
    let spread = (0.5 * (xx + yy) - (0.5 * (xx - yy)).hypot(xy)).max(0.0).sqrt();
    let limit = if spread < 0.005 { 0 } else if spread < 0.15 { 1 } else { 4 };
    (0..=limit).rev().find(|&d| offsets.len() >= 8 * terms(d)).unwrap_or(0)
}

pub struct Fit {
    n: usize,
    k: usize,
    /// Basis values, frame by term.
    b: Vec<f64>,
    /// Term by frame, single precision.
    bt: Vec<f32>,
    /// Normal matrix of all frames, and its factor.
    gram: Vec<f64>,
    factor: Option<Vec<f64>>,
    pub clip: f32,
}

#[derive(Default)]
pub struct Work {
    model: Vec<f32>,
    dev: Vec<f32>,
    good: Vec<bool>,
}

impl Fit {
    pub fn new(offsets: &[(f64, f64)], degree: usize) -> Fit {
        let (n, k) = (offsets.len(), terms(degree));
        let b: Vec<f64> = offsets.iter().flat_map(|&(x, y)| basis(x, y, degree)).collect();
        let bt = (0..k).flat_map(|t| b.iter().skip(t).step_by(k).map(|&v| v as f32)).collect();
        let mut gram = vec![0.0; k * k];
        b.chunks(k).for_each(|r| add_outer(&mut gram, r, 1.0));
        let mut f = gram.clone();
        let factor = cholesky(&mut f, k).then_some(f);
        Fit { n, k, b, bt, gram, factor, clip: 4.5 }
    }

    /// Fit one pixel's values over the frames, ignoring NaN and clipping outliers beyond `clip` times the larger of
    /// the scatter and `floor`. Leaves the residuals in `out` and returns the reference value at zero offset.
    pub fn pixel(&self, y: &[f32], floor: f32, w: &mut Work, out: &mut [f32]) -> f32 {
        let (n, k) = (self.n, self.k);
        w.good.clear();
        w.good.extend(y.iter().map(|v| v.is_finite()));
        w.model.resize(n, 0.0);
        let mut coef = [0f64; MAX_TERMS];
        for round in 0..4 {
            let kept = w.good.iter().filter(|&&g| g).count();
            if kept < k + 3 {
                out.fill(f32::NAN);
                return f32::NAN;
            }
            coef = [0.0; MAX_TERMS];
            for (i, r) in self.b.chunks_exact(k).enumerate() {
                if w.good[i] {
                    let v = y[i] as f64;
                    r.iter().zip(&mut coef).for_each(|(b, c)| *c += b * v);
                }
            }
            let ok = if let (true, Some(f)) = (kept == n, &self.factor) {
                solve_factored(f, k, &mut coef[..k]);
                true
            } else {
                let mut g = [0f64; MAX_TERMS * MAX_TERMS];
                let g = &mut g[..k * k];
                g.copy_from_slice(&self.gram);
                for (i, r) in self.b.chunks_exact(k).enumerate() {
                    if !w.good[i] {
                        add_outer(g, r, -1.0);
                    }
                }
                let ok = cholesky(g, k);
                if ok {
                    solve_factored(g, k, &mut coef[..k]);
                }
                ok
            };
            if !ok {
                out.fill(f32::NAN);
                return f32::NAN;
            }
            predict(&self.bt, &coef[..k], &mut w.model, y, out);
            if round == 3 {
                break;
            }
            w.dev.clear();
            w.dev.extend(out.iter().zip(&w.good).filter(|(_, g)| **g).map(|(r, _)| r.abs()));
            let m = w.dev.len() / 2;
            let mad = *w.dev.select_nth_unstable_by(m, f32::total_cmp).1;
            let limit = self.clip * (1.4826 * mad).max(floor);
            let mut changed = false;
            for (g, (r, y)) in w.good.iter_mut().zip(out.iter().zip(y)) {
                let keep = y.is_finite() && r.abs() <= limit;
                changed |= keep != *g;
                *g = keep;
            }
            if !changed {
                break;
            }
        }
        coef[0] as f32
    }
}

impl Fit {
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

fn add_outer(g: &mut [f64], r: &[f64], w: f64) {
    let k = r.len();
    for i in 0..k {
        for j in 0..=i {
            g[i * k + j] += w * r[i] * r[j];
        }
    }
}

dispatch! {
    /// `out = y - B c`.
    fn predict(bt: &[f32], c: &[f64], model: &mut [f32], y: &[f32], out: &mut [f32]) => predict_body
}

#[inline(always)]
fn predict_body<const FMA: bool>(bt: &[f32], c: &[f64], model: &mut [f32], y: &[f32], out: &mut [f32]) {
    model.fill(0.0);
    for (row, &c) in bt.chunks_exact(model.len()).zip(c) {
        let c = c as f32;
        model.iter_mut().zip(row).for_each(|(m, b)| *m += b * c);
    }
    out.iter_mut().zip(y.iter().zip(&*model)).for_each(|(o, (y, m))| *o = y - m);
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
}
