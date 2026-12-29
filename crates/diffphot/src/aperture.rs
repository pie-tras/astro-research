//! Circular aperture photometry with exact pixel overlap and a sigma-clipped median annulus.

use crate::clip;

pub const MASKED: i32 = 1;
pub const FEW_ANNULUS: i32 = 2;
pub const OFF_IMAGE: i32 = 4;
pub const REJECTED: i32 = 8;

#[derive(Debug, Clone, Copy)]
pub struct Radii {
    pub ap: f64,
    pub inner: f64,
    pub outer: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct Phot {
    pub flux: f64,
    pub err: f64,
    /// Annulus median per pixel.
    pub background: f64,
    pub flag: i32,
}

#[derive(Default)]
pub struct Scratch {
    weights: Vec<f64>,
    hx: Vec<(f64, f64)>,
    corner: Vec<f64>,
    ring: Vec<i32>,
    sort: Vec<f32>,
}

/// Pixel box around a circle: first pixel and count on one axis.
fn span(c: f64, r: f64) -> (i64, usize) {
    let lo = (c - r + 0.5).floor() as i64;
    let hi = (c + r + 0.5).ceil() as i64;
    (lo, (hi - lo).max(1) as usize)
}

/// Overlap area of each pixel with a circle centred at `(cx, cy)`, for the box from [`span`].
///
/// The area of a circle to the lower left of a point has a closed form whose costly parts depend on
/// x or y alone, so one set of values per grid line serves all pixels.
fn weights(cx: f64, cy: f64, r: f64, s: &mut Scratch) -> (i64, i64, usize, usize) {
    let ((x0, w), (y0, h)) = (span(cx, r), span(cy, r));
    let half = |t: f64| {
        let t = t.clamp(-r, r);
        0.5 * (t * (r * r - t * t).max(0.0).sqrt() + r * r * (t / r).asin())
    };
    let quarter = std::f64::consts::FRAC_PI_4 * r * r;
    s.hx.clear();
    s.hx.extend((0..=w).map(|i| (x0 + i as i64) as f64 - 0.5 - cx).map(|x| (x, half(x))));
    s.corner.clear();
    s.weights.clear();
    for j in 0..=h {
        let y = (y0 + j as i64) as f64 - 0.5 - cy;
        let hy = half(y);
        for &(x, hx) in &s.hx {
            s.corner.push(if x * x + y * y < r * r {
                x * y + hx + hy + quarter
            } else {
                // The corner is outside, so the parts cut off by its two lines do not overlap.
                match (x >= 0.0, y >= 0.0) {
                    (true, true) => 2.0 * (hx + hy),
                    (true, false) => 2.0 * (hy + quarter),
                    (false, true) => 2.0 * (hx + quarter),
                    (false, false) => 0.0,
                }
            });
        }
    }
    for j in 0..h {
        let (a, b) = (&s.corner[j * (w + 1)..][..w + 1], &s.corner[(j + 1) * (w + 1)..][..w + 1]);
        for i in 0..w {
            s.weights.push((b[i + 1] - b[i] - a[i + 1] + a[i]).clamp(0.0, 1.0));
        }
    }
    (x0, y0, w, h)
}

/// Exact overlap weights and the box they cover, for checking against photutils.
pub fn overlap(cx: f64, cy: f64, r: f64) -> (Vec<f64>, i64, i64, usize, usize) {
    let mut s = Scratch::default();
    let (x, y, w, h) = weights(cx, cy, r, &mut s);
    (s.weights, x, y, w, h)
}

/// Measure one position. `value` and `sigma` give a pixel's value and error; NaN values are masked.
#[allow(clippy::too_many_arguments)]
pub fn measure(
    nx: usize, ny: usize, value: impl Fn(usize) -> f32, sigma: impl Fn(usize) -> f32, x: f64, y: f64, r: Radii, s: &mut Scratch,
) -> Phot {
    let nan = Phot { flux: f64::NAN, err: f64::NAN, background: f64::NAN, flag: OFF_IMAGE };
    if !(x.is_finite() && y.is_finite()) || x < -0.5 || y < -0.5 || x > nx as f64 - 0.5 || y > ny as f64 - 0.5 {
        return nan;
    }
    let (x0, y0, w, h) = weights(x, y, r.ap, s);
    let (mut sum, mut var, mut area, mut flag) = (0.0, 0.0, 0.0, 0);
    for j in 0..h {
        for i in 0..w {
            let a = s.weights[j * w + i];
            // Pixels the circle only touches come out at the size of a rounding error.
            if a < 1e-9 {
                continue;
            }
            let (px, py) = (x0 + i as i64, y0 + j as i64);
            if px < 0 || py < 0 || px >= nx as i64 || py >= ny as i64 {
                flag |= OFF_IMAGE;
                continue;
            }
            let p = py as usize * nx + px as usize;
            let (v, e) = (value(p) as f64, sigma(p) as f64);
            if v.is_finite() && e.is_finite() {
                sum += a * v;
                var += a * a * e * e;
                area += a;
            } else {
                flag |= MASKED;
            }
        }
    }
    if area == 0.0 {
        return Phot { flag: flag | MASKED, ..nan };
    }
    s.ring.clear();
    let (ri, ro) = (r.inner * r.inner, r.outer * r.outer);
    let range = |c: f64, n: usize| (((c - r.outer).ceil().max(0.0)) as usize, ((c + r.outer).floor() as usize).min(n - 1));
    let ((ax, bx), (ay, by)) = (range(x, nx), range(y, ny));
    for py in ay..=by {
        let dy = py as f64 - y;
        for px in ax..=bx {
            let d = (px as f64 - x).powi(2) + dy * dy;
            if d >= ri && d < ro {
                clip::push(&mut s.ring, value(py * nx + px));
            }
        }
    }
    let c = clip::stats(&mut s.ring, &mut s.sort, 3.0, 5);
    let mut bg = c.median;
    if c.n < 10 {
        flag |= FEW_ANNULUS;
        bg = if c.n == 0 { 0.0 } else { bg };
    } else {
        // Error of a median of normal noise.
        var += area * area * c.std * c.std / c.n as f64 * std::f64::consts::FRAC_PI_2;
    }
    Phot { flux: sum - area * bg, err: var.sqrt(), background: bg, flag }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weights_sum_to_the_circle() {
        for (x, y, r) in [(5.0, 5.0, 2.5), (5.3, 4.9, 0.3), (5.5, 5.5, 3.0), (7.123, 9.876, 4.4)] {
            let (w, ..) = overlap(x, y, r);
            let sum: f64 = w.iter().sum();
            assert!((sum - std::f64::consts::PI * r * r).abs() < 1e-12, "{sum}");
        }
    }

    #[test]
    fn flat_image_has_no_flux() {
        let r = Radii { ap: 2.5, inner: 4.0, outer: 7.0 };
        let p = measure(30, 30, |_| 7.0, |_| 1.0, 14.2, 15.7, r, &mut Scratch::default());
        assert!(p.flux.abs() < 1e-10 && p.flag == 0);
        assert_eq!(measure(30, 30, |_| 7.0, |_| 1.0, 0.0, 15.0, r, &mut Scratch::default()).flag & OFF_IMAGE, OFF_IMAGE);
    }
}
