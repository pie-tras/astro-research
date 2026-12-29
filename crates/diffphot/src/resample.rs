//! Lanczos-3 resampling onto another image's pixels.

use crate::fits::Image;
use crate::wcs::Wcs;
use gaiaphot::dispatch;
use rayon::prelude::*;

const STEP: usize = 32;

/// `src` on the pixel grid of an `nx` x `ny` image with WCS `to`. The mapping is exact on a 32-pixel grid and
/// interpolated in between. Pixels within reach of a NaN or the edge become NaN. Surface brightness is kept.
pub fn to_grid(src: &Image, from: &Wcs, to: &Wcs, nx: usize, ny: usize) -> Image {
    let (gx, gy) = (nx.div_ceil(STEP) + 1, ny.div_ceil(STEP) + 1);
    let nodes: Vec<(f64, f64)> = (0..gx * gy)
        .into_par_iter()
        .map(|i| {
            let (ra, dec) = to.to_world(((i % gx) * STEP) as f64, ((i / gx) * STEP) as f64);
            from.to_pixel(ra, dec, (src.nx as f64 / 2.0, src.ny as f64 / 2.0)).unwrap_or((f64::NAN, f64::NAN))
        })
        .collect();
    let mut out = Image::new(nx, ny, f32::NAN);
    out.data.par_chunks_mut(nx).enumerate().for_each(|(y, row)| {
        let (j, t) = (y / STEP, (y % STEP) as f64 / STEP as f64);
        let line: Vec<(f64, f64)> = (0..gx)
            .map(|i| {
                let (a, b) = (nodes[j * gx + i], nodes[(j + 1) * gx + i]);
                (a.0 + (b.0 - a.0) * t, a.1 + (b.1 - a.1) * t)
            })
            .collect();
        sample_row(src, &line, row);
    });
    out
}

dispatch! {
    fn sample_row(src: &Image, line: &[(f64, f64)], row: &mut [f32]) => sample_body
}

/// Lanczos-3 weights at fractions t in [0, 1), tabulated because sin is slow.
fn table() -> &'static [[f32; 6]] {
    static T: std::sync::OnceLock<Vec<[f32; 6]>> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let sinc = |x: f64| if x.abs() < 1e-12 { 1.0 } else { (std::f64::consts::PI * x).sin() / (std::f64::consts::PI * x) };
        (0..=TABLE)
            .map(|i| {
                let t = i as f64 / TABLE as f64;
                let w: [f64; 6] = std::array::from_fn(|k| t + 2.0 - k as f64).map(|x| if x.abs() < 3.0 { sinc(x) * sinc(x / 3.0) } else { 0.0 });
                let s: f64 = w.iter().sum();
                w.map(|v| (v / s) as f32)
            })
            .collect()
    })
}
const TABLE: usize = 4096;

#[inline(always)]
fn fma32<const FMA: bool>(a: f32, b: f32, c: f32) -> f32 {
    if FMA { a.mul_add(b, c) } else { a * b + c }
}

#[inline(always)]
fn sample_body<const FMA: bool>(src: &Image, line: &[(f64, f64)], row: &mut [f32]) {
    let table = table();
    for (i, o) in row.iter_mut().enumerate() {
        let (k, t) = (i / STEP, (i % STEP) as f64 / STEP as f64);
        let (a, b) = (line[k], line[k + 1]);
        let x = gaiaphot::simd::fma::<FMA>(b.0 - a.0, t, a.0);
        let y = gaiaphot::simd::fma::<FMA>(b.1 - a.1, t, a.1);
        let (fx, fy) = (x.floor(), y.floor());
        if !(fx >= 2.0 && fy >= 2.0 && fx + 3.0 < src.nx as f64 && fy + 3.0 < src.ny as f64) {
            continue;
        }
        let (wx, wy) = (&table[((x - fx) * TABLE as f64 + 0.5) as usize], &table[((y - fy) * TABLE as f64 + 0.5) as usize]);
        let (x0, y0) = (fx as usize - 2, fy as usize - 2);
        let mut s = 0.0f32;
        for (j, &wy) in wy.iter().enumerate() {
            let r: &[f32; 6] = src.data[(y0 + j) * src.nx + x0..][..6].try_into().unwrap();
            let mut row_sum = r[0] * wx[0];
            for l in 1..6 {
                row_sum = fma32::<FMA>(r[l], wx[l], row_sum);
            }
            s = fma32::<FMA>(wy, row_sum, s);
        }
        *o = s;
    }
}
