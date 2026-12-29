//! Find point sources: a matched filter for a Gaussian point spread function, then connected groups of pixels.

use gaiaphot::dispatch;
use rayon::prelude::*;

#[derive(Debug, Clone, Copy)]
pub struct Detection {
    pub x: f64,
    pub y: f64,
    /// Matched-filter significance, negative for a source that faded.
    pub snr: f64,
    pub pixels: u32,
}

/// Matched-filter signal to noise map of `data` with error `sigma`. Bad pixels carry no weight.
pub fn snr_map(data: &[f32], sigma: impl Fn(usize) -> f32 + Sync, nx: usize, fwhm: f64) -> Vec<f32> {
    let s = fwhm / 2.3548200450309493;
    let half = (3.0 * s).ceil().max(1.0) as usize;
    let g: Vec<f32> = (0..=2 * half).map(|i| (-(i as f64 - half as f64).powi(2) / (2.0 * s * s)).exp() as f32).collect();
    let g2: Vec<f32> = g.iter().map(|v| v * v).collect();
    let ny = data.len() / nx;
    let mut out = vec![0f32; data.len()];
    // Bands of rows, small enough for the sums along rows to stay in cache until the sums along columns need them.
    const BAND: usize = 32;
    let size = (BAND + 2 * half) * nx;
    out.par_chunks_mut(nx * BAND).enumerate().for_each_init(
        || (vec![0f32; nx + 2 * half], vec![0f32; nx + 2 * half], vec![0f32; size], vec![0f32; size], vec![0f32; nx]),
        |(p, q, a, b, den), (band, out)| {
            let first = band * BAND;
            let rows = out.len() / nx;
            // Along rows: sum g d / var and sum g² / var.
            for r in 0..rows + 2 * half {
                let (a, b) = (&mut a[r * nx..][..nx], &mut b[r * nx..][..nx]);
                a.fill(0.0);
                b.fill(0.0);
                let Some(y) = (first + r).checked_sub(half).filter(|y| *y < ny) else { continue };
                for x in 0..nx {
                    let (d, e) = (data[y * nx + x], sigma(y * nx + x));
                    let w = 1.0 / (e * e);
                    let ok = d.is_finite() && w.is_finite() && w > 0.0;
                    p[x + half] = if ok { d * w } else { 0.0 };
                    q[x + half] = if ok { w } else { 0.0 };
                }
                for i in 0..g.len() {
                    axpy(g[i], &p[i..][..nx], a);
                    axpy(g2[i], &q[i..][..nx], b);
                }
            }
            for (r, o) in out.chunks_exact_mut(nx).enumerate() {
                den.fill(0.0);
                for i in 0..g.len() {
                    axpy(g[i], &a[(r + i) * nx..][..nx], o);
                    axpy(g2[i], &b[(r + i) * nx..][..nx], den);
                }
                o.iter_mut().zip(&*den).for_each(|(o, d)| *o = if *d > 0.0 { *o / d.sqrt() } else { 0.0 });
            }
        },
    );
    out
}

dispatch! {
    fn axpy(k: f32, x: &[f32], y: &mut [f32]) => axpy_body
}
#[inline(always)]
fn axpy_body<const FMA: bool>(k: f32, x: &[f32], y: &mut [f32]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y = if FMA { k.mul_add(*x, *y) } else { *y + k * x };
    }
}

/// Robust standard deviation about zero, from a subsample.
pub fn scatter(v: &[f32]) -> f64 {
    let mut s: Vec<f32> = v.iter().step_by((v.len() / 200_000).max(1)).filter(|v| v.is_finite() && **v != 0.0).map(|v| v.abs()).collect();
    if s.is_empty() {
        return f64::NAN;
    }
    let m = s.len() / 2;
    1.4826 * *s.select_nth_unstable_by(m, f32::total_cmp).1 as f64
}

/// Connected groups of pixels beyond `low` in the same direction, whose peak is beyond `high`.
pub fn groups(snr: &[f32], nx: usize, low: f32, high: f32, max_pixels: usize) -> Vec<Detection> {
    let ny = snr.len() / nx;
    let seeds: Vec<usize> = snr.par_chunks(nx).enumerate().flat_map_iter(|(y, r)| r.iter().enumerate().filter(|(_, v)| v.abs() >= high).map(move |(x, _)| y * nx + x)).collect();
    let mut seen = std::collections::HashSet::new();
    let mut out = Vec::new();
    let mut stack = Vec::new();
    for s in seeds {
        if !seen.insert(s) {
            continue;
        }
        let sign = snr[s].signum();
        let (mut sw, mut sx, mut sy, mut peak, mut n) = (0.0, 0.0, 0.0, 0f32, 0u32);
        stack.push(s);
        while let Some(p) = stack.pop() {
            let (x, y, v) = (p % nx, p / nx, snr[p] * sign);
            n += 1;
            peak = peak.max(v);
            sw += v as f64;
            sx += v as f64 * x as f64;
            sy += v as f64 * y as f64;
            for (dx, dy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1), (-1, -1), (1, 1), (-1, 1), (1, -1)] {
                let (a, b) = (x as i64 + dx, y as i64 + dy);
                if a >= 0 && b >= 0 && a < nx as i64 && b < ny as i64 {
                    let q = b as usize * nx + a as usize;
                    if snr[q] * sign >= low && seen.insert(q) {
                        stack.push(q);
                    }
                }
            }
        }
        if n as usize <= max_pixels {
            out.push(Detection { x: sx / sw, y: sy / sw, snr: (peak * sign) as f64, pixels: n });
        }
    }
    out
}

/// Stars in a reference: local maxima of the matched filter over a local background, brightest first.
pub fn stars(data: &[f32], sigma: impl Fn(usize) -> f32 + Sync + Copy, nx: usize, fwhm: f64, threshold: f32) -> Vec<Detection> {
    let ny = data.len() / nx;
    let bg = background(data, nx, 32);
    let flat: Vec<f32> = data.par_iter().zip(&bg).map(|(d, b)| d - b).collect();
    let snr = snr_map(&flat, sigma, nx, fwhm);
    let reach = (0.6 * fwhm).ceil().max(1.0) as usize;
    let mut out: Vec<Detection> = (reach..ny - reach)
        .into_par_iter()
        .flat_map_iter(|y| {
            let (snr, flat) = (&snr, &flat);
            (reach..nx - reach).filter_map(move |x| {
                let v = snr[y * nx + x];
                if !(v >= threshold) {
                    return None;
                }
                for j in y - reach..=y + reach {
                    for i in x - reach..=x + reach {
                        let o = snr[j * nx + i];
                        if o > v || (o == v && (j, i) < (y, x)) || !flat[j * nx + i].is_finite() {
                            return None;
                        }
                    }
                }
                let (cx, cy) = centroid(flat, nx, x, y, fwhm)?;
                Some(Detection { x: cx, y: cy, snr: v as f64, pixels: 1 })
            })
        })
        .collect();
    out.sort_by(|a, b| b.snr.total_cmp(&a.snr));
    out
}

/// Gaussian-weighted centroid, iterated so the weight follows the star.
fn centroid(d: &[f32], nx: usize, x: usize, y: usize, fwhm: f64) -> Option<(f64, f64)> {
    let r = fwhm.ceil().max(1.0) as usize;
    let ny = d.len() / nx;
    if x < r || y < r || x + r >= nx || y + r >= ny {
        return Some((x as f64, y as f64));
    }
    let s2 = (fwhm / 2.3548).powi(2).max(0.36);
    let (mut cx, mut cy) = (x as f64, y as f64);
    for _ in 0..8 {
        let (mut w, mut wx, mut wy) = (0.0, 0.0, 0.0);
        for j in y - r..=y + r {
            for i in x - r..=x + r {
                let v = d[j * nx + i];
                let (dx, dy) = (i as f64 - cx, j as f64 - cy);
                let g = (-(dx * dx + dy * dy) / (2.0 * s2)).exp() * if v.is_finite() { v as f64 } else { 0.0 };
                w += g;
                wx += g * dx;
                wy += g * dy;
            }
        }
        if !(w > 0.0) {
            return Some((x as f64, y as f64));
        }
        // A Gaussian weight halves the offset of a Gaussian star of the same width.
        cx = (cx + 2.0 * wx / w).clamp(x as f64 - 0.75, x as f64 + 0.75);
        cy = (cy + 2.0 * wy / w).clamp(y as f64 - 0.75, y as f64 + 0.75);
    }
    Some((cx, cy))
}

/// Smooth background: sigma-clipped medians on a mesh, interpolated linearly.
pub fn background(data: &[f32], nx: usize, cell: usize) -> Vec<f32> {
    let ny = data.len() / nx;
    let (mx, my) = (nx.div_ceil(cell), ny.div_ceil(cell));
    let mesh = mesh(data, nx, cell);
    let mut out = vec![0f32; data.len()];
    let place = |p: usize, m: usize| {
        let t = ((p as f64 + 0.5) / cell as f64 - 0.5).clamp(0.0, (m - 1) as f64);
        let i = (t as usize).min(m.saturating_sub(2));
        (i, (i + 1).min(m - 1), (t - i as f64) as f32)
    };
    let cols: Vec<_> = (0..nx).map(|x| place(x, mx)).collect();
    out.par_chunks_mut(nx).enumerate().for_each(|(y, o)| {
        let (j, k, t) = place(y, my);
        let line: Vec<f32> = (0..mx).map(|i| mesh[j * mx + i] * (1.0 - t) + mesh[k * mx + i] * t).collect();
        o.iter_mut().zip(&cols).for_each(|(o, &(a, b, t))| *o = line[a] * (1.0 - t) + line[b] * t);
    });
    out
}

/// Sigma-clipped median of each `cell` x `cell` box.
pub fn mesh(data: &[f32], nx: usize, cell: usize) -> Vec<f32> {
    let ny = data.len() / nx;
    let (mx, my) = (nx.div_ceil(cell), ny.div_ceil(cell));
    let mut m: Vec<f32> = (0..mx * my)
        .into_par_iter()
        .map_init(
            || (Vec::new(), Vec::new()),
            |(v, s), i| {
                v.clear();
                for y in (i / mx * cell)..((i / mx + 1) * cell).min(ny) {
                    data[y * nx..][(i % mx * cell)..((i % mx + 1) * cell).min(nx)].iter().for_each(|&d| crate::clip::push(v, d));
                }
                crate::clip::stats(v, s, 3.0, 10).median as f32
            },
        )
        .collect();
    // Boxes with no good pixel take the overall median.
    let mut ok: Vec<f32> = m.iter().copied().filter(|v| v.is_finite()).collect();
    ok.sort_unstable_by(f32::total_cmp);
    let fill = ok.get(ok.len() / 2).copied().unwrap_or(0.0);
    m.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = fill);
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_a_source_at_its_place() {
        let (nx, ny) = (64, 48);
        let s: f64 = 2.0 / 2.3548;
        let d: Vec<f32> = (0..nx * ny).map(|i| (50.0 * (-(((i % nx) as f64 - 20.3).powi(2) + ((i / nx) as f64 - 30.8).powi(2)) / (2.0 * s * s)).exp()) as f32).collect();
        let m = snr_map(&d, |_| 1.0, nx, 2.0);
        let g = groups(&m, nx, 4.0, 5.0, 1000);
        assert_eq!(g.len(), 1);
        assert!((g[0].x - 20.3).abs() < 0.05 && (g[0].y - 30.8).abs() < 0.05, "{:?}", g[0]);
        // Known answer: amplitude x sqrt(sum of g²) = 50 x sqrt(pi) s.
        assert!((g[0].snr / (50.0 * std::f64::consts::PI.sqrt() * s) - 1.0).abs() < 0.1);
        let st = stars(&d, |_| 1.0, nx, 2.0, 10.0);
        assert!((st[0].x - 20.3).abs() < 0.03 && (st[0].y - 30.8).abs() < 0.03, "{:?}", st[0]);
    }
}
