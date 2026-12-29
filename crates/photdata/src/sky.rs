//! Places on the sky and HEALPix cells. Angles are ICRS degrees.

use cdshealpix::nested;

/// Nested HEALPix pixel of order 29.
pub fn healpix29(ra: f64, dec: f64) -> i64 {
    nested::hash(29, ra.rem_euclid(360.0).to_radians(), dec.to_radians()) as i64
}

/// Centre of a pixel.
pub fn centre(order: u8, pixel: i64) -> (f64, f64) {
    let (lon, lat) = nested::center(order, pixel as u64);
    (lon.to_degrees().rem_euclid(360.0), lat.to_degrees())
}

pub fn unit(ra: f64, dec: f64) -> [f64; 3] {
    let ((sa, ca), (sd, cd)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
    [cd * ca, cd * sa, sd]
}

/// Separation in degrees (Vincenty's form, accurate at every scale).
pub fn separation(ra1: f64, dec1: f64, ra2: f64, dec2: f64) -> f64 {
    let (sl, cl) = (ra2 - ra1).to_radians().sin_cos();
    let ((s1, c1), (s2, c2)) = (dec1.to_radians().sin_cos(), dec2.to_radians().sin_cos());
    (c2 * sl).hypot(c1 * s2 - s1 * c2 * cl).atan2(s1 * s2 + c1 * c2 * cl).to_degrees()
}

/// MOC numbering of a cell of any order.
pub fn nuniq(order: u8, pixel: i64) -> i64 {
    (4 << (2 * order)) + pixel
}

/// Order and pixel of a NUNIQ number.
pub fn from_nuniq(n: i64) -> (u8, i64) {
    let order = ((63 - n.leading_zeros()) / 2 - 1) as u8;
    (order, n - (4 << (2 * order)))
}

/// Whether a set of cells holds an order-29 pixel.
pub fn in_cells(cells: &[i64], healpix29: i64) -> bool {
    cells.iter().any(|&c| {
        let (order, pixel) = from_nuniq(c);
        healpix29 >> (2 * (29 - order)) == pixel
    })
}

/// Cells that cover a convex outline given as ra, dec, ra, dec... They are small enough to follow it closely.
pub fn cover(corners: &[f64]) -> Vec<i64> {
    let v: Vec<(f64, f64)> = corners.as_chunks::<2>().0.iter().map(|c| (c[0].to_radians(), c[1].to_radians())).collect();
    if v.len() < 3 {
        return Vec::new();
    }
    let size = corners.as_chunks::<2>().0.iter().skip(1).map(|c| separation(corners[0], corners[1], c[0], c[1])).fold(0.0, f64::max);
    // Cells about a tenth of the outline across.
    let order = (0..=20u8).find(|&d| 58.6 / f64::from(1u32 << d) < size / 10.0).unwrap_or(20);
    let cells = nested::polygon_coverage(order, &v, true);
    let mut out: Vec<i64> = (&cells).into_iter().map(|c| nuniq(c.depth, c.hash as i64)).collect();
    out.sort_unstable();
    out
}

/// Whether a place lies inside a convex outline less than a hemisphere across.
pub fn inside(corners: &[f64], ra: f64, dec: f64) -> bool {
    let v: Vec<[f64; 3]> = corners.as_chunks::<2>().0.iter().map(|c| unit(c[0], c[1])).collect();
    let p = unit(ra, dec);
    let middle = v.iter().fold([0.0; 3], |s, c| [s[0] + c[0], s[1] + c[1], s[2] + c[2]]);
    if v.len() < 3 || dot(p, middle) <= 0.0 {
        return false;
    }
    let side = |i: usize| dot(cross(v[i], v[(i + 1) % v.len()]), p);
    let s = (0..v.len()).map(side);
    s.clone().all(|s| s >= 0.0) || s.clone().all(|s| s <= 0.0)
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

/// Offset in degrees east and north of a place `(ra, dec)` from `(ra0, dec0)`, on the tangent plane.
pub fn offset(ra0: f64, dec0: f64, ra: f64, dec: f64) -> (f64, f64) {
    let ((s0, c0), (s, c), (sa, ca)) = (dec0.to_radians().sin_cos(), dec.to_radians().sin_cos(), (ra - ra0).to_radians().sin_cos());
    let d = s * s0 + c * c0 * ca;
    ((c * sa / d).to_degrees(), ((s * c0 - c * s0 * ca) / d).to_degrees())
}

/// The place at an offset on the tangent plane, the reverse of [`offset`].
pub fn moved(ra0: f64, dec0: f64, east: f64, north: f64) -> (f64, f64) {
    let (x, y) = (east.to_radians(), north.to_radians());
    let (s0, c0) = dec0.to_radians().sin_cos();
    let d = c0 - y * s0;
    ((ra0 + x.atan2(d).to_degrees()).rem_euclid(360.0), (s0 + y * c0).atan2(x.hypot(d)).to_degrees())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn outlines_cells_and_offsets() {
        for (ra, dec) in [(80.0, -69.5), (359.99, 0.0), (0.02, 89.9), (270.0, -29.0)] {
            let at = |e, n| moved(ra, dec, e, n);
            let ring: Vec<f64> = [(-0.06, -0.06), (0.06, -0.06), (0.06, 0.06), (-0.06, 0.06)].iter().flat_map(|&(e, n)| <[f64; 2]>::from(at(e, n))).collect();
            let cells = cover(&ring);
            assert!(!cells.is_empty() && cells.len() < 1000);
            for i in -20..=20 {
                for j in -20..=20 {
                    let (e, n) = (i as f64 * 0.0049, j as f64 * 0.0049);
                    let (r, d) = at(e, n);
                    let (e2, n2) = offset(ra, dec, r, d);
                    assert!((e - e2).abs() < 1e-11 && (n - n2).abs() < 1e-11);
                    let within = e.abs() < 0.06 && n.abs() < 0.06;
                    assert_eq!(inside(&ring, r, d), within, "{ra} {dec} {e} {n}");
                    assert!(!within || in_cells(&cells, healpix29(r, d)));
                }
            }
            let (r, d) = at(0.5, 0.0);
            assert!(!in_cells(&cells, healpix29(r, d)) && !inside(&ring, (ra + 180.0) % 360.0, -dec));
        }
        assert_eq!(from_nuniq(nuniq(0, 11)), (0, 11));
        assert_eq!(from_nuniq(nuniq(29, (12i64 << 58) - 1)), (29, (12i64 << 58) - 1));
    }
}
