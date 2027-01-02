//! Pixel to sky. Pixels are 0-based with integers at pixel centres.

use crate::asdf::Tf;
use crate::fits::Header;
use crate::linalg::solve_spd;
use anyhow::{Context, Result, bail, ensure};

/// Tangent-plane WCS with optional TPV or SIP distortion.
#[derive(Debug, Clone)]
pub struct Tan {
    pub crval: [f64; 2],
    /// 0-based.
    pub crpix: [f64; 2],
    pub cd: [f64; 4],
    pub distortion: Distortion,
}

#[derive(Debug, Clone)]
pub enum Distortion {
    None,
    Tpv(Box<[[f64; 17]; 2]>),
    /// Coefficients of uᵖ vᵠ at `p * 6 + q`, for the two axes.
    Sip(Box<[[f64; 36]; 2]>),
}

#[derive(Debug, Clone)]
pub enum Wcs {
    Tan(Tan),
    Gwcs(Tf),
}

fn deproject(xi: f64, eta: f64, crval: [f64; 2]) -> (f64, f64) {
    let (xi, eta) = (xi.to_radians(), eta.to_radians());
    let (s0, c0) = crval[1].to_radians().sin_cos();
    let d = c0 - eta * s0;
    let ra = crval[0] + xi.atan2(d).to_degrees();
    (ra.rem_euclid(360.0), (s0 + eta * c0).atan2(xi.hypot(d)).to_degrees())
}

/// Tangent plane coordinates in degrees. NaN for a point 90 degrees or more away, which has none.
pub fn project(ra: f64, dec: f64, crval: [f64; 2]) -> (f64, f64) {
    let ((s0, c0), (s, c)) = (crval[1].to_radians().sin_cos(), dec.to_radians().sin_cos());
    let (sa, ca) = (ra - crval[0]).to_radians().sin_cos();
    let d = s * s0 + c * c0 * ca;
    if !(d > 1e-12) {
        return (f64::NAN, f64::NAN);
    }
    ((c * sa / d).to_degrees(), ((s * c0 - c * s0 * ca) / d).to_degrees())
}

fn tpv(c: &[f64; 17], x: f64, y: f64) -> f64 {
    let r = x.hypot(y);
    let t = [
        1.0, x, y, r, x * x, x * y, y * y, x * x * x, x * x * y, x * y * y, y * y * y, r * r * r,
        x.powi(4), x.powi(3) * y, x * x * y * y, x * y.powi(3), y.powi(4),
    ];
    c.iter().zip(t).map(|(a, b)| a * b).sum()
}

fn sip(c: &[f64; 36], u: f64, v: f64) -> f64 {
    c.as_chunks::<6>().0.iter().rev().fold(0.0, |s, row| s * u + row.iter().rev().fold(0.0, |s, c| s * v + c))
}

impl Tan {
    pub fn from_header(h: &Header) -> Result<Tan> {
        let f = |k: &str| h.f64(k).with_context(|| format!("no {k} in the header"));
        let kind = h.get("CTYPE1").unwrap_or("").to_string();
        let distortion = if kind.ends_with("TPV") || (kind.ends_with("TAN") && h.get("PV1_1").is_some()) {
            let mut c = [[0.0; 17]; 2];
            c[0][1] = 1.0;
            c[1][1] = 1.0;
            for (i, c) in c.iter_mut().enumerate() {
                for (j, c) in c.iter_mut().enumerate() {
                    *c = h.f64(&format!("PV{}_{j}", i + 1)).unwrap_or(*c);
                }
                ensure!((17..40).all(|j| h.get(&format!("PV{}_{j}", i + 1)).is_none()), "TPV order above 4 is not supported");
            }
            Distortion::Tpv(Box::new(c))
        } else if kind.ends_with("SIP") {
            ensure!(h.f64("A_ORDER").unwrap_or(0.0).max(h.f64("B_ORDER").unwrap_or(0.0)) <= 5.0, "SIP order above 5");
            let mut c = [[0.0; 36]; 2];
            for (c, n) in c.iter_mut().zip(["A", "B"]) {
                for p in 0..6 {
                    for q in 0..6 - p {
                        c[p * 6 + q] = h.f64(&format!("{n}_{p}_{q}")).unwrap_or(0.0);
                    }
                }
            }
            Distortion::Sip(Box::new(c))
        } else if kind.ends_with("TAN") {
            Distortion::None
        } else {
            bail!("projection {kind} is not supported")
        };
        Ok(Tan {
            crval: [f("CRVAL1")?, f("CRVAL2")?],
            crpix: [f("CRPIX1")? - 1.0, f("CRPIX2")? - 1.0],
            cd: [f("CD1_1")?, h.f64("CD1_2").unwrap_or(0.0), h.f64("CD2_1").unwrap_or(0.0), f("CD2_2")?],
            distortion,
        })
    }

    fn world(&self, x: f64, y: f64) -> (f64, f64) {
        let (mut u, mut v) = (x - self.crpix[0], y - self.crpix[1]);
        if let Distortion::Sip(c) = &self.distortion {
            (u, v) = (u + sip(&c[0], u, v), v + sip(&c[1], u, v));
        }
        let (mut a, mut b) = (self.cd[0] * u + self.cd[1] * v, self.cd[2] * u + self.cd[3] * v);
        if let Distortion::Tpv(c) = &self.distortion {
            (a, b) = (tpv(&c[0], a, b), tpv(&c[1], b, a));
        }
        deproject(a, b, self.crval)
    }

    /// Header cards, for an image whose pixel (0, 0) is `(x0, y0)` of this one.
    pub fn cards(&self, x0: f64, y0: f64) -> Vec<(String, String)> {
        let s = |v: f64| format!("{v:.15E}");
        let (ra, dec) = match self.distortion {
            Distortion::None => ("RA---TAN", "DEC--TAN"),
            Distortion::Tpv(_) => ("RA---TPV", "DEC--TPV"),
            Distortion::Sip(_) => ("RA---TAN-SIP", "DEC--TAN-SIP"),
        };
        let mut c = vec![
            ("CTYPE1".into(), format!("'{ra}'")),
            ("CTYPE2".into(), format!("'{dec}'")),
            ("CUNIT1".into(), "'deg     '".into()),
            ("CUNIT2".into(), "'deg     '".into()),
            ("RADESYS".into(), "'ICRS    '".into()),
            ("CRVAL1".into(), s(self.crval[0])),
            ("CRVAL2".into(), s(self.crval[1])),
            ("CRPIX1".into(), s(self.crpix[0] + 1.0 - x0)),
            ("CRPIX2".into(), s(self.crpix[1] + 1.0 - y0)),
        ];
        for (k, v) in ["CD1_1", "CD1_2", "CD2_1", "CD2_2"].iter().zip(self.cd) {
            c.push((k.to_string(), s(v)));
        }
        if let Distortion::Tpv(k) = &self.distortion {
            for (i, k) in k.iter().enumerate() {
                // The linear term is 1 when absent, so it is always written.
                let used = k.iter().enumerate().filter(|(j, v)| *j == 1 || **v != 0.0);
                c.extend(used.map(|(j, v)| (format!("PV{}_{j}", i + 1), s(*v))));
            }
        }
        if let Distortion::Sip(k) = &self.distortion {
            for (n, k) in ["A", "B"].iter().zip(k.iter()) {
                c.push((format!("{n}_ORDER"), "5".into()));
                for p in 0..6 {
                    for q in 0..6 - p {
                        if p + q >= 2 {
                            c.push((format!("{n}_{p}_{q}"), s(k[p * 6 + q])));
                        }
                    }
                }
            }
        }
        c
    }

    /// TAN with SIP distortion matching any WCS over an image, through order 5. Also gives the largest error in pixels.
    pub fn fit(w: &Wcs, nx: usize, ny: usize) -> Result<(Tan, f64)> {
        let c = [(nx - 1) as f64 / 2.0, (ny - 1) as f64 / 2.0];
        let (ra, dec) = w.to_world(c[0], c[1]);
        let crval = [ra, dec];
        // Terms uᵖ vᵠ with 1 <= p + q <= 5, on coordinates scaled to about 1.
        let terms: Vec<(i32, i32)> = (0..6).flat_map(|p| (0..6 - p).map(move |q| (p, q))).skip(1).collect();
        let k = terms.len();
        let scale = c[0].max(c[1]);
        let grid = |n: usize| (0..n * n).map(move |i| ((i % n) as f64, (i / n) as f64, (n - 1) as f64));
        let (mut a, mut b1, mut b2) = (vec![0.0; k * k], vec![0.0; k], vec![0.0; k]);
        for (i, j, m) in grid(25) {
            let (x, y) = (i / m * 2.0 * c[0], j / m * 2.0 * c[1]);
            let (u, v) = ((x - c[0]) / scale, (y - c[1]) / scale);
            let t: Vec<f64> = terms.iter().map(|&(p, q)| u.powi(p) * v.powi(q)).collect();
            let (ra, dec) = w.to_world(x, y);
            let (xi, eta) = project(ra, dec, crval);
            for r in 0..k {
                b1[r] += t[r] * xi;
                b2[r] += t[r] * eta;
                for s in 0..=r {
                    a[r * k + s] += t[r] * t[s];
                }
            }
        }
        ensure!(solve_spd(&mut a.clone(), k, &mut b1) && solve_spd(&mut a, k, &mut b2), "cannot fit the WCS");
        let at = |p: i32, q: i32| terms.iter().position(|&t| t == (p, q)).unwrap();
        let (u, v) = (at(1, 0), at(0, 1));
        let cd = [b1[u] / scale, b1[v] / scale, b2[u] / scale, b2[v] / scale];
        let det = cd[0] * cd[3] - cd[1] * cd[2];
        let mut s = [[0.0; 36]; 2];
        for (i, &(p, q)) in terms.iter().enumerate().filter(|(_, (p, q))| p + q >= 2) {
            let f = scale.powi(p + q) * det;
            s[0][(p * 6 + q) as usize] = (cd[3] * b1[i] - cd[1] * b2[i]) / f;
            s[1][(p * 6 + q) as usize] = (cd[0] * b2[i] - cd[2] * b1[i]) / f;
        }
        let t = Tan { crval, crpix: c, cd, distortion: Distortion::Sip(Box::new(s)) };
        let px = det.abs().sqrt();
        let worst = grid(38).fold(0.0f64, |e, (i, j, m)| {
            let (x, y) = (i / m * 2.0 * c[0], j / m * 2.0 * c[1]);
            let ((r1, d1), (r2, d2)) = (w.to_world(x, y), t.world(x, y));
            let (a, b) = project(r1, d1, [r2, d2]);
            e.max(a.hypot(b) / px)
        });
        Ok((t, worst))
    }
}

impl Wcs {
    /// RA and Dec in degrees.
    pub fn to_world(&self, x: f64, y: f64) -> (f64, f64) {
        match self {
            Wcs::Tan(t) => t.world(x, y),
            Wcs::Gwcs(t) => {
                let mut coords = crate::asdf::SmallCoords { data: [x, y, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0], len: 2 };
                if t.try_eval(&mut coords).is_ok() && coords.len >= 2 {
                    (coords.data[0].rem_euclid(360.0), coords.data[1])
                } else {
                    (f64::NAN, f64::NAN)
                }
            }
        }
    }

    /// Degrees per pixel derivatives at a pixel, in the tangent plane there.
    pub fn jacobian(&self, x: f64, y: f64) -> [f64; 4] {
        let (ra, dec) = self.to_world(x, y);
        let d = |x, y| {
            let (r, d) = self.to_world(x, y);
            project(r, d, [ra, dec])
        };
        let ((a, b), (c, e)) = (d(x + 1.0, y), d(x, y + 1.0));
        [a, c, b, e]
    }

    pub fn pixel_scale_arcsec(&self, x: f64, y: f64) -> f64 {
        let j = self.jacobian(x, y);
        (j[0] * j[3] - j[1] * j[2]).abs().sqrt() * 3600.0
    }

    /// Pixel solid angle in steradians at `(x, y)`.
    pub fn pixel_area_sr(&self, x: f64, y: f64) -> f64 {
        let j = self.jacobian(x, y);
        let deg_to_rad = std::f64::consts::PI / 180.0;
        (j[0] * j[3] - j[1] * j[2]).abs() * deg_to_rad * deg_to_rad
    }

    /// Pixel of a sky position, by Newton's method from a starting pixel. None if it does not converge.
    pub fn to_pixel(&self, ra: f64, dec: f64, start: (f64, f64)) -> Option<(f64, f64)> {
        let (mut x, mut y) = start;
        for _ in 0..30 {
            let j = self.jacobian(x, y);
            let (r, d) = self.to_world(x, y);
            let (a, b) = project(ra, dec, [r, d]);
            let det = j[0] * j[3] - j[1] * j[2];
            if !(det.is_finite() && det.abs() > 1e-30 && a.is_finite() && b.is_finite()) {
                return None;
            }
            let (dx, dy) = ((j[3] * a - j[1] * b) / det, (j[0] * b - j[2] * a) / det);
            x += dx;
            y += dy;
            if !(x.is_finite() && y.is_finite()) || x.abs().max(y.abs()) > 1e6 {
                return None;
            }
            if dx.hypot(dy) < 1e-7 {
                return Some((x, y));
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_sip() {
        let mut c = [[0.0; 17]; 2];
        c[0][..3].copy_from_slice(&[1e-5, 1.00004, -3e-4]);
        c[1][..3].copy_from_slice(&[5e-5, 1.0001, -9e-5]);
        c[0][4] = -4e-4;
        c[1][12] = 4e-4;
        let w = Wcs::Tan(Tan { crval: [359.99, -70.0], crpix: [1500.0, 1500.0], cd: [-2.8e-4, 3e-6, -3e-6, -2.8e-4], distortion: Distortion::Tpv(Box::new(c)) });
        let (ra, dec) = w.to_world(10.25, 2900.5);
        let (x, y) = w.to_pixel(ra, dec, (1500.0, 1500.0)).unwrap();
        assert!((x - 10.25).abs() < 1e-5 && (y - 2900.5).abs() < 1e-5, "{x} {y}");
        assert!(Tan::fit(&w, 3000, 3000).unwrap().1 < 1e-4);
        // A point on the other side of the sky has no pixel.
        let far = |k: f64| w.to_pixel((ra + 180.0).rem_euclid(360.0), -dec + k, (1500.0, 1500.0));
        assert!(far(0.0).is_none() && far(0.1).is_none());
    }

    #[test]
    fn antipodal_degenerate_and_pixel_area() {
        // Point at 90 degrees or antipodal returns NaN.
        let (xi, eta) = project(90.0, 0.0, [0.0, 0.0]);
        assert!(xi.is_nan() && eta.is_nan());
        let (xi2, eta2) = project(180.0, -30.0, [0.0, 30.0]);
        assert!(xi2.is_nan() && eta2.is_nan());

        // Degenerate zero-determinant WCS returns None instead of NaN/inf loop.
        let deg = Wcs::Tan(Tan { crval: [10.0, 20.0], crpix: [0.0, 0.0], cd: [0.0, 0.0, 0.0, 0.0], distortion: Distortion::None });
        assert!(deg.to_pixel(10.0, 20.0, (0.0, 0.0)).is_none());

        // Roman-like 0.11 arcsec pixel solid angle.
        let scale_deg = 0.11 / 3600.0;
        let roman = Wcs::Tan(Tan { crval: [10.0, 20.0], crpix: [0.0, 0.0], cd: [scale_deg, 0.0, 0.0, scale_deg], distortion: Distortion::None });
        let expected_sr = (0.11f64 / 206_264.806_247_096_36).powi(2);
        let got_sr = roman.pixel_area_sr(0.0, 0.0);
        assert!((got_sr - expected_sr).abs() / expected_sr < 1e-6, "got {got_sr} expected {expected_sr}");
        let ratio = crate::frame::pixel_area_scale(&roman, 0.0, 0.0, expected_sr);
        assert!((ratio - 1.0).abs() < 1e-6);
    }

    #[test]
    fn cards_keep_the_distortion() {
        let mut p = [[0.0; 17]; 2];
        p[0][..3].copy_from_slice(&[1e-5, 1.00004, -3e-4]);
        p[1][..3].copy_from_slice(&[5e-5, 1.0001, -9e-5]);
        (p[0][4], p[1][12]) = (-4e-4, 4e-4);
        let mut s = [[0.0; 36]; 2];
        (s[0][2], s[1][7]) = (3e-6, -2e-6);
        for distortion in [Distortion::None, Distortion::Tpv(Box::new(p)), Distortion::Sip(Box::new(s))] {
            let t = Tan { crval: [359.99, -70.0], crpix: [1500.0, 1500.0], cd: [-2.8e-4, 3e-6, -3e-6, -2.8e-4], distortion };
            let mut bytes = Vec::new();
            crate::fits::hdu(&mut bytes, None, &[2, 2], &[0.0; 4], &t.cards(100.0, 200.0));
            let path = std::env::temp_dir().join(format!("diffphot-cards-{}.fits", std::process::id()));
            std::fs::write(&path, &bytes).unwrap();
            let back = Tan::from_header(&crate::fits::read(&path).unwrap().0).unwrap();
            std::fs::remove_file(&path).unwrap();
            let ((a, b), (c, d)) = (t.world(2500.0, 300.0), back.world(2400.0, 100.0));
            assert!((a - c).abs() < 1e-10 && (b - d).abs() < 1e-10, "{:?}", t.distortion);
        }
    }
}
