//! Barycentric times.

pub const AU_KM: f64 = 149_597_870.7;
const C_KM_S: f64 = 299_792.458;
/// Gaia's epoch, JD 2455197.5.
pub const EPOCH_MJD: f64 = 55197.0;

/// TT minus UTC in seconds. Only valid from 2017 on, with 37 leap seconds.
const TT_UTC: f64 = 69.184;

/// Low-precision barycentric position of the Earth in km, ICRS axes. Good to a few hundred thousandths of an AU
/// in the Earth's orbit, and about 0.001 AU (0.5 s of light time) in the Sun's offset from the barycentre.
pub fn earth(mjd_tt: f64) -> [f64; 3] {
    let n = mjd_tt - 51544.5;
    // Astronomical Almanac formula for the Sun seen from the Earth.
    let g = (357.529 + 0.98560028 * n).to_radians();
    let l = 280.459 + 0.98564736 * n + 1.915 * g.sin() + 0.020 * (2.0 * g).sin();
    // Take precession out to get back to the J2000 equinox.
    let l = (l - 3.82e-5 * n).to_radians();
    let r = 1.00014 - 0.01671 * g.cos() - 0.00014 * (2.0 * g).cos();
    let mut p = [-r * l.cos(), -r * l.sin(), 0.0];
    // The giant planets move the Sun: mass over (1 + mass), and their mean orbits (a, e, L0, rate, perihelion, i, node).
    for (m, a, e, l0, rate, w, i, node) in [
        (1.0 / 1047.35, 5.2026, 0.0485, 34.35, 0.0830853, 14.33, 1.304, 100.46),
        (1.0 / 3497.9, 9.5549, 0.0555, 50.08, 0.0334443, 93.06, 2.486, 113.66),
        (1.0 / 22903.0, 19.2184, 0.0463, 314.05, 0.0117258, 173.01, 0.773, 74.01),
        (1.0 / 19412.0, 30.1104, 0.0090, 304.35, 0.0059810, 48.12, 1.770, 131.78f64),
    ] {
        let mean = (l0 + rate * n - w).to_radians();
        let mut ea: f64 = mean;
        for _ in 0..6 {
            ea = mean + e * ea.sin();
        }
        let (x, y) = (a * (ea.cos() - e), a * (1.0 - e * e).sqrt() * ea.sin());
        let ((sw, cw), (si, ci), (so, co)) = ((w - node).to_radians().sin_cos(), f64::to_radians(i).sin_cos(), node.to_radians().sin_cos());
        let (u, v) = (x * cw - y * sw, x * sw + y * cw);
        let f = m / (1.0 + m);
        p[0] -= f * (u * co - v * ci * so);
        p[1] -= f * (u * so + v * ci * co);
        p[2] -= f * v * si;
    }
    // The first term is the heliocentric Earth; ecliptic to equatorial.
    let (s, c) = 23.4392911f64.to_radians().sin_cos();
    [p[0] * AU_KM, (c * p[1] - s * p[2]) * AU_KM, (s * p[1] + c * p[2]) * AU_KM]
}

/// Barycentric TDB days since Gaia's epoch, for a UTC time at an observer whose barycentric position is known.
pub fn barycentric(mjd_utc: f64, observer_km: [f64; 3], ra: f64, dec: f64) -> f64 {
    let ((sa, ca), (sd, cd)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
    let light = (observer_km[0] * cd * ca + observer_km[1] * cd * sa + observer_km[2] * sd) / C_KM_S;
    let tt = mjd_utc + TT_UTC / 86400.0;
    let g = (357.53 + 0.985_600_28 * (tt - 51544.5)).to_radians();
    let tdb_tt = 0.001657 * g.sin() + 0.000022 * (2.0 * g).sin();
    tt - EPOCH_MJD + (light + tdb_tt) / 86400.0
}

pub fn tt(mjd_utc: f64) -> f64 {
    mjd_utc + TT_UTC / 86400.0
}

/// `2026-11-29T23:22:44.759` to MJD.
pub fn parse_iso(s: &str) -> Option<f64> {
    let (d, t) = s.trim().split_once(['T', ' '])?;
    let mut d = d.split('-').map(|v| v.parse::<i64>().ok());
    let (y, m, day) = (d.next()??, d.next()??, d.next()??);
    let mut t = t.trim_end_matches('Z').split(':').map(|v| v.parse::<f64>().ok());
    let sec = t.next()?? * 3600.0 + t.next()?? * 60.0 + t.next()??;
    // Days from civil date (Hinnant).
    let (y, m) = if m <= 2 { (y - 1, m + 9) } else { (y, m - 3) };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + (153 * m + 2) / 5 + day - 1;
    Some((era * 146097 + doe - 719468 + 40587) as f64 + sec / 86400.0)
}

#[cfg(test)]
mod tests {
    #[test]
    fn iso() {
        assert_eq!(super::parse_iso("2026-11-29T12:00:00.0"), Some(61373.5));
        assert_eq!(super::parse_iso("2000-01-01 00:00:00"), Some(51544.0));
    }
}
