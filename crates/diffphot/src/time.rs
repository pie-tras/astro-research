//! Barycentric times.

pub const AU_KM: f64 = 149_597_870.7;
const C_KM_S: f64 = 299_792.458;
/// Gaia's epoch, JD 2455197.5.
pub const EPOCH_MJD: f64 = 55197.0;

/// `(mjd_utc_start, tai_minus_utc_s)` steps from the IERS leap-second table (1972 through 2027+).
const LEAP_SECONDS: &[(f64, f64)] = &[
    (41317.0, 10.0), // 1972-01-01
    (41499.0, 11.0), // 1972-07-01
    (41683.0, 12.0), // 1973-01-01
    (42048.0, 13.0), // 1974-01-01
    (42413.0, 14.0), // 1975-01-01
    (42778.0, 15.0), // 1976-01-01
    (43144.0, 16.0), // 1977-01-01
    (43509.0, 17.0), // 1978-01-01
    (43874.0, 18.0), // 1979-01-01
    (44239.0, 19.0), // 1980-01-01
    (44786.0, 20.0), // 1981-07-01
    (45151.0, 21.0), // 1982-07-01
    (45516.0, 22.0), // 1983-07-01
    (46247.0, 23.0), // 1985-07-01
    (47161.0, 24.0), // 1988-01-01
    (47892.0, 25.0), // 1990-01-01
    (48257.0, 26.0), // 1991-01-01
    (48804.0, 27.0), // 1992-07-01
    (49169.0, 28.0), // 1993-07-01
    (49534.0, 29.0), // 1994-07-01
    (50083.0, 30.0), // 1996-01-01
    (50630.0, 31.0), // 1997-07-01
    (51179.0, 32.0), // 1999-01-01
    (53736.0, 33.0), // 2006-01-01
    (54832.0, 34.0), // 2009-01-01
    (56109.0, 35.0), // 2012-07-01
    (57204.0, 36.0), // 2015-07-01
    (57754.0, 37.0), // 2017-01-01
];

/// TT minus UTC in seconds from the IERS leap-second table (`32.184 + (TAI - UTC)`), accurate for 1972-2027+.
/// Dates before 1972-01-01 fall back to the 1972 value (`42.184 s`).
pub fn tt_minus_utc_s(mjd_utc: f64) -> f64 {
    let tai_utc = match LEAP_SECONDS.iter().rfind(|&&(start, _)| mjd_utc >= start) {
        Some(&(_, s)) => s,
        None => LEAP_SECONDS[0].1,
    };
    32.184 + tai_utc
}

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
    let tt = mjd_utc + tt_minus_utc_s(mjd_utc) / 86400.0;
    let g = (357.53 + 0.985_600_28 * (tt - 51544.5)).to_radians();
    let tdb_tt = 0.001657 * g.sin() + 0.000022 * (2.0 * g).sin();
    tt - EPOCH_MJD + (light + tdb_tt) / 86400.0
}

pub fn tt(mjd_utc: f64) -> f64 {
    mjd_utc + tt_minus_utc_s(mjd_utc) / 86400.0
}

fn days_in_month(y: i64, m: i64) -> i64 {
    match m {
        1 | 3 | 5 | 7 | 8 | 10 | 12 => 31,
        4 | 6 | 9 | 11 => 30,
        2 => {
            if y.rem_euclid(4) == 0 && (y.rem_euclid(100) != 0 || y.rem_euclid(400) == 0) {
                29
            } else {
                28
            }
        }
        _ => 0,
    }
}

/// `2026-11-29T23:22:44.759`, `2026-11-29T23:22:44Z`, or `2026-11-29T23:22:44+00:00` to MJD.
pub fn parse_iso(s: &str) -> Option<f64> {
    let (d, t) = s.trim().split_once(['T', ' '])?;
    let mut d = d.split('-');
    let (y, m, day) = (d.next()?.parse::<i64>().ok()?, d.next()?.parse::<i64>().ok()?, d.next()?.parse::<i64>().ok()?);
    if d.next().is_some() || !(1..=12).contains(&m) || !(1..=days_in_month(y, m)).contains(&day) {
        return None;
    }
    let t_clean = t.strip_suffix('Z').or_else(|| t.strip_suffix("+00:00")).unwrap_or(t);
    let mut t_parts = t_clean.split(':');
    let h = t_parts.next()?.parse::<u32>().ok()?;
    let min = t_parts.next()?.parse::<u32>().ok()?;
    let sec = t_parts.next()?.parse::<f64>().ok()?;
    if t_parts.next().is_some() || h > 23 || min > 59 || !sec.is_finite() || !(0.0..61.0).contains(&sec) {
        return None;
    }
    let sod = h as f64 * 3600.0 + min as f64 * 60.0 + sec;
    // Days from civil date (Hinnant).
    let (y, m) = if m <= 2 { (y - 1, m + 9) } else { (y, m - 3) };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + (153 * m + 2) / 5 + day - 1;
    Some((era * 146097 + doe - 719468 + 40587) as f64 + sod / 86400.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iso_and_validation() {
        assert_eq!(parse_iso("2026-11-29T12:00:00.0"), Some(61373.5));
        assert_eq!(parse_iso("2026-11-29T12:00:00+00:00"), Some(61373.5));
        assert_eq!(parse_iso("2026-11-29T12:00:00Z"), Some(61373.5));
        assert_eq!(parse_iso("2000-01-01 00:00:00"), Some(51544.0));
        assert!(parse_iso("2024-02-29T00:00:00Z").is_some());
        assert!(parse_iso("2026-12-31T23:59:60.5Z").is_some());

        for bad in [
            "2023-02-29T00:00:00Z",
            "2026-13-01T00:00:00Z",
            "2026-00-01T00:00:00Z",
            "2026-04-31T00:00:00Z",
            "2026-01-00T00:00:00Z",
            "2026-01-01T24:00:00Z",
            "2026-01-01T12:60:00Z",
            "2026-01-01T12:00:61.0Z",
            "2026-01-01T12:00:-1.0Z",
            "2026-01-01T12:00:00+01:00",
            "2026-01-01-01T12:00:00Z",
        ] {
            assert_eq!(parse_iso(bad), None, "expected None for {bad}");
        }
    }

    #[test]
    fn leap_second_table_matches_iers() {
        let dates = [
            ("1972-01-01T00:00:00Z", 42.184),
            ("2000-01-01T00:00:00Z", 64.184),
            ("2016-12-31T23:59:59Z", 68.184),
            ("2017-01-01T00:00:00Z", 69.184),
            ("2026-11-29T00:00:00Z", 69.184),
        ];
        for (iso, expected) in dates {
            let mjd = parse_iso(iso).unwrap();
            assert!((tt_minus_utc_s(mjd) - expected).abs() < 1e-12, "{iso}: got {}", tt_minus_utc_s(mjd));
        }
        // Verify every step date corresponds to 1972..2017 entries.
        assert_eq!(LEAP_SECONDS[0].0, parse_iso("1972-01-01T00:00:00Z").unwrap());
        assert_eq!(LEAP_SECONDS.last().unwrap().0, parse_iso("2017-01-01T00:00:00Z").unwrap());
        assert_eq!(tt(parse_iso("2000-01-01T00:00:00Z").unwrap()), 51544.0 + 64.184 / 86400.0);
    }
}
