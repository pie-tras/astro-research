//! Time scales. The tables use TDB days since JD 2455197.5.

use std::sync::LazyLock;

/// MJD of time 0.
pub const EPOCH_MJD: f64 = 55197.0;
/// Rate of TCB minus TDB, and the date at which they agreed (IAU 2006 resolution B3).
const L_B: f64 = 1.550519768e-8;
const T0_MJD: f64 = 43144.0003725;
const TDB0_DAYS: f64 = -6.55e-5 / 86400.0;

/// TCB to TDB, both in days since JD 2455197.5.
pub fn tcb_to_tdb(t: f64) -> f64 {
    t - (L_B * (t + (EPOCH_MJD - T0_MJD)) - TDB0_DAYS)
}

/// Julian year, such as 2016.0, of a time.
pub fn julian_year(t: f64) -> f64 {
    2000.0 + (t + EPOCH_MJD - 51544.5) / 365.25
}

/// TT minus UTC in days. Valid from 2017 on, with 37 leap seconds.
const TT_UTC: f64 = 69.184 / 86400.0;
/// Light time for one au, days.
const LIGHT: f64 = 149_597_870.7 / 299_792.458 / 86400.0;

/// The Earth from the Sun and the Sun from the solar system's barycentre, au, ICRS axes, and TDB minus TT, days.
///
/// The Earth follows the Astronomical Almanac's low-precision formula, good to 0.0002 au. The Sun is moved by the giant
/// planets on their mean orbits, good to 0.00004 au, or 0.02 s of light time.
fn solar_system(mjd_tt: f64) -> [f64; 7] {
    let n = mjd_tt - 51544.5;
    let g = (357.529 + 0.98560028 * n).to_radians();
    let l = 280.459 + 0.98564736 * n + 1.915 * g.sin() + 0.020 * (2.0 * g).sin();
    // Take precession out to get back to the J2000 equinox.
    let l = (l - 3.82e-5 * n).to_radians();
    let r = 1.00014 - 0.01671 * g.cos() - 0.00014 * (2.0 * g).cos();
    let mut sun = [0.0; 3];
    // Mass over (1 + mass), and the mean orbit: a, e, L0, rate, perihelion, i, node.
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
        sun[0] -= f * (u * co - v * ci * so);
        sun[1] -= f * (u * so + v * ci * co);
        sun[2] -= f * v * si;
    }
    let (s, c) = 23.4392911f64.to_radians().sin_cos();
    let equatorial = |p: [f64; 3]| [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]];
    let ([a, b, c], [d, e, f]) = (equatorial([-r * l.cos(), -r * l.sin(), 0.0]), equatorial(sun));
    [a, b, c, d, e, f, (0.001657 * g.sin() + 0.000022 * (2.0 * g).sin()) / 86400.0]
}

/// First day (MJD, TT) and number of days for which [`solar_system`] is kept ready.
const FIRST: f64 = 57754.0;
const DAYS: usize = 8000;
static DAILY: LazyLock<Vec<[f64; 7]>> = LazyLock::new(|| (0..=DAYS).map(|i| solar_system(FIRST + i as f64)).collect());

/// [`solar_system`] between two days, to 0.00004 au.
fn daily(mjd_tt: f64) -> [f64; 7] {
    let d = mjd_tt - FIRST;
    if !(0.0..DAYS as f64).contains(&d) {
        return solar_system(mjd_tt);
    }
    let (a, b) = (&DAILY[d as usize], &DAILY[d as usize + 1]);
    std::array::from_fn(|k| a[k] + (b[k] - a[k]) * d.fract())
}

fn along(p: &[f64], towards: [f64; 3]) -> f64 {
    LIGHT * (p[0] * towards[0] + p[1] * towards[1] + p[2] * towards[2])
}

/// A heliocentric MJD in UTC, as ground surveys give them, in the time of the tables. `towards` is the star's [`crate::sky::unit`]. For 2017 and later.
pub fn heliocentric_to_tdb(hmjd: f64, towards: [f64; 3]) -> f64 {
    let s = daily(hmjd + TT_UTC);
    hmjd - EPOCH_MJD + TT_UTC + s[6] + along(&s[3..6], towards)
}

/// The MJD in UTC on the ground at which light with that heliocentric time arrived.
pub fn heliocentric_to_utc(hmjd: f64, towards: [f64; 3]) -> f64 {
    let first = hmjd - along(&daily(hmjd + TT_UTC)[..3], towards);
    hmjd - along(&daily(first + TT_UTC)[..3], towards)
}

pub fn utc_to_heliocentric(mjd_utc: f64, towards: [f64; 3]) -> f64 {
    mjd_utc + along(&daily(mjd_utc + TT_UTC)[..3], towards)
}

/// An MJD in UTC at the centre of the Earth in the time of the tables. For 2017 and later.
pub fn utc_to_tdb(mjd_utc: f64, towards: [f64; 3]) -> f64 {
    heliocentric_to_tdb(utc_to_heliocentric(mjd_utc, towards), towards)
}

/// Barycentric position of the centre of the Earth at an MJD in UTC, au, ICRS axes, good to 0.0003 au.
pub fn earth(mjd_utc: f64) -> [f64; 3] {
    let s = daily(mjd_utc + TT_UTC);
    [s[0] + s[3], s[1] + s[4], s[2] + s[5]]
}

/// Barycentric position of the Sun-Earth L2 point at an MJD in UTC, au, ICRS axes, good to 0.0003 au. A telescope that circles L2 is
/// not at it: Gaia was typically 0.0019 au (280,000 km) away and up to 0.0026, a fifth of its distance from the Earth.
pub fn l2(mjd_utc: f64) -> [f64; 3] {
    let s = daily(mjd_utc + TT_UTC);
    std::array::from_fn(|k| s[3 + k] + 1.01007 * s[k])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaia_epoch() {
        // J2016.0 is JD 2457389.0.
        assert!((julian_year(2191.5) - 2016.0).abs() < 1e-9);
        let late = -86400.0 * (tcb_to_tdb(2500.0) - 2500.0);
        assert!((late - 19.4959).abs() < 1e-3, "{late}");
    }

    #[test]
    fn heliocentric_times() {
        let n = crate::sky::unit(4.160577, 24.101444);
        for utc in [58271.9433796, 60968.3] {
            let h = utc_to_heliocentric(utc, n);
            assert!((heliocentric_to_utc(h, n) - utc).abs() * 86400.0 < 1e-4);
            assert!((heliocentric_to_tdb(h, n) - (utc_to_tdb(utc, n))).abs() < 1e-12);
        }
        // An image that ZTF started at JD 2458271.943206 and exposed for 30 s. Its light curves say 58271.44046.
        assert!((utc_to_heliocentric(58271.443206 + 15.0 / 86400.0, n) - 58271.44046).abs() < 1.0 / 86400.0);
    }

    #[test]
    fn l2_lies_anti_solar_beyond_earth() {
        for mjd in [58000.0, 59500.0, 60500.0] {
            let s = daily(mjd + TT_UTC);
            let e = earth(mjd);
            let p = l2(mjd);
            let diff = [p[0] - e[0], p[1] - e[1], p[2] - e[2]];
            let dist = (diff[0] * diff[0] + diff[1] * diff[1] + diff[2] * diff[2]).sqrt();
            let sun_earth_dot = diff[0] * s[0] + diff[1] * s[1] + diff[2] * s[2];
            assert!((dist - 0.01007).abs() < 3e-4, "mjd={mjd} dist={dist}");
            assert!(sun_earth_dot > 0.0, "mjd={mjd} dot={sun_earth_dot}");
        }
    }
}
