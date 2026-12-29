//! Made-up surveys with known answers.
//!
//! Star counts and noise follow Penny et al. (2019) for the Roman bulge field, as in the detection study. Dips have
//! sharp edges: diffraction (about 2 km at 42 au) and the size of the star are left out, which is fair above about 20 km.

use crate::link::Sighting;
use crate::orbit::{GM, Orbit, Plane, V3, add, dot, norm, sub, unit};
use crate::rng::Rng;
use crate::track::{Exposure, Point, Star};
use crate::{AU_KM, MAS};

/// Middle of the simulated bulge field.
pub const FIELD: (f64, f64) = (268.5, -28.7);
/// Seconds of exposure, and days between exposures.
pub const EXPOSURE: f64 = 66.0;
pub const CADENCE: f64 = 12.1 / 1440.0;

/// Barycentric Earth on a circle in the ecliptic. Only for simulations, where it is exact by definition.
pub fn earth(t: f64) -> V3 {
    let l = (t * 360.0 / 365.256_36).to_radians();
    let (s, c) = 23.439_291_1f64.to_radians().sin_cos();
    [l.cos(), l.sin() * c, l.sin() * s]
}

/// Near the second Lagrange point, on a wide loop of half a year.
pub fn roman(t: f64) -> V3 {
    let e = earth(t);
    let phase = t * std::f64::consts::TAU / 178.0;
    let (s, c) = 23.439_291_1f64.to_radians().sin_cos();
    let up = [0.0, -s, c];
    let side = [e[1] * up[2] - e[2] * up[1], e[2] * up[0] - e[0] * up[2], e[0] * up[1] - e[1] * up[0]];
    add(add(add(e, 0.01, unit(e)), 0.004 * phase.cos(), side), 0.003 * phase.sin(), up)
}

/// Middle of a 72-day season, when the field is 90 degrees from the Sun.
pub fn season_middle() -> f64 {
    let f = crate::orbit::direction(FIELD.0, FIELD.1);
    // The Sun is opposite the Earth. Take the crossing in spring, on the way to opposition.
    (0..36525).map(|i| i as f64 * 0.01).find(|&t| dot(earth(t), f) < 0.0 && dot(earth(t + 0.01), f) >= 0.0).unwrap()
}

pub fn exposures(middle: f64, days: f64) -> Vec<Exposure> {
    let n = (days / CADENCE) as usize;
    (0..n)
        .map(|i| {
            let time = middle - 0.5 * days + i as f64 * CADENCE;
            Exposure { time, seconds: EXPOSURE, observer: roman(time) }
        })
        .collect()
}

/// A bound orbit that crosses the field at `time`, `distance` au from the Sun, with a tilt and eccentricity typical of the Kuiper Belt.
pub fn orbit(rng: &mut Rng, time: f64, distance: f64) -> Orbit {
    let plane = Plane::new(FIELD.0 + rng.between(-0.4, 0.4), FIELD.1 + rng.between(-0.4, 0.4));
    // Far enough along the line of sight to be that far from the Sun.
    let e = roman(time);
    let b = dot(e, plane.centre);
    let along = -b + (b * b - dot(e, e) + distance * distance).sqrt();
    let r = add(e, along, plane.centre);
    let (s, c) = 23.439_291_1f64.to_radians().sin_cos();
    let pole = [0.0, -s, c];
    let out = unit(r);
    let east = unit([pole[1] * out[2] - pole[2] * out[1], pole[2] * out[0] - pole[0] * out[2], pole[0] * out[1] - pole[1] * out[0]]);
    let up = unit(sub(pole, out.map(|x| x * dot(pole, out))));
    let circular = (GM / norm(r)).sqrt();
    let (tilt, speed, radial) = ((8.0 * rng.normal()).to_radians(), rng.between(0.9, 1.1), rng.between(-0.12, 0.12));
    let mut v = east.map(|x| x * circular * speed * tilt.cos());
    v = add(v, circular * speed * tilt.sin(), up);
    v = add(v, circular * radial, out);
    Orbit { time, r, v }
}

/// Stars per square arcsecond brighter than each magnitude.
const COUNTS: [(f64, f64); 6] = [(15.0, 0.3), (17.0, 1.4), (19.0, 5.8), (21.0, 38.0), (23.0, 110.0), (25.0, 240.0)];
const PER_ARCSEC2: f64 = 1e6 / 1.96 / 3600.0 / 3600.0;
pub const DENSITY: f64 = 240.0 * PER_ARCSEC2;

/// Magnitude of a random star brighter than 25.
pub fn magnitude(rng: &mut Rng) -> f64 {
    let n = rng.uniform() * COUNTS[5].1;
    if n < COUNTS[0].1 {
        return (15.0 + (n.max(1e-6) / COUNTS[0].1).log10() / 0.33).max(12.0);
    }
    let k = COUNTS.windows(2).position(|w| n <= w[1].1).unwrap_or(4);
    let ((m0, n0), (m1, n1)) = (COUNTS[k], COUNTS[k + 1]);
    m0 + (m1 - m0) * (n / n0).ln() / (n1 / n0).ln()
}

/// Electrons in one exposure.
pub fn electrons(mag: f64) -> f64 {
    10f64.powf(0.4 * (27.615 - mag)) * EXPOSURE
}

/// Relative error of one exposure of a star.
pub fn relative_error(mag: f64) -> f64 {
    let (s, anchor) = (electrons(mag), electrons(21.15));
    let background = (0.01 * anchor).powi(2) - anchor;
    (s + background + (1e-3 * s).powi(2)).sqrt() / s
}

/// Magnitude in F146 of a body with 10% reflectivity.
pub fn body_magnitude(diameter_km: f64, distance: f64) -> f64 {
    5.0 * (1329.0 / (diameter_km * 0.1f64.sqrt())).log10() + 10.0 * distance.log10() - 1.0
}

/// Everything near the track of one body during one season.
pub struct Season {
    pub orbit: Orbit,
    pub radius_km: f64,
    pub exposures: Vec<Exposure>,
    pub stars: Vec<Star>,
    /// Measurements of each star in the exposures in which the body came near, or in which a control track did.
    pub points: Vec<Vec<Point>>,
    /// Fraction of an exposure hidden, for each star and exposure where that is above zero.
    pub truth: Vec<(usize, usize, f64)>,
}

/// Simulates stars within `strip` arcsec of the track, with all their exposures within `near` arcsec of it.
///
/// `star_error` is the error of the catalogue positions in mas. `glow` adds the body's own light, with a profile this many
/// times as wide as the one the search assumes.
pub fn season(rng: &mut Rng, orbit: Orbit, radius_km: f64, days: f64, strip: f64, star_error: f64, glow: Option<f64>) -> Season {
    let exposures = exposures(orbit.time, days);
    let plane = Plane::new(FIELD.0, FIELD.1);
    let arcsec = 1e3 * MAS;
    let seen: Vec<V3> = exposures.iter().map(|e| orbit.seen_from(e.observer, e.time)).collect();
    let place: Vec<[f64; 2]> = seen.iter().map(|&d| plane.project(d)).collect();
    // Fill cells of one arcsec that come within the strip.
    let mut cells = std::collections::BTreeSet::new();
    let reach = strip.ceil() as i64;
    for p in &place {
        let (i, j) = ((p[0] / arcsec).floor() as i64, (p[1] / arcsec).floor() as i64);
        if !cells.contains(&(i, j, true)) {
            cells.insert((i, j, true));
            (-reach..=reach).for_each(|a| (-reach..=reach).for_each(|b| {
                cells.insert((i + a, j + b, false));
            }));
        }
    }
    let mut truth_xy = Vec::new();
    let mut stars = Vec::new();
    for &(i, j, _) in cells.iter().filter(|c| !c.2) {
        for _ in 0..rng.poisson(DENSITY) {
            let xy = [(i as f64 + rng.uniform()) * arcsec, (j as f64 + rng.uniform()) * arcsec];
            let shown = xy.map(|v| v + star_error * MAS * rng.normal());
            let (ra, dec) = plane.ra_dec(shown);
            let mag = magnitude(rng);
            truth_xy.push((xy, mag));
            stars.push(Star { id: stars.len() as i64, ra, dec, sigma_mas: star_error, flux: electrons(mag), fraction: 1.0 });
        }
    }
    let grid = crate::track::Grid::new(&truth_xy.iter().map(|s| s.0).collect::<Vec<_>>(), arcsec);
    let mut points = vec![Vec::new(); stars.len()];
    let mut truth = Vec::new();
    let body = electrons(body_magnitude(2.0 * radius_km, norm(orbit.r)));
    for (k, e) in exposures.iter().enumerate() {
        let half = 0.5 * e.seconds / 86400.0;
        let v = {
            let (a, b) = (plane.project(orbit.seen_from(roman(e.time - half), e.time - half)), plane.project(orbit.seen_from(roman(e.time + half), e.time + half)));
            [b[0] - a[0], b[1] - a[1]]
        };
        let size = radius_km / AU_KM / norm(seen[k]);
        grid.near(place[k], strip * arcsec, |s| {
            let (xy, mag) = truth_xy[s];
            let d = [xy[0] - place[k][0], xy[1] - place[k][1]];
            let hidden = crate::track::hidden(d, v, size);
            if hidden > 0.0 {
                truth.push((s, k, hidden));
            }
            let r = d[0].hypot(d[1]) / arcsec;
            let light = glow.map_or(0.0, |w| body / electrons(mag) * crate::track::glow(r / w));
            let sigma = relative_error(mag);
            points[s].push(Point { exposure: k, flux: 1.0 - hidden + light + sigma * rng.normal(), error: sigma });
        });
    }
    Season { orbit, radius_km, exposures, stars, points, truth }
}

/// Error of a dip's place: the body's radius and its motion during the exposure, spread evenly.
fn dip_sigma(radius: f64, motion: f64) -> f64 {
    (radius * radius / 4.0 + motion * motion / 12.0).sqrt() / MAS
}

/// Clear dips of one body in one season: only the stars it crosses are made.
pub fn dips(rng: &mut Rng, orbit: &Orbit, radius_km: f64, days: f64, threshold: f64, first_id: i64) -> Vec<Sighting> {
    let plane = Plane::new(FIELD.0, FIELD.1);
    let mut out = Vec::new();
    let half = 0.5 * EXPOSURE / 86400.0;
    for e in exposures(orbit.time, days) {
        let seen = orbit.seen_from(e.observer, e.time);
        let at = plane.project(seen);
        let (a, b) = (plane.project(orbit.seen_from(roman(e.time - half), e.time - half)), plane.project(orbit.seen_from(roman(e.time + half), e.time + half)));
        let v = [b[0] - a[0], b[1] - a[1]];
        let size = radius_km / AU_KM / norm(seen);
        // Stars in a box that holds the whole path of this exposure.
        let reach = size + 0.5 * v[0].hypot(v[1]);
        let area = (2.0 * reach / MAS / 1e3).powi(2);
        for _ in 0..rng.poisson(area * DENSITY) {
            let d = [rng.between(-reach, reach), rng.between(-reach, reach)];
            let hidden = crate::track::hidden(d, v, size);
            let mag = magnitude(rng);
            let body = electrons(body_magnitude(2.0 * radius_km, norm(orbit.r)));
            let sigma = (relative_error(mag).powi(2) + body / electrons(mag).powi(2)).sqrt();
            // The body's own light falls into the same aperture and fills the dip up, or turns it into a brightening.
            if hidden - body / electrons(mag) + sigma * rng.normal() < threshold * sigma {
                continue;
            }
            let (ra, dec) = plane.ra_dec([at[0] + d[0], at[1] + d[1]]);
            let id = first_id + out.len() as i64;
            out.push(Sighting { time: e.time, ra, dec, sigma_mas: dip_sigma(size, v[0].hypot(v[1])).max(2.0), observer: e.observer, source: Some(id) });
        }
    }
    out
}

/// False dips spread evenly over a square field and a season.
pub fn noise(rng: &mut Rng, middle: f64, days: f64, side_deg: f64, count: usize, first_id: i64) -> Vec<Sighting> {
    let plane = Plane::new(FIELD.0, FIELD.1);
    let half = 0.5 * side_deg.to_radians();
    let n = (days / CADENCE) as usize;
    (0..count)
        .map(|i| {
            let time = middle - 0.5 * days + rng.below(n) as f64 * CADENCE;
            let (ra, dec) = plane.ra_dec([rng.between(-half, half), rng.between(-half, half)]);
            Sighting { time, ra, dec, sigma_mas: 3.0, observer: roman(time), source: Some(first_id + i as i64) }
        })
        .collect()
}
