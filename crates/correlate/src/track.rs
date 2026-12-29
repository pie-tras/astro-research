//! Adds up the dips along the predicted track of a known object.
//!
//! Most dips are too shallow to notice alone. With the track known, the stars and moments to look at are known too.
//! Each star gets the likelihood ratio between "hidden by a disc of this size on this track" and "not hidden", averaged
//! over the error of the star's place. The sum over stars is the score. Whether a score means anything is measured with
//! the same sum along tracks moved to the side, where the object never was.

use crate::orbit::{Orbit, Plane, V3, norm};
use crate::{AU_KM, MAS};
use rayon::prelude::*;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug)]
pub struct Exposure {
    /// Middle, TDB at the observer, days.
    pub time: f64,
    pub seconds: f64,
    /// Barycentric position, au. An error of 30 km moves an object at 42 au by a milliarcsecond.
    pub observer: V3,
}

#[derive(Clone, Copy, Debug)]
pub struct Star {
    pub id: i64,
    /// ICRS degrees, moved to the time of the observations.
    pub ra: f64,
    pub dec: f64,
    /// Error on one axis.
    pub sigma_mas: f64,
    /// Normal flux, in any unit that is the same for all stars.
    pub flux: f64,
    /// Share of the measured flux that is this star's own. A dip is at most this deep.
    pub fraction: f64,
}

/// One measurement of a star, relative to its normal flux.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub exposure: usize,
    pub flux: f64,
    pub error: f64,
}

#[derive(Clone, Debug)]
pub struct Options {
    /// Radii tried, km.
    pub radii_km: Vec<f64>,
    /// Largest error of the track on each axis, mas, and the step of the offsets tried.
    pub offset_mas: f64,
    pub step_mas: f64,
    /// Relative error of the assumed profile of the object's own light. It hides dips of stars fainter than the object.
    pub light_error: f64,
    /// Share of measurements with a false dip that has nothing to do with noise. This limits what one deep dip can prove:
    /// about 11 for the default, so a glitch on the track does not pass for the object.
    pub false_dips: f64,
    /// Side tracks used to measure how often chance does as well.
    pub controls: usize,
    /// Distance of the side tracks, arcsec. The nearest must be clear of the object's own light.
    pub control_near: f64,
    pub control_far: f64,
}

impl Default for Options {
    fn default() -> Self {
        let radii_km = (0..16).map(|i| 8.0 * 1.35f64.powi(i)).collect();
        Options { radii_km, offset_mas: 2.0, step_mas: 0.5, light_error: 0.02, false_dips: 1e-5, controls: 200, control_near: 0.6, control_far: 2.4 }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Crossing {
    /// Index of the star, and of the exposure.
    pub star: usize,
    pub exposure: usize,
    /// Fraction hidden: predicted for a star exactly at its catalogue place, and measured.
    pub predicted: f64,
    pub measured: f64,
    pub error: f64,
    /// From the star to the track at mid-exposure, mas, east and north.
    pub offset: [f64; 2],
    /// Log likelihood ratio of this star.
    pub gain: f64,
}

#[derive(Clone, Debug)]
pub struct Sum {
    /// Log likelihood ratio of the best radius and offset.
    pub score: f64,
    pub radius_km: f64,
    pub offset_mas: [f64; 2],
    /// Share of side tracks that did as well. Never below 1 / (controls + 1).
    pub chance: f64,
    /// Best scores of the side tracks, highest first.
    pub controls: Vec<f64>,
    /// Smallest and largest radius within a score of 2 of the best.
    pub radius_range: (f64, f64),
    /// The object's own flux, in the unit of `Star::flux`. The object adds it to the photometry of every star it passes, and next
    /// to a faint star it hides a shallow dip completely.
    pub own_flux: f64,
    pub crossings: Vec<Crossing>,
}

/// Fraction of an exposure during which a disc of radius `size` hides a star. `d` is the star's place relative to the
/// disc at mid-exposure, and `v` the disc's motion during the whole exposure.
pub fn hidden(d: [f64; 2], v: [f64; 2], size: f64) -> f64 {
    let vv = v[0] * v[0] + v[1] * v[1];
    let c = d[0] * d[0] + d[1] * d[1] - size * size;
    if vv < 1e-12 * size * size {
        return if c < 0.0 { 1.0 } else { 0.0 };
    }
    let b = d[0] * v[0] + d[1] * v[1];
    let q = b * b - vv * c;
    if q <= 0.0 {
        return 0.0;
    }
    let (m, h) = (b / vv, q.sqrt() / vv);
    ((m + h).min(0.5) - (m - h).max(-0.5)).max(0.0)
}

/// Share of a point source's light that ends up in the photometry of a star `arcsec` away. A smooth stand-in for Roman
/// F146 with an aperture of 0.33 arcsec.
pub fn glow(arcsec: f64) -> f64 {
    1.0 / (1.0 + (arcsec / 0.33).powi(6))
}

/// Places on the map by cell.
pub struct Grid {
    cell: f64,
    places: Vec<[f64; 2]>,
    cells: HashMap<(i64, i64), Vec<u32>>,
}

impl Grid {
    pub fn new(places: &[[f64; 2]], cell: f64) -> Grid {
        let mut cells: HashMap<_, Vec<u32>> = HashMap::new();
        for (i, p) in places.iter().enumerate() {
            cells.entry(((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64)).or_default().push(i as u32);
        }
        Grid { cell, places: places.to_vec(), cells }
    }
    pub fn near(&self, at: [f64; 2], radius: f64, mut f: impl FnMut(usize)) {
        let r = |k: usize| ((at[k] - radius) / self.cell).floor() as i64..=((at[k] + radius) / self.cell).floor() as i64;
        for i in r(0) {
            for j in r(1) {
                for &s in self.cells.get(&(i, j)).into_iter().flatten() {
                    let p = self.places[s as usize];
                    if (p[0] - at[0]).hypot(p[1] - at[1]) <= radius {
                        f(s as usize);
                    }
                }
            }
        }
    }
}

struct Pass {
    star: u32,
    exposure: u32,
    /// Star minus object at mid-exposure, and the object's motion during it.
    d: [f64; 2],
    v: [f64; 2],
    /// Radians per km of radius.
    scale: f64,
    /// Measured fraction hidden, and one over its variance.
    depth: f64,
    weight: f64,
    fraction: f64,
    sigma: f64,
    /// Log likelihood without the object, relative to noise alone: above zero if a glitch explains the point better.
    unhidden: f64,
}

/// See `Pass::unhidden`. A false dip has any depth from nothing to all of the light.
fn unhidden(depth: f64, weight: f64, rate: f64) -> f64 {
    if depth <= 0.0 {
        return 0.0;
    }
    let l = 0.5 * weight * depth * depth + (rate * (std::f64::consts::TAU / weight).sqrt()).ln();
    if l > 30.0 { l } else { l.exp().ln_1p() }
}

/// Places of a star that stand for its error: equal steps in both directions, weighted by a normal distribution.
fn spread() -> Vec<([f64; 2], f64)> {
    let mut out = Vec::new();
    for i in -4..=4 {
        for j in -4..=4 {
            let (x, y) = (0.6 * i as f64, 0.6 * j as f64);
            out.push(([x, y], (-0.5 * (x * x + y * y)).exp()));
        }
    }
    let total: f64 = out.iter().map(|p| p.1).sum();
    out.iter_mut().for_each(|p| p.1 /= total);
    out
}

struct Along<'a> {
    stars: &'a [Star],
    points: &'a [Vec<Point>],
    grid: Grid,
    /// Place, motion during the exposure, and radians per km, of the object in each exposure.
    path: Vec<([f64; 2], [f64; 2], f64)>,
    opt: &'a Options,
    nodes: Vec<([f64; 2], f64)>,
}

impl Along<'_> {
    /// Measurements of stars that the largest body on this track, moved by `shift`, could hide. `light` is the object's
    /// own flux, which is taken out.
    fn passes(&self, shift: [f64; 2], light: Option<f64>) -> Vec<Pass> {
        let mut out = Vec::new();
        let largest = self.opt.radii_km.iter().copied().fold(0.0, f64::max);
        let far_star = self.stars.iter().map(|s| s.sigma_mas).fold(0.0, f64::max);
        for (k, &(at, v, scale)) in self.path.iter().enumerate() {
            let at = [at[0] + shift[0], at[1] + shift[1]];
            let margin = largest * scale + 0.5 * v[0].hypot(v[1]) + 1.5 * self.opt.offset_mas * MAS;
            self.grid.near(at, margin + 3.4 * far_star * MAS, |s| {
                let star = &self.stars[s];
                let p = self.grid.places[s];
                let d = [p[0] - at[0], p[1] - at[1]];
                if d[0].hypot(d[1]) > margin + 3.4 * star.sigma_mas * MAS {
                    return;
                }
                let points = &self.points[s];
                let Ok(i) = points.binary_search_by_key(&k, |q| q.exposure) else { return };
                let q = &points[i];
                if !(q.flux.is_finite() && q.error > 0.0) {
                    return;
                }
                let own = light.map_or(0.0, |l| l * glow(d[0].hypot(d[1]) / MAS / 1e3) / star.flux);
                let (depth, weight) = (1.0 - q.flux + own, 1.0 / (q.error * q.error + (self.opt.light_error * own).powi(2)));
                out.push(Pass {
                    star: s as u32,
                    exposure: k as u32,
                    d,
                    v,
                    scale,
                    depth,
                    weight,
                    fraction: star.fraction,
                    sigma: star.sigma_mas * MAS,
                    unhidden: unhidden(depth, weight, self.opt.false_dips),
                });
            });
        }
        out.sort_by_key(|p| (p.star, p.exposure));
        out
    }

    /// Least-squares fit of the object's own light, from stars that it passed too far away to hide. Only passes well inside
    /// the aperture count: an error in the profile further out would turn into false dips of every star on the track, which
    /// the side tracks cannot show.
    fn light(&self) -> f64 {
        let arcsec = 1e3 * MAS;
        let largest = self.opt.radii_km.iter().copied().fold(0.0, f64::max);
        let (mut top, mut bottom) = (0.0, 0.0);
        for (k, &(at, v, scale)) in self.path.iter().enumerate() {
            let clear = largest * scale + v[0].hypot(v[1]) + 10.0 * MAS;
            self.grid.near(at, 0.15 * arcsec, |s| {
                let p = self.grid.places[s];
                let r = (p[0] - at[0]).hypot(p[1] - at[1]);
                let Ok(i) = self.points[s].binary_search_by_key(&k, |q| q.exposure) else { return };
                let q = &self.points[s][i];
                if r < clear || !(q.flux.is_finite() && q.error > 0.0) {
                    return;
                }
                let g = glow(r / arcsec) / self.stars[s].flux;
                top += (q.flux - 1.0) * g / (q.error * q.error);
                bottom += g * g / (q.error * q.error);
            });
        }
        if bottom > 0.0 { (top / bottom).max(0.0) } else { 0.0 }
    }

    /// Log likelihood ratio of the measurements of one star.
    fn gain(&self, passes: &[Pass], offset: [f64; 2], radius: f64) -> f64 {
        let sigma = passes[0].sigma;
        let reach = |p: &Pass| radius * p.scale + 0.5 * p.v[0].hypot(p.v[1]) + 3.4 * sigma;
        if passes.iter().all(|p| (p.d[0] - offset[0]).hypot(p.d[1] - offset[1]) > reach(p)) {
            return 0.0;
        }
        // Sums of exponentials, relative to the largest so that they do not overflow.
        let (mut top, mut total) = (f64::NEG_INFINITY, 0.0);
        for (at, w) in &self.nodes {
            let mut l = 0.0;
            for p in passes {
                let d = [p.d[0] - offset[0] + at[0] * sigma, p.d[1] - offset[1] + at[1] * sigma];
                let m = p.fraction * hidden(d, p.v, radius * p.scale);
                l += p.weight * m * (p.depth - 0.5 * m);
            }
            if l > top {
                total = total * (top - l).exp() + w;
                top = l;
            } else {
                total += w * (l - top).exp();
            }
        }
        top + total.ln() - passes.iter().map(|p| p.unhidden).sum::<f64>()
    }

    /// Best score over radii and offsets, with the profile over radius.
    fn best(&self, passes: &[Pass]) -> (f64, f64, [f64; 2], Vec<f64>) {
        let n = (self.opt.offset_mas / self.opt.step_mas).round() as i32;
        let groups: Vec<&[Pass]> = passes.chunk_by(|a, b| a.star == b.star).collect();
        let mut best = (f64::NEG_INFINITY, self.opt.radii_km[0], [0.0; 2]);
        let mut profile = vec![f64::NEG_INFINITY; self.opt.radii_km.len()];
        for i in -n..=n {
            for j in -n..=n {
                let offset = [i, j].map(|k| k as f64 * self.opt.step_mas * MAS);
                for (k, &radius) in self.opt.radii_km.iter().enumerate() {
                    let score: f64 = groups.iter().map(|g| self.gain(g, offset, radius)).sum();
                    profile[k] = profile[k].max(score);
                    if score > best.0 {
                        best = (score, radius, offset);
                    }
                }
            }
        }
        (best.0, best.1, best.2, profile)
    }
}

/// The measurements of one star with the object's own light taken out.
pub fn without_light(orbit: &Orbit, exposures: &[Exposure], star: &Star, points: &[Point], own_flux: f64) -> Vec<Point> {
    let plane = Plane::new(star.ra, star.dec);
    let clean = |p: &Point| {
        let e = &exposures[p.exposure];
        let [x, y] = plane.project(orbit.seen_from(e.observer, e.time));
        Point { flux: p.flux - own_flux * glow(x.hypot(y) / MAS / 1e3) / star.flux, ..*p }
    };
    points.iter().map(clean).collect()
}

/// Sums the dips of the stars on the track of `orbit`.
///
/// `points` holds, for each star, its measurements sorted by exposure. Only those near the track or a side track are used.
pub fn sum(orbit: &Orbit, exposures: &[Exposure], stars: &[Star], points: &[Vec<Point>], opt: &Options) -> Option<Sum> {
    assert_eq!(stars.len(), points.len());
    let middle = exposures.get(exposures.len() / 2)?;
    let (ra, dec) = crate::orbit::ra_dec(orbit.seen_from(middle.observer, middle.time));
    let plane = Plane::new(ra, dec);
    let places: Vec<[f64; 2]> = stars.iter().map(|s| plane.project(crate::orbit::direction(s.ra, s.dec))).collect();
    let seen: Vec<V3> = exposures.par_iter().map(|e| orbit.seen_from(e.observer, e.time)).collect();
    let at: Vec<[f64; 2]> = seen.iter().map(|&d| plane.project(d)).collect();
    let path = (0..exposures.len())
        .map(|i| {
            // Motion from the neighbouring exposure, which includes the observer's.
            let (a, b) = if i + 1 < exposures.len() { (i, i + 1) } else { (i.max(1) - 1, i) };
            let dt = (exposures[b].time - exposures[a].time).max(1e-9);
            let k = if a == b { 0.0 } else { exposures[i].seconds / 86400.0 / dt };
            (at[i], [(at[b][0] - at[a][0]) * k, (at[b][1] - at[a][1]) * k], 1.0 / AU_KM / norm(seen[i]))
        })
        .collect();
    let along = Along { stars, points, grid: Grid::new(&places, 1e3 * MAS), path, opt, nodes: spread() };
    let light = along.light();
    let passes = along.passes([0.0; 2], Some(light));
    let (score, radius_km, offset, profile) = along.best(&passes);
    let mut controls: Vec<f64> = (0..opt.controls)
        .into_par_iter()
        .map(|i| {
            // Spread evenly in area over a ring.
            let q = (i as f64 + 0.5) / opt.controls as f64;
            let r = (opt.control_near.powi(2) * (1.0 - q) + opt.control_far.powi(2) * q).sqrt() * 1e3 * MAS;
            let a = i as f64 * 2.399_963_229_728_653;
            along.best(&along.passes([r * a.cos(), r * a.sin()], None)).0
        })
        .collect();
    controls.sort_by(|a, b| b.total_cmp(a));
    let chance = (1 + controls.iter().filter(|c| **c >= score).count()) as f64 / (opt.controls + 1) as f64;
    let within = |r: &&(f64, f64)| r.1 >= score - 2.0;
    let radii: Vec<(f64, f64)> = opt.radii_km.iter().copied().zip(profile).collect();
    let radius_range = (radii.iter().find(within)?.0, radii.iter().rev().find(within)?.0);
    let mut crossings = Vec::new();
    for g in passes.chunk_by(|a, b| a.star == b.star) {
        let gain = along.gain(g, offset, radius_km);
        for p in g {
            let d = [p.d[0] - offset[0], p.d[1] - offset[1]];
            let predicted = p.fraction * hidden(d, p.v, radius_km * p.scale);
            if predicted > 0.0 || gain.abs() > 0.5 {
                crossings.push(Crossing {
                    star: p.star as usize,
                    exposure: p.exposure as usize,
                    predicted,
                    measured: p.depth,
                    error: p.weight.powf(-0.5),
                    offset: d.map(|v| v / MAS),
                    gain,
                });
            }
        }
    }
    crossings.sort_by_key(|c| c.exposure);
    Some(Sum { score, radius_km, offset_mas: offset.map(|v| v / MAS), chance, controls, radius_range, own_flux: light, crossings })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hidden_fraction() {
        // A disc of radius 1 that moves by 10: a central crossing takes 2 / 10 of the exposure.
        assert!((hidden([0.0, 0.0], [10.0, 0.0], 1.0) - 0.2).abs() < 1e-12);
        assert!((hidden([0.0, 0.6], [10.0, 0.0], 1.0) - 0.16).abs() < 1e-12);
        assert_eq!(hidden([0.0, 1.1], [10.0, 0.0], 1.0), 0.0);
        // Half of the crossing falls after the exposure.
        assert!((hidden([5.0, 0.0], [10.0, 0.0], 1.0) - 0.1).abs() < 1e-12);
        assert_eq!(hidden([0.5, 0.0], [0.0, 0.0], 1.0), 1.0);
        assert_eq!(hidden([0.1, 0.0], [0.2, 0.0], 1.0), 1.0);
    }
}
