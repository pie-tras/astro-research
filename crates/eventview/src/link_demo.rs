//! Simulated groups for `--demo`, made with the real searches of the `correlate` crate.

use crate::links::{Curve, CurvePoint, Detail, Link, LinkSource, Member};
use anyhow::Result;
use correlate::lens::{self, SiteFit, Source, Truth, Value};
use correlate::link::{self, Sighting};
use correlate::orbit::{self, Orbit, Plane, norm, sub};
use correlate::rng::Rng;
use correlate::sim::{self, Season};
use correlate::track::{self, Exposure};
use correlate::MAS;

/// Simulated times are days into an arbitrary year.
const MJD: f64 = 61200.0;

pub struct Demo {
    links: Vec<Link>,
    details: Vec<Detail>,
}

impl Default for Demo {
    fn default() -> Self {
        Self::new()
    }
}

impl LinkSource for Demo {
    fn links(&self) -> &[Link] {
        &self.links
    }
    fn detail(&self, link: usize) -> Result<Detail> {
        Ok(self.details[link].clone())
    }
}

fn fact(name: &str, value: String) -> (String, String) {
    (name.into(), value)
}

fn range(v: Value, unit: &str) -> String {
    let digits = if v.mid.abs() >= 100.0 { 0 } else if v.mid.abs() >= 1.0 { 1 } else { 3 };
    format!("{:.digits$} ({:.digits$} to {:.digits$}) {unit}", v.mid, v.low, v.high)
}

pub(crate) fn path(o: &Orbit, exposures: &[Exposure], origin: f64) -> Vec<[f64; 3]> {
    exposures
        .iter()
        .step_by((exposures.len() / 400).max(1))
        .map(|e| {
            let (ra, dec) = orbit::ra_dec(o.seen_from(e.observer, e.time));
            [origin + e.time, ra, dec]
        })
        .collect()
}

/// Two hours of one star's light curve on each side of an exposure, with the object's own light taken out.
fn curve(own_flux: f64, s: &Season, star: usize, exposure: usize, model: impl Fn(usize) -> f64) -> Curve {
    let near = |k: usize| k.abs_diff(exposure) <= 10;
    let clean = track::without_light(&s.orbit, &s.exposures, &s.stars[star], &s.points[star], own_flux);
    let points = clean.iter().filter(|p| near(p.exposure));
    let (lo, hi) = (exposure.saturating_sub(10), (exposure + 10).min(s.exposures.len() - 1));
    Curve {
        name: format!("Star {}", s.stars[star].id),
        points: points
            .map(|p| CurvePoint { mjd: MJD + s.exposures[p.exposure].time, flux: p.flux, flux_err: p.error, member: p.exposure == exposure })
            .collect(),
        model: (lo..=hi).map(|k| [MJD + s.exposures[k].time, model(k)]).collect(),
    }
}

impl Demo {
    pub fn new() -> Self {
        let mut demo = Demo { links: Vec::new(), details: Vec::new() };
        demo.unknown_orbit();
        demo.known_track();
        demo.two_sites();
        demo
    }

    fn push(&mut self, kind: &str, score: f64, expected_false: Option<f64>, detail: Detail) {
        let id = format!("SIM-L{}", self.links.len() + 1);
        self.links.push(Link { id, kind: kind.into(), members: detail.members.len(), score, expected_false });
        self.details.push(detail);
    }

    fn unknown_orbit(&mut self) {
        let mut rng = Rng::new(31);
        let t = sim::season_middle();
        let s = {
            // Far away, so that its own light does not fill up the dips.
            let o = sim::orbit(&mut rng, t, 300.0);
            sim::season(&mut rng, o, 1500.0, 72.0, 1.0, 0.3, Some(1.0))
        };
        let own = sim::electrons(sim::body_magnitude(3000.0, 300.0));
        let mut sightings = Vec::new();
        let mut origin = Vec::new();
        for (star, points) in s.points.iter().enumerate() {
            for p in points.iter().filter(|p| 1.0 - p.flux > 5.0 * p.error) {
                let e = &s.exposures[p.exposure];
                let (ra, dec) = (s.stars[star].ra, s.stars[star].dec);
                sightings.push(Sighting { time: e.time, ra, dec, sigma_mas: 4.0, observer: e.observer, source: Some(star as i64) });
                origin.push((star, p.exposure));
            }
        }
        sightings.extend(sim::noise(&mut rng, t, 72.0, 1.3, 5000, 1_000_000));
        let opt = link::Options { min_members: 5, ..Default::default() };
        let rounds = 20;
        let chance = link::chance_scores(&sightings, &opt, rounds, 7);
        for g in link::link(&sightings, &opt) {
            let mut d = Detail { path: path(&g.orbit, &s.exposures, MJD), ..Default::default() };
            for (&i, r) in g.members.iter().zip(&g.residuals) {
                let v = &sightings[i];
                let place = origin.get(i).copied();
                d.members.push(Member {
                    name: place.map_or("False dip".into(), |(star, _)| format!("Star {star}")),
                    mjd: MJD + v.time,
                    ra: v.ra,
                    dec: v.dec,
                    residual: Some(*r),
                distance: None,
                    sigma: Some(v.sigma_mas),
                    curve: place.map(|_| d.curves.len()),
                    event: None,
                });
                if let Some((star, k)) = place {
                    let depth = s.truth.iter().find(|t| (t.0, t.1) == (star, k)).map_or(0.0, |t| t.2);
                    d.curves.push(curve(own, &s, star, k, |e| if e == k { 1.0 - depth } else { 1.0 }));
                }
            }
            let (a, e, tilt) = g.orbit.shape();
            d.facts = vec![
                fact("Distance from the Sun", format!("{:.1} au", norm(g.orbit.r))),
                fact("Orbit", format!("a {a:.1} au, e {e:.2}, tilt {tilt:.1}°")),
                fact("Fit", format!("chi² {:.1} for {} free", g.chi2, 2 * g.members.len() as i64 - 6)),
                fact("Searched", format!("{} dips", sightings.len())),
                fact("Light curves", "without the object's own light".into()),
            ];
            self.push("Unknown orbit", g.score, Some(link::expected_false(g.score, &chance, rounds)), d);
        }
    }

    fn known_track(&mut self) {
        let mut rng = Rng::new(1002);
        let o = sim::orbit(&mut rng, sim::season_middle(), 42.0);
        let s = sim::season(&mut rng, o, 60.0, 72.0, 3.0, 0.3, Some(1.0));
        let opt = track::Options { controls: 40, ..Default::default() };
        let Some(r) = track::sum(&o, &s.exposures, &s.stars, &s.points, &opt) else { return };
        let mut d = Detail { path: path(&o, &s.exposures, MJD), ..Default::default() };
        for c in r.crossings.iter().filter(|c| c.predicted > 0.0) {
            let star = &s.stars[c.star];
            d.members.push(Member {
                name: format!("Star {}", star.id),
                mjd: MJD + s.exposures[c.exposure].time,
                ra: star.ra,
                dec: star.dec,
                residual: Some(c.offset),
                distance: None,
                sigma: Some(r.radius_km / correlate::AU_KM / norm(o.r) / MAS),
                curve: Some(d.curves.len()),
                event: None,
            });
            d.curves.push(curve(r.own_flux, &s, c.star, c.exposure, |e| if e == c.exposure { 1.0 - c.predicted } else { 1.0 }));
        }
        d.facts = vec![
            fact("Diameter", format!("{:.0} km ({:.0} to {:.0})", 2.0 * r.radius_km, 2.0 * r.radius_range.0, 2.0 * r.radius_range.1)),
            fact("Side tracks as good", format!("{} of {}", r.controls.iter().filter(|c| **c >= r.score).count(), r.controls.len())),
            fact("Best side track", format!("{:.1}", r.controls[0])),
            fact("Light curves", "without the object's own light".into()),
        ];
        self.push("Known track", r.score, Some(r.chance), d);
    }

    fn two_sites(&mut self) {
        let mut rng = Rng::new(9);
        let source = Source { ra: sim::FIELD.0, dec: sim::FIELD.1, radius_uas: Some((0.9, 0.05)), distance_kpc: 8.0 };
        let truth = Truth { mass_jupiter: 0.3, distance_kpc: 3.0, motion: 6.0, angle: 0.7, u0: 0.12, t0: sim::season_middle() };
        let (ring, _, _) = truth.ring(&source);
        let rho = 0.9e-3 / ring;
        let step = sub(sim::roman(truth.t0), sim::earth(truth.t0));
        let mut d = Detail { overlay: true, ..Default::default() };
        let mut fits = Vec::new();
        // An observatory on the ground sees the field for a third of the day.
        for (name, offset, sigma, every, night) in [("Earth", [0.0; 3], 0.02, 15.0 / 1440.0, true), ("Roman", step, 0.006, sim::CADENCE, false)] {
            let (t0, te, u0) = truth.seen(&source, offset);
            let bright = |t: f64| {
                let u = u0.hypot((t - t0) / te);
                (u * u + 2.0) / (u * (u * u + 4.0).sqrt())
            };
            let at = |i: i32| truth.t0 + i as f64 * every;
            let n = (1.6 / every) as i32;
            let points = (-n..=n).map(at).filter(|t| !night || ((t - truth.t0 + 0.12).rem_euclid(1.0)) < 0.4);
            let points: Vec<CurvePoint> = points
                .map(|t| CurvePoint { mjd: MJD + t, flux: bright(t) + sigma * rng.normal(), flux_err: sigma, member: ((t - t0) / te).abs() < 1.0 })
                .collect();
            let fine = |i: i32| truth.t0 + i as f64 * 3.2 / 600.0;
            let model = (-300..=300).map(|i| [MJD + fine(i), bright(fine(i))]).collect();
            // Typical errors for this noise; the simulated curve itself is not fitted here.
            let errors = [0.1 * sigma, 0.4 * sigma, 0.2 * sigma, 0.5 * sigma * rho];
            let mut cov = [[0.0; 4]; 4];
            (0..4).for_each(|i| cov[i][i] = errors[i] * errors[i]);
            fits.push(SiteFit { t0: t0 + errors[0] * rng.normal(), te: te + errors[1] * rng.normal(), u0: u0.abs(), rho: Some(rho), cov });
            d.members.push(Member {
                name: name.into(),
                mjd: MJD + t0,
                ra: source.ra,
                dec: source.dec,
                residual: None,
                distance: None,
                sigma: None,
                curve: Some(d.curves.len()),
                event: None,
            });
            d.curves.push(Curve { name: name.into(), points, model });
        }
        let Some(p) = lens::compare(&fits[0], &fits[1], step, &source) else { return };
        d.facts.push(fact("Time shift", range(Value { mid: p.shift.mid * 24.0, low: p.shift.low * 24.0, high: p.shift.high * 24.0 }, "h")));
        for s in &p.solutions {
            let side = if s.same_side { "Same side" } else { "Opposite sides" };
            if let (Some(m), Some(k)) = (s.mass_jupiter, s.distance_kpc) {
                d.facts.push(fact(side, format!("{}, {}", range(m, "Jupiter masses"), range(k, "kpc"))));
            }
        }
        d.facts.push(fact("Fit", format!("chi² {:.1} for {} shared values", p.chi2, p.shared)));
        self.push("Lens from two places", f64::NAN, None, d);
    }
}

/// Middle of the members, to centre the map.
pub(crate) fn map_plane(members: &[Member], path: &[[f64; 3]]) -> Plane {
    let mut sum = [0.0; 3];
    let places = path.iter().map(|p| (p[1], p[2])).chain(members.iter().map(|m| (m.ra, m.dec)));
    for (ra, dec) in places {
        let d = orbit::direction(ra, dec);
        (0..3).for_each(|i| sum[i] += d[i]);
    }
    let (ra, dec) = orbit::ra_dec(sum);
    Plane::new(ra, dec)
}
