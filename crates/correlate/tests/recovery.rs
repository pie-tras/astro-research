//! Finds made-up objects among made-up noise, and does not find them when they are not there.

use correlate::link::{self, Sighting, link};
use correlate::orbit::{Plane, norm};
use correlate::rng::Rng;
use correlate::track::{self, sum};
use correlate::{MAS, sim};

#[test]
fn links_the_dips_of_one_body() {
    let mut rng = Rng::new(3);
    let t = sim::season_middle();
    let noise = sim::noise(&mut rng, t, 72.0, 1.3, 5000, 1_000_000);
    let mut checked = 0;
    for _ in 0..8 {
        let orbit = sim::orbit(&mut rng, t, 300.0);
        let mut s = sim::dips(&mut rng, &orbit, 1500.0, 72.0, 5.0, 0);
        let n = s.len();
        if n < 6 {
            continue;
        }
        checked += 1;
        s.extend(&noise);
        let groups = link(&s, &Default::default());
        let g = groups.first().expect("no group");
        assert!(g.members.iter().all(|&i| i < n), "a false dip was linked");
        assert!(g.members.len() * 10 >= n * 9, "{} of {n}", g.members.len());
        let found = g.orbit.at(orbit.time);
        assert!((norm(found.r) / norm(orbit.r) - 1.0).abs() < 0.01, "distance {} not {}", norm(found.r), norm(orbit.r));
    }
    assert!(checked >= 4);
    assert!(link(&noise, &Default::default()).is_empty());
}

/// Two detections on each of eight nights, good to 60 mas, as a ground survey gives.
#[test]
fn links_moving_detections_over_nights() {
    let mut rng = Rng::new(4);
    let t = sim::season_middle();
    let plane = Plane::new(sim::FIELD.0, sim::FIELD.1);
    let nights = [-20.0, -17.0, -13.0, -8.0, -3.0, 2.0, 9.0, 15.0];
    let times: Vec<f64> = nights.iter().flat_map(|n| [t + n, t + n + 0.03]).collect();
    let sighting = |time: f64, xy: [f64; 2]| {
        let (ra, dec) = plane.ra_dec(xy);
        Sighting { time, ra, dec, sigma_mas: 60.0, observer: sim::earth(time), source: None }
    };
    let mut s = Vec::new();
    let orbits: Vec<_> = [35.0, 45.0, 80.0].iter().map(|&au| sim::orbit(&mut rng, t, au)).collect();
    for o in &orbits {
        for &time in &times {
            let xy = plane.project(o.seen_from(sim::earth(time), time)).map(|v| v + 60.0 * MAS * rng.normal());
            s.push(sighting(time, xy));
        }
    }
    let real = s.len();
    for _ in 0..3000 {
        let xy = [rng.between(-0.011, 0.011), rng.between(-0.011, 0.011)];
        s.push(sighting(times[rng.below(times.len())], xy));
    }
    let opt = link::Options { min_members: 8, ..Default::default() };
    let groups = link(&s, &opt);
    for (k, _) in orbits.iter().enumerate() {
        let own = |i: &&usize| **i < real && **i / times.len() == k;
        let best = groups.iter().map(|g| (g.members.iter().filter(own).count(), g.members.len())).max().unwrap();
        assert!(best.0 >= 14 && best.1 - best.0 <= 1, "object {k}: {best:?}");
    }
    assert_eq!(groups.len(), orbits.len());
}

#[test]
fn sums_the_dips_of_a_known_body() {
    let opt = track::Options { controls: 40, ..Default::default() };
    let mut rng = Rng::new(1000);
    let orbit = sim::orbit(&mut rng, sim::season_middle(), 42.0);
    let s = sim::season(&mut rng, orbit, 100.0, 40.0, 3.0, 0.3, Some(1.0));
    let r = sum(&orbit, &s.exposures, &s.stars, &s.points, &opt).unwrap();
    assert!(r.score > r.controls[0] + 10.0 && r.chance < 0.03, "{} against {}", r.score, r.controls[0]);
    assert!((r.radius_km / 100.0).ln().abs() < 0.35, "{}", r.radius_km);
    // The same stars, with every dip taken out.
    let mut points = s.points.clone();
    for &(star, k, hidden) in &s.truth {
        points[star].iter_mut().filter(|p| p.exposure == k).for_each(|p| p.flux += hidden);
    }
    let r = sum(&orbit, &s.exposures, &s.stars, &points, &opt).unwrap();
    assert!(r.score < 6.0, "found a body that is not there: {}", r.score);
    // One deep glitch on the track is not a detection either.
    let &(star, k, _) = s.truth.first().unwrap();
    points[star].iter_mut().filter(|p| p.exposure == k).for_each(|p| p.flux = 0.0);
    let r = sum(&orbit, &s.exposures, &s.stars, &points, &opt).unwrap();
    assert!(r.score < 15.0, "one glitch scored {}", r.score);
}
