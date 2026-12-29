//! From two telescopes' light curves in a store, through the microlensing search, to the mass of the planet.

use correlate::lens::{Source, Truth};
use correlate::rng::Rng;
use gaiaphot::{lens, lens_events};
use photdata::column::*;
use photdata::schema::Table;
use photdata::store::{Origin, Store};

const PLANET: i64 = 5;
const FLAT: i64 = 6;

#[test]
fn weighs_a_planet_seen_by_two_telescopes() {
    weigh("tables", 6000.0, [("one", [0.0, 0.0, 0.0]), ("two", [0.004, 0.009, 0.002])], true);
}

/// Neither Gaia's tables nor those of a survey on the ground say where the telescope was.
#[test]
fn weighs_a_planet_seen_by_gaia_and_from_the_ground() {
    let t0 = 2774.0;
    let [earth, gaia] = ["rome", "gaia_dr4"].map(|set| correlate::observer::position(set, t0).unwrap());
    weigh("built-in", t0, [("rome", [0.0; 3]), ("gaia_dr4", correlate::orbit::sub(gaia, earth))], false);
}

/// `sites` are the datasets and their places relative to the point for which the planet's path is given, au.
/// `placed` tells whether the exposures hold them.
fn weigh(name: &str, t0: f64, sites: [(&str, [f64; 3]); 2], placed: bool) {
    let root = std::env::temp_dir().join(format!("lens-pair-{name}-{}", std::process::id()));
    let store = Store::new(&root);
    let sky = Source { ra: 268.0, dec: -29.0, radius_uas: Some((0.6, 0.03)), distance_kpc: 8.0 };
    let truth = Truth { mass_jupiter: 0.3, distance_kpc: 4.0, motion: 6.0, angle: 1.0, u0: 0.015, t0 };
    let rho = 0.6e-3 / truth.ring(&sky).0;
    let mut rng = Rng::new(3);
    for (set, place) in sites {
        let o = Origin { dataset: set.into(), section: "a".into(), software: "test".into(), more: vec![] };
        let (peak, te, u0) = truth.seen(&sky, place);
        let time: Vec<f64> = (0..1500).map(|i| t0 - 6.3 + f64::from(i) * 0.0084).collect();
        let n = time.len();
        // The planet's errors are quoted at half their size, which the search has to notice.
        let planet: Vec<f64> = time.iter().map(|t| 40.0 + 60.0 * lens::magnification(u0.hypot((t - peak) / te), rho, 0.0) + 0.2 * rng.normal()).collect();
        let flat: Vec<f64> = (0..n).map(|_| 50.0 + 0.1 * rng.normal()).collect();
        // One glaring value that is flagged, so it must not count.
        let flux = |i: usize| if i == 10 { 1e4 } else if i < n { planet[i] } else { flat[i - n] };
        store.write(Table::Measurements, &o, &Table::Measurements.batch(vec![
            ("dataset", same(set, 2 * n)),
            ("source_id", i64s((0..2 * n).map(|i| if i < n { PLANET } else { FLAT }))),
            ("band", same("W", 2 * n)),
            ("time", f64s((0..2 * n).map(|i| time[i % n]))),
            ("flux", f64s((0..2 * n).map(flux))),
            ("flux_err", f64s(vec![0.1; 2 * n])),
            ("flag", i32s((0..2 * n).map(|i| i32::from(i == 10)))),
        ]).unwrap()).unwrap();
        store.write(Table::Sources, &o, &Table::Sources.batch(vec![
            ("dataset", same(set, 2)),
            ("band", same("W", 2)),
            ("source_id", i64s([PLANET, FLAT])),
            ("healpix29", i64s([1, 2])),
            ("ra", f64s([sky.ra, sky.ra + 0.1])),
            ("dec", f64s([sky.dec; 2])),
            ("epoch", f64s([2026.0; 2])),
        ]).unwrap()).unwrap();
        let at = |i: usize| if placed { place[i] } else { f64::NAN };
        store.write(Table::Exposures, &o, &Table::Exposures.batch(vec![
            ("exposure_id", i64s(0..n as i64)),
            ("healpix29", i64s(vec![1; n])),
            ("dataset", same(set, n)),
            ("band", same("W", n)),
            ("name", strings((0..n).map(|i| i.to_string()))),
            ("ra", f64s(vec![sky.ra; n])),
            ("dec", f64s(vec![sky.dec; n])),
            ("time", f64s(time.iter().copied())),
            ("obs_x", f64s(vec![at(0); n])),
            ("obs_y", f64s(vec![at(1); n])),
            ("obs_z", f64s(vec![at(2); n])),
            ("cells", i64_lists((0..n).map(|_| &[4i64][..]))),
            ("used", bools(vec![true; n])),
        ]).unwrap()).unwrap();
        for _ in 0..2 {
            let done = lens_events::save(&store, set, None, &["W".into()], lens::Options::default()).unwrap();
            assert!(done.len() == 1 && done[0].stars == 2 && done[0].lenses == 1);
        }
        assert!(lens_events::save(&store, set, None, &["X".into()], lens::Options::default()).is_err());
    }
    let o = Origin { dataset: "all".into(), section: "m".into(), software: "test".into(), more: vec![] };
    store.write(Table::Objects, &o, &Table::Objects.batch(vec![
        ("object_id", i64s([9, 9])),
        ("dataset", strings(sites.map(|s| s.0))),
        ("source_id", i64s([PLANET, PLANET])),
        ("band", same("W", 2)),
        ("relation", strings(["anchor", "match"])),
        ("separation", f64s([f64::NAN, 0.0])),
        ("probability", f64s([1.0, 1.0])),
    ]).unwrap()).unwrap();

    let events = store.read(Table::Events, None, &["source_id", "time_start", "time_peak", "time_end", "n_points", "snr", "baseline", "params"], None).unwrap();
    assert_eq!(events.iter().map(|b| b.num_rows()).sum::<usize>(), 2);
    for b in &events {
        let get = |c: &str| numbers(b, c).unwrap()[0];
        assert!(get("time_start") < get("time_peak") && get("time_peak") < get("time_end") && get("snr") > 100.0);
        assert!((get("baseline") - 100.0).abs() < 1.0);
        let p: serde_json::Value = serde_json::from_str(texts(b, "params").unwrap()[0].as_deref().unwrap()).unwrap();
        assert!((p["noise"].as_f64().unwrap() - 4.0).abs() < 0.6, "{p}");
    }

    let (links, lost) = correlate::tables::lenses(&store, 0.3, &sky, 50.0).unwrap();
    assert!(links.len() == 1 && lost == 0);
    let two = truth.seen(&sky, sites[1].1).2;
    let s = &links[0].params["solutions"][if truth.u0 * two > 0.0 { 0 } else { 1 }];
    println!("{}", links[0].params);
    let near = |v: &serde_json::Value, x: f64| {
        let v: Vec<f64> = v.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
        assert!((v[0] - x).abs() < 3.0 * (v[2] - v[1]) / 2.0 && v[2] - v[1] < x, "{v:?} {x}");
    };
    near(&s["pi_e"], truth.ring(&sky).1);
    near(&s["mass_jupiter"], truth.mass_jupiter);
    near(&s["distance_kpc"], truth.distance_kpc);
    std::fs::remove_dir_all(root).unwrap();
}
