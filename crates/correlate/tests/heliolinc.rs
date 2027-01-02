//! Level 2 integration test for Holman et al. (2018) HelioLinC linking,
//! 6x6 covariance positive-definiteness, ADES 2022 round-trip, and known-body matching.

use correlate::ades::{self, AdesContext, AdesObservation, KnownBody, match_known_bodies};
use correlate::heliolinc::{HelioLincOptions, link_heliolinc};
use correlate::link::Sighting;
use correlate::orbit::{Plane, norm, sub};
use correlate::rng::Rng;
use correlate::{AU_KM, MAS, sim};

fn is_symmetric_positive_definite(m: &[[f64; 6]; 6]) -> bool {
    for i in 0..6 {
        for j in 0..6 {
            if !m[i][j].is_finite() || (m[i][j] - m[j][i]).abs() > 1e-12 * m[i][i].abs().max(m[j][j].abs()).max(1.0) {
                return false;
            }
        }
    }
    // Scale by diagonal before Cholesky so units (au^2 vs au^2/day^2) do not skew pivot checks.
    let mut s = [0.0; 6];
    for i in 0..6 {
        if !(m[i][i] > 0.0 && m[i][i].is_finite()) {
            return false;
        }
        s[i] = 1.0 / m[i][i].sqrt();
    }
    let mut l = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let v = m[i][j] * s[i] * s[j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if !(v > 0.0 && v.is_finite()) {
                    return false;
                }
                l[i][i] = v.sqrt();
            } else {
                l[i][j] = v / l[j][j];
            }
        }
    }
    true
}

#[test]
fn recovers_five_tnos_over_30_days_from_roman_l2_with_noise() {
    let mut rng = Rng::new(2027_0102);
    let t_mid = sim::season_middle();
    let plane = Plane::new(sim::FIELD.0, sim::FIELD.1);

    // 6 observing nights across a 30-day arc, 2 detections per night separated by 0.03 d (~43 min).
    let nights = [-15.0, -9.0, -3.0, 3.0, 9.0, 15.0];
    let times: Vec<f64> = nights.iter().flat_map(|n| [t_mid + n, t_mid + n + 0.03]).collect();
    let sigma_mas = 8.0;

    let distances_au = [35.0, 48.0, 62.0, 78.0, 95.0];
    let orbits: Vec<_> = distances_au.iter().map(|&au| sim::orbit(&mut rng, t_mid, au)).collect();

    let mut sightings = Vec::new();
    for o in &orbits {
        for &time in &times {
            let obs = sim::roman(time);
            let xy = plane.project(o.seen_from(obs, time)).map(|v| v + sigma_mas * MAS * rng.normal());
            let (ra, dec) = plane.ra_dec(xy);
            sightings.push(Sighting { time, ra, dec, sigma_mas, observer: obs, source: None });
        }
    }
    let n_true = sightings.len();

    // 400 random noise detections per night spread across a 1.2 x 1.2 deg field.
    let half_field = 0.6f64.to_radians();
    for &night in &nights {
        for k in 0..400usize {
            let time = t_mid + night + if k % 2 == 0 { 0.0 } else { 0.03 };
            let xy = [rng.between(-half_field, half_field), rng.between(-half_field, half_field)];
            let (ra, dec) = plane.ra_dec(xy);
            sightings.push(Sighting { time, ra, dec, sigma_mas, observer: sim::roman(time), source: None });
        }
    }

    let opt = HelioLincOptions::default();
    let clusters = link_heliolinc(&sightings, &opt);

    let mut matched_true = vec![false; orbits.len()];
    let mut false_clusters = 0usize;
    let mut worst_rms = 0.0f64;

    for c in &clusters {
        let cov = c.cov_matrix();
        assert!(is_symmetric_positive_definite(&cov), "non-SPD covariance: {cov:?}");
        assert!(c.arc_days > 25.0, "unexpectedly short arc {}", c.arc_days);
        assert!(c.n_tracklets >= 5, "expected >= 5 nights, got {}", c.n_tracklets);
        assert!(c.rms_mas < 20.0, "RMS {} mas exceeded 20 mas limit", c.rms_mas);
        worst_rms = worst_rms.max(c.rms_mas);

        let mut hit = None;
        for (obj_idx, _) in orbits.iter().enumerate() {
            let count = c.members.iter().filter(|&&i| i < n_true && i / times.len() == obj_idx).count();
            if count >= 10 {
                assert_eq!(count, c.members.len(), "noise leaked into object {obj_idx}: {count}/{}", c.members.len());
                hit = Some(obj_idx);
            }
        }
        match hit {
            Some(obj_idx) => matched_true[obj_idx] = true,
            None => false_clusters += 1,
        }
    }

    let recovered = matched_true.iter().filter(|&&v| v).count();
    eprintln!(
        "HelioLinC 30d Roman L2 test: recovered={recovered}/{}, false={false_clusters}, worst_rms={worst_rms:.2} mas",
        orbits.len()
    );
    assert_eq!(recovered, orbits.len(), "matched flags: {matched_true:?}");
    assert_eq!(false_clusters, 0, "expected 0 false clusters, got {false_clusters}");
    assert_eq!(clusters.len(), orbits.len());

    // Known-body cross-matching matches every recovered cluster to its corresponding true orbit.
    let known: Vec<KnownBody> = orbits
        .iter()
        .enumerate()
        .map(|(k, &orbit)| KnownBody { name: format!("TNO-{}", distances_au[k] as u32), orbit })
        .collect();
    let matches = match_known_bodies(&clusters, &known, 60.0);
    for (c, m) in clusters.iter().zip(&matches) {
        let obj_idx = c.members[0] / times.len();
        let expected_name = format!("TNO-{}", distances_au[obj_idx] as u32);
        let (name, sep) = m.as_ref().expect("expected known-body match");
        assert_eq!(name, &expected_name);
        assert!(*sep < 60.0, "separation {sep} arcsec too large");
        let true_at = orbits[obj_idx].at(c.orbit.time);
        let rel_r = norm(sub(c.orbit.r, true_at.r)) / norm(true_at.r);
        assert!(rel_r < 0.01, "relative distance error {rel_r:.4} for {expected_name}");
    }

    // Export one recovered cluster's observations to ADES 2022 PSV and verify round-trip.
    let sample_obs: Vec<AdesObservation> = clusters[0]
        .members
        .iter()
        .map(|&i| {
            let s = &sightings[i];
            AdesObservation {
                perm_id: None,
                prov_id: None,
                trk_sub: "HL0001".into(),
                mode: "CCD".into(),
                stn: "289".into(),
                obs_time_utc: ades::tdb_to_iso_utc(s.time),
                ra: s.ra,
                dec: s.dec,
                rms_ra: Some(s.sigma_mas * 1e-3),
                rms_dec: Some(s.sigma_mas * 1e-3),
                ast_cat: "UNK".into(),
                mag: None,
                rms_mag: None,
                band: None,
                observer_km: Some([0.01 * AU_KM, 0.0, 0.0]),
                remarks: Some("F146".into()),
            }
        })
        .collect();
    let ctx = AdesContext {
        stn: "289".into(),
        submitter: "A. Nobody".into(),
        observers: "A. Nobody".into(),
        measurers: "A. Nobody".into(),
        telescope_design: "Three-mirror anastigmat".into(),
        aperture: 2.4,
        detector: "HgCdTe".into(),
    };
    let psv = ades::format_psv(&ctx, &sample_obs).unwrap();
    let parsed = ades::parse_psv(&psv).expect("round-trip ADES PSV");
    assert_eq!(parsed.len(), sample_obs.len());
    assert!(parsed.iter().all(|o| o.observer_km.is_some()));
}
