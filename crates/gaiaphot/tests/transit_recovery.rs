//! Level-2 integration tests for `gaiaphot::transit` (TLS vs BLS gain, automated vetting flags,
//! and iterative multi-planet recovery with detrending + white-noise rejection).

use gaiaphot::bls;
use gaiaphot::detrend::{Method, Options as DetrendOptions};
use gaiaphot::transit::{
    CENTROID_SHIFT, LOW_TRANSIT_COUNT, ODD_EVEN_MISMATCH, SECONDARY_ECLIPSE, SearchOptions,
    StellarParams, TlsOptions, TransitCandidate, V_SHAPED, VetOptions, mandel_agol_quad,
    reason_names, refine_tls, search_multiplanet, transit_duration_days, vet_candidate,
};

fn lcg_rand(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
}

fn lcg_norm(seed: &mut u64) -> f64 {
    let u1 = lcg_rand(seed);
    let u2 = lcg_rand(seed);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

fn transit_flux(t: f64, period: f64, t0: f64, duration: f64, p: f64, b: f64, ld: (f64, f64)) -> f64 {
    let half_p = 0.5 * period;
    let dt = ((t - t0 + half_p).rem_euclid(period) - half_p).abs();
    let half_d = 0.5 * duration;
    if dt >= half_d {
        return 1.0;
    }
    let x = dt / half_d;
    let z_contact = 1.0 + p;
    let z = (b * b + x * x * (z_contact * z_contact - b * b)).sqrt();
    mandel_agol_quad(z, p, ld.0, ld.1)
}

#[test]
fn tls_beats_box_bls_on_limb_darkened_transit() {
    let dt = 20.0 / 1440.0; // 20-min cadence
    let n = 1800; // 25 days
    let period = 3.4;
    let t0 = 1.1;
    let duration = 0.16;
    let p = 0.12;
    let b = 0.0;
    let (u1, u2) = (0.45, 0.25);
    let noise = 0.0005;

    let mut seed = 42u64;
    let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
    let dy = vec![noise; n];
    let y: Vec<f64> = t
        .iter()
        .map(|&ti| transit_flux(ti, period, t0, duration, p, b, (u1, u2)) + noise * lcg_norm(&mut seed))
        .collect();

    let durs = [0.08, 0.12, 0.16, 0.20, 0.24];
    let bls_cfg = bls::Config {
        durations: &durs,
        oversample: 12,
        objective: bls::Objective::Snr,
        keep_last_bin: true,
        wrap: true,
    };
    let box_fit = bls::power(&t, &y, &dy, &[period], bls_cfg).unwrap()[0];
    let box_dchi2 = box_fit.depth_snr * box_fit.depth_snr;

    let cand = TransitCandidate { period, t0: box_fit.transit_time, duration: box_fit.duration };
    let tls_opt = TlsOptions { u1, u2, ..TlsOptions::default() };
    let tls_fit = refine_tls(&t, &y, &dy, &[cand], 15.0, &tls_opt).unwrap();

    let snr_gain_pct = 100.0 * (tls_fit.snr_white / box_fit.depth_snr - 1.0);
    let dchi2_gain = tls_fit.delta_chi2 - box_dchi2;
    eprintln!(
        "TLS vs BLS: bls_snr={:.3} (dchi2={box_dchi2:.2}) vs tls_snr={:.3} (dchi2={:.2}), gain={snr_gain_pct:+.2}% (dchi2={dchi2_gain:+.2})",
        box_fit.depth_snr, tls_fit.snr_white, tls_fit.delta_chi2
    );

    assert!((tls_fit.period - period).abs() / period < 1e-3, "got P={}", tls_fit.period);
    assert!(tls_fit.delta_chi2 > box_dchi2, "TLS delta_chi2 did not beat box BLS");
    assert!(tls_fit.snr_white > box_fit.depth_snr, "TLS SNR did not beat box BLS");
    assert!(tls_fit.n_transits >= 7);
}

#[test]
fn vetting_suite_flags_false_positives_and_passes_clean_planet() {
    let dt = 20.0 / 1440.0;
    let n = 1800; // 25 days
    let period = 3.0;
    let t0 = 1.0;
    let duration = 0.16;
    let (u1, u2) = (0.3, 0.2);
    let noise = 0.0004;
    let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
    let dy = vec![noise; n];
    let tls_opt = TlsOptions { u1, u2, ..TlsOptions::default() };
    let vet_opt = VetOptions::default();

    let make_centroid = |seed: &mut u64, shift_px: f64| -> (Vec<f64>, Vec<f64>) {
        let mut cx = Vec::with_capacity(n);
        let mut cy = Vec::with_capacity(n);
        for &ti in &t {
            let in_tr = ((ti - t0 + 0.5 * period).rem_euclid(period) - 0.5 * period).abs()
                < 0.5 * duration;
            let s = if in_tr { shift_px } else { 0.0 };
            cx.push(100.0 + s + 0.015 * lcg_norm(seed));
            cy.push(200.0 + 0.015 * lcg_norm(seed));
        }
        (cx, cy)
    };

    // Clean U-shaped planet passes every vetting check.
    let mut seed = 1001u64;
    let y_clean: Vec<f64> = t
        .iter()
        .map(|&ti| transit_flux(ti, period, t0, duration, 0.08, 0.1, (u1, u2)) + noise * lcg_norm(&mut seed))
        .collect();
    let (cx_ok, cy_ok) = make_centroid(&mut seed, 0.0);
    let fit_clean = refine_tls(
        &t,
        &y_clean,
        &dy,
        &[TransitCandidate { period, t0, duration }],
        18.0,
        &tls_opt,
    )
    .unwrap();
    let vet_clean = vet_candidate(&t, &y_clean, &dy, Some((&cx_ok, &cy_ok)), &fit_clean, &vet_opt);
    assert!(
        vet_clean.pass && vet_clean.reasons == 0,
        "clean planet rejected: reasons={} ({}) oe={:.2} sec={:.2} dchi2_uv={:.2} t23/t14={:.2} cent={:?}",
        vet_clean.reasons,
        reason_names(vet_clean.reasons),
        vet_clean.odd_even.diff_sigma,
        vet_clean.secondary.snr,
        vet_clean.shape.delta_chi2_uv,
        vet_clean.shape.t23_over_t14,
        vet_clean.centroid
    );
    assert_eq!(reason_names(vet_clean.reasons), "");
    assert!(vet_clean.shape.delta_chi2_uv > 0.0);
    assert!(vet_clean.shape.t23_over_t14 >= 0.4);

    // (a) Alternating odd/even depth eclipsing binary.
    let mut seed_oe = 1002u64;
    let y_oe: Vec<f64> = t
        .iter()
        .map(|&ti| {
            let epoch = ((ti - t0) / period).round() as i64;
            let p_eff = if epoch.rem_euclid(2) == 1 { 0.095 } else { 0.070 };
            transit_flux(ti, period, t0, duration, p_eff, 0.1, (u1, u2)) + noise * lcg_norm(&mut seed_oe)
        })
        .collect();
    let fit_oe = refine_tls(&t, &y_oe, &dy, &[TransitCandidate { period, t0, duration }], 20.0, &tls_opt).unwrap();
    let vet_oe = vet_candidate(&t, &y_oe, &dy, None, &fit_oe, &vet_opt);
    assert!(!vet_oe.pass);
    assert_ne!(vet_oe.reasons & ODD_EVEN_MISMATCH, 0, "expected ODD_EVEN_MISMATCH: {:?}", vet_oe.odd_even);

    // (b) Secondary eclipse at phase 0.5.
    let mut seed_sec = 1003u64;
    let y_sec: Vec<f64> = t
        .iter()
        .map(|&ti| {
            let pri = transit_flux(ti, period, t0, duration, 0.085, 0.1, (u1, u2));
            let sec = transit_flux(ti, period, t0 + 0.5 * period, duration, 0.055, 0.1, (u1, u2));
            pri + sec - 1.0 + noise * lcg_norm(&mut seed_sec)
        })
        .collect();
    let fit_sec =
        refine_tls(&t, &y_sec, &dy, &[TransitCandidate { period, t0, duration }], 20.0, &tls_opt).unwrap();
    let vet_sec = vet_candidate(&t, &y_sec, &dy, None, &fit_sec, &vet_opt);
    assert!(!vet_sec.pass);
    assert_ne!(vet_sec.reasons & SECONDARY_ECLIPSE, 0, "expected SECONDARY_ECLIPSE: {:?}", vet_sec.secondary);

    // (c) V-shaped grazing eclipsing binary.
    let mut seed_v = 1004u64;
    let y_v: Vec<f64> = t
        .iter()
        .map(|&ti| {
            let dt_abs = ((ti - t0 + 0.5 * period).rem_euclid(period) - 0.5 * period).abs();
            let dip = if dt_abs < 0.5 * duration {
                0.015 * (1.0 - dt_abs / (0.5 * duration))
            } else {
                0.0
            };
            1.0 - dip + noise * lcg_norm(&mut seed_v)
        })
        .collect();
    let fit_v = refine_tls(&t, &y_v, &dy, &[TransitCandidate { period, t0, duration }], 20.0, &tls_opt).unwrap();
    let vet_v = vet_candidate(&t, &y_v, &dy, None, &fit_v, &vet_opt);
    assert!(!vet_v.pass);
    assert_ne!(vet_v.reasons & V_SHAPED, 0, "expected V_SHAPED: {:?}", vet_v.shape);
    assert!(vet_v.shape.is_v_shaped && vet_v.shape.delta_chi2_uv < 0.0);

    // (d) 0.05 px centroid shift during transit.
    let (cx_shift, cy_shift) = make_centroid(&mut seed, 0.05);
    let vet_cent = vet_candidate(&t, &y_clean, &dy, Some((&cx_shift, &cy_shift)), &fit_clean, &vet_opt);
    assert!(!vet_cent.pass);
    assert_ne!(vet_cent.reasons & CENTROID_SHIFT, 0, "expected CENTROID_SHIFT: {:?}", vet_cent.centroid);
    assert!((vet_cent.centroid.unwrap().shift - 0.05).abs() < 0.01);

    // Verify LOW_TRANSIT_COUNT and reason_names formatting.
    let strict_vet = VetOptions { min_transits: 20, ..vet_opt };
    let vet_low = vet_candidate(&t, &y_clean, &dy, None, &fit_clean, &strict_vet);
    assert_ne!(vet_low.reasons & LOW_TRANSIT_COUNT, 0);
    assert_eq!(reason_names(ODD_EVEN_MISMATCH | CENTROID_SHIFT), "odd_even_mismatch,centroid_shift");
}

#[test]
fn search_multiplanet_recovers_two_planets_and_rejects_white_noise() {
    let dt = 30.0 / 1440.0; // 30-min TESS-like cadence
    let n = 1920; // 40 days
    let noise = 0.0004;
    let stellar = StellarParams::default();

    let p1 = 2.7;
    let t0_1 = 0.85;
    let dur1 = transit_duration_days(p1, &stellar, 0.2);
    let rp1 = 0.068; // ~0.5% depth

    let p2 = 6.4;
    let t0_2 = 2.15;
    let dur2 = transit_duration_days(p2, &stellar, 0.25);
    let rp2 = 0.056; // ~0.35% depth

    let mut seed = 202701u64;
    let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
    let dy = vec![noise; n];
    let flare_times = [5.1, 14.3, 24.8, 33.7];
    let y: Vec<f64> = t
        .iter()
        .map(|&ti| {
            let rot = 1.0
                + 0.015 * (std::f64::consts::TAU * ti / 9.3).sin()
                + 0.003 * (std::f64::consts::TAU * ti / 4.65 + 0.5).cos();
            let f1 = transit_flux(ti, p1, t0_1, dur1, rp1, 0.2, (stellar.u1, stellar.u2));
            let f2 = transit_flux(ti, p2, t0_2, dur2, rp2, 0.25, (stellar.u1, stellar.u2));
            let mut flare = 0.0;
            for &ft in &flare_times {
                if ti >= ft && ti < ft + 0.14 {
                    flare += 0.018 * (-(ti - ft) / 0.025).exp();
                }
            }
            rot * (f1 * f2 + flare) + noise * lcg_norm(&mut seed)
        })
        .collect();

    let det_opt = DetrendOptions {
        method: Method::PSpline { knot_spacing: 0.7, lambda: 1.0 },
        break_tolerance: 0.5,
        sigma_lower: 3.0,
        sigma_upper: 3.0,
        max_iters: 4,
        min_points: 5,
        edge_cutoff: 0.0,
    };
    let search_opt = SearchOptions {
        detrend: Some(det_opt),
        stellar,
        min_transits: 3,
        max_planets: 4,
        min_sde: 7.0,
        min_snr: 7.0,
        top_k: 5,
        vet_options: VetOptions::default(),
        force_bls: false,
    };

    let found = search_multiplanet(&t, &y, &dy, None, &search_opt).unwrap();
    for (i, c) in found.iter().enumerate() {
        eprintln!(
            "Multiplanet[{i}]: P={:.6} d, t0={:.4}, dur={:.4}, depth={:.5}, snr_w={:.2}, snr_r={:.2}, sde={:.2}, n_tr={}, pass={} ({})",
            c.fit.period,
            c.fit.t0,
            c.fit.duration,
            c.fit.depth,
            c.fit.snr_white,
            c.fit.snr_red,
            c.fit.sde,
            c.fit.n_transits,
            c.vet.pass,
            reason_names(c.vet.reasons)
        );
    }
    assert!(found.len() >= 2, "expected at least 2 planets, found {}", found.len());
    let has_p1 = found.iter().any(|c| (c.fit.period - p1).abs() / p1 < 5e-3);
    let has_p2 = found.iter().any(|c| (c.fit.period - p2).abs() / p2 < 5e-3);
    assert!(has_p1, "missing P1={p1} d in {:?}", found.iter().map(|c| c.fit.period).collect::<Vec<_>>());
    assert!(has_p2, "missing P2={p2} d in {:?}", found.iter().map(|c| c.fit.period).collect::<Vec<_>>());

    // Pure Gaussian white noise must return 0 candidates.
    let mut seed_w = 99999u64;
    let y_white: Vec<f64> = (0..n).map(|_| 1.0 + noise * lcg_norm(&mut seed_w)).collect();
    let white_opt = SearchOptions { detrend: None, ..search_opt };
    let white_found = search_multiplanet(&t, &y_white, &dy, None, &white_opt).unwrap();
    assert!(
        white_found.is_empty(),
        "expected 0 candidates on white noise, got {:?}",
        white_found.iter().map(|c| (c.fit.period, c.fit.sde, c.fit.snr_red)).collect::<Vec<_>>()
    );
}
