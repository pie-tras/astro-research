//! End-to-end Level-2 integration tests wiring `gaiaphot::detrend` into `gaiaphot::ffa::search_par`
//! and `gaiaphot::bls::power_par`.

use gaiaphot::bls;
use gaiaphot::detrend::{Method, Options, apply_cbvs, detrend, extract_cbvs};
use gaiaphot::ffa;

fn lcg_rand(seed: &mut u64) -> f64 {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    ((*seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
}

fn lcg_norm(seed: &mut u64) -> f64 {
    let u1 = lcg_rand(seed);
    let u2 = lcg_rand(seed);
    (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
}

/// Regular 30-min TESS-like curve with 2% sinusoidal stellar rotation, positive flares, and 0.2%
/// periodic transits at P = 3.2 d. Raw FFA fails or produces much weaker SNR than detrended;
/// Biweight, PSpline, and GpMatern32 all recover P = 3.2 d to < 1e-3 relative error with preserved
/// depth in both FFA and BLS.
#[test]
fn tess_like_rotation_flares_transit_recovery() {
    let dt = 30.0 / 1440.0; // 30-min cadence in days
    let n = 1350; // ~28.1-day TESS sector
    let period = 3.2;
    let duration = 0.14;
    let t0 = 1.15;
    let depth = 0.002; // 0.2%
    let noise = 0.0003;

    let mut seed = 2027u64;
    let mut t = Vec::with_capacity(n);
    let mut y = Vec::with_capacity(n);
    let dy = vec![noise; n];

    let flare_times = [4.2, 11.7, 19.3, 25.1];
    for i in 0..n {
        let ti = i as f64 * dt;
        // 2% stellar rotation modulation (period 10.5 d) + weak first harmonic.
        let rot = 1.0
            + 0.02 * (std::f64::consts::TAU * ti / 10.5).sin()
            + 0.004 * (std::f64::consts::TAU * ti / 5.25 + 0.6).cos();
        let phase = (ti - t0 + 0.5 * duration).rem_euclid(period);
        let in_transit = phase < duration;
        let mut flare = 0.0;
        for &ft in &flare_times {
            if ti >= ft && ti < ft + 0.12 {
                flare += 0.015 * (-(ti - ft) / 0.025).exp();
            }
        }
        let flux = rot * (1.0 - if in_transit { depth } else { 0.0 } + flare) + noise * lcg_norm(&mut seed);
        t.push(ti);
        y.push(flux);
    }

    let durs = [0.08, 0.14, 0.20];
    let ffa_cfg = ffa::Config {
        period_min: 1.0,
        period_max: 8.0,
        durations: &durs,
        dt: Some(dt),
        refine_top: 5,
    };
    let raw_ffa = ffa::search_par(&t, &y, &dy, ffa_cfg).unwrap();
    let raw_err = (raw_ffa.best_period - period).abs() / period;

    let methods = [
        (
            "Biweight",
            Options {
                method: Method::Biweight { window: 1.0, cval: 5.0 },
                break_tolerance: 0.5,
                sigma_lower: 3.0,
                sigma_upper: 3.0,
                max_iters: 0,
                min_points: 5,
                edge_cutoff: 0.5,
            },
        ),
        (
            "SavGol3",
            Options {
                method: Method::SavGol { window: 1.2, poly_order: 3 },
                break_tolerance: 0.5,
                sigma_lower: 3.0,
                sigma_upper: 3.0,
                max_iters: 4,
                min_points: 5,
                edge_cutoff: 0.0,
            },
        ),
        (
            "PSpline",
            Options {
                method: Method::PSpline { knot_spacing: 0.7, lambda: 1.0 },
                break_tolerance: 0.5,
                sigma_lower: 3.0,
                sigma_upper: 3.0,
                max_iters: 4,
                min_points: 5,
                edge_cutoff: 0.0,
            },
        ),
        (
            "GpMatern32",
            Options {
                method: Method::GpMatern32 { amp: 0.025, length_scale: 4.5 },
                break_tolerance: 0.5,
                sigma_lower: 2.2,
                sigma_upper: 3.0,
                max_iters: 8,
                min_points: 5,
                edge_cutoff: 0.0,
            },
        ),
    ];

    // Fine BLS period grid centered around 2.0..4.5 d.
    let bls_periods: Vec<f64> = (0..500).map(|i| 2.0 + i as f64 * 0.005).collect();
    let bls_cfg = bls::Config {
        durations: &durs,
        oversample: 10,
        objective: bls::Objective::Snr,
        keep_last_bin: true,
        wrap: true,
    };

    for (name, opt) in methods {
        let det = detrend(&t, &y, Some(&dy), &opt).unwrap();
        let mut tc = Vec::new();
        let mut yc = Vec::new();
        let mut ec = Vec::new();
        for i in 0..n {
            let f = det.flattened[i];
            if f.is_finite() {
                tc.push(t[i]);
                yc.push(f);
                ec.push(noise / det.trend[i]);
            }
        }

        let res_ffa = ffa::search_par(&tc, &yc, &ec, ffa_cfg).unwrap();
        let rel_err_ffa = (res_ffa.best_period - period).abs() / period;
        let depth_err_ffa = (res_ffa.best.depth - depth).abs() / depth;
        eprintln!(
            "{name}: rms={:.5}->{:.5} raw_err={raw_err:.4} raw_snr={:.1} -> ffa_p={:.6} (rel={rel_err_ffa:.6}) depth={:.6} (rel={depth_err_ffa:.4}) snr={:.1}",
            det.rms_before,
            det.rms_after,
            raw_ffa.best.depth_snr,
            res_ffa.best_period,
            res_ffa.best.depth,
            res_ffa.best.depth_snr
        );
        let fits = bls::power_par(&tc, &yc, &ec, &bls_periods, bls_cfg).unwrap();
        let (best_i, best_fit) = fits
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.power.total_cmp(&b.1.power))
            .unwrap();
        let bls_p = bls_periods[best_i];
        let rel_err_bls = (bls_p - period).abs() / period;
        let depth_err_bls = (best_fit.depth - depth).abs() / depth;
        eprintln!(
            "{name}: bls_p={bls_p:.6} (rel={rel_err_bls:.6}) depth={:.6} (rel={depth_err_bls:.4}) snr={:.1}",
            best_fit.depth,
            best_fit.depth_snr
        );
        assert!(
            raw_err > 1e-3 || res_ffa.best.depth_snr > raw_ffa.best.depth_snr,
            "{name}: detrending did not improve over raw"
        );
        assert!(
            rel_err_ffa < 1e-3,
            "{name} FFA period {:.6} vs {period} (rel {rel_err_ffa:.6})",
            res_ffa.best_period
        );
        assert!(
            depth_err_ffa < 0.25,
            "{name} FFA depth {:.6} vs {depth} (rel {depth_err_ffa:.4})",
            res_ffa.best.depth
        );
        assert!(res_ffa.best.depth_snr > 15.0, "{name} FFA SNR too low: {}", res_ffa.best.depth_snr);
        assert!(rel_err_bls < 2e-3, "{name} BLS period {bls_p:.6} vs {period}");
        assert!(depth_err_bls < 0.25, "{name} BLS depth {:.6} vs {depth}", best_fit.depth);
        assert!(best_fit.depth_snr > 15.0, "{name} BLS SNR too low: {}", best_fit.depth_snr);
    }
}

/// Ensemble 40-star Roman-like 12.1-min light curve with strong shared systematic drifts and a
/// shallow periodic transit injected into star 0. `extract_cbvs -> apply_cbvs -> ffa::search_par`
/// recovers the transit period cleanly.
#[test]
fn roman_ensemble_cbv_transit_recovery() {
    let dt = 12.1 / 1440.0; // 12.1-min Roman GBTDS cadence
    let n_stars = 40;
    let n_epochs = 2400; // ~20.2 days
    let period = 3.15;
    let duration = 0.11;
    let t0 = 0.9;
    let depth = 0.0025;
    let noise = 0.0006;

    let mut seed = 7777u64;
    let t: Vec<f64> = (0..n_epochs).map(|i| i as f64 * dt).collect();
    let drift1: Vec<f64> = t.iter().map(|&ti| (std::f64::consts::TAU * ti / 7.2).sin()).collect();
    let drift2: Vec<f64> = t.iter().map(|&ti| (std::f64::consts::TAU * ti / 1.9 + 0.4).cos()).collect();

    let mut flux = vec![vec![0.0; n_epochs]; n_stars];
    let mut err = vec![vec![noise; n_epochs]; n_stars];
    for s in 0..n_stars {
        let a1 = 0.02 * (if s == 0 { 0.85 } else { lcg_rand(&mut seed) * 2.0 - 1.0 });
        let a2 = 0.012 * (if s == 0 { -0.7 } else { lcg_rand(&mut seed) * 2.0 - 1.0 });
        let base = 100.0 + 40.0 * lcg_rand(&mut seed);
        let sigma_s = noise * base;
        for j in 0..n_epochs {
            let phase = (t[j] - t0 + 0.5 * duration).rem_euclid(period);
            let dip = if s == 0 && phase < duration { depth } else { 0.0 };
            flux[s][j] = base * (1.0 + a1 * drift1[j] + a2 * drift2[j] - dip) + sigma_s * lcg_norm(&mut seed);
            err[s][j] = sigma_s;
        }
    }

    let basis = extract_cbvs(&flux, 2).unwrap();
    let det = apply_cbvs(&flux[0], Some(&err[0]), &basis, 1e-8, 3.0, 5).unwrap();
    assert!(
        det.rms_before / det.rms_after > 10.0,
        "CBV rms reduction only {:.1}x ({} -> {})",
        det.rms_before / det.rms_after,
        det.rms_before,
        det.rms_after
    );

    let dy_norm: Vec<f64> = err[0].iter().zip(&det.trend).map(|(&e, &tr)| e / tr).collect();
    let durs = [0.06, 0.11, 0.16];
    let ffa_cfg = ffa::Config {
        period_min: 1.0,
        period_max: 8.0,
        durations: &durs,
        dt: Some(dt),
        refine_top: 5,
    };
    let res = ffa::search_par(&t, &det.flattened, &dy_norm, ffa_cfg).unwrap();
    let rel_err = (res.best_period - period).abs() / period;
    let depth_err = (res.best.depth - depth).abs() / depth;
    eprintln!(
        "Roman CBV: p={:.6} (rel={rel_err:.6}) depth={:.6} (rel={depth_err:.4}) snr={:.1} rms={:.5}->{:.5}",
        res.best_period,
        res.best.depth,
        res.best.depth_snr,
        det.rms_before,
        det.rms_after
    );
    assert!(rel_err < 1e-3, "Roman CBV period {:.6} vs {period}", res.best_period);
    assert!(depth_err < 0.15, "Roman CBV depth {:.6} vs {depth}", res.best.depth);
    assert!(res.best.depth_snr > 20.0, "Roman CBV SNR too low: {}", res.best.depth_snr);
}
