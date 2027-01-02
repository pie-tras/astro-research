use gaiaphot::ls::{self, Grid, Prepared, Workspace};
use gaiaphot::multiband::{
    AliasOptions, BandSeries, MultiBandCurve, MultiBandOptions, check_aliases, color_slope,
    extract_features, extract_features_batch, flux_periodogram, flux_periodogram_par,
    gls_harmonic, gls_harmonic_par, multiband_ls, multiband_ls_par, stetson_j_two_band,
    window_function,
};
use std::f64::consts::TAU;

/// Deterministic SplitMix64 + Box–Muller PRNG for reproducible tests with zero extra deps.
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-15);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (TAU * u2).cos()
    }
}

fn argmax(v: &[f64]) -> (usize, f64) {
    v.iter()
        .copied()
        .enumerate()
        .fold((0, f64::NEG_INFINITY), |best, cur| if cur.1 > best.1 { cur } else { best })
}

#[test]
fn gls_harmonic_nterms1_matches_ls_power_par() {
    // Both direct (< NUFFT_FROM) and NUFFT (>= NUFFT_FROM) paths in gaiaphot::ls.
    let mut rng = Rng(42);
    for n in [53usize, 220usize] {
        let mut t = Vec::with_capacity(n);
        let mut y = Vec::with_capacity(n);
        let mut dy = Vec::with_capacity(n);
        let mut cur = 0.0;
        for i in 0..n {
            cur += 0.35 + 1.1 * rng.uniform();
            let err = 0.02 + 0.03 * (i % 4) as f64;
            let val = 14.3
                + 0.35 * (TAU * 0.413 * cur).sin()
                - 0.12 * (TAU * 0.413 * cur).cos()
                + err * rng.normal();
            t.push(cur);
            y.push(val);
            dy.push(err);
        }
        let grid = Grid::auto(&t, 5.0, 2.5);
        let p = Prepared::new(&t, &y, &dy);
        let ref_pow = ls::power_par(&p, grid, &mut Workspace::default());
        let h_seq = gls_harmonic(&t, &y, &dy, grid, 1).expect("gls_harmonic should succeed");
        let h_par = gls_harmonic_par(&t, &y, &dy, grid, 1).expect("gls_harmonic_par should succeed");
        assert_eq!(h_seq.len(), ref_pow.len());
        assert_eq!(h_par.len(), ref_pow.len());

        let mut max_diff_seq = 0.0f64;
        let mut max_diff_par = 0.0f64;
        for i in 0..grid.n {
            max_diff_seq = max_diff_seq.max((h_seq[i] - ref_pow[i]).abs());
            max_diff_par = max_diff_par.max((h_par[i] - ref_pow[i]).abs());
            assert!((0.0..=1.0).contains(&h_seq[i]));
            assert!((0.0..=1.0).contains(&h_par[i]));
        }
        eprintln!("LS parity n={n}: max_diff_seq={max_diff_seq:.3e} max_diff_par={max_diff_par:.3e}");
        assert!(max_diff_seq < 1e-11, "n={n}: seq diff {max_diff_seq:.3e}");
        assert!(max_diff_par < 1e-11, "n={n}: par diff {max_diff_par:.3e}");
    }
}

#[test]
fn gls_harmonic_validation_and_degenerate_cases() {
    let t = [0.0, 1.0, 2.0, 3.0, 4.0];
    let y = [1.0, 1.0, 1.0, 1.0, 1.0];
    let dy = [0.1; 5];
    let grid = Grid { f0: 0.1, df: 0.1, n: 10 };

    assert!(gls_harmonic(&t, &y[..4], &dy, grid, 1).is_err());
    assert!(gls_harmonic(&t, &y, &dy[..3], grid, 1).is_err());
    assert!(gls_harmonic(&t, &y, &dy, grid, 0).is_err());
    assert!(gls_harmonic(&t, &y, &dy, grid, 6).is_err());
    assert!(gls_harmonic(&t, &y, &dy, Grid { f0: 0.1, df: 0.1, n: 0 }, 1).is_err());
    assert!(gls_harmonic(&t, &y, &[0.1, 0.0, 0.1, 0.1, 0.1], grid, 1).is_err());
    assert!(gls_harmonic(&t, &y, &[0.1, -0.2, 0.1, 0.1, 0.1], grid, 1).is_err());
    assert!(gls_harmonic(&t, &y, &[0.1, f64::NAN, 0.1, 0.1, 0.1], grid, 1).is_err());
    assert!(gls_harmonic(&t, &[1.0, f64::INFINITY, 1.0, 1.0, 1.0], &dy, grid, 1).is_err());

    // Constant signal returns finite zeros (no NaN).
    let const_pow = gls_harmonic(&t, &y, &dy, grid, 3).expect("constant signal should succeed");
    assert!(const_pow.iter().all(|&p| p == 0.0));
    let const_curve = MultiBandCurve {
        bands: vec![
            BandSeries { name: "G", time: &t, flux: &y, err: &dy },
            BandSeries { name: "BP", time: &t, flux: &[5.0; 5], err: &dy },
        ],
    };
    let const_mb = multiband_ls(&const_curve, grid, MultiBandOptions::default()).expect("const multiband");
    assert!(const_mb.iter().all(|&p| p == 0.0));

    // Evenly spaced Nyquist/rank-deficient grid stays finite and clamped in [0, 1].
    let te: Vec<f64> = (0..64).map(|i| i as f64 * 0.125).collect();
    let ye: Vec<f64> = te.iter().map(|&ti| (TAU * 1.5 * ti).sin()).collect();
    let dye = vec![0.05; 64];
    let ge = Grid { f0: 0.5, df: 0.125, n: 70 };
    let pe = gls_harmonic(&te, &ye, &dye, ge, 4).expect("rank-deficient grid should succeed");
    assert!(pe.iter().all(|&p| p.is_finite() && (0.0..=1.0).contains(&p)));
}

#[test]
fn gls_harmonic_recovers_eclipsing_binary_and_rr_lyrae() {
    let mut rng = Rng(1337);

    // 1. Eclipsing binary (primary -0.60, secondary -0.18, width 0.08):
    // m=2 exceeds m=1 so nterms=1 picks 2*f_true, while nterms=3 captures the asymmetry and nails f_true!
    let f_eb = 0.25; // P = 4.0 d
    let n_eb = 180;
    let mut t_eb = Vec::with_capacity(n_eb);
    let mut y_eb = Vec::with_capacity(n_eb);
    let dy_eb = vec![0.02; n_eb];
    let mut cur = 0.0;
    for _ in 0..n_eb {
        cur += 0.18 + 0.55 * rng.uniform();
        let phase = (cur * f_eb).rem_euclid(1.0);
        let d0 = phase.min(1.0 - phase);
        let d5 = (phase - 0.5).abs();
        let eclipse = 0.60 * (-0.5 * (d0 / 0.08).powi(2)).exp()
            + 0.18 * (-0.5 * (d5 / 0.08).powi(2)).exp();
        t_eb.push(cur);
        y_eb.push(1.0 - eclipse + 0.02 * rng.normal());
    }
    let grid_eb = Grid { f0: 0.05, df: 0.002, n: 600 };
    let p1_eb = gls_harmonic(&t_eb, &y_eb, &dy_eb, grid_eb, 1).unwrap();
    let p3_eb = gls_harmonic_par(&t_eb, &y_eb, &dy_eb, grid_eb, 3).unwrap();
    let (i1_eb, max1_eb) = argmax(&p1_eb);
    let (i3_eb, max3_eb) = argmax(&p3_eb);
    let f1_eb = grid_eb.freq(i1_eb);
    let f3_eb = grid_eb.freq(i3_eb);
    let idx_fund = ((f_eb - grid_eb.f0) / grid_eb.df).round() as usize;
    eprintln!(
        "EB: f_true={f_eb:.3} | n1 peak={f1_eb:.4} (P={max1_eb:.3}, P@f_true={:.3}) | n3 peak={f3_eb:.4} (P={max3_eb:.3}, P@f_true={:.3})",
        p1_eb[idx_fund], p3_eb[idx_fund]
    );
    assert!((f1_eb - 2.0 * f_eb).abs() < 0.01, "expected n1 to hit half-period harmonic 2*f_true, got {f1_eb}");
    assert!((f3_eb - f_eb).abs() < 0.01, "expected n3 to recover fundamental f_true, got {f3_eb}");
    assert!(p3_eb[idx_fund] > p1_eb[idx_fund] + 0.35);
    assert!(max3_eb > max1_eb + 0.25);
    assert!(max3_eb > 0.90);

    // 2. Asymmetric sawtooth RR Lyrae with strong harmonics (P = 0.58 d, f_true = 1.724 c/d).
    let f_rr = 1.0 / 0.58;
    let n_rr = 140;
    let mut t_rr = Vec::with_capacity(n_rr);
    let mut y_rr = Vec::with_capacity(n_rr);
    let dy_rr = vec![0.04; n_rr];
    cur = 0.0;
    for _ in 0..n_rr {
        cur += 0.23 + 0.85 * rng.uniform();
        let phase = (cur * f_rr).rem_euclid(1.0);
        // Steep rise (0..0.15), slower exponential-like decline (0.15..1.0).
        let saw = if phase < 0.15 {
            phase / 0.15
        } else {
            ((1.0 - phase) / 0.85).powi(2)
        };
        t_rr.push(cur);
        y_rr.push(15.5 - 0.9 * saw + 0.04 * rng.normal());
    }
    let grid_rr = Grid { f0: 0.4, df: 0.005, n: 800 };
    let p1_rr = gls_harmonic(&t_rr, &y_rr, &dy_rr, grid_rr, 1).unwrap();
    let p3_rr = gls_harmonic_par(&t_rr, &y_rr, &dy_rr, grid_rr, 3).unwrap();
    let (i1_rr, max1_rr) = argmax(&p1_rr);
    let (i3_rr, max3_rr) = argmax(&p3_rr);
    let f1_rr = grid_rr.freq(i1_rr);
    let f3_rr = grid_rr.freq(i3_rr);
    eprintln!(
        "RR: f_true={f_rr:.4} | n1 peak={f1_rr:.4} (P={max1_rr:.3}) | n3 peak={f3_rr:.4} (P={max3_rr:.3})"
    );
    assert!((f3_rr - f_rr).abs() < 0.015, "n3 missed RR Lyrae freq: {f3_rr} vs {f_rr}");
    assert!(max3_rr > max1_rr + 0.08, "n3 should strongly beat n1 on sawtooth RR Lyrae");
    assert!(max3_rr > 0.90);
}

#[test]
fn multiband_ls_recovers_sparse_3band_and_survives_zero_point_offsets() {
    let mut rng = Rng(2027);
    let f_true = 0.637; // P ≈ 1.57 d, deliberately non-alias.

    // Build 3 sparse bands reminiscent of Gaia G/BP/RP + ground ZTF with huge zero-point offsets:
    // Each band alone has only 9 epochs and phase gaps so single-band recovery is noisy/ambiguous.
    let configs = [
        ("Gaia_G", 100_000.0, 0.42, 0.0, 9usize, 0.08),
        ("ZTF_g", -50_000.0, 0.62, 0.15, 9usize, 0.09),
        ("ZTF_r", 250.0, 0.36, -0.10, 9usize, 0.08),
    ];

    let mut times = Vec::new();
    let mut fluxes = Vec::new();
    let mut errs = Vec::new();
    let mut names = Vec::new();

    for (b_idx, &(name, zp, amp, phase_shift, n_pts, noise)) in configs.iter().enumerate() {
        let mut bt = Vec::with_capacity(n_pts);
        let mut bf = Vec::with_capacity(n_pts);
        let mut be = Vec::with_capacity(n_pts);
        // Distinct irregular sampling windows per band (near-nightly offsets that alias individually).
        for k in 0..n_pts {
            let ti = 3.0 * k as f64 + b_idx as f64 * 0.37 + 0.04 * (rng.uniform() - 0.5) + if k > 4 { 1.15 } else { 0.0 };
            let signal = zp + amp * (TAU * f_true * ti + phase_shift).sin();
            bt.push(ti);
            bf.push(signal + noise * rng.normal());
            be.push(noise);
        }
        names.push(name);
        times.push(bt);
        fluxes.push(bf);
        errs.push(be);
    }

    // Add a non-finite and err<=0 point to band 0 to verify clean filtering.
    times[0].push(1.23);
    fluxes[0].push(f64::NAN);
    errs[0].push(0.1);
    times[1].push(4.56);
    fluxes[1].push(0.0);
    errs[1].push(0.0);

    let grid = Grid { f0: 0.1, df: 0.002, n: 1200 };
    for b in 0..3 {
        let valid_n = configs[b].4;
        let sp = gls_harmonic(&times[b][..valid_n], &fluxes[b][..valid_n], &errs[b][..valid_n], grid, 1).unwrap();
        let (ib, pb) = argmax(&sp);
        eprintln!("Single band {}: peak_f={:.4} (true {f_true:.4}), power={pb:.3}", names[b], grid.freq(ib));
        // Confirm each sparse band alone fails to cleanly isolate f_true.
        assert!((grid.freq(ib) - f_true).abs() > 0.05, "band {} unexpectedly nailed f_true alone", names[b]);
    }

    let bands: Vec<BandSeries<'_>> = (0..3)
        .map(|b| BandSeries { name: names[b], time: &times[b], flux: &fluxes[b], err: &errs[b] })
        .collect();
    let curve = MultiBandCurve { bands };

    // Shared-base + regularized per-band residual harmonics (default MultiBandOptions).
    let opt = MultiBandOptions::default();
    let mb_seq = multiband_ls(&curve, grid, opt).expect("multiband_ls should succeed");
    let mb_par = multiband_ls_par(&curve, grid, opt).expect("multiband_ls_par should succeed");
    assert_eq!(mb_seq.len(), grid.n);
    assert!(mb_seq.iter().zip(&mb_par).all(|(a, b)| (a - b).abs() < 1e-12));
    assert!(mb_seq.iter().all(|&p| p.is_finite() && (0.0..=1.0).contains(&p)));

    let (imb, pmb) = argmax(&mb_seq);
    let f_mb = grid.freq(imb);
    eprintln!("Multi-band (default opt): peak_f={f_mb:.4} (true {f_true:.4}), power={pmb:.3}");
    assert!((f_mb - f_true).abs() < 0.006, "multiband_ls missed f_true: {f_mb} vs {f_true}");
    assert!(pmb > 0.85);

    // Zero-point offset invariance: shift band 0 by +1e7 and band 2 by -1e7; power must match.
    let mut shifted_fluxes = fluxes.clone();
    for x in &mut shifted_fluxes[0] {
        *x += 1e7;
    }
    for x in &mut shifted_fluxes[2] {
        *x -= 1e7;
    }
    let shifted_curve = MultiBandCurve {
        bands: (0..3)
            .map(|b| BandSeries { name: names[b], time: &times[b], flux: &shifted_fluxes[b], err: &errs[b] })
            .collect(),
    };
    let mb_shifted = multiband_ls(&shifted_curve, grid, opt).unwrap();
    let max_zp_diff = mb_seq
        .iter()
        .zip(&mb_shifted)
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("Multi-band zero-point invariance max_diff={max_zp_diff:.3e}");
    assert!(max_zp_diff < 1e-6);

    // Validation checks.
    assert!(multiband_ls(&curve, grid, MultiBandOptions { nterms_base: 0, ..opt }).is_err());
    assert!(multiband_ls(&curve, grid, MultiBandOptions { nterms_band: 3, ..opt }).is_err());
    assert!(multiband_ls(&curve, grid, MultiBandOptions { reg_band: -1e-3, ..opt }).is_err());
}

#[test]
fn flux_periodogram_handles_zero_and_negative_difference_fluxes() {
    let mut rng = Rng(99);
    let f_true = 0.812;
    let n = 100;
    let mut t = Vec::with_capacity(n);
    let mut df = Vec::with_capacity(n);
    let err = vec![5.0; n];
    let mut cur = 0.0;
    for i in 0..n {
        cur += 0.14 + 0.4 * rng.uniform();
        let val = if i == 0 {
            0.0 // explicit exact zero difference flux
        } else {
            120.0 * (TAU * f_true * cur).sin() + 40.0 * (TAU * 2.0 * f_true * cur).cos() + 5.0 * rng.normal()
        };
        t.push(cur);
        df.push(val);
    }
    assert!(df.iter().any(|&v| v < -100.0));
    assert!(df.contains(&0.0));

    let grid = Grid::auto(&t, 5.0, 2.0);
    let p_seq = flux_periodogram(&t, &df, &err, grid, 2).expect("flux_periodogram should succeed");
    let p_par = flux_periodogram_par(&t, &df, &err, grid, 2).expect("flux_periodogram_par should succeed");
    assert!(p_seq.iter().zip(&p_par).all(|(a, b)| (a - b).abs() < 1e-12));
    let (imax, pmax) = argmax(&p_seq);
    let f_est = grid.freq(imax);
    eprintln!("Flux periodogram: f_est={f_est:.4} (true {f_true:.4}), power={pmax:.4}");
    assert!((f_est - f_true).abs() < 2.0 * grid.df);
    assert!(pmax > 0.95);
}

#[test]
fn window_function_and_alias_flagging() {
    let mut rng = Rng(777);
    let opt = AliasOptions::default();

    // 1. Ground nightly cadence (~1 sidereal day = 0.997269 d => 1.002738 c/d).
    let t_sid: Vec<f64> = (0..60)
        .map(|k| k as f64 / 1.002_738 + 0.015 * (rng.uniform() - 0.5))
        .collect();
    let grid = Grid { f0: 0.05, df: 0.005, n: 600 };
    let wf = window_function(&t_sid, None, grid);
    let i_sid = ((1.002_738 - grid.f0) / grid.df).round() as usize;
    assert!(wf[i_sid] > 0.9, "expected strong sidereal window peak, got {}", wf[i_sid]);

    let rep_sid = check_aliases(1.002_738, &t_sid, None, &opt);
    eprintln!("Sidereal alias report: {rep_sid:?}");
    assert!(rep_sid.is_alias);
    assert!(rep_sid.window_power_at_peak > 0.9);
    assert!(rep_sid.matched_aliases.iter().any(|s| s.contains("sidereal_day")));

    // Clear genuine non-alias astrophysical frequency (P = 3.21 d => f = 0.3115 c/d).
    let rep_real = check_aliases(0.3115, &t_sid, None, &opt);
    eprintln!("Non-alias astrophysical report: {rep_real:?}");
    assert!(!rep_real.is_alias, "unexpectedly flagged real period: {rep_real:?}");
    assert!(rep_real.window_power_at_peak < 0.1);

    // 2. Gaia 6-hour spin cadence (0.25 d => 4.0 c/d).
    let t_gaia: Vec<f64> = (0..80)
        .map(|k| k as f64 * 0.25 + 0.002 * (rng.uniform() - 0.5))
        .collect();
    let dy_gaia: Vec<f64> = (0..80).map(|i| 0.01 + 0.005 * (i % 3) as f64).collect();
    let rep_gaia = check_aliases(4.0, &t_gaia, Some(&dy_gaia), &opt);
    eprintln!("Gaia 6-h spin alias report: {rep_gaia:?}");
    assert!(rep_gaia.is_alias);
    assert!(rep_gaia.window_power_at_peak > 0.9);
    assert!(rep_gaia.matched_aliases.iter().any(|s| s.contains("gaia_spin_4cd")));

    // Non-alias frequency on Gaia 6-h spin cadence (f = 1.37 c/d).
    let rep_gaia_clean = check_aliases(1.37, &t_gaia, Some(&dy_gaia), &opt);
    eprintln!("Gaia clean report: {rep_gaia_clean:?}");
    assert!(!rep_gaia_clean.is_alias, "unexpectedly flagged 1.37 c/d: {rep_gaia_clean:?}");

    // 3. Roman's bulge cadence (an image every 12.1 minutes for 70 days) has no daily alias, so a true period of a day stays.
    let t_roman: Vec<f64> = (0..8300).map(|k| k as f64 * 12.1 / 1440.0).collect();
    for f in [1.0, 1.002_738, 2.0, 4.0, 8.0, 12.0] {
        let rep = check_aliases(f, &t_roman, None, &opt);
        assert!(!rep.is_alias, "flagged {f} c/d without a gap in the data: {rep:?}");
    }
}

#[test]
fn variability_features_gaussian_vs_coherent_and_batch() {
    let mut rng = Rng(314159);
    let n = 5000;
    let t: Vec<f64> = (0..n).map(|i| i as f64 * 0.1).collect();
    let sigma = 0.05;
    let dy = vec![sigma; n];
    let y_gauss: Vec<f64> = (0..n).map(|_| 15.0 + sigma * rng.normal()).collect();

    let fg = extract_features(&t, &y_gauss, &dy, 0.2).expect("gaussian features");
    eprintln!(
        "Gaussian n={n}: kurt={:.4} eta={:.4} K={:.4} J={:.4} b1={:.4} b2={:.4} chi2r={:.4}",
        fg.kurtosis, fg.von_neumann_eta, fg.stetson_k, fg.stetson_j, fg.beyond_1std, fg.beyond_2std, fg.reduced_chi2
    );
    assert_eq!(fg.n, n);
    assert!(fg.kurtosis.abs() < 0.2, "expected kurtosis ~ 0, got {}", fg.kurtosis);
    assert!((fg.von_neumann_eta - 2.0).abs() < 0.08, "expected eta ~ 2, got {}", fg.von_neumann_eta);
    assert!((fg.stetson_k - 0.798).abs() < 0.02, "expected K ~ 0.798, got {}", fg.stetson_k);
    assert!(fg.stetson_j.abs() < 0.15, "expected J ~ 0, got {}", fg.stetson_j);
    assert!((fg.beyond_1std - 0.317).abs() < 0.025, "expected beyond_1std ~ 0.317, got {}", fg.beyond_1std);
    assert!((fg.beyond_2std - 0.0455).abs() < 0.015, "expected beyond_2std ~ 0.0455, got {}", fg.beyond_2std);
    assert!((fg.reduced_chi2 - 1.0).abs() < 0.08);
    assert!(fg.excess_variance.abs() < 1e-5);

    // Coherent smooth variable star sampled densely relative to its period.
    let n_var = 200;
    let t_var: Vec<f64> = (0..n_var).map(|i| i as f64 * 0.05).collect();
    let dy_var = vec![0.02; n_var];
    let y_var: Vec<f64> = t_var
        .iter()
        .map(|&ti| 15.0 + 0.5 * (TAU * ti / 5.0).sin() + 0.02 * rng.normal())
        .collect();
    let fv = extract_features(&t_var, &y_var, &dy_var, 0.1).expect("variable features");
    eprintln!(
        "Coherent var: eta={:.4} J={:.4} K={:.4} L={:.4} amp={:.4}",
        fv.von_neumann_eta, fv.stetson_j, fv.stetson_k, fv.stetson_l, fv.amplitude
    );
    assert!(fv.von_neumann_eta < 0.5, "expected eta < 0.5, got {}", fv.von_neumann_eta);
    assert!(fv.stetson_j > 2.0, "expected J > 2.0, got {}", fv.stetson_j);
    assert!(fv.stetson_l > 2.0, "expected L > 2.0, got {}", fv.stetson_l);

    // Unsorted timestamps + non-finite filtering produce identical results to sorted clean input.
    let mut idx: Vec<usize> = (0..n_var).rev().collect();
    idx.swap(5, 30);
    let mut t_shuf: Vec<f64> = idx.iter().map(|&i| t_var[i]).collect();
    let mut y_shuf: Vec<f64> = idx.iter().map(|&i| y_var[i]).collect();
    let mut dy_shuf: Vec<f64> = idx.iter().map(|&i| dy_var[i]).collect();
    t_shuf.push(1.0);
    y_shuf.push(f64::NAN);
    dy_shuf.push(0.02);
    let fv_shuf = extract_features(&t_shuf, &y_shuf, &dy_shuf, 0.1).unwrap();
    assert_eq!(fv_shuf.n, n_var);
    assert!((fv_shuf.von_neumann_eta - fv.von_neumann_eta).abs() < 1e-12);
    assert!((fv_shuf.stetson_j - fv.stetson_j).abs() < 1e-12);

    // Small-n returns NaN cleanly without panicking.
    let f0 = extract_features(&[], &[], &[], 0.1).unwrap();
    assert_eq!(f0.n, 0);
    assert!(f0.weighted_mean.is_nan() && f0.stetson_j.is_nan());
    let f1 = extract_features(&[1.0], &[15.0], &[0.1], 0.1).unwrap();
    assert_eq!(f1.n, 1);
    assert_eq!(f1.weighted_mean, 15.0);
    assert!(f1.std.is_nan() && f1.kurtosis.is_nan() && f1.von_neumann_eta.is_nan());
    let f3 = extract_features(&[0.0, 1.0, 2.0], &[10.0, 11.0, 10.5], &[0.1; 3], 0.0).unwrap();
    assert!(f3.skewness.is_finite());
    assert!(f3.kurtosis.is_nan());
    assert!(f3.stetson_j.is_finite()); // pair_dt_days <= 0 uses consecutive fallback

    // Batch extraction matches individual calls.
    let mut t_all = Vec::new();
    let mut y_all = Vec::new();
    let mut dy_all = Vec::new();
    let offsets = [0usize, n, n + n_var, n + n_var + 1];
    t_all.extend_from_slice(&t);
    t_all.extend_from_slice(&t_var);
    t_all.push(2.0);
    y_all.extend_from_slice(&y_gauss);
    y_all.extend_from_slice(&y_var);
    y_all.push(12.0);
    dy_all.extend_from_slice(&dy);
    dy_all.extend_from_slice(&dy_var);
    dy_all.push(0.05);

    let batch = extract_features_batch(&t_all, &y_all, &dy_all, &offsets, 0.2).expect("batch");
    assert_eq!(batch.len(), 3);
    assert!((batch[0].stetson_k - fg.stetson_k).abs() < 1e-12);
    assert!((batch[1].von_neumann_eta - fv.von_neumann_eta).abs() < 1e-12);
    assert_eq!(batch[2].n, 1);
}

#[test]
fn two_band_stetson_j_and_color_slope_achromatic_vs_chromatic() {
    let mut rng = Rng(8888);
    let n = 120;
    let t1: Vec<f64> = (0..n).map(|i| -30.0 + i as f64 * 0.5).collect();
    let t2: Vec<f64> = t1.iter().map(|&ti| ti + 0.04).collect(); // synchronized within 0.04 d

    // Paczyński PSPL magnification bump (u0 = 0.25, tE = 10 d, t0 = 0).
    let mag_pspl = |t: f64| -> f64 {
        let u = (0.25_f64.powi(2) + (t / 10.0).powi(2)).sqrt();
        (u * u + 2.0) / (u * (u * u + 4.0).sqrt())
    };

    // 1. Achromatic microlensing: identical fractional amplification in both bands.
    let f1_base = 100.0;
    let f2_base = 250.0;
    let dy1 = vec![2.0; n];
    let dy2 = vec![5.0; n];
    let y1_ach: Vec<f64> = t1.iter().map(|&ti| f1_base * mag_pspl(ti) + 2.0 * rng.normal()).collect();
    let y2_ach: Vec<f64> = t2.iter().map(|&ti| f2_base * mag_pspl(ti) + 5.0 * rng.normal()).collect();

    let j2_ach = stetson_j_two_band(&t1, &y1_ach, &dy1, &t2, &y2_ach, &dy2, 0.1);
    let cs_ach = color_slope(&t1, &y1_ach, &dy1, &t2, &y2_ach, &dy2, 0.1);
    eprintln!("Achromatic PSPL: J2={j2_ach:.3} slope={:.4}±{:.4} corr={:.4} pairs={}", cs_ach.slope, cs_ach.slope_err, cs_ach.corr, cs_ach.n_pairs);
    assert_eq!(cs_ach.n_pairs, n);
    assert!(j2_ach > 5.0);
    assert!((cs_ach.slope - 1.0).abs() < 0.08, "expected achromatic slope ~ 1.0, got {}", cs_ach.slope);
    assert!(cs_ach.slope_err.is_finite() && cs_ach.slope_err > 0.0);
    assert!(cs_ach.corr > 0.99);

    // 2. Chromatic flare: blue band (band 2) flares 3× more strongly in fractional flux than red band (band 1).
    let y1_chr: Vec<f64> = t1
        .iter()
        .map(|&ti| f1_base * (1.0 + 0.6 * (-(ti.abs() / 3.0)).exp()) + 2.0 * rng.normal())
        .collect();
    let y2_chr: Vec<f64> = t2
        .iter()
        .map(|&ti| f2_base * (1.0 + 1.8 * (-(ti.abs() / 3.0)).exp()) + 5.0 * rng.normal())
        .collect();
    let cs_chr = color_slope(&t1, &y1_chr, &dy1, &t2, &y2_chr, &dy2, 0.1);
    eprintln!("Chromatic flare: slope={:.4}±{:.4} corr={:.4} pairs={}", cs_chr.slope, cs_chr.slope_err, cs_chr.corr, cs_chr.n_pairs);
    assert!(cs_chr.slope > 2.5, "expected chromatic slope > 2.0 (~3.0), got {}", cs_chr.slope);
    assert!((cs_chr.slope - 3.0).abs() < 0.15);
    assert!(cs_chr.corr > 0.95);
}
