//! Level 2 end-to-end recovery test: 64-epoch curved L2 reflex stack at 45 AU with a faint
//! 1.8-sigma/frame TNO and 10 bright 25-sigma single-frame cosmic rays.

use photdata::column;
use photdata::schema::Table;
use photdata::store::Store;
use shiftstack::{
    GpuMode, PsiPhiFrame, StackOptions, VelocityGrid, VetOptions, export, reflex_pixel_shifts, search,
    vet_candidate,
};
use std::time::{SystemTime, UNIX_EPOCH};

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn u01(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn gauss(&mut self) -> f64 {
        let u1 = self.u01().max(1e-12);
        let u2 = self.u01();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}

#[test]
fn recovers_faint_tno_with_l2_reflex_rejects_crs_and_exports_store() {
    let (nx, ny, n_epochs) = (64usize, 64usize, 64usize);
    let dt_step = 0.5;
    let t_start = 2461000.0;
    let t_mid = t_start + 0.5 * (n_epochs - 1) as f64 * dt_step;

    // Circular Sun-Earth L2 orbit inclined by Earth's obliquity; viewed near quadrature
    // (ra=90 deg, dec=23.44 deg) so reflex motion forms a strong curved arc across the 31.5-day span.
    let r_l2 = 1.01_f64;
    let omega = std::f64::consts::TAU / 365.25636;
    let (se, ce) = 23.439291_f64.to_radians().sin_cos();
    let ra0 = 90.0;
    let dec0 = 23.439291;
    let pixel_scale_arcsec = 20.0;
    let dist_au = 45.0;

    let stub_frames: Vec<PsiPhiFrame> = (0..n_epochs)
        .map(|k| {
            let t = t_start + k as f64 * dt_step;
            let th = omega * (t - t_mid);
            let obs = [r_l2 * th.cos(), r_l2 * th.sin() * ce, r_l2 * th.sin() * se];
            PsiPhiFrame { nx, ny, time_tdb: t, observer_au: obs, psi: Vec::new(), phi: Vec::new() }
        })
        .collect();
    let reflex_shifts = reflex_pixel_shifts(&stub_frames, ra0, dec0, pixel_scale_arcsec, dist_au);

    let max_rx = reflex_shifts.iter().map(|s| s.0.abs()).fold(0.0f64, f64::max);
    let mid_rx = reflex_shifts[n_epochs / 2].0;
    assert!(max_rx > 7.0 && mid_rx.abs() > 7.0, "expected strong curved L2 reflex arc, mid_rx={mid_rx} max_rx={max_rx}");

    // True faint TNO trajectory anchored at t_start.
    let true_x0 = 18.35;
    let true_y0 = 24.62;
    let true_vx = 0.42;
    let true_vy = 0.28;
    let tno_amp = 1.8;
    let psf_sigma = 1.5;

    let mut rng = Rng(0x710c_0de5_1234_5678);
    let mut frames = Vec::with_capacity(n_epochs);
    // 10 bright 25-sigma single-frame cosmic rays at distinct pixels/epochs.
    let cosmic_rays: [(usize, usize, usize); 10] = [
        (2, 10, 10),
        (7, 50, 12),
        (13, 35, 48),
        (19, 14, 42),
        (25, 44, 20),
        (31, 28, 30),
        (38, 52, 52),
        (45, 8, 25),
        (52, 38, 15),
        (59, 48, 40),
    ];

    let mut single_frame_tno_max = 0.0f64;
    for k in 0..n_epochs {
        let t = t_start + k as f64 * dt_step;
        let dt = t - t_start;
        let (rx, ry) = reflex_shifts[k];
        let mut diff = vec![0.0f32; nx * ny];
        let sigma = vec![1.0f32; nx * ny];
        for v in &mut diff {
            *v = rng.gauss() as f32;
        }

        let tx = true_x0 + true_vx * dt + rx;
        let ty = true_y0 + true_vy * dt + ry;
        assert!(tx >= 4.0 && tx <= (nx - 5) as f64 && ty >= 4.0 && ty <= (ny - 5) as f64, "TNO left frame at k={k}: ({tx}, {ty})");

        for y in 0..ny {
            for x in 0..nx {
                let r2 = (x as f64 - tx).powi(2) + (y as f64 - ty).powi(2);
                let val = tno_amp * (-0.5 * r2 / (psf_sigma * psf_sigma)).exp();
                diff[y * nx + x] += val as f32;
            }
        }
        let ix = tx.round() as usize;
        let iy = ty.round() as usize;
        single_frame_tno_max = single_frame_tno_max.max(diff[iy * nx + ix] as f64);

        for &(ck, cx, cy) in &cosmic_rays {
            if ck == k {
                diff[cy * nx + cx] += 25.0;
            }
        }

        frames.push(PsiPhiFrame::from_diff_sigma(&diff, &sigma, nx, ny, t, stub_frames[k].observer_au).unwrap());
    }
    assert!(single_frame_tno_max < 5.0, "TNO should stay below 5-sigma in individual frames, got {single_frame_tno_max}");

    let grid = VelocityGrid {
        vx_min: 0.20,
        vx_max: 0.60,
        vx_steps: 9,
        vy_min: 0.10,
        vy_max: 0.50,
        vy_steps: 9,
    };
    let stack_opt = StackOptions {
        min_snr: 7.0,
        min_epochs: 32,
        clip_sigma: 5.0,
        trim_top_k: 2,
        cluster_px: 6.0,
        cluster_vel: 0.3,
        use_bilinear: false,
    };

    // Run on GPU if available (ForceAny exercises lavapipe in CI), otherwise CPU.
    #[cfg(feature = "gpu")]
    let mode = if shiftstack::gpu::GpuStacker::new(GpuMode::ForceAny).ok().flatten().is_some() {
        GpuMode::ForceAny
    } else {
        GpuMode::Off
    };
    #[cfg(not(feature = "gpu"))]
    let mode = GpuMode::Off;

    let cands = search(&frames, &reflex_shifts, grid, stack_opt, mode).unwrap();
    assert!(!cands.is_empty(), "failed to detect faint TNO");

    let vet_opt = VetOptions {
        min_half_snr: 4.5,
        min_split_ratio: 0.4,
        max_untrimmed_ratio: 2.0,
        min_psf_corr: 0.6,
        psf_sigma_px: psf_sigma,
    };

    let mut passed = Vec::new();
    for c in &cands {
        let rep = vet_candidate(c, &frames, &reflex_shifts, stack_opt, vet_opt).unwrap();
        if rep.pass {
            passed.push((c.clone(), rep));
        }
    }

    assert_eq!(passed.len(), 1, "expected exactly 1 vetted TNO (0 cosmic rays), got {passed:?}");
    let (best, rep) = &passed[0];
    let pos_err = (rep.refined_x0 - true_x0).hypot(rep.refined_y0 - true_y0);
    let vel_err = (rep.refined_vx - true_vx).hypot(rep.refined_vy - true_vy);
    assert!(best.snr > 12.0, "expected stacked SNR > 12, got {}", best.snr);
    assert!(pos_err < 0.5, "position error {pos_err:.4} px >= 0.5 px (refined=({}, {}))", rep.refined_x0, rep.refined_y0);
    assert!(vel_err < 0.05, "velocity error {vel_err:.4} px/day >= 0.05 (refined=({}, {}))", rep.refined_vx, rep.refined_vy);

    // Ensure none of the 10 bright 25-sigma cosmic rays leaked into vetted detections,
    // and verify vet_candidate itself rejects 100% of them even if trimming is disabled.
    let untrimmed_opt = StackOptions { trim_top_k: 0, clip_sigma: 0.0, ..stack_opt };
    for &(ck, cx, cy) in &cosmic_rays {
        let t_cr = ck as f64 * dt_step;
        let px = rep.refined_x0 + rep.refined_vx * t_cr + reflex_shifts[ck].0;
        let py = rep.refined_y0 + rep.refined_vy * t_cr + reflex_shifts[ck].1;
        assert!((px - cx as f64).hypot(py - cy as f64) > 2.0, "candidate matched CR {ck} at ({cx},{cy})");

        let cr_x0 = cx as f64 - reflex_shifts[ck].0;
        let cr_y0 = cy as f64 - reflex_shifts[ck].1;
        let cr_cand = shiftstack::Candidate {
            x0: cr_x0,
            y0: cr_y0,
            vx: 0.0,
            vy: 0.0,
            snr: 25.0 / (n_epochs as f64).sqrt(),
            snr_untrimmed: 25.0,
            flux: 25.0 / n_epochs as f64,
            flux_err: 1.0 / (n_epochs as f64).sqrt(),
            n_epochs,
            n_trimmed: 0,
        };
        let cr_rep = vet_candidate(&cr_cand, &frames, &reflex_shifts, untrimmed_opt, vet_opt).unwrap();
        assert!(!cr_rep.pass, "CR {ck} at ({cx},{cy}) unexpectedly passed vetting: {cr_rep:?}");
    }

    // Without L2 reflex curvature correction, the TNO must not stack to >12 sigma.
    let zero_shifts = vec![(0.0, 0.0); n_epochs];
    let uncorr = search(&frames, &zero_shifts, grid, stack_opt, GpuMode::Off).unwrap();
    let max_uncorr_snr = uncorr.iter().map(|c| c.snr).fold(0.0f64, f64::max);
    assert!(max_uncorr_snr < best.snr * 0.7, "expected reflex correction to boost SNR strongly: corr={} uncorr={max_uncorr_snr}", best.snr);

    // Export to a temporary photdata::Store and verify Table::check passes on both tables.
    let stamp = SystemTime::now().duration_since(UNIX_EPOCH).unwrap().as_nanos();
    let tmp_dir = std::env::temp_dir().join(format!("shiftstack_recovery_{}_{stamp}", std::process::id()));
    let store = Store::new(&tmp_dir);
    let deg_per_px = pixel_scale_arcsec / 3600.0;
    let cos_dec = dec0.to_radians().cos();
    let pixel_to_sky = |x: f64, y: f64| {
        let ra = ra0 + (x - 32.0) * deg_per_px / cos_dec;
        let dec = dec0 + (y - 32.0) * deg_per_px;
        (ra, dec)
    };
    let (n_ev, n_det) = export::export_to_store(&store, "synth_tno", "field01", "F146", std::slice::from_ref(best), &frames, &reflex_shifts, pixel_to_sky).unwrap();
    assert_eq!(n_ev, 1);
    assert!(n_det >= 32, "expected forced detections across track, got {n_det}");

    let ev_files = store.files(Table::Events, Some("synth_tno")).unwrap();
    let det_files = store.files(Table::Detections, Some("synth_tno")).unwrap();
    assert_eq!(ev_files.len(), 1);
    assert_eq!(det_files.len(), 1);

    let ev_fields = Table::Events.fields();
    let det_fields = Table::Detections.fields();
    let ev_cols: Vec<&str> = ev_fields.iter().map(|f| f.name().as_str()).collect();
    let det_cols: Vec<&str> = det_fields.iter().map(|f| f.name().as_str()).collect();
    let ev_batches = store.read(Table::Events, Some("synth_tno"), &ev_cols, None).unwrap();
    let det_batches = store.read(Table::Detections, Some("synth_tno"), &det_cols, None).unwrap();
    assert_eq!(ev_batches.len(), 1);
    assert_eq!(det_batches.len(), 1);
    Table::Events.check(&ev_batches[0]).unwrap();
    Table::Detections.check(&det_batches[0]).unwrap();
    assert_eq!(column::texts(&ev_batches[0], "kind").unwrap(), [Some("moving".to_string())]);
    assert_eq!(column::texts(&ev_batches[0], "search").unwrap(), [Some("shiftstack".to_string())]);
    assert!(column::truths(&det_batches[0], "forced").unwrap().into_iter().all(|v| v));

    // The saved track must follow the body, parallax included, and hold its light.
    let b = &det_batches[0];
    let n = |c: &str| column::numbers(b, c).unwrap();
    let (time, ra, dec, snr) = (n("time"), n("ra"), n("dec"), n("snr"));
    for i in 0..time.len() {
        let k = ((time[i] - t_start) / dt_step).round() as usize;
        let dt = time[i] - t_start;
        let (ra_t, dec_t) = pixel_to_sky(true_x0 + true_vx * dt + reflex_shifts[k].0, true_y0 + true_vy * dt + reflex_shifts[k].1);
        let off = photdata::sky::separation(ra_t, dec_t, ra[i], dec[i]) / deg_per_px;
        assert!(off < 2.0, "epoch {k}: saved {off:.1} px from the body");
    }
    let mean_snr = snr.iter().sum::<f64>() / snr.len() as f64;
    assert!(mean_snr > 1.0, "the saved rows miss the body: mean significance {mean_snr:.2} of {tno_amp}");
    let (x_a, x_b) = (pixel_to_sky(true_x0, true_y0), {
        let (dt, s) = ((n_epochs - 1) as f64 * dt_step, reflex_shifts[n_epochs - 1]);
        pixel_to_sky(true_x0 + true_vx * dt + s.0, true_y0 + true_vy * dt + s.1)
    });
    let rate = (x_b.1 - x_a.1) / ((n_epochs - 1) as f64 * dt_step) * 150.0;
    let saved = column::numbers(&ev_batches[0], "rate_dec").unwrap()[0];
    assert!((rate - saved).abs() < 0.1 * pixel_scale_arcsec / 24.0, "rate {saved} arcsec/h, true {rate}");

    let _ = std::fs::remove_dir_all(&tmp_dir);
    eprintln!(
        "recovery mode={mode:?} snr={:.2} uncorr_max={max_uncorr_snr:.2} pos_err={pos_err:.3}px vel_err={vel_err:.4}px/d psf_corr={:.3} split=({:.2},{:.2}) exported=({n_ev},{n_det})",
        best.snr, rep.psf_corr, rep.snr_first_half, rep.snr_second_half
    );
}
