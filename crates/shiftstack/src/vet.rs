//! Candidate vetting: split-half persistence, untrimmed consistency, PSF stamp correlation,
//! and `f64` sub-pixel trajectory refinement.

use crate::stack::{self, Candidate, PsiPhiFrame, StackOptions, Trajectory};
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

/// Thresholds controlling [`vet_candidate`].
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct VetOptions {
    pub min_half_snr: f64,
    pub min_split_ratio: f64,
    pub max_untrimmed_ratio: f64,
    pub min_psf_corr: f64,
    pub psf_sigma_px: f64,
}

impl Default for VetOptions {
    fn default() -> Self {
        Self {
            min_half_snr: 3.5,
            min_split_ratio: 0.35,
            max_untrimmed_ratio: 2.0,
            min_psf_corr: 0.5,
            psf_sigma_px: 1.5,
        }
    }
}

/// Diagnostic vetting metrics and refined trajectory for a single candidate.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct VetReport {
    pub snr_first_half: f64,
    pub snr_second_half: f64,
    pub split_ratio: f64,
    pub untrimmed_ratio: f64,
    pub psf_corr: f64,
    pub refined_x0: f64,
    pub refined_y0: f64,
    pub refined_vx: f64,
    pub refined_vy: f64,
    pub pass: bool,
}

/// Builds a `7x7` trimmed flux postage stamp centered on `(x0, y0, vx, vy)`.
pub fn stamp_7x7(
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    x0: f64,
    y0: f64,
    vx: f64,
    vy: f64,
    stack_opt: StackOptions,
) -> [[Option<f64>; 7]; 7] {
    let t0 = frames[0].time_tdb;
    let dts: Vec<f64> = frames.iter().map(|f| f.time_tdb - t0).collect();
    let idxs: Vec<usize> = (0..frames.len()).collect();
    let bil_opt = StackOptions { use_bilinear: true, ..stack_opt };
    let mut stamp = [[None; 7]; 7];
    for (sy, dy) in (-3..=3).enumerate() {
        for (sx, dx) in (-3..=3).enumerate() {
            let st = stack::eval_trajectory_indices(
                frames,
                &dts,
                reflex_shifts,
                &idxs,
                Trajectory { x0: x0 + dx as f64, y0: y0 + dy as f64, vx, vy },
                bil_opt,
            );
            if st.n_epochs > 0 && st.flux.is_finite() {
                stamp[sy][sx] = Some(st.flux);
            }
        }
    }
    stamp
}

fn pearson_psf_corr(stamp: &[[Option<f64>; 7]; 7], psf_sigma_px: f64) -> f64 {
    let inv_2s2 = 0.5 / (psf_sigma_px * psf_sigma_px);
    let mut data = Vec::with_capacity(49);
    let mut tmpl = Vec::with_capacity(49);
    for (sy, dy) in (-3..=3).enumerate() {
        for (sx, dx) in (-3..=3).enumerate() {
            if let Some(val) = stamp[sy][sx] {
                let r2 = (dx * dx + dy * dy) as f64;
                data.push(val);
                tmpl.push((-r2 * inv_2s2).exp());
            }
        }
    }
    if data.len() < 9 {
        return 0.0;
    }
    let n = data.len() as f64;
    let mean_d = data.iter().sum::<f64>() / n;
    let mean_t = tmpl.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut vd = 0.0;
    let mut vt = 0.0;
    for (&d, &t) in data.iter().zip(&tmpl) {
        let dd = d - mean_d;
        let dt = t - mean_t;
        num += dd * dt;
        vd += dd * dd;
        vt += dt * dt;
    }
    let denom = (vd * vt).sqrt();
    if denom > 0.0 && denom.is_finite() { num / denom } else { 0.0 }
}

/// Refines `(x0, y0, vx, vy)` in `f64` using coarse-to-fine coordinate grid search with bilinear sampling.
fn refine_trajectory(
    frames: &[PsiPhiFrame],
    dts: &[f64],
    reflex_shifts: &[(f64, f64)],
    all_idxs: &[usize],
    cand: &Candidate,
    stack_opt: StackOptions,
) -> (f64, f64, f64, f64) {
    let mut min_t = dts[0];
    let mut max_t = dts[0];
    for &dt in dts {
        min_t = min_t.min(dt);
        max_t = max_t.max(dt);
    }
    let span = (max_t - min_t).max(1.0);
    let bil_opt = StackOptions { use_bilinear: true, ..stack_opt };

    let mut bx = cand.x0;
    let mut by = cand.y0;
    let mut bvx = cand.vx;
    let mut bvy = cand.vy;
    let score = |x0, y0, vx, vy| {
        let st = stack::eval_trajectory_indices(
            frames,
            dts,
            reflex_shifts,
            all_idxs,
            Trajectory { x0, y0, vx, vy },
            bil_opt,
        );
        if st.n_epochs >= stack_opt.min_epochs && st.snr.is_finite() {
            st.snr
        } else {
            f64::NEG_INFINITY
        }
    };

    let mut bsnr = score(bx, by, bvx, bvy);
    let mut step_pos = 0.5;
    let mut step_vel = (0.5 / span).clamp(0.02, 0.15);

    for _ in 0..6 {
        // Refine position (x0, y0) holding velocity fixed.
        let (cx, cy) = (bx, by);
        for iy in -2..=2 {
            for ix in -2..=2 {
                let x = cx + ix as f64 * step_pos;
                let y = cy + iy as f64 * step_pos;
                let s = score(x, y, bvx, bvy);
                if s > bsnr {
                    bsnr = s;
                    bx = x;
                    by = y;
                }
            }
        }
        // Refine velocity (vx, vy) holding position fixed.
        let (cvx, cvy) = (bvx, bvy);
        for iy in -2..=2 {
            for ix in -2..=2 {
                let vx = cvx + ix as f64 * step_vel;
                let vy = cvy + iy as f64 * step_vel;
                let s = score(bx, by, vx, vy);
                if s > bsnr {
                    bsnr = s;
                    bvx = vx;
                    bvy = vy;
                }
            }
        }
        step_pos *= 0.5;
        step_vel *= 0.5;
    }

    // Bilinear interpolation peaks on integer pixel corners; refine sub-pixel position and velocity
    // via background-subtracted flux-weighted centroids of the two temporal halves.
    let half_centroid = |idxs: &[usize]| -> Option<(f64, f64, f64)> {
        if idxs.is_empty() {
            return None;
        }
        let mean_dt = idxs.iter().map(|&i| dts[i]).sum::<f64>() / idxs.len() as f64;
        let mut vals = [[None::<f64>; 7]; 7];
        let mut peak = f64::NEG_INFINITY;
        let mut border = Vec::with_capacity(24);
        for (sy, dy) in (-3i32..=3).enumerate() {
            for (sx, dx) in (-3i32..=3).enumerate() {
                let st = stack::eval_trajectory_indices(
                    frames,
                    dts,
                    reflex_shifts,
                    idxs,
                    Trajectory { x0: bx + dx as f64, y0: by + dy as f64, vx: bvx, vy: bvy },
                    bil_opt,
                );
                if st.n_epochs > 0 && st.flux.is_finite() {
                    vals[sy][sx] = Some(st.flux);
                    if dx.abs() <= 2 && dy.abs() <= 2 && st.flux > peak {
                        peak = st.flux;
                    }
                    if dx.abs() == 3 || dy.abs() == 3 {
                        border.push(st.flux);
                    }
                }
            }
        }
        if !(peak > 0.0) || !peak.is_finite() {
            return None;
        }
        let bg = if border.is_empty() {
            0.0
        } else {
            border.sort_by(f64::total_cmp);
            border[border.len() / 2]
        };
        let thr = bg + 0.25 * (peak - bg).max(0.0);
        let mut wsum = 0.0;
        let mut wx = 0.0;
        let mut wy = 0.0;
        for (sy, dy) in (-2..=2).enumerate() {
            for (sx, dx) in (-2..=2).enumerate() {
                if let Some(v) = vals[sy + 1][sx + 1]
                    && v > thr
                {
                    let w = v - bg;
                    wsum += w;
                    wx += w * dx as f64;
                    wy += w * dy as f64;
                }
            }
        }
        if !(wsum > 0.0) {
            return None;
        }
        let ox = wx / wsum;
        let oy = wy / wsum;
        if ox.abs() <= 1.5 && oy.abs() <= 1.5 {
            Some((mean_dt, ox, oy))
        } else {
            None
        }
    };

    let mid = all_idxs.len() / 2;
    if let (Some((t1, dx1, dy1)), Some((t2, dx2, dy2))) =
        (half_centroid(&all_idxs[..mid]), half_centroid(&all_idxs[mid..]))
        && (t2 - t1).abs() > 0.1
    {
        let dvx = (dx2 - dx1) / (t2 - t1);
        let dvy = (dy2 - dy1) / (t2 - t1);
        let dx0 = dx1 - dvx * t1;
        let dy0 = dy1 - dvy * t1;
        if dx0.abs() <= 1.5 && dy0.abs() <= 1.5 && dvx.abs() <= 0.2 && dvy.abs() <= 0.2 {
            bx += dx0;
            by += dy0;
            bvx += dvx;
            bvy += dvy;
        }
    } else if let Some((_, dx, dy)) = half_centroid(all_idxs) {
        bx += dx;
        by += dy;
    }

    (bx, by, bvx, bvy)
}

/// Evaluates split-half persistence, untrimmed consistency, PSF stamp correlation, and `f64`
/// sub-pixel trajectory refinement for a shift-and-stack candidate.
pub fn vet_candidate(
    cand: &Candidate,
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    stack_opt: StackOptions,
    vet_opt: VetOptions,
) -> Result<VetReport> {
    ensure!(!frames.is_empty(), "frames must not be empty");
    ensure!(reflex_shifts.len() == frames.len(), "reflex_shifts length mismatch");
    ensure!(vet_opt.psf_sigma_px > 0.0 && vet_opt.psf_sigma_px.is_finite(), "psf_sigma_px must be positive and finite");

    let t0 = frames[0].time_tdb;
    let dts: Vec<f64> = frames.iter().map(|f| f.time_tdb - t0).collect();
    let mut order: Vec<usize> = (0..frames.len()).collect();
    order.sort_by(|&a, &b| frames[a].time_tdb.total_cmp(&frames[b].time_tdb));

    let (rx0, ry0, rvx, rvy) = refine_trajectory(frames, &dts, reflex_shifts, &order, cand, stack_opt);

    let bil_opt = StackOptions { use_bilinear: true, ..stack_opt };
    let traj = Trajectory { x0: rx0, y0: ry0, vx: rvx, vy: rvy };
    let full = stack::eval_trajectory_indices(frames, &dts, reflex_shifts, &order, traj, bil_opt);

    let mid = order.len() / 2;
    let first = stack::eval_trajectory_indices(frames, &dts, reflex_shifts, &order[..mid], traj, bil_opt);
    let second = stack::eval_trajectory_indices(frames, &dts, reflex_shifts, &order[mid..], traj, bil_opt);

    let snr_first_half = first.snr;
    let snr_second_half = second.snr;
    let hi = snr_first_half.max(snr_second_half);
    let lo = snr_first_half.min(snr_second_half).max(0.0);
    let split_ratio = if hi > 0.0 && hi.is_finite() { lo / hi } else { 0.0 };

    let ratio_cand = if cand.snr > 0.0 && cand.snr.is_finite() {
        cand.snr_untrimmed.abs() / cand.snr
    } else {
        f64::INFINITY
    };
    let ratio_ref = if full.snr > 0.0 && full.snr.is_finite() {
        full.snr_untrimmed.abs() / full.snr
    } else {
        f64::INFINITY
    };
    let untrimmed_ratio = ratio_cand.max(ratio_ref);

    let stamp = stamp_7x7(frames, reflex_shifts, rx0, ry0, rvx, rvy, stack_opt);
    let psf_corr = pearson_psf_corr(&stamp, vet_opt.psf_sigma_px);

    let pass = snr_first_half >= vet_opt.min_half_snr
        && snr_second_half >= vet_opt.min_half_snr
        && split_ratio >= vet_opt.min_split_ratio
        && untrimmed_ratio <= vet_opt.max_untrimmed_ratio
        && psf_corr >= vet_opt.min_psf_corr;

    Ok(VetReport {
        snr_first_half,
        snr_second_half,
        split_ratio,
        untrimmed_ratio,
        psf_corr,
        refined_x0: rx0,
        refined_y0: ry0,
        refined_vx: rvx,
        refined_vy: rvy,
        pass,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vetting_rejects_single_frame_spike_and_accepts_persistent_psf() {
        let (nx, ny, n) = (21, 21, 24);
        let shifts = vec![(0.0, 0.0); n];
        let stack_opt = StackOptions {
            min_snr: 5.0,
            min_epochs: 5,
            clip_sigma: 0.0,
            trim_top_k: 0,
            cluster_px: 2.0,
            cluster_vel: 0.2,
            use_bilinear: false,
        };
        let vet_opt = VetOptions::default();

        // Persistent Gaussian PSF source at (10.3, 10.7) moving at (0.0, 0.0).
        let mut good_frames = Vec::with_capacity(n);
        for k in 0..n {
            let mut diff = vec![0.0f32; nx * ny];
            let sigma = vec![1.0f32; nx * ny];
            for y in 0..ny {
                for x in 0..nx {
                    let r2 = (x as f64 - 10.3).powi(2) + (y as f64 - 10.7).powi(2);
                    diff[y * nx + x] = (2.5 * (-0.5 * r2 / (1.5 * 1.5)).exp()) as f32;
                }
            }
            good_frames.push(PsiPhiFrame::from_diff_sigma(&diff, &sigma, nx, ny, k as f64, [0.0; 3]).unwrap());
        }
        let good_cand = Candidate {
            x0: 10.0,
            y0: 11.0,
            vx: 0.01,
            vy: -0.01,
            snr: 12.0,
            snr_untrimmed: 12.0,
            flux: 2.4,
            flux_err: 0.2,
            n_epochs: n,
            n_trimmed: 0,
        };
        let good_rep = vet_candidate(&good_cand, &good_frames, &shifts, stack_opt, vet_opt).unwrap();
        assert!(good_rep.pass, "good candidate failed vetting: {good_rep:?}");
        assert!((good_rep.refined_x0 - 10.3).abs() < 0.05);
        assert!((good_rep.refined_y0 - 10.7).abs() < 0.05);
        assert!(good_rep.psf_corr > 0.95);

        // Single-frame 25-sigma cosmic ray spike in epoch 0 (fails split-half and PSF correlation).
        let mut cr_frames = Vec::with_capacity(n);
        for k in 0..n {
            let mut diff = vec![0.0f32; nx * ny];
            let sigma = vec![1.0f32; nx * ny];
            if k == 0 {
                diff[10 * nx + 10] = 25.0;
            }
            cr_frames.push(PsiPhiFrame::from_diff_sigma(&diff, &sigma, nx, ny, k as f64, [0.0; 3]).unwrap());
        }
        let cr_cand = Candidate {
            x0: 10.0,
            y0: 10.0,
            vx: 0.0,
            vy: 0.0,
            snr: 25.0 / (n as f64).sqrt(),
            snr_untrimmed: 25.0 / (n as f64).sqrt(),
            flux: 25.0 / n as f64,
            flux_err: 1.0 / (n as f64).sqrt(),
            n_epochs: n,
            n_trimmed: 0,
        };
        let cr_rep = vet_candidate(&cr_cand, &cr_frames, &shifts, stack_opt, vet_opt).unwrap();
        assert!(!cr_rep.pass, "CR spike must fail vetting: {cr_rep:?}");
    }
}
