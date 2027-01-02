//! CPU KBMOD-style shift-and-stack engine and shared data structures.

use anyhow::{Result, ensure};
use diffphot::zogy::ZogyResult;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// A single epoch's likelihood (`psi = diff / var`) and inverse-variance (`phi = 1 / var`) images.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct PsiPhiFrame {
    pub nx: usize,
    pub ny: usize,
    pub time_tdb: f64,
    pub observer_au: [f64; 3],
    pub psi: Vec<f32>,
    pub phi: Vec<f32>,
}

impl PsiPhiFrame {
    /// Builds a `(psi, phi)` frame from difference and 1-sigma noise images.
    ///
    /// Non-finite pixels or pixels with `sigma <= 0` are masked to `psi = 0, phi = 0`.
    pub fn from_diff_sigma(
        diff: &[f32],
        sigma: &[f32],
        nx: usize,
        ny: usize,
        time_tdb: f64,
        observer_au: [f64; 3],
    ) -> Result<Self> {
        ensure!(nx > 0 && ny > 0, "frame dimensions must be positive");
        let npix = nx.checked_mul(ny).ok_or_else(|| anyhow::anyhow!("frame size overflow"))?;
        ensure!(diff.len() == npix, "diff length {} != {nx}*{ny}", diff.len());
        ensure!(sigma.len() == npix, "sigma length {} != {nx}*{ny}", sigma.len());
        ensure!(time_tdb.is_finite(), "time_tdb must be finite");
        ensure!(observer_au.iter().all(|v| v.is_finite()), "observer_au must be finite");

        let mut psi = vec![0.0f32; npix];
        let mut phi = vec![0.0f32; npix];
        for i in 0..npix {
            let d = diff[i] as f64;
            let s = sigma[i] as f64;
            if d.is_finite() && s.is_finite() && s > 0.0 {
                let var = s * s;
                if var > 0.0 && var.is_finite() {
                    let p = (d / var) as f32;
                    let w = (1.0 / var) as f32;
                    if p.is_finite() && w.is_finite() && w > 0.0 {
                        psi[i] = p;
                        phi[i] = w;
                    }
                }
            }
        }
        Ok(Self { nx, ny, time_tdb, observer_au, psi, phi })
    }

    /// Builds a `(psi, phi)` frame from a [`ZogyResult`], matched to the star image.
    ///
    /// `psi / sqrt(phi)` is ZOGY's score (noise of 1 per pixel) and `psi / phi` is the flux of a point source centered on the
    /// pixel, in the units in which the two images were given with `flux_new` and `flux_ref`. `res.variance` belongs to the
    /// matched filter, not to the difference image `res.diff`, which has noise of 1 by construction.
    ///
    /// The images are smoothed once more by the star image. So give [`crate::VetOptions::psf_sigma_px`] the width of a star in
    /// the matched image: `sqrt(2)` times that of the difference image, if it is a Gaussian.
    ///
    /// Non-finite pixels or pixels with `variance <= 0` are masked to `psi = 0, phi = 0`.
    pub fn from_zogy(res: &ZogyResult, time_tdb: f64, observer_au: [f64; 3]) -> Self {
        let nx = res.diff.nx;
        let ny = res.diff.ny;
        let npix = nx * ny;
        assert_eq!(res.score.data.len(), npix, "ZogyResult score length mismatch");
        assert_eq!(res.variance.len(), npix, "ZogyResult variance length mismatch");
        assert!(time_tdb.is_finite(), "time_tdb must be finite");
        assert!(observer_au.iter().all(|v| v.is_finite()), "observer_au must be finite");

        // What the matched filter gives for a source of flux 1, at its center.
        let response = res.flux_norm * res.flux_norm * res.psf_diff.data.iter().map(|&p| (p as f64).powi(2)).sum::<f64>();

        let mut psi = vec![0.0f32; npix];
        let mut phi = vec![0.0f32; npix];
        for i in 0..npix {
            let score = res.score.data[i] as f64;
            let var = res.variance[i] as f64;
            if score.is_finite() && var.is_finite() && var > 0.0 {
                let root = response / var.sqrt();
                let p = (score * root) as f32;
                let w = (root * root) as f32;
                if p.is_finite() && w.is_finite() && w > 0.0 {
                    psi[i] = p;
                    phi[i] = w;
                }
            }
        }
        Self { nx, ny, time_tdb, observer_au, psi, phi }
    }
}

/// Rectangular trial-velocity grid in pixels per day.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct VelocityGrid {
    pub vx_min: f64,
    pub vx_max: f64,
    pub vx_steps: usize,
    pub vy_min: f64,
    pub vy_max: f64,
    pub vy_steps: usize,
}

impl VelocityGrid {
    /// Returns all trial `(vx, vy)` pairs in row-major order (`vy_idx * vx_steps + vx_idx`).
    pub fn velocities(&self) -> Vec<(f64, f64)> {
        if self.vx_steps == 0 || self.vy_steps == 0 {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(self.vx_steps * self.vy_steps);
        for iy in 0..self.vy_steps {
            let vy = if self.vy_steps <= 1 {
                self.vy_min
            } else {
                self.vy_min + (self.vy_max - self.vy_min) * (iy as f64 / (self.vy_steps - 1) as f64)
            };
            for ix in 0..self.vx_steps {
                let vx = if self.vx_steps <= 1 {
                    self.vx_min
                } else {
                    self.vx_min + (self.vx_max - self.vx_min) * (ix as f64 / (self.vx_steps - 1) as f64)
                };
                out.push((vx, vy));
            }
        }
        out
    }

    pub fn velocity_at(&self, vx_idx: usize, vy_idx: usize) -> (f64, f64) {
        let vx = if self.vx_steps <= 1 {
            self.vx_min
        } else {
            self.vx_min + (self.vx_max - self.vx_min) * (vx_idx as f64 / (self.vx_steps - 1) as f64)
        };
        let vy = if self.vy_steps <= 1 {
            self.vy_min
        } else {
            self.vy_min + (self.vy_max - self.vy_min) * (vy_idx as f64 / (self.vy_steps - 1) as f64)
        };
        (vx, vy)
    }
}

/// Configuration for shift-and-stack coaddition, outlier rejection, and NMS clustering.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct StackOptions {
    pub min_snr: f64,
    pub min_epochs: usize,
    pub clip_sigma: f64,
    pub trim_top_k: usize,
    pub cluster_px: f64,
    pub cluster_vel: f64,
    pub use_bilinear: bool,
}

impl Default for StackOptions {
    fn default() -> Self {
        Self {
            min_snr: 7.0,
            min_epochs: 5,
            clip_sigma: 0.0,
            trim_top_k: 2,
            cluster_px: 2.0,
            cluster_vel: 0.2,
            use_bilinear: false,
        }
    }
}

/// Per-pixel winning trajectory summary returned by [`best_map_cpu`] and the GPU kernel.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
#[cfg_attr(feature = "gpu", derive(bytemuck::Pod, bytemuck::Zeroable))]
pub struct PixelBest {
    pub snr: f32,
    pub flux: f32,
    pub flux_err: f32,
    pub vx_idx: u32,
    pub vy_idx: u32,
    pub n_epochs: u32,
    pub snr_untrimmed: f32,
    pub n_trimmed: u32,
}

/// Clustered shift-and-stack detection candidate anchored at `frames[0].time_tdb`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Candidate {
    pub x0: f64,
    pub y0: f64,
    pub vx: f64,
    pub vy: f64,
    pub snr: f64,
    pub snr_untrimmed: f64,
    pub flux: f64,
    pub flux_err: f64,
    pub n_epochs: usize,
    pub n_trimmed: usize,
}

/// Output of coadding a single trajectory in `f64`.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct TrajectoryStats {
    pub snr: f64,
    pub snr_untrimmed: f64,
    pub flux: f64,
    pub flux_err: f64,
    pub n_epochs: usize,
    pub n_trimmed: usize,
}

pub(crate) fn validate_inputs(
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    grid: VelocityGrid,
    opt: StackOptions,
) -> Result<(usize, usize)> {
    ensure!(!frames.is_empty(), "frames must not be empty");
    let nx = frames[0].nx;
    let ny = frames[0].ny;
    ensure!(nx > 0 && ny > 0, "frame dimensions must be positive");
    let npix = nx.checked_mul(ny).ok_or_else(|| anyhow::anyhow!("frame size overflow"))?;
    for (i, f) in frames.iter().enumerate() {
        ensure!(f.nx == nx && f.ny == ny, "frame {i} dimensions {}x{} != {nx}x{ny}", f.nx, f.ny);
        ensure!(f.psi.len() == npix && f.phi.len() == npix, "frame {i} buffer length mismatch");
        ensure!(f.time_tdb.is_finite(), "frame {i} time_tdb is non-finite");
    }
    ensure!(
        reflex_shifts.len() == frames.len(),
        "reflex_shifts length {} != frames length {}",
        reflex_shifts.len(),
        frames.len()
    );
    for (i, &(rx, ry)) in reflex_shifts.iter().enumerate() {
        ensure!(rx.is_finite() && ry.is_finite(), "reflex shift {i} is non-finite");
    }
    ensure!(grid.vx_steps >= 1 && grid.vy_steps >= 1, "velocity grid must have at least 1 step per axis");
    ensure!(
        grid.vx_min.is_finite() && grid.vx_max.is_finite() && grid.vy_min.is_finite() && grid.vy_max.is_finite(),
        "velocity grid bounds must be finite"
    );
    ensure!(grid.vx_min <= grid.vx_max && grid.vy_min <= grid.vy_max, "velocity grid min > max");
    ensure!(opt.min_snr.is_finite(), "min_snr must be finite");
    ensure!(opt.min_epochs >= 1, "min_epochs must be >= 1");
    ensure!(opt.clip_sigma >= 0.0 && opt.clip_sigma.is_finite(), "clip_sigma must be non-negative and finite");
    ensure!(opt.cluster_px >= 0.0 && opt.cluster_px.is_finite(), "cluster_px must be non-negative and finite");
    ensure!(opt.cluster_vel >= 0.0 && opt.cluster_vel.is_finite(), "cluster_vel must be non-negative and finite");
    Ok((nx, ny))
}

/// Samples `(psi, phi)` from `frame` at pixel-center coordinates `(xk, yk)`.
///
/// Nearest-neighbor uses `floor(x + 0.5)` so CPU and WGSL agree on half-integer ties.
#[inline]
pub(crate) fn sample_frame_f64(frame: &PsiPhiFrame, xk: f64, yk: f64, use_bilinear: bool) -> (f64, f64) {
    let nx = frame.nx;
    let ny = frame.ny;
    if !use_bilinear {
        let ix = (xk + 0.5).floor() as isize;
        let iy = (yk + 0.5).floor() as isize;
        if ix < 0 || ix >= nx as isize || iy < 0 || iy >= ny as isize {
            return (0.0, 0.0);
        }
        let idx = iy as usize * nx + ix as usize;
        return (frame.psi[idx] as f64, frame.phi[idx] as f64);
    }

    let max_x = (nx - 1) as f64;
    let max_y = (ny - 1) as f64;
    if xk < 0.0 || xk > max_x || yk < 0.0 || yk > max_y {
        return (0.0, 0.0);
    }
    let x0 = xk.floor() as usize;
    let y0 = yk.floor() as usize;
    let x1 = (x0 + 1).min(nx - 1);
    let y1 = (y0 + 1).min(ny - 1);
    let fx = xk - x0 as f64;
    let fy = yk - y0 as f64;
    let w00 = (1.0 - fx) * (1.0 - fy);
    let w10 = fx * (1.0 - fy);
    let w01 = (1.0 - fx) * fy;
    let w11 = fx * fy;

    let i00 = y0 * nx + x0;
    let i10 = y0 * nx + x1;
    let i01 = y1 * nx + x0;
    let i11 = y1 * nx + x1;
    let psi = w00 * frame.psi[i00] as f64
        + w10 * frame.psi[i10] as f64
        + w01 * frame.psi[i01] as f64
        + w11 * frame.psi[i11] as f64;
    let phi = w00 * frame.phi[i00] as f64
        + w10 * frame.phi[i10] as f64
        + w01 * frame.phi[i01] as f64
        + w11 * frame.phi[i11] as f64;
    (psi, phi)
}

/// Trial linear trajectory anchored at `frames[0].time_tdb`.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Trajectory {
    pub x0: f64,
    pub y0: f64,
    pub vx: f64,
    pub vy: f64,
}

/// Evaluates a trajectory over `epoch_indices` using deferred top-K positive outlier trimming
/// followed by optional `|s_k| > clip_sigma` clipping, avoiding cancellation from extreme outliers.
pub(crate) fn eval_trajectory_indices(
    frames: &[PsiPhiFrame],
    dts: &[f64],
    reflex_shifts: &[(f64, f64)],
    epoch_indices: &[usize],
    traj: Trajectory,
    opt: StackOptions,
) -> TrajectoryStats {
    let Trajectory { x0, y0, vx, vy } = traj;
    let StackOptions { trim_top_k, clip_sigma, use_bilinear, .. } = opt;
    let clip_on = clip_sigma > 0.0;
    let mut raw_psi = 0.0f64;
    let mut raw_phi = 0.0f64;
    let mut raw_n = 0usize;

    let mut sum_psi = 0.0f64;
    let mut sum_phi = 0.0f64;
    let mut kept_n = 0usize;

    let mut top0 = (0.0f64, 0.0f64, 0.0f64, false);
    let mut top1 = (0.0f64, 0.0f64, 0.0f64, false);
    let mut top_dyn: Vec<(f64, f64, f64)> = if trim_top_k > 2 { Vec::with_capacity(trim_top_k + 1) } else { Vec::new() };

    for &e in epoch_indices {
        let dt = dts[e];
        let (rx, ry) = reflex_shifts[e];
        let xk = x0 + vx * dt + rx;
        let yk = y0 + vy * dt + ry;
        let (psi, phi) = sample_frame_f64(&frames[e], xk, yk, use_bilinear);
        if !(phi > 0.0) || !psi.is_finite() || !phi.is_finite() {
            continue;
        }
        let s = psi / phi.sqrt();
        raw_psi += psi;
        raw_phi += phi;
        raw_n += 1;

        match trim_top_k {
            0 => {
                if !clip_on || s.abs() <= clip_sigma {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1;
                }
            }
            1 => {
                if s > top0.0 {
                    if top0.3 && (!clip_on || top0.0.abs() <= clip_sigma) {
                        sum_psi += top0.1;
                        sum_phi += top0.2;
                        kept_n += 1;
                    }
                    top0 = (s, psi, phi, true);
                } else if !clip_on || s.abs() <= clip_sigma {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1;
                }
            }
            2 => {
                if s > top0.0 {
                    if top1.3 && (!clip_on || top1.0.abs() <= clip_sigma) {
                        sum_psi += top1.1;
                        sum_phi += top1.2;
                        kept_n += 1;
                    }
                    top1 = top0;
                    top0 = (s, psi, phi, true);
                } else if s > top1.0 {
                    if top1.3 && (!clip_on || top1.0.abs() <= clip_sigma) {
                        sum_psi += top1.1;
                        sum_phi += top1.2;
                        kept_n += 1;
                    }
                    top1 = (s, psi, phi, true);
                } else if !clip_on || s.abs() <= clip_sigma {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1;
                }
            }
            k => {
                if s > 0.0 {
                    let pos = top_dyn.iter().position(|&(ts, _, _)| s > ts).unwrap_or(top_dyn.len());
                    if pos < k {
                        top_dyn.insert(pos, (s, psi, phi));
                        if top_dyn.len() > k {
                            let (es, ep, ew) = top_dyn.pop().unwrap();
                            if !clip_on || es.abs() <= clip_sigma {
                                sum_psi += ep;
                                sum_phi += ew;
                                kept_n += 1;
                            }
                        }
                        continue;
                    }
                }
                if !clip_on || s.abs() <= clip_sigma {
                    sum_psi += psi;
                    sum_phi += phi;
                    kept_n += 1;
                }
            }
        }
    }

    let snr_untrimmed = if raw_phi > 0.0 { raw_psi / raw_phi.sqrt() } else { 0.0 };
    if kept_n == 0 || !(sum_phi > 0.0) {
        return TrajectoryStats { snr_untrimmed, n_trimmed: raw_n - kept_n, ..Default::default() };
    }
    let sqrt_phi = sum_phi.sqrt();
    TrajectoryStats {
        snr: sum_psi / sqrt_phi,
        snr_untrimmed,
        flux: sum_psi / sum_phi,
        flux_err: 1.0 / sqrt_phi,
        n_epochs: kept_n,
        n_trimmed: raw_n - kept_n,
    }
}

/// Computes the per-pixel best velocity and coadded statistics across `grid` on CPU using Rayon.
pub fn best_map_cpu(
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    grid: VelocityGrid,
    opt: StackOptions,
) -> Result<Vec<PixelBest>> {
    let (nx, ny) = validate_inputs(frames, reflex_shifts, grid, opt)?;
    let t0 = frames[0].time_tdb;
    let dts: Vec<f64> = frames.iter().map(|f| f.time_tdb - t0).collect();
    let epoch_indices: Vec<usize> = (0..frames.len()).collect();
    let velocities = grid.velocities();

    let best_map: Vec<PixelBest> = (0..nx * ny)
        .into_par_iter()
        .map(|pix_idx| {
            let x0 = (pix_idx % nx) as f64;
            let y0 = (pix_idx / nx) as f64;
            let mut best = PixelBest::default();
            let mut has_best = false;

            for (v_idx, &(vx, vy)) in velocities.iter().enumerate() {
                let st = eval_trajectory_indices(
                    frames,
                    &dts,
                    reflex_shifts,
                    &epoch_indices,
                    Trajectory { x0, y0, vx, vy },
                    opt,
                );
                if st.n_epochs >= opt.min_epochs && st.snr.is_finite() {
                    let snr32 = st.snr as f32;
                    if !has_best || snr32 > best.snr {
                        best = PixelBest {
                            snr: snr32,
                            flux: st.flux as f32,
                            flux_err: st.flux_err as f32,
                            vx_idx: (v_idx % grid.vx_steps) as u32,
                            vy_idx: (v_idx / grid.vx_steps) as u32,
                            n_epochs: st.n_epochs as u32,
                            snr_untrimmed: st.snr_untrimmed as f32,
                            n_trimmed: st.n_trimmed as u32,
                        };
                        has_best = true;
                    }
                }
            }
            best
        })
        .collect();

    Ok(best_map)
}

/// Applies threshold filtering and greedy non-maximum suppression in `(x0, y0, vx, vy)`.
pub(crate) fn cluster_best_map(
    best_map: &[PixelBest],
    nx: usize,
    ny: usize,
    grid: VelocityGrid,
    opt: StackOptions,
) -> Vec<Candidate> {
    let mut raw: Vec<Candidate> = Vec::new();
    for (pix_idx, b) in best_map.iter().enumerate() {
        if b.n_epochs as usize >= opt.min_epochs && b.snr.is_finite() && (b.snr as f64) >= opt.min_snr {
            let x0 = (pix_idx % nx) as f64;
            let y0 = (pix_idx / nx) as f64;
            let (vx, vy) = grid.velocity_at(b.vx_idx as usize, b.vy_idx as usize);
            debug_assert!(pix_idx / nx < ny);
            raw.push(Candidate {
                x0,
                y0,
                vx,
                vy,
                snr: b.snr as f64,
                snr_untrimmed: b.snr_untrimmed as f64,
                flux: b.flux as f64,
                flux_err: b.flux_err as f64,
                n_epochs: b.n_epochs as usize,
                n_trimmed: b.n_trimmed as usize,
            });
        }
    }

    raw.sort_by(|a, b| {
        b.snr
            .total_cmp(&a.snr)
            .then_with(|| a.y0.total_cmp(&b.y0))
            .then_with(|| a.x0.total_cmp(&b.x0))
            .then_with(|| a.vy.total_cmp(&b.vy))
            .then_with(|| a.vx.total_cmp(&b.vx))
    });

    let mut kept: Vec<Candidate> = Vec::new();
    for c in raw {
        let suppressed = kept.iter().any(|k| {
            (c.x0 - k.x0).hypot(c.y0 - k.y0) <= opt.cluster_px
                && (c.vx - k.vx).hypot(c.vy - k.vy) <= opt.cluster_vel
        });
        if !suppressed {
            kept.push(c);
        }
    }
    kept
}

/// Runs the Rayon-parallel CPU shift-and-stack search and returns NMS-clustered candidates.
pub fn search_cpu(
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    grid: VelocityGrid,
    opt: StackOptions,
) -> Result<Vec<Candidate>> {
    let (nx, ny) = (frames.first().map_or(0, |f| f.nx), frames.first().map_or(0, |f| f.ny));
    let best_map = best_map_cpu(frames, reflex_shifts, grid, opt)?;
    Ok(cluster_best_map(&best_map, nx, ny, grid, opt))
}

#[cfg(test)]
mod tests {
    use super::*;
    use diffphot::fits::Image;
    use diffphot::zogy::{ZogyOptions, subtract};

    #[test]
    fn from_diff_sigma_masks_bad_pixels() {
        let diff = [2.0f32, f32::NAN, 3.0, 4.0];
        let sigma = [2.0f32, 1.0, 0.0, -1.0];
        let f = PsiPhiFrame::from_diff_sigma(&diff, &sigma, 2, 2, 100.0, [0.0; 3]).unwrap();
        assert!((f.psi[0] - 0.5).abs() < 1e-6);
        assert!((f.phi[0] - 0.25).abs() < 1e-6);
        for i in 1..4 {
            assert_eq!(f.psi[i], 0.0);
            assert_eq!(f.phi[i], 0.0);
        }
    }

    #[test]
    fn from_zogy_builds_finite_psi_phi() {
        let mut psf = Image::new(5, 5, 0.0);
        psf.data[12] = 1.0;
        let mut new_img = Image::new(16, 16, 0.0);
        let ref_img = Image::new(16, 16, 0.0);
        new_img.data[8 * 16 + 8] = 10.0;
        let opt = ZogyOptions {
            sigma_new: 1.0,
            sigma_ref: 1.0,
            flux_new: 1.0,
            flux_ref: 1.0,
            astrom_err_x: 0.0,
            astrom_err_y: 0.0,
        };
        let res = subtract(&new_img, &ref_img, &psf, &psf, opt).unwrap();
        let frame = PsiPhiFrame::from_zogy(&res, 2461000.0, [1.0, 0.0, 0.0]);
        assert_eq!(frame.nx, 16);
        assert_eq!(frame.ny, 16);
        // Flux 10, noise 1 in both images: 7.07 sigma.
        let (p, w) = (frame.psi[8 * 16 + 8] as f64, frame.phi[8 * 16 + 8] as f64);
        assert!((p / w - 10.0).abs() < 1e-3 && (p / w.sqrt() - 50f64.sqrt()).abs() < 1e-3, "psi {p} phi {w}");
        assert!(frame.phi.iter().all(|&w| w > 0.0 && w.is_finite()));
    }

    #[test]
    fn from_zogy_has_unit_noise_and_true_flux() {
        let (n, m) = (128usize, 25usize);
        let mut state = 5u64;
        let mut uniform = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        };
        let mut gauss = || (-2.0 * uniform().ln()).sqrt() * (std::f64::consts::TAU * uniform()).cos();
        for sigma in [0.8f64, 1.5] {
            let mut psf = Image::new(m, m, 0.0);
            for (i, v) in psf.data.iter_mut().enumerate() {
                let (x, y) = ((i % m) as f64 - 12.0, (i / m) as f64 - 12.0);
                *v = ((-0.5 * (x * x + y * y) / (sigma * sigma)).exp() / (std::f64::consts::TAU * sigma * sigma)) as f32;
            }
            let (mut new_img, mut ref_img) = (Image::new(n, n, 0.0), Image::new(n, n, 0.0));
            new_img.data.iter_mut().for_each(|v| *v = (3.0 * gauss()) as f32);
            ref_img.data.iter_mut().for_each(|v| *v = gauss() as f32);
            let opt = ZogyOptions { sigma_new: 3.0, sigma_ref: 1.0, flux_new: 1.0, flux_ref: 1.0, astrom_err_x: 0.0, astrom_err_y: 0.0 };
            let noise = PsiPhiFrame::from_zogy(&subtract(&new_img, &ref_img, &psf, &psf, opt).unwrap(), 0.0, [0.0; 3]);
            let scatter = (noise.psi.iter().zip(&noise.phi).map(|(&p, &w)| (p as f64).powi(2) / w as f64).sum::<f64>() / (n * n) as f64).sqrt();
            assert!((scatter - 1.0).abs() < 0.05, "scatter {scatter} for a star of width {sigma}");

            let flux = 5000.0;
            for (i, &p) in psf.data.iter().enumerate() {
                new_img.data[(64 - 12 + i / m) * n + 64 - 12 + i % m] += flux * p;
            }
            let star = PsiPhiFrame::from_zogy(&subtract(&new_img, &ref_img, &psf, &psf, opt).unwrap(), 0.0, [0.0; 3]);
            let (p, w) = (star.psi[64 * n + 64] as f64, star.phi[64 * n + 64] as f64);
            assert!((p / w - flux as f64).abs() < 5.0 / w.sqrt(), "flux {} +- {}", p / w, 1.0 / w.sqrt());
        }
    }

    #[test]
    fn deferred_trimming_handles_extreme_cosmic_rays_and_clip_sigma() {
        let n = 16;
        let mut frames = Vec::with_capacity(n);
        for k in 0..n {
            let val = match k {
                3 => 1.0e6f32,  // huge CR -> dropped by top-2
                7 => 500.0f32,  // second CR -> dropped by top-2
                11 => -9.0f32,  // negative outlier -> dropped by clip_sigma = 5.0
                _ => 2.0f32,
            };
            frames.push(PsiPhiFrame::from_diff_sigma(&[val], &[1.0], 1, 1, k as f64, [0.0; 3]).unwrap());
        }
        let shifts = vec![(0.0, 0.0); n];
        let grid = VelocityGrid { vx_min: 0.0, vx_max: 0.0, vx_steps: 1, vy_min: 0.0, vy_max: 0.0, vy_steps: 1 };
        let opt = StackOptions {
            min_snr: 0.0,
            min_epochs: 5,
            clip_sigma: 5.0,
            trim_top_k: 2,
            cluster_px: 1.0,
            cluster_vel: 0.1,
            use_bilinear: false,
        };
        let best = best_map_cpu(&frames, &shifts, grid, opt).unwrap();
        assert_eq!(best[0].n_epochs, 13);
        assert_eq!(best[0].n_trimmed, 3);
        let expected_snr = 2.0 * (13.0f32).sqrt();
        assert!((best[0].snr - expected_snr).abs() < 1e-5, "got {} expected {expected_snr}", best[0].snr);
        assert!((best[0].flux - 2.0).abs() < 1e-5);
        assert!(best[0].snr_untrimmed > 1.0e5);
    }
}
