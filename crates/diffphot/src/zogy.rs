//! Proper image subtraction (Zackay, Ofek & Gal-Yam 2016, ApJ 830, 27) via 2-D FFTs.

use crate::fits::Image;
use anyhow::{Result, ensure};
use rustfft::FftPlanner;
use rustfft::num_complex::Complex64;
use std::sync::Arc;

/// Noise, photometric zero-point scaling, and astrometric registration parameters for ZOGY subtraction.
#[derive(Debug, Clone, Copy)]
pub struct ZogyOptions {
    /// Background noise standard deviation of the new image (image units).
    pub sigma_new: f64,
    /// Background noise standard deviation of the reference image (image units).
    pub sigma_ref: f64,
    /// Photometric flux scaling of the new image (`F_n`).
    pub flux_new: f64,
    /// Photometric flux scaling of the reference image (`F_r`).
    pub flux_ref: f64,
    /// Relative astrometric registration uncertainty along x, in pixels.
    pub astrom_err_x: f64,
    /// Relative astrometric registration uncertainty along y, in pixels.
    pub astrom_err_y: f64,
}

/// Outputs of [`subtract`].
pub struct ZogyResult {
    /// Proper difference image `D` (statistically white background noise of unit variance when inputs match options).
    pub diff: Image,
    /// Normalized matched-filter score image `S / sqrt(V_S)`.
    pub score: Image,
    /// Per-pixel score variance map `V_S` including background noise and optional astrometric gradient noise.
    pub variance: Vec<f32>,
    /// Effective PSF `P_D` of the proper difference image, shifted so its center lies at `(nx / 2, ny / 2)`.
    pub psf_diff: Image,
    /// Flux normalization `F_D = F_r F_n / sqrt(sigma_n^2 F_r^2 + sigma_r^2 F_n^2)`.
    pub flux_norm: f64,
}

struct Fft2d {
    nx: usize,
    ny: usize,
    fwd_x: Arc<dyn rustfft::Fft<f64>>,
    fwd_y: Arc<dyn rustfft::Fft<f64>>,
    inv_x: Arc<dyn rustfft::Fft<f64>>,
    inv_y: Arc<dyn rustfft::Fft<f64>>,
    col_buf: Vec<Complex64>,
    scratch: Vec<Complex64>,
}

impl Fft2d {
    fn new(nx: usize, ny: usize) -> Self {
        let mut planner = FftPlanner::new();
        let fwd_x = planner.plan_fft_forward(nx);
        let fwd_y = planner.plan_fft_forward(ny);
        let inv_x = planner.plan_fft_inverse(nx);
        let inv_y = planner.plan_fft_inverse(ny);
        let scratch_len = [
            fwd_x.get_inplace_scratch_len(),
            fwd_y.get_inplace_scratch_len(),
            inv_x.get_inplace_scratch_len(),
            inv_y.get_inplace_scratch_len(),
        ]
        .into_iter()
        .max()
        .unwrap_or(0);
        Self {
            nx,
            ny,
            fwd_x,
            fwd_y,
            inv_x,
            inv_y,
            col_buf: vec![Complex64::new(0.0, 0.0); ny],
            scratch: vec![Complex64::new(0.0, 0.0); scratch_len],
        }
    }

    fn forward(&mut self, buf: &mut [Complex64]) {
        let (nx, ny) = (self.nx, self.ny);
        for row in buf.chunks_exact_mut(nx) {
            self.fwd_x.process_with_scratch(row, &mut self.scratch);
        }
        for x in 0..nx {
            for y in 0..ny {
                self.col_buf[y] = buf[y * nx + x];
            }
            self.fwd_y.process_with_scratch(&mut self.col_buf, &mut self.scratch);
            for y in 0..ny {
                buf[y * nx + x] = self.col_buf[y];
            }
        }
    }

    fn inverse(&mut self, buf: &mut [Complex64]) {
        let (nx, ny) = (self.nx, self.ny);
        let scale = 1.0 / (nx * ny) as f64;
        for row in buf.chunks_exact_mut(nx) {
            self.inv_x.process_with_scratch(row, &mut self.scratch);
        }
        for x in 0..nx {
            for y in 0..ny {
                self.col_buf[y] = buf[y * nx + x];
            }
            self.inv_y.process_with_scratch(&mut self.col_buf, &mut self.scratch);
            for y in 0..ny {
                buf[y * nx + x] = self.col_buf[y] * scale;
            }
        }
    }
}

fn validate_image(img: &Image, label: &str) -> Result<()> {
    ensure!(img.nx > 0 && img.ny > 0, "{label} must be non-empty");
    ensure!(img.data.len() == img.nx * img.ny, "{label} buffer length mismatch");
    ensure!(img.data.iter().all(|v| v.is_finite()), "{label} contains non-finite pixels");
    Ok(())
}

/// Normalize a PSF to unit sum, zero-pad to `(nx, ny)`, and shift its center `(psf.nx / 2, psf.ny / 2)` to `(0, 0)`.
fn pad_and_shift_psf(psf: &Image, nx: usize, ny: usize, label: &str) -> Result<Vec<Complex64>> {
    validate_image(psf, label)?;
    ensure!(psf.nx <= nx && psf.ny <= ny, "{label} ({}x{}) exceeds image size ({nx}x{ny})", psf.nx, psf.ny);
    let sum: f64 = psf.data.iter().map(|&v| v as f64).sum();
    ensure!(sum > 0.0 && sum.is_finite(), "{label} sum must be positive and finite, got {sum}");
    let inv = 1.0 / sum;
    let cx = (psf.nx / 2) as isize;
    let cy = (psf.ny / 2) as isize;
    let mut out = vec![Complex64::new(0.0, 0.0); nx * ny];
    for j in 0..psf.ny {
        let dj = (j as isize - cy).rem_euclid(ny as isize) as usize;
        for i in 0..psf.nx {
            let di = (i as isize - cx).rem_euclid(nx as isize) as usize;
            out[dj * nx + di] = Complex64::new(psf.data[j * psf.nx + i] as f64 * inv, 0.0);
        }
    }
    Ok(out)
}

fn central_grad_sq(field: &[Complex64], nx: usize, ny: usize, x: usize, y: usize) -> (f64, f64) {
    let xm = if x == 0 { nx - 1 } else { x - 1 };
    let xp = if x + 1 == nx { 0 } else { x + 1 };
    let ym = if y == 0 { ny - 1 } else { y - 1 };
    let yp = if y + 1 == ny { 0 } else { y + 1 };
    let dx = 0.5 * (field[y * nx + xp].re - field[y * nx + xm].re);
    let dy = 0.5 * (field[yp * nx + x].re - field[ym * nx + x].re);
    (dx * dx, dy * dy)
}

/// Compute the ZOGY (2016) proper difference image, effective PSF, matched-filter score, and variance map.
pub fn subtract(new_img: &Image, ref_img: &Image, psf_new: &Image, psf_ref: &Image, opt: ZogyOptions) -> Result<ZogyResult> {
    validate_image(new_img, "new_img")?;
    validate_image(ref_img, "ref_img")?;
    ensure!(new_img.nx == ref_img.nx && new_img.ny == ref_img.ny, "image dimensions do not match");
    ensure!(opt.sigma_new > 0.0 && opt.sigma_new.is_finite(), "sigma_new must be positive and finite");
    ensure!(opt.sigma_ref > 0.0 && opt.sigma_ref.is_finite(), "sigma_ref must be positive and finite");
    ensure!(opt.flux_new > 0.0 && opt.flux_new.is_finite(), "flux_new must be positive and finite");
    ensure!(opt.flux_ref > 0.0 && opt.flux_ref.is_finite(), "flux_ref must be positive and finite");
    ensure!(opt.astrom_err_x >= 0.0 && opt.astrom_err_x.is_finite(), "astrom_err_x must be non-negative and finite");
    ensure!(opt.astrom_err_y >= 0.0 && opt.astrom_err_y.is_finite(), "astrom_err_y must be non-negative and finite");

    let (nx, ny) = (new_img.nx, new_img.ny);
    let npix = nx * ny;
    let mut fft = Fft2d::new(nx, ny);

    let mut n_hat: Vec<Complex64> = new_img.data.iter().map(|&v| Complex64::new(v as f64, 0.0)).collect();
    let mut r_hat: Vec<Complex64> = ref_img.data.iter().map(|&v| Complex64::new(v as f64, 0.0)).collect();
    let mut pn_hat = pad_and_shift_psf(psf_new, nx, ny, "psf_new")?;
    let mut pr_hat = pad_and_shift_psf(psf_ref, nx, ny, "psf_ref")?;

    fft.forward(&mut n_hat);
    fft.forward(&mut r_hat);
    fft.forward(&mut pn_hat);
    fft.forward(&mut pr_hat);

    let sn = opt.sigma_new;
    let sr = opt.sigma_ref;
    let fn_ = opt.flux_new;
    let fr = opt.flux_ref;
    let sn2 = sn * sn;
    let sr2 = sr * sr;
    let fn2 = fn_ * fn_;
    let fr2 = fr * fr;

    let denom_dc = sr2 * fn2 + sn2 * fr2;
    let flux_norm = (fr * fn_) / denom_dc.sqrt();
    let pd_scale = (fr * fn_) / flux_norm;
    let denom_floor = 1e-30 * denom_dc;

    let want_astrom = opt.astrom_err_x > 0.0 || opt.astrom_err_y > 0.0;
    let mut d_hat = vec![Complex64::new(0.0, 0.0); npix];
    let mut pd_hat = vec![Complex64::new(0.0, 0.0); npix];
    let mut s_hat = vec![Complex64::new(0.0, 0.0); npix];
    let mut sn_hat = if want_astrom { vec![Complex64::new(0.0, 0.0); npix] } else { Vec::new() };
    let mut sr_hat = if want_astrom { vec![Complex64::new(0.0, 0.0); npix] } else { Vec::new() };

    let mut kn_power = 0.0f64;
    let mut kr_power = 0.0f64;

    for i in 0..npix {
        let pn = pn_hat[i];
        let pr = pr_hat[i];
        let pn2 = pn.norm_sqr();
        let pr2 = pr.norm_sqr();
        let denom = sr2 * fn2 * pn2 + sn2 * fr2 * pr2;
        if denom <= denom_floor {
            continue;
        }
        let sqrt_denom = denom.sqrt();
        let num_d = pr * fr * n_hat[i] - pn * fn_ * r_hat[i];
        let d = num_d / sqrt_denom;
        let pd = (pr * pn) * (pd_scale / sqrt_denom);
        let s = d * pd.conj() * flux_norm;

        d_hat[i] = d;
        pd_hat[i] = pd;
        s_hat[i] = s;

        let kn = pn.conj() * (fr2 * fn_ * pr2 / denom);
        let kr = pr.conj() * (fn2 * fr * pn2 / denom);
        kn_power += kn.norm_sqr();
        kr_power += kr.norm_sqr();

        if want_astrom {
            sn_hat[i] = kn * n_hat[i];
            sr_hat[i] = kr * r_hat[i];
        }
    }

    fft.inverse(&mut d_hat);
    fft.inverse(&mut pd_hat);
    fft.inverse(&mut s_hat);
    if want_astrom {
        fft.inverse(&mut sn_hat);
        fft.inverse(&mut sr_hat);
    }

    // By Parseval's theorem, sum(|k|^2) in image space equals sum(|k_hat|^2) / npix.
    let base_var = (sn2 * kn_power + sr2 * kr_power) / npix as f64;
    let mut variance = vec![base_var as f32; npix];
    let mut score = Image::new(nx, ny, 0.0);

    if want_astrom {
        // Split relative astrometric variance symmetrically across S_N and S_R so a shifted
        // constant star (S_N == S_R) picks up sigma_ast^2 * (dS_N/dx)^2 + ... .
        let ax2 = 0.5 * opt.astrom_err_x * opt.astrom_err_x;
        let ay2 = 0.5 * opt.astrom_err_y * opt.astrom_err_y;
        for y in 0..ny {
            for x in 0..nx {
                let i = y * nx + x;
                let (gnx2, gny2) = central_grad_sq(&sn_hat, nx, ny, x, y);
                let (grx2, gry2) = central_grad_sq(&sr_hat, nx, ny, x, y);
                let v = base_var + ax2 * (gnx2 + grx2) + ay2 * (gny2 + gry2);
                variance[i] = v as f32;
                score.data[i] = if v > 0.0 && v.is_finite() { (s_hat[i].re / v.sqrt()) as f32 } else { 0.0 };
            }
        }
    } else if base_var > 0.0 && base_var.is_finite() {
        let inv_std = 1.0 / base_var.sqrt();
        for i in 0..npix {
            score.data[i] = (s_hat[i].re * inv_std) as f32;
        }
    }

    let diff = Image { nx, ny, data: d_hat.iter().map(|c| c.re as f32).collect() };
    let mut psf_diff = Image::new(nx, ny, 0.0);
    let cx = nx / 2;
    let cy = ny / 2;
    for j in 0..ny {
        let dj = (j + cy) % ny;
        for i in 0..nx {
            let di = (i + cx) % nx;
            psf_diff.data[dj * nx + di] = pd_hat[j * nx + i].re as f32;
        }
    }

    Ok(ZogyResult { diff, score, variance, psf_diff, flux_norm })
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);

    impl Rng {
        fn u01(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
        }

        fn gauss(&mut self) -> f64 {
            let u1 = self.u01().max(1e-12);
            let u2 = self.u01();
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        }
    }

    fn elliptical_psf(side: usize, sx: f64, sy: f64, angle_deg: f64) -> Image {
        let c = (side / 2) as f64;
        let (sa, ca) = angle_deg.to_radians().sin_cos();
        let mut data = vec![0f32; side * side];
        let mut sum = 0.0f64;
        for j in 0..side {
            for i in 0..side {
                let dx = i as f64 - c;
                let dy = j as f64 - c;
                let u = ca * dx + sa * dy;
                let v = -sa * dx + ca * dy;
                let val = (-0.5 * ((u / sx).powi(2) + (v / sy).powi(2))).exp();
                data[j * side + i] = val as f32;
                sum += val;
            }
        }
        for v in &mut data {
            *v = (*v as f64 / sum) as f32;
        }
        Image { nx: side, ny: side, data }
    }

    fn stamp_psf(img: &mut Image, psf: &Image, cx: usize, cy: usize, flux: f64) {
        let hx = psf.nx / 2;
        let hy = psf.ny / 2;
        for j in 0..psf.ny {
            let dj = (cy as isize + j as isize - hy as isize).rem_euclid(img.ny as isize) as usize;
            for i in 0..psf.nx {
                let di = (cx as isize + i as isize - hx as isize).rem_euclid(img.nx as isize) as usize;
                img.data[dj * img.nx + di] += (flux * psf.data[j * psf.nx + i] as f64) as f32;
            }
        }
    }

    fn analytical_opt_snr(psf_new: &Image, psf_ref: &Image, nx: usize, ny: usize, flux: f64, opt: ZogyOptions) -> f64 {
        let mut fft = Fft2d::new(nx, ny);
        let mut pn_hat = pad_and_shift_psf(psf_new, nx, ny, "psf_new").unwrap();
        let mut pr_hat = pad_and_shift_psf(psf_ref, nx, ny, "psf_ref").unwrap();
        fft.forward(&mut pn_hat);
        fft.forward(&mut pr_hat);
        let (sn2, sr2, fn2, fr2) = (opt.sigma_new.powi(2), opt.sigma_ref.powi(2), opt.flux_new.powi(2), opt.flux_ref.powi(2));
        let acc: f64 = pn_hat
            .iter()
            .zip(&pr_hat)
            .map(|(pn, pr)| {
                let (pn2, pr2) = (pn.norm_sqr(), pr.norm_sqr());
                let denom = sr2 * fn2 * pn2 + sn2 * fr2 * pr2;
                if denom > 0.0 { fr2 * fn2 * pr2 * pn2 / denom } else { 0.0 }
            })
            .sum();
        flux * (acc / (nx * ny) as f64).sqrt()
    }

    #[test]
    fn white_noise_gives_unit_score_std_and_flat_diff_spectrum() {
        let (nx, ny) = (128, 128);
        let mut rng = Rng(42);
        let opt = ZogyOptions { sigma_new: 2.3, sigma_ref: 1.7, flux_new: 1.4, flux_ref: 0.9, astrom_err_x: 0.0, astrom_err_y: 0.0 };
        let new_img = Image { nx, ny, data: (0..nx * ny).map(|_| (rng.gauss() * opt.sigma_new) as f32).collect() };
        let ref_img = Image { nx, ny, data: (0..nx * ny).map(|_| (rng.gauss() * opt.sigma_ref) as f32).collect() };
        let psf_new = elliptical_psf(15, 2.2, 1.3, 25.0);
        let psf_ref = elliptical_psf(15, 1.5, 2.8, -40.0);

        let res = subtract(&new_img, &ref_img, &psf_new, &psf_ref, opt).unwrap();
        let mean = res.score.data.iter().map(|&v| v as f64).sum::<f64>() / (nx * ny) as f64;
        let var = res.score.data.iter().map(|&v| (v as f64 - mean).powi(2)).sum::<f64>() / (nx * ny) as f64;
        let std = var.sqrt();
        assert!((0.9..=1.1).contains(&std), "score std={std}");

        // Check flatness of the proper difference image's power spectrum across radial frequency bins.
        let mut fft = Fft2d::new(nx, ny);
        let mut spec: Vec<Complex64> = res.diff.data.iter().map(|&v| Complex64::new(v as f64, 0.0)).collect();
        fft.forward(&mut spec);
        let mut low = (0.0f64, 0usize);
        let mut high = (0.0f64, 0usize);
        for y in 0..ny {
            let ky = y.min(ny - y) as f64;
            for x in 0..nx {
                let kx = x.min(nx - x) as f64;
                let k = kx.hypot(ky);
                let p = spec[y * nx + x].norm_sqr() / (nx * ny) as f64;
                if (2.0..=20.0).contains(&k) {
                    low.0 += p;
                    low.1 += 1;
                } else if k >= 40.0 {
                    high.0 += p;
                    high.1 += 1;
                }
            }
        }
        let ratio = (low.0 / low.1 as f64) / (high.0 / high.1 as f64);
        assert!((0.85..=1.15).contains(&ratio), "diff power spectrum ratio low/high={ratio}");
    }

    #[test]
    fn transient_under_mismatched_elliptical_psfs_matches_flux_and_optimal_snr() {
        let (nx, ny) = (96, 96);
        let opt = ZogyOptions { sigma_new: 1.5, sigma_ref: 1.0, flux_new: 1.2, flux_ref: 0.8, astrom_err_x: 0.0, astrom_err_y: 0.0 };
        let psf_new = elliptical_psf(17, 2.6, 1.2, 32.0);
        let psf_ref = elliptical_psf(17, 1.4, 2.9, -55.0);

        let mut new_img = Image::new(nx, ny, 0.0);
        let ref_img = Image::new(nx, ny, 0.0);
        let true_flux = 500.0;
        let (sx, sy) = (48, 48);
        stamp_psf(&mut new_img, &psf_new, sx, sy, opt.flux_new * true_flux);

        let res = subtract(&new_img, &ref_img, &psf_new, &psf_ref, opt).unwrap();
        let diff_sum: f64 = res.diff.data.iter().map(|&v| v as f64).sum();
        let recovered_flux = diff_sum / res.flux_norm;
        assert!((recovered_flux - true_flux).abs() / true_flux < 1e-3, "recovered={recovered_flux} true={true_flux}");

        let peak_score = res.score.data[sy * nx + sx] as f64;
        let expected_snr = analytical_opt_snr(&psf_new, &psf_ref, nx, ny, true_flux, opt);
        assert!((peak_score - expected_snr).abs() / expected_snr < 1e-3, "peak={peak_score} expected={expected_snr}");

        // Verify PSF sum is normalized to 1.
        let pd_sum: f64 = res.psf_diff.data.iter().map(|&v| v as f64).sum();
        assert!((pd_sum - 1.0).abs() < 1e-3, "psf_diff sum={pd_sum}");
    }

    #[test]
    fn constant_bright_star_under_mismatched_psfs_leaves_no_dipole() {
        let (nx, ny) = (96, 96);
        let opt = ZogyOptions { sigma_new: 1.0, sigma_ref: 1.2, flux_new: 1.5, flux_ref: 0.7, astrom_err_x: 0.0, astrom_err_y: 0.0 };
        let psf_new = elliptical_psf(17, 2.8, 1.3, 40.0);
        let psf_ref = elliptical_psf(17, 1.5, 2.5, -25.0);

        let mut new_img = Image::new(nx, ny, 0.0);
        let mut ref_img = Image::new(nx, ny, 0.0);
        let star_flux = 100_000.0;
        stamp_psf(&mut new_img, &psf_new, 48, 48, opt.flux_new * star_flux);
        stamp_psf(&mut ref_img, &psf_ref, 48, 48, opt.flux_ref * star_flux);

        let res = subtract(&new_img, &ref_img, &psf_new, &psf_ref, opt).unwrap();
        let max_diff = res.diff.data.iter().fold(0.0f32, |a, &v| a.max(v.abs()));
        let max_score = res.score.data.iter().fold(0.0f32, |a, &v| a.max(v.abs()));
        assert!(max_diff < 1e-2, "max_diff={max_diff}");
        assert!(max_score < 1e-2, "max_score={max_score}");
    }

    #[test]
    fn astrometric_error_increases_variance_on_star_flanks() {
        let (nx, ny) = (64, 64);
        let psf = elliptical_psf(15, 2.0, 2.0, 0.0);
        let mut new_img = Image::new(nx, ny, 0.0);
        let mut ref_img = Image::new(nx, ny, 0.0);
        stamp_psf(&mut new_img, &psf, 32, 32, 10_000.0);
        stamp_psf(&mut ref_img, &psf, 32, 32, 10_000.0);
        let base_opt = ZogyOptions { sigma_new: 1.0, sigma_ref: 1.0, flux_new: 1.0, flux_ref: 1.0, astrom_err_x: 0.0, astrom_err_y: 0.0 };
        let ast_opt = ZogyOptions { astrom_err_x: 0.1, astrom_err_y: 0.1, ..base_opt };
        let r0 = subtract(&new_img, &ref_img, &psf, &psf, base_opt).unwrap();
        let r1 = subtract(&new_img, &ref_img, &psf, &psf, ast_opt).unwrap();
        assert!(r1.variance[32 * nx + 34] > r0.variance[32 * nx + 34] * 2.0);
    }

    #[test]
    fn validates_inputs() {
        let img = Image::new(16, 16, 0.0);
        let small = Image::new(8, 8, 0.0);
        let psf = elliptical_psf(5, 1.0, 1.0, 0.0);
        let ok = ZogyOptions { sigma_new: 1.0, sigma_ref: 1.0, flux_new: 1.0, flux_ref: 1.0, astrom_err_x: 0.0, astrom_err_y: 0.0 };
        assert!(subtract(&img, &small, &psf, &psf, ok).is_err());
        assert!(subtract(&img, &img, &psf, &psf, ZogyOptions { sigma_new: 0.0, ..ok }).is_err());
        assert!(subtract(&img, &img, &psf, &psf, ZogyOptions { flux_ref: -1.0, ..ok }).is_err());
        assert!(subtract(&img, &img, &Image::new(0, 0, 0.0), &psf, ok).is_err());
    }
}
