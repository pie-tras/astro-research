//! Exact `f64` barycentric observer reflex-parallax projection onto a local tangent plane.

use crate::stack::PsiPhiFrame;

/// Arcseconds per radian (`180 * 3600 / pi`).
pub const ARCSEC_PER_RAD: f64 = 180.0 * 3600.0 / std::f64::consts::PI;

/// Computes per-epoch tangent-plane reflex shifts `(dx_px, dy_px)` relative to `frames[0]`
/// for a distant object at `(ra_deg, dec_deg)` and heliocentric/barycentric distance `dist_au`.
///
/// Convention: `+x` points East (increasing RA) and `+y` points North (increasing Dec).
/// Because observer motion by `+delta_r` shifts a distant object's apparent line of sight by
/// `-delta_r / dist_au`, the returned pixel shift equals the predicted apparent displacement
/// to add to `(x0 + vx * dt_k, y0 + vy * dt_k)` when stacking frames.
pub fn reflex_pixel_shifts(
    frames: &[PsiPhiFrame],
    ra_deg: f64,
    dec_deg: f64,
    pixel_scale_arcsec: f64,
    dist_au: f64,
) -> Vec<(f64, f64)> {
    reflex_pixel_shifts_rotated(frames, ra_deg, dec_deg, pixel_scale_arcsec, dist_au, 0.0)
}

/// Same as [`reflex_pixel_shifts`], rotated into a detector frame whose `+x` axis is rotated
/// counter-clockwise from East toward North by `roll_deg`.
pub fn reflex_pixel_shifts_rotated(
    frames: &[PsiPhiFrame],
    ra_deg: f64,
    dec_deg: f64,
    pixel_scale_arcsec: f64,
    dist_au: f64,
    roll_deg: f64,
) -> Vec<(f64, f64)> {
    assert!(pixel_scale_arcsec > 0.0 && pixel_scale_arcsec.is_finite(), "pixel_scale_arcsec must be positive and finite");
    assert!(roll_deg.is_finite(), "roll_deg must be finite");
    let (sr, cr) = roll_deg.to_radians().sin_cos();
    reflex_sky_shifts(frames, ra_deg, dec_deg, dist_au)
        .into_iter()
        .map(|(east, north)| (east / pixel_scale_arcsec, north / pixel_scale_arcsec))
        .map(|(east, north)| (cr * east + sr * north, -sr * east + cr * north))
        .collect()
}

/// Same as [`reflex_pixel_shifts`], for a detector described by the `CD` matrix of its image header, in degrees per pixel:
/// `east = cd[0][0] * dx + cd[0][1] * dy` and `north = cd[1][0] * dx + cd[1][1] * dy`.
///
/// Use this for real images. Nearly all of them are mirrored against the convention above (East is to the left when North
/// is up, a negative determinant), which a rotation alone cannot express.
pub fn reflex_pixel_shifts_cd(
    frames: &[PsiPhiFrame],
    ra_deg: f64,
    dec_deg: f64,
    cd: [[f64; 2]; 2],
    dist_au: f64,
) -> Vec<(f64, f64)> {
    let det = cd[0][0] * cd[1][1] - cd[0][1] * cd[1][0];
    assert!(det.is_finite() && det != 0.0, "the CD matrix cannot be inverted");
    reflex_sky_shifts(frames, ra_deg, dec_deg, dist_au)
        .into_iter()
        .map(|(east, north)| (east / 3600.0, north / 3600.0))
        .map(|(east, north)| ((cd[1][1] * east - cd[0][1] * north) / det, (cd[0][0] * north - cd[1][0] * east) / det))
        .collect()
}

/// Apparent displacement `(east, north)` in arcsec, relative to `frames[0]`, due to the telescope's own motion.
fn reflex_sky_shifts(frames: &[PsiPhiFrame], ra_deg: f64, dec_deg: f64, dist_au: f64) -> Vec<(f64, f64)> {
    if frames.is_empty() {
        return Vec::new();
    }
    assert!(ra_deg.is_finite() && dec_deg.is_finite(), "non-finite sky coordinates");
    assert!(dec_deg.abs() <= 90.0, "declination {dec_deg} out of [-90, 90]");
    assert!(dist_au > 0.0 && dist_au.is_finite(), "dist_au must be positive and finite");

    let (sa, ca) = ra_deg.to_radians().sin_cos();
    let (sd, cd) = dec_deg.to_radians().sin_cos();
    // Orthonormal ICRS tangent-plane basis vectors (East, North).
    let east = [-sa, ca, 0.0];
    let north = [-sd * ca, -sd * sa, cd];

    let obs0 = frames[0].observer_au;
    let scale = ARCSEC_PER_RAD / dist_au;

    frames
        .iter()
        .map(|f| {
            let dr = [
                f.observer_au[0] - obs0[0],
                f.observer_au[1] - obs0[1],
                f.observer_au[2] - obs0[2],
            ];
            let east_arcsec = -(dr[0] * east[0] + dr[1] * east[1] + dr[2] * east[2]) * scale;
            let north_arcsec = -(dr[0] * north[0] + dr[1] * north[1] + dr[2] * north[2]) * scale;
            (east_arcsec, north_arcsec)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dummy_frame(time_tdb: f64, observer_au: [f64; 3]) -> PsiPhiFrame {
        PsiPhiFrame { nx: 1, ny: 1, time_tdb, observer_au, psi: vec![0.0], phi: vec![1.0] }
    }

    #[test]
    fn synthetic_l2_30_day_parallax_at_45_au_matches_exact_amplitude() {
        // Approximate Sun-Earth L2 orbit at r_L2 = 1.01 AU in the equatorial/ecliptic plane (simplified).
        let r_l2 = 1.01_f64;
        let omega = std::f64::consts::TAU / 365.25636;
        let n = 31;
        let frames: Vec<PsiPhiFrame> = (0..n)
            .map(|k| {
                let dt = k as f64;
                let th = omega * dt;
                dummy_frame(2461000.0 + dt, [r_l2 * th.cos(), r_l2 * th.sin(), 0.0])
            })
            .collect();

        let pixel_scale = 0.11; // Roman WFI-like arcsec/pixel
        let dist_au = 45.0;
        let shifts = reflex_pixel_shifts(&frames, 0.0, 0.0, pixel_scale, dist_au);
        assert_eq!(shifts.len(), n);
        assert_eq!(shifts[0], (0.0, 0.0));

        // Over 30 days from theta=0 looking toward (ra=0, dec=0), observer moves +r_L2*sin(theta) in +y (East).
        // Exact apparent shift in East is -(r_L2 * sin(omega * 30)) / 45 rad.
        let dy_au = r_l2 * (omega * 30.0).sin();
        let expected_arcsec = -(dy_au / dist_au) * ARCSEC_PER_RAD;
        let expected_px = expected_arcsec / pixel_scale;
        let (dx_30, dy_30) = shifts[30];
        assert!((dx_30 - expected_px).abs() < 1e-12, "dx_30={dx_30} expected={expected_px}");
        assert!(dy_30.abs() < 1e-12, "dy_30={dy_30}");

        // Check magnitude is ~ (1/45 rad per AU) * dy_au.
        let arcsec_per_au = ARCSEC_PER_RAD / dist_au;
        assert!((expected_arcsec.abs() / dy_au - arcsec_per_au).abs() < 1e-10);
        assert!((arcsec_per_au - 4583.662361).abs() < 1e-4);

        // Verify 90-degree roll maps East shift into -y detector shift (cos(90 deg) ~ 6e-17 * ~2e4 px ~ 1e-12 px).
        let rot = reflex_pixel_shifts_rotated(&frames, 0.0, 0.0, pixel_scale, dist_au, 90.0);
        assert!(rot[30].0.abs() < 1e-10, "rot[30].0={}", rot[30].0);
        assert!((rot[30].1 + expected_px).abs() < 1e-10, "rot[30].1={} expected={}", rot[30].1, -expected_px);
    }

    #[test]
    fn cd_matrix_matches_rotation_and_handles_mirrored_images() {
        let frames = vec![dummy_frame(0.0, [0.0; 3]), dummy_frame(10.0, [0.1, 0.2, 0.3])];
        let (ra, dec, scale, roll) = (270.0, -29.0, 0.11, 33.0f64);
        let (s, c) = roll.to_radians().sin_cos();
        let d = scale / 3600.0;
        let turned = reflex_pixel_shifts_rotated(&frames, ra, dec, scale, 45.0, roll)[1];
        let same = reflex_pixel_shifts_cd(&frames, ra, dec, [[d * c, -d * s], [d * s, d * c]], 45.0)[1];
        assert!((turned.0 - same.0).abs() < 1e-8 && (turned.1 - same.1).abs() < 1e-8, "{turned:?} {same:?}");

        // A real Roman image (program 1083): negative determinant. Going back through the matrix gives the place on the sky.
        let cd = [[3.01e-5, -5.1e-6], [-5.4e-6, -2.96e-5]];
        let (x, y) = reflex_pixel_shifts_cd(&frames, ra, dec, cd, 45.0)[1];
        let (east, north) = reflex_sky_shifts(&frames, ra, dec, 45.0)[1];
        assert!(((cd[0][0] * x + cd[0][1] * y) * 3600.0 - east).abs() < 1e-8);
        assert!(((cd[1][0] * x + cd[1][1] * y) * 3600.0 - north).abs() < 1e-8);
    }

    #[test]
    fn high_declination_north_projection_and_empty_frames() {
        assert!(reflex_pixel_shifts(&[], 10.0, 20.0, 0.1, 40.0).is_empty());
        let frames = vec![
            dummy_frame(0.0, [0.0, 0.0, 0.0]),
            dummy_frame(10.0, [0.0, 0.0, 1.0]),
        ];
        // Looking at equator (ra=0, dec=0), observer moving +1 AU in +z (North) shifts apparent sky position -1/40 rad in North.
        let s = reflex_pixel_shifts(&frames, 0.0, 0.0, 1.0, 40.0);
        assert!(s[1].0.abs() < 1e-12);
        assert!((s[1].1 + ARCSEC_PER_RAD / 40.0).abs() < 1e-10);

        // Looking at north celestial pole (ra=0, dec=90), +z is radial so reflex shift is 0.
        let pole = reflex_pixel_shifts(&frames, 0.0, 90.0, 1.0, 40.0);
        assert!(pole[1].0.abs() < 1e-12 && pole[1].1.abs() < 1e-12);
    }
}
