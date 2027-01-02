//! Limb-darkened Transit Least Squares (TLS) refinement, Keplerian period/duration grid
//! generation, Pont+ (2006) red-noise significance, automated vetting, and iterative multi-planet
//! search.

pub mod grid;
pub mod tls;
pub mod vet;

pub use grid::{StellarParams, TransitGrid, autoperiod, transit_duration_days};
pub use tls::{
    DEFAULT_DURATION_FACTORS, DEFAULT_IMPACT_PARAMS, RedNoise, TlsFit, TlsOptions,
    TransitCandidate, compute_sde, mandel_agol_quad, red_noise_stats, refine_tls,
};
pub use vet::{
    CENTROID_SHIFT, CentroidReport, LOW_TRANSIT_COUNT, ODD_EVEN_MISMATCH, OddEvenReport,
    PlanetCandidate, REASON_NAMES, SECONDARY_ECLIPSE, SearchOptions, SecondaryReport, ShapeReport,
    TransitVetReport, V_SHAPED, VetOptions, centroid_shift_test, odd_even_test, reason_names,
    search_multiplanet, secondary_eclipse_test, shape_test, vet_candidate,
};

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn lcg_rand(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }

    fn lcg_norm(seed: &mut u64) -> f64 {
        let u1 = lcg_rand(seed);
        let u2 = lcg_rand(seed);
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }

    /// Brute-force 2D midpoint-rule integration in `(x, y)` over the stellar unit disk using a
    /// fine grid (`2 * n` per side), returning the exact quadratic limb-darkened transit flux ratio
    /// to `< 1e-7`. Wait: polar `(r, theta)` grid converges even faster with exact boundary handling!
    fn brute_force_disk_quad(z: f64, p: f64, u1: f64, u2: f64) -> f64 {
        let nr = 1024;
        let nt = 1024;
        let f0 = PI * (1.0 - u1 / 3.0 - u2 / 6.0);
        // Integrate strictly over the planet's own bounding radial band via 2D polar cells
        // centered on the planet center (x = z + rho*cos(phi), y = rho*sin(phi)).
        // Even simpler and completely independent of our 1D ring formula: integrate over the planet
        // disk directly!
        let mut blocked = 0.0;
        let drho = p / nr as f64;
        let dphi = PI / nt as f64; // symmetric in y -> double upper half-disk
        for ir in 0..nr {
            let rho = (ir as f64 + 0.5) * drho;
            let rho_area = 2.0 * rho * drho * dphi;
            for it in 0..nt {
                let phi = (it as f64 + 0.5) * dphi;
                let x = z + rho * phi.cos();
                let y = rho * phi.sin();
                let r2 = x * x + y * y;
                if r2 < 1.0 {
                    let mu = (1.0 - r2).sqrt();
                    let om = 1.0 - mu;
                    let intensity = 1.0 - u1 * om - u2 * om * om;
                    blocked += intensity * rho_area;
                }
            }
        }
        1.0 - blocked / f0
    }

    /// Exact analytic uniform-disk overlap flux for `(u1, u2) = (0, 0)`.
    fn analytic_uniform_flux(z: f64, p: f64) -> f64 {
        if z >= 1.0 + p {
            1.0
        } else if z <= (1.0 - p).abs() {
            if p <= 1.0 { 1.0 - p * p } else { 0.0 }
        } else {
            let k0 = ((p * p + z * z - 1.0) / (2.0 * p * z)).clamp(-1.0, 1.0).acos();
            let k1 = ((1.0 - p * p + z * z) / (2.0 * z)).clamp(-1.0, 1.0).acos();
            let root = ((4.0 * z * z - (1.0 + z * z - p * p).powi(2)) * 0.25).max(0.0).sqrt();
            1.0 - (p * p * k0 + k1 - root) / PI
        }
    }

    #[test]
    fn mandel_agol_quad_matches_analytic_uniform_and_2d_disk() {
        let bs = [0.0, 0.4, 0.85, 0.98];
        let ps: [f64; 3] = [0.02, 0.1, 0.25];
        let lds = [(0.0, 0.0), (0.3, 0.2), (0.6, 0.3)];

        let mut max_uniform_err = 0.0_f64;
        for &p in &ps {
            for &z in &[0.0, 0.4, 0.85, 0.98, (1.0 - p).abs(), 1.0 + p, p] {
                let got = mandel_agol_quad(z, p, 0.0, 0.0);
                let want = analytic_uniform_flux(z, p);
                let err = (got - want).abs();
                assert!(got.is_finite(), "NaN/Inf at z={z}, p={p}");
                max_uniform_err = max_uniform_err.max(err);
                assert!(err < 1e-10, "uniform z={z} p={p}: got={got} want={want} err={err:.3e}");
            }
        }

        let mut max_2d_err = 0.0_f64;
        for &(u1, u2) in &lds {
            for &p in &ps {
                for &b in &bs {
                    let got = mandel_agol_quad(b, p, u1, u2);
                    let want = brute_force_disk_quad(b, p, u1, u2);
                    let err = (got - want).abs();
                    assert!(got.is_finite(), "NaN at b={b}, p={p}, ld=({u1},{u2})");
                    max_2d_err = max_2d_err.max(err);
                    // Wait: near grazing contact b=0.98, p=0.02 or 0.1, 1024x1024 planet-polar grid
                    // can have ~5e-7 boundary discretization error; assert strictly < 1e-6.
                    assert!(
                        err < 1e-6,
                        "2D b={b} p={p} ld=({u1},{u2}): got={got:.10} want={want:.10} err={err:.3e}"
                    );
                }
                // Check exact contact points z = |1 - p| and z = 1 + p for NaN-freedom and continuity.
                for z in [(1.0 - p).abs(), 1.0 + p, p] {
                    let got = mandel_agol_quad(z, p, u1, u2);
                    let want = brute_force_disk_quad(z, p, u1, u2);
                    let err = (got - want).abs();
                    assert!(got.is_finite(), "NaN at contact z={z} p={p} ld=({u1},{u2})");
                    max_2d_err = max_2d_err.max(err);
                    assert!(
                        err < 1e-6,
                        "contact z={z} p={p} ld=({u1},{u2}): got={got:.10} want={want:.10} err={err:.3e}"
                    );
                }
                assert_eq!(mandel_agol_quad(1.0 + p, p, u1, u2), 1.0);
            }
        }
        // Check large p=0.5 boundary too.
        for &(u1, u2) in &lds {
            for z in [0.0, 0.25, 0.5, 0.9, 1.5] {
                let got = mandel_agol_quad(z, 0.5, u1, u2);
                let want = brute_force_disk_quad(z, 0.5, u1, u2);
                let err = (got - want).abs();
                max_2d_err = max_2d_err.max(err);
                assert!(err < 1e-6, "p=0.5 z={z} ld=({u1},{u2}): err={err:.3e}");
            }
        }
        eprintln!(
            "mandel_agol_quad max_uniform_err={max_uniform_err:.3e} max_2d_err={max_2d_err:.3e}"
        );
    }

    #[test]
    fn autoperiod_physical_bounds_and_durations() {
        let stellar = StellarParams::default();
        // Earth around the Sun: ~12.98 hours (0.5407 d).
        let t14_earth = transit_duration_days(365.25636, &stellar, 0.0);
        assert!((t14_earth - 0.5407).abs() < 0.01, "Earth T14={t14_earth}");
        assert!(transit_duration_days(365.25636, &stellar, 0.7) < t14_earth);
        assert_eq!(transit_duration_days(365.25636, &stellar, 1.0), 0.0);
        assert_eq!(transit_duration_days(-1.0, &stellar, 0.0), 0.0);

        let t: Vec<f64> = (0..1000).map(|i| i as f64 * 0.03).collect(); // 29.97 d baseline
        let grid = autoperiod(&t, &stellar, 3, 1.5).unwrap();
        assert!((grid.baseline - 29.97).abs() < 1e-9);
        assert!(grid.p_min > 0.55 && grid.p_min < 0.65, "solar Roche p_min={}", grid.p_min);
        assert!((grid.p_max - grid.baseline / 3.0).abs() < 1e-9);
        assert_eq!(grid.periods.len(), grid.t14_of_period.len());
        assert!(grid.periods.windows(2).all(|w| w[0] < w[1]));
        assert!(grid.durations.windows(2).all(|w| w[0] < w[1]));
        assert!(*grid.durations.first().unwrap() <= 0.5 * grid.t14_of_period[0] * 1.01);
        assert!(*grid.durations.last().unwrap() < grid.p_min);

        // Input validation returns Err instead of panicking.
        assert!(autoperiod(&[1.0], &stellar, 3, 1.0).is_err());
        assert!(autoperiod(&[0.0, 0.5], &stellar, 3, 1.0).is_err()); // baseline too short
        assert!(autoperiod(&t, &StellarParams { u1: 0.8, u2: 0.5, ..stellar }, 3, 1.0).is_err());
        assert!(autoperiod(&t, &stellar, 0, 1.0).is_err());
        assert!(autoperiod(&t, &stellar, 3, -1.0).is_err());
    }

    #[test]
    fn red_noise_distinguishes_white_and_ar1() {
        let n = 2000;
        let dt = 0.02;
        let sigma = 0.001;
        let t: Vec<f64> = (0..n).map(|i| i as f64 * dt).collect();
        let dy = vec![sigma; n];

        let mut seed = 101u64;
        let white: Vec<f64> = (0..n).map(|_| sigma * lcg_norm(&mut seed)).collect();
        let rn_w = red_noise_stats(&t, &white, &dy, 0.2, 5);
        assert!((rn_w.sigma_w - sigma).abs() / sigma < 0.1, "white sigma_w={}", rn_w.sigma_w);
        assert!(
            rn_w.sigma_r < 0.25 * sigma,
            "white noise should have near-zero sigma_r, got {}",
            rn_w.sigma_r
        );

        let phi = 0.85_f64;
        let innov = (1.0 - phi * phi).sqrt() * sigma;
        let mut ar1 = Vec::with_capacity(n);
        let mut state = 0.0;
        for _ in 0..n {
            state = phi * state + innov * lcg_norm(&mut seed);
            ar1.push(state);
        }
        let rn_r = red_noise_stats(&t, &ar1, &dy, 0.2, 5);
        assert!(
            rn_r.sigma_r > 0.3 * sigma,
            "AR(1) red noise should have strong sigma_r, got {}",
            rn_r.sigma_r
        );
        assert!(rn_r.effective_err > rn_w.effective_err);
    }

    #[test]
    fn compute_sde_detects_sharp_peak_and_stays_low_on_white_noise() {
        let mut seed = 202u64;
        let mut noise: Vec<f64> = (0..1000).map(|_| lcg_norm(&mut seed)).collect();
        let (max_noise, _) = compute_sde(&noise);
        assert!(max_noise < 5.0, "white-noise max SDE unexpectedly high: {max_noise}");

        // Inject a sharp spike plus a gentle baseline slope across the periodogram.
        for (i, v) in noise.iter_mut().enumerate() {
            *v += 0.004 * i as f64;
        }
        noise[612] += 15.0;
        let (max_sig, sde) = compute_sde(&noise);
        assert!(max_sig > 10.0, "expected sharp peak SDE > 10, got {max_sig}");
        let peak_idx = sde
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.total_cmp(b.1))
            .unwrap()
            .0;
        assert_eq!(peak_idx, 612);
    }
}
