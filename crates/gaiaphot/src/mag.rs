//! Flux to magnitude conversion with errors.

use crate::dispatch;
use crate::simd::{fma, ln_normal};
use rayon::prelude::*;

/// Vega zero points, in magnitudes for a flux in e-/s.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ZeroPoints {
    pub g: f64,
    pub bp: f64,
    pub rp: f64,
}

/// Gaia (E)DR3 zero points, Riello et al. 2021 (A&A 649, A3).
pub const DR3: ZeroPoints = ZeroPoints { g: 25.6873668671, bp: 25.3385422158, rp: 24.7478955012 };

/// Gaia DR4 zero points, recovered from the release itself as `mag + 2.5 log10(flux)`: constant to
/// the float32 rounding of the magnitudes (2e-6) over 28,763 sources and 35,904 transits.
/// `python/validate.py` repeats the comparison.
pub const DR4: ZeroPoints = ZeroPoints { g: 25.6237152, bp: 25.3313385, rp: 24.7746569 };

/// 2.5 / ln(10)
pub const POGSON: f64 = 1.085_736_204_758_129_6;

#[inline(always)]
fn body<const FMA: bool>(flux: &[f64], err: &[f64], zp: f64, mag: &mut [f64], mag_err: &mut [f64]) {
    let n = flux.len();
    assert!(err.len() == n && mag.len() == n && mag_err.len() == n);
    for i in 0..n {
        let f = flux[i];
        let m = fma::<FMA>(-POGSON, ln_normal::<FMA>(f), zp);
        let ok = (f64::MIN_POSITIVE..f64::INFINITY).contains(&f);
        mag[i] = if ok { m } else { f64::NAN };
        mag_err[i] = if ok { POGSON * err[i] / f } else { f64::NAN };
    }
}

dispatch! {
    /// `mag = zp - 2.5 log10(flux)` and its first-order error. Non-positive or non-finite flux
    /// gives NaN. Runs on the calling thread.
    pub fn flux_to_mag(flux: &[f64], err: &[f64], zp: f64, mag: &mut [f64], mag_err: &mut [f64]) => body
}

/// [`flux_to_mag`] over the rayon pool.
pub fn flux_to_mag_par(flux: &[f64], err: &[f64], zp: f64, mag: &mut [f64], mag_err: &mut [f64]) {
    const CHUNK: usize = 16 * 1024;
    flux.par_chunks(CHUNK)
        .zip(err.par_chunks(CHUNK))
        .zip(mag.par_chunks_mut(CHUNK).zip(mag_err.par_chunks_mut(CHUNK)))
        .for_each(|((f, e), (m, me))| flux_to_mag(f, e, zp, m, me));
}
