//! Hubble and JWST as follow-up: what they measured at a place, taken from the archive's own catalogues and light curves
//! in STScI's public bucket. No images are read.

pub mod bucket;
pub mod ecsv;
pub mod hubble;
pub mod jwst;

pub(crate) fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let k = v.len() / 2;
    *v.select_nth_unstable_by(k, f64::total_cmp).1
}
