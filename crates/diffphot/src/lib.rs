//! Difference image photometry: read calibrated images, subtract a reference, measure and find what changed.
pub mod aperture;
pub mod asdf;
pub mod clip;
pub mod detect;
pub mod events;
pub mod fetch;
pub mod fits;
pub mod frame;
pub mod kernel;
pub mod linalg;
pub mod output;
pub mod phase;
pub mod pipeline;
pub mod resample;
pub mod streaming;
pub mod time;
pub mod wcs;
