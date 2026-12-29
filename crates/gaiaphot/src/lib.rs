//! Fast access to Gaia data and fast photometry kernels.
pub mod bls;
pub mod catalog;
pub mod ccd;
pub mod clip;
pub mod events;
pub mod ffa;
pub mod lens;
pub mod lens_events;
pub mod lightcurve;
pub mod ls;
#[cfg(feature = "gpu")]
pub mod ls_gpu;
pub mod mag;
pub mod nufft;
pub mod remote;
pub mod simd;
pub mod vet;
