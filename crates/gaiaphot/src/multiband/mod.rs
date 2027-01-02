//! Multi-harmonic, multi-band, and flux-space periodograms, spectral window alias checks,
//! and standard single-/two-band variability feature extraction.

pub mod features;
pub mod periodogram;

pub use features::{
    ColorSlope, VariabilityFeatures, color_slope, extract_features, extract_features_batch,
    stetson_j_two_band,
};
pub use periodogram::{
    AliasOptions, AliasReport, BandSeries, MultiBandCurve, MultiBandOptions, check_aliases,
    flux_periodogram, flux_periodogram_par, gls_harmonic, gls_harmonic_par, multiband_ls,
    multiband_ls_par, window_function,
};
