//! Links events that one object caused.
//!
//! - [`link`]: finds unknown orbits through single dips or moving detections.
//! - [`heliolinc`]: Holman et al. (2018) heliocentric curved-orbit tracklet linking with covariance.
//! - [`ades`]: MPC ADES 2022 PSV/XML export, TDB→UTC conversion, and known-body cross-matching.
//! - [`track`]: adds up the dips along the predicted track of a known object.
//! - [`lens`]: distance and mass from one lensing event seen from two places.
//! - [`observer`]: where Gaia and the Earth were, for tables that do not say.
//! - [`tables`]: reads events from the common tables and writes the links there.
//! - [`sim`]: made-up surveys with known answers, to measure what each of these finds.
//!
//! Units: au, days and radians inside; milliarcseconds and km where a name says so. Times are TDB at
//! the observer, not barycentric: over a season the difference is worth arcseconds for an object at 40 au.
pub mod ades;
pub mod heliolinc;
pub mod lens;
pub mod link;
pub mod observer;
pub mod orbit;
pub mod rng;
pub mod sim;
pub mod tables;
pub mod track;

pub const MAS: f64 = std::f64::consts::PI / 180.0 / 3600.0e3;
pub const AU_KM: f64 = 149_597_870.7;
