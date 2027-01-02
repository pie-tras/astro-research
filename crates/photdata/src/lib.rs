//! The common photometry tables, format version 2, described in `docs/photometry-format.md`: schema, readers, writers,
//! converters from each telescope's files, and matching of the same star between telescopes.

pub mod column;
pub mod coverage;
pub mod diffphot;
pub mod gaia;
pub mod id;
pub mod index;
pub mod matching;
pub mod schema;
pub mod sky;
pub mod store;
pub mod time;
pub mod ztf;

/// Version of the table layout, saved in every file.
pub const FORMAT_VERSION: &str = "2";

/// AB magnitude zero point of a flux in microjansky.
pub const AB_UJY: f64 = 23.9;
