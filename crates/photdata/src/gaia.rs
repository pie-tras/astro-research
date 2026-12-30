//! Gaia's own files in the shape of the common tables.
//!
//! Everything here works on one batch at a time, so that a section can be streamed. `gaiaphot cone` and `gaiaphot epochs`
//! keep Gaia's column names, so their output works too.

use crate::column::{self, f64s, i32s, i64_lists, i64s, numbers, numbers_or_nan, same, strings};
use crate::schema::Table;
use crate::{id, sky, time};
use anyhow::Result;
use arrow::array::RecordBatch;
use rayon::prelude::*;

pub const DR4: &str = "gaia_dr4";

pub struct Band {
    pub name: &'static str,
    /// Start of the column names in the light curve files.
    pub prefix: &'static str,
    /// Microjansky per e-/s.
    pub ujy: f64,
    pub wavelength_nm: f64,
}

/// Table 5.1 of the DR4 documentation, section 5.4.2.2: conversion factors and pivot wavelengths of the official
/// passbands (v3.5). The magnitudes in the archive were made with an earlier version, and are 0.0036 (G) and 0.0060 (BP)
/// brighter than these passbands give; the fluxes are not affected.
pub const BANDS: [Band; 3] = [
    Band { name: "G", prefix: "g", ujy: 0.187267, wavelength_nm: 621.37 },
    Band { name: "BP", prefix: "bp", ujy: 0.269698, wavelength_nm: 511.93 },
    Band { name: "RP", prefix: "rp", ujy: 0.322844, wavelength_nm: 779.13 },
];

/// Order of the cells that stand for Gaia's passes.
pub const PASS_ORDER: u8 = 8;

/// The order-12 HEALPix cell in a source_id.
pub fn cell(source_id: i64) -> i64 {
    source_id >> 35
}

/// Centre of the 51 arcsec cell in which a source was first seen. The source can be up to 45 arcsec away, or typically 20.
pub fn cell_position(source_id: i64) -> (f64, f64) {
    sky::centre(12, cell(source_id))
}

/// Typical error of [`cell_position`] on each axis, mas.
pub const CELL_ERR: f64 = 15_000.0;

pub fn bands() -> Result<RecordBatch> {
    Table::Bands.batch(vec![
        ("dataset", same(DR4, 3)),
        ("band", strings(BANDS.iter().map(|b| b.name))),
        ("native_unit", same("e-/s", 3)),
        ("wavelength_nm", f64s(BANDS.iter().map(|b| b.wavelength_nm))),
        ("ujy_per_native", f64s(BANDS.iter().map(|b| b.ujy))),
    ])
}

/// `sources` from rows of GaiaSource. Columns other than source_id, ra, dec and ref_epoch may be missing.
pub fn sources(b: &RecordBatch) -> Result<RecordBatch> {
    let n = b.num_rows();
    let (ra, dec) = (numbers(b, "ra")?, numbers(b, "dec")?);
    let get = |name: &str| numbers_or_nan(b, name).map(f64s);
    let flux = |name: &str| numbers_or_nan(b, name).map(|v| f64s(v.into_iter().map(|f| f * BANDS[0].ujy)));
    Table::Sources.batch(vec![
        ("dataset", same(DR4, n)),
        ("source_id", i64s(column::ids(b, "source_id")?)),
        ("healpix29", i64s(ra.iter().zip(&dec).map(|(&r, &d)| sky::healpix29(r, d)))),
        ("ra", f64s(ra)),
        ("dec", f64s(dec)),
        ("epoch", f64s(numbers(b, "ref_epoch")?)),
        ("ra_err", get("ra_error")?),
        ("dec_err", get("dec_error")?),
        ("pm_ra", get("pmra")?),
        ("pm_dec", get("pmdec")?),
        ("pm_ra_err", get("pmra_error")?),
        ("pm_dec_err", get("pmdec_error")?),
        ("parallax", get("parallax")?),
        ("parallax_err", get("parallax_error")?),
        ("band", same(BANDS[0].name, n)),
        ("ref_flux", flux("phot_g_mean_flux")?),
        ("ref_flux_err", flux("phot_g_mean_flux_error")?),
    ])
}

/// Transit flags that say the processing had trouble finding the star: initial centroid (bit 14) and attitude (bit 15).
const TROUBLE: i64 = 0xC000;

/// `measurements` from rows of EpochPhotometry: one row per band and transit that has a time. Gaia's own transit flags
/// are kept in the extra column `transit_proc_flags`, and `transit_id`, which tells where on the detectors a star was seen,
/// in the rows of the first band.
pub fn measurements(b: &RecordBatch) -> Result<RecordBatch> {
    let id = column::ids(b, "source_id")?;
    let native = if b.column_by_name("transit_proc_flags").is_some() { column::integers(b, "transit_proc_flags")? } else { vec![None; id.len()] };
    let transit = b.column_by_name("transit_id").map(|_| column::integers(b, "transit_id")).transpose()?;
    let (mut source, mut band, mut t, mut f, mut e, mut flag, mut raw, mut place) = (vec![], vec![], vec![], vec![], vec![], vec![], vec![], vec![]);
    for k in &BANDS {
        let c = |s: &str| format!("{}_{s}", k.prefix);
        if b.column_by_name(&c("flux")).is_none() {
            continue;
        }
        let (time, flux, err) = (numbers(b, &c("obs_time"))?, numbers(b, &c("flux"))?, numbers(b, &c("flux_error"))?);
        for i in (0..id.len()).filter(|&i| time[i].is_finite()) {
            let good = flux[i].is_finite() && err[i] > 0.0 && native[i].unwrap_or(0) & TROUBLE == 0;
            source.push(id[i]);
            band.push(k.name);
            t.push(time::tcb_to_tdb(time[i]));
            f.push(flux[i] * k.ujy);
            e.push(err[i] * k.ujy);
            flag.push(if good { 0 } else { 16 });
            raw.push(native[i]);
            place.push(transit.as_ref().filter(|_| k.name == BANDS[0].name).and_then(|t| t[i]));
        }
    }
    let mut columns = vec![
        ("dataset", same(DR4, source.len())),
        ("source_id", i64s(source)),
        ("band", strings(band)),
        ("time", f64s(t)),
        ("flux", f64s(f)),
        ("flux_err", f64s(e)),
        ("flag", i32s(flag)),
        ("transit_proc_flags", column::i64_opt(raw)),
    ];
    if transit.is_some() {
        columns.push(("transit_id", column::i64_opt(place)));
    }
    Table::Measurements.sorted(&Table::Measurements.batch(columns)?)
}

/// `exposures` from the G times of the stars of a section: one row each time the scan crossed a cell. Give it all
/// batches of the section at once; it needs only source_id, g_obs_time and g_flux_error.
pub fn passes(batches: &[RecordBatch]) -> Result<RecordBatch> {
    /// A cell takes 14 s to cross, and the other field of view follows after 106 minutes.
    const GAP: f64 = 0.01;
    let shift = 2 * (12 - PASS_ORDER);
    let mut seen: Vec<(i64, f64, f64)> = Vec::new();
    for b in batches {
        let (id, t, e) = (column::ids(b, "source_id")?, numbers(b, "g_obs_time")?, numbers_or_nan(b, "g_flux_error")?);
        seen.extend((0..id.len()).filter(|&i| t[i].is_finite()).map(|i| (cell(id[i]) >> shift, time::tcb_to_tdb(t[i]), e[i])));
    }
    seen.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let groups: Vec<&[(i64, f64, f64)]> = seen.chunk_by(|a, b| a.0 == b.0 && b.1 - a.1 < GAP).collect();
    let mean: Vec<f64> = groups.iter().map(|g| g.iter().map(|s| s.1).sum::<f64>() / g.len() as f64).collect();
    // The smallest errors belong to the faintest stars, so five of them is about what could just be seen.
    let depth = groups.iter().map(|g| {
        let mut e: Vec<f64> = g.iter().map(|s| s.2).filter(|e| *e > 0.0).collect();
        e.sort_unstable_by(f64::total_cmp);
        e.get(e.len() / 10).map_or(f64::NAN, |e| 5.0 * e * BANDS[0].ujy)
    });
    let names: Vec<String> = groups.iter().zip(&mean).map(|(g, t)| format!("cell {} at {t:.4}", g[0].0)).collect();
    let centres: Vec<(f64, f64)> = groups.iter().map(|g| sky::centre(PASS_ORDER, g[0].0)).collect();
    let cells: Vec<[i64; 1]> = groups.iter().map(|g| [sky::nuniq(PASS_ORDER, g[0].0)]).collect();
    let n = groups.len();
    Table::Exposures.batch(vec![
        ("exposure_id", i64s(names.iter().map(|s| id::exposure(DR4, s)))),
        ("dataset", same(DR4, n)),
        ("band", same(BANDS[0].name, n)),
        ("name", strings(&names)),
        ("instrument", same("Gaia", n)),
        ("healpix29", i64s(centres.iter().map(|c| sky::healpix29(c.0, c.1)))),
        ("ra", f64s(centres.iter().map(|c| c.0))),
        ("dec", f64s(centres.iter().map(|c| c.1))),
        ("time", f64s(mean.iter().copied())),
        ("cells", i64_lists(cells.iter().map(|c| &c[..]))),
        ("depth", f64s(depth)),
        ("used", column::bools(vec![true; n])),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factors_are_the_ab_zero_points() {
        for (b, zero) in BANDS.iter().zip([25.7188, 25.3228, 25.1275]) {
            assert!((crate::AB_UJY - 2.5 * b.ujy.log10() - zero).abs() < 1e-4);
        }
    }

    #[test]
    fn reshapes_transits() {
        // Two stars in one cell of order 8, seen twice, the second time by one of them.
        let (a, c) = (65_000_760_909_622_528i64, 65_000_760_909_622_529i64);
        let b = RecordBatch::try_from_iter_with_nullable([
            ("source_id", i64s([a, a, c]), true),
            ("g_obs_time", f64s([1831.0, 1709.0, 1709.0001]), true),
            ("g_flux", f64s([100.0, 110.0, f64::NAN]), true),
            ("g_flux_error", f64s([1.0, 1.0, 2.0]), true),
            ("rp_obs_time", f64s([f64::NAN, 1709.0002, f64::NAN]), true),
            ("rp_flux", f64s([f64::NAN, 50.0, f64::NAN]), true),
            ("rp_flux_error", f64s([f64::NAN, 1.0, f64::NAN]), true),
            ("transit_proc_flags", i32s([564, 564 | -0x8000, 564]), true),
        ])
        .unwrap();
        let m = measurements(&b).unwrap();
        assert_eq!(column::ids(&m, "source_id").unwrap(), [a, a, a, c]);
        assert_eq!(column::flags(&m, "flag").unwrap(), [16, 0, 16, 16]);
        assert!((numbers(&m, "flux").unwrap()[1] - 18.7267).abs() < 1e-12);
        let t = numbers(&m, "time").unwrap();
        assert!(t[0] < t[1] && ((1831.0 - t[1]) * 86400.0 - 18.6).abs() < 0.1);
        let p = passes(&[b]).unwrap();
        assert_eq!(p.num_rows(), 2);
        assert!(sky::in_cells(&column::i64_rows(&p, "cells").unwrap()[0], cell(a) << 34));
        let (ra, dec) = cell_position(a);
        assert!(sky::separation(ra, dec, 57.020271919471035, 23.689043614032784) < 45.0 / 3600.0);
    }
}
