//! Search the Gaia DR4 per-CCD fluxes for events that last a few seconds.
//!
//! A star crosses nine CCDs (AF1 to AF9) one after another, 4.9 s apart, so an object passing in
//! front of it for a second or so dims one flux and leaves its neighbours alone.

use crate::events::{self, Event, Options};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, AsArray, RecordBatch};
use arrow::datatypes::{ArrowPrimitiveType, Float32Type, Int32Type, Int64Type};

pub const COLUMNS: &[&str] = &[
    "source_id", "transit_id", "af_flux", "af_flux_error", "transit_acq_flags", "ccd_acq_flags", "ccd_proc_flags",
    "phot_ccd_proc_flags",
];

/// CCDs of a transit.
pub const AF: usize = 9;

/// Whether a flux is free of known measurement problems. `ccd` is 0 for AF1.
///
/// AF1 is left out, since it uses another window. Bit 7 of `phot`, "rejected as an outlier", is
/// ignored on purpose: it marks exactly the fluxes a real event would produce.
fn good(ccd: usize, acq: i32, proc: i32, proc2: i32, phot: i32) -> bool {
    const ACQ: i32 = 0xbf; // all but "wide window"
    const PROC: i32 = 0x1fff; // fit result, cosmetics, cosmics, saturation, missing samples, background
    const PROC2: i32 = 0x1bf; // all but the background mode
    const PHOT: i32 = 0x17f; // saturation, centring, calibration, pre-filter, satellite event
    ccd > 0 && acq & ACQ == 0 && proc & PROC == 0 && proc2 & PROC2 == 0 && phot & PHOT == 0
}

fn fixed<'a, T: ArrowPrimitiveType>(b: &'a RecordBatch, name: &str, width: usize) -> Result<&'a [T::Native]> {
    let list = b.column_by_name(name).with_context(|| format!("no column {name}"))?;
    let list = list.as_list_opt::<i32>().with_context(|| format!("{name} is not a list"))?;
    ensure!(
        list.null_count() == 0 && list.offsets().windows(2).all(|w| (w[1] - w[0]) as usize == width),
        "{name} does not have {width} values in every row"
    );
    let (a, z) = (list.offsets()[0] as usize, list.offsets()[b.num_rows()] as usize);
    Ok(&list.values().as_primitive::<T>().values()[a..z])
}

#[derive(Clone, Debug)]
pub struct Star {
    pub source_id: i64,
    /// Mean of the usable fluxes, electrons per second.
    pub flux: f64,
    pub transits: usize,
    pub points: usize,
    pub error_scale: f64,
    /// Transit and event; the start counts from AF1.
    pub events: Vec<(i64, Event)>,
}

/// Rows must be grouped by source, as in the archive files.
pub fn search(b: &RecordBatch, keep: impl Fn(i64) -> bool, opt: Options) -> Result<Vec<Star>> {
    let id = b.column_by_name("source_id").context("no column source_id")?.as_primitive::<Int64Type>().values();
    let transit = b.column_by_name("transit_id").context("no column transit_id")?.as_primitive::<Int64Type>().values();
    let flux = fixed::<Float32Type>(b, "af_flux", AF)?;
    let err = fixed::<Float32Type>(b, "af_flux_error", AF)?;
    let acq = fixed::<Int32Type>(b, "ccd_acq_flags", AF + 1)?;
    let proc = fixed::<Int32Type>(b, "ccd_proc_flags", 2 * (AF + 1))?;
    let phot = fixed::<Int32Type>(b, "phot_ccd_proc_flags", AF + 3)?;

    let (mut f, mut e, mut rows, mut stars, mut ids) = (Vec::new(), Vec::new(), Vec::new(), vec![0], Vec::new());
    for r in 0..b.num_rows() {
        if !keep(id[r]) {
            continue;
        }
        if ids.last() != Some(&id[r]) {
            if !ids.is_empty() {
                stars.push(rows.len());
            }
            ids.push(id[r]);
        }
        rows.push(r);
        for c in 0..AF {
            let k = 1 + c;
            let ok = good(c, acq[r * (AF + 1) + k], proc[r * 2 * (AF + 1) + k], proc[r * 2 * (AF + 1) + AF + 1 + k], phot[r * (AF + 3) + k]);
            let (x, s) = (f64::from(flux[r * AF + c]), f64::from(err[r * AF + c]));
            f.push(if ok && x > 0.0 { x } else { f64::NAN });
            e.push(s);
        }
    }
    if ids.is_empty() {
        return Ok(Vec::new());
    }
    stars.push(rows.len());
    let groups: Vec<usize> = (0..=rows.len()).map(|i| i * AF).collect();
    let found = events::find(&f, &e, &groups, &stars, opt);
    Ok(found
        .into_iter()
        .enumerate()
        .map(|(i, (s, ev))| {
            let x = f[stars[i] * AF..stars[i + 1] * AF].iter().filter(|x| x.is_finite());
            Star {
                source_id: ids[i],
                flux: x.sum::<f64>() / s.n as f64,
                transits: stars[i + 1] - stars[i],
                points: s.n,
                error_scale: s.error_scale,
                events: ev
                    .into_iter()
                    .map(|v| (transit[rows[v.start / AF]], Event { start: v.start % AF, ..v }))
                    .collect(),
            }
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::good;

    #[test]
    fn quality_flags() {
        // A normal flux: wide window, background from the neighbours.
        assert!(good(3, 0x40, 0, 0x40, 0));
        // Rejected by the archive as an outlier: kept, since an event would be.
        assert!(good(3, 0x40, 0, 0, 0x80));
        assert!(!good(0, 0x40, 0, 0, 0)); // AF1
        assert!(!good(3, 0x44, 0, 0, 0)); // several gates
        assert!(!good(3, 0x40, 0x80, 0, 0)); // cosmic ray removed
        assert!(!good(3, 0x40, 0, 0x08, 0)); // saturated samples
        assert!(!good(3, 0x40, 0, 0, 0x08)); // no calibration
        assert!(!good(3, -0x80 | 0x40, 0, 0, 0)); // missing window, sign-extended byte
    }
}
