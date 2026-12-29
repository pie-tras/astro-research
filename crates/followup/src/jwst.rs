//! JWST: the archive's light curves of time-series observations, mostly transiting planets.

use crate::ecsv::Ecsv;
use crate::{bucket, median};
use anyhow::{Context, Result};
use arrow::array::RecordBatch;
use gaiaphot::remote::{get, get_range, in_io_pool};
use photdata::column::*;
use photdata::schema::Table;
use photdata::time::EPOCH_MJD;
use photdata::{id, sky};
use rayon::prelude::*;
use std::collections::BTreeMap;

pub const DATASET: &str = "jwst";

#[derive(Clone, Debug)]
pub struct Series {
    /// File in the bucket.
    pub key: String,
    /// Program and target number, such as `jw01366_t001`.
    pub target: String,
    pub band: String,
    pub unit: String,
    pub ra: f64,
    pub dec: f64,
    pub time: Vec<f64>,
    /// µJy. For a spectrum it is the sum over its wavelength points, which only compares with itself.
    pub flux: Vec<f64>,
    pub err: Vec<f64>,
}

/// `.../jw01366-o001_t001_nirspec_f290lp-g395h-s1600a1-sub2048_whtlt.ecsv` to the target and `NIRSPEC_F290LP-G395H`.
fn parts(key: &str) -> Option<(String, String)> {
    let n: Vec<&str> = key.rsplit('/').next()?.split('_').collect();
    let (program, target, camera, setup) = (n.first()?.split('-').next()?, *n.get(1)?, *n.get(2)?, *n.get(3)?);
    if n.len() < 5 || !target.starts_with('t') {
        return None;
    }
    let setup: Vec<&str> = setup.split('-').filter(|p| !["sub", "s1600", "s200", "s400", "slitless"].iter().any(|s| p.starts_with(s))).collect();
    Some((format!("{program}_{target}"), format!("{camera}_{}", setup.join("-")).to_uppercase()))
}

fn per_unit(unit: &str) -> Option<f64> {
    match unit {
        "Jy" => Some(1e6),
        "MJy" => Some(1e12),
        _ => None,
    }
}

/// Error of each point from the scatter between neighbours, which a slow change such as a transit does not affect.
fn scatter(flux: &[f64]) -> f64 {
    let mut d: Vec<f64> = flux.windows(2).map(|w| (w[1] - w[0]).abs()).filter(|d| d.is_finite()).collect();
    1.4826 * median(&mut d) / std::f64::consts::SQRT_2
}

/// The light curves in one file. Empty if the archive gives no physical unit, or only sums below zero. Without a position for a spectrum.
pub fn read(key: &str, text: &str) -> Result<Vec<Series>> {
    let t = Ecsv::parse(text)?;
    let (target, band) = parts(key).context("not the name of a time series")?;
    let mut out = Vec::new();
    for name in t.names.iter().filter(|n| **n == "net_aperture_sum" || n.starts_with("whitelight_flux")) {
        let unit = t.unit(name).unwrap_or_default();
        let Some(k) = per_unit(unit) else { continue };
        let tail = name.strip_prefix("whitelight_flux").unwrap_or_default();
        let clock = format!("BJD_TDB{}", if tail.starts_with("_NRS") { tail } else { "" });
        let time = t.numbers(&clock)?;
        let flux: Vec<f64> = t.numbers(name)?.iter().map(|f| f * k).collect();
        let (mut err, mut place) = (vec![scatter(&flux); flux.len()], (f64::NAN, f64::NAN));
        if *name == "net_aperture_sum" {
            err = t.numbers("net_aperture_sum_err")?.iter().map(|f| f * k).collect();
            place = (median(&mut t.numbers("aperture_ra_icrs")?), median(&mut t.numbers("aperture_dec_icrs")?));
        }
        let good: Vec<usize> = (0..time.len()).filter(|&i| time[i] > EPOCH_MJD && flux[i].is_finite()).collect();
        // Some pipelines give sums around or below zero, which hold no star.
        if good.is_empty() || median(&mut good.iter().map(|&i| flux[i]).collect::<Vec<_>>()) <= 0.0 {
            continue;
        }
        out.push(Series {
            key: key.into(),
            target: target.clone(),
            band: format!("{band}{}", tail.replace("_order_", "_O")),
            unit: if tail.is_empty() && *name == "net_aperture_sum" { unit.into() } else { format!("{unit}, summed over the spectrum") },
            ra: place.0,
            dec: place.1,
            time: good.iter().map(|&i| time[i] - EPOCH_MJD).collect(),
            flux: good.iter().map(|&i| flux[i]).collect(),
            err: good.iter().map(|&i| err[i]).collect(),
        });
    }
    Ok(out)
}

/// A number in the header of a FITS file.
fn card(head: &[u8], key: &str) -> Option<f64> {
    let c = head.as_chunks::<80>().0.iter().find(|c| c.starts_with(format!("{key:<8}=").as_bytes()))?;
    std::str::from_utf8(&c[10..]).ok()?.split('/').next()?.trim().parse().ok()
}

pub struct Found {
    pub series: Vec<Series>,
    /// Files without a physical unit, a usable time or a place, and why.
    pub left_out: Vec<(String, String)>,
}

/// Light curves of one program, or of all.
pub fn fetch(program: Option<u32>) -> Result<Found> {
    in_io_pool(|| {
        let programs = match program {
            Some(p) => vec![format!("jwst/public/jw{p:05}/")],
            None => (0..20).into_par_iter().map(|k| bucket::directories(&format!("jwst/public/jw{k:02}"))).collect::<Result<Vec<_>>>()?.concat(),
        };
        let names: Vec<Vec<String>> = programs
            .par_iter()
            .map(|p| {
                let mut f = bucket::files(&format!("{p}L3/t/"))?;
                f.retain(|k| k.ends_with("_whtlt.ecsv") || k.ends_with("_phot.ecsv"));
                Ok(f)
            })
            .collect::<Result<_>>()?;
        let one = |k: &String| -> Result<Vec<Series>> {
            let mut s = read(k, std::str::from_utf8(&get(&format!("{}{k}", bucket::URL))?)?)?;
            anyhow::ensure!(!s.is_empty(), "no positive light curve in a physical unit");
            if s.iter().any(|s| !s.ra.is_finite()) {
                // The spectra next to it say where the telescope pointed.
                let near = k.replace("_whtlt.ecsv", "_x1dints.fits");
                let (h, _) = get_range(&format!("{}{near}", bucket::URL), "0-57599")?;
                let (ra, dec) = card(&h, "TARG_RA").zip(card(&h, "TARG_DEC")).context("no position")?;
                s.iter_mut().for_each(|s| (s.ra, s.dec) = (ra, dec));
            }
            Ok(s)
        };
        let all: Vec<(String, Result<Vec<Series>>)> = names.concat().into_par_iter().map(|k| (k.clone(), one(&k))).collect();
        let mut out = Found { series: Vec::new(), left_out: Vec::new() };
        for (k, r) in all {
            match r {
                Ok(s) => out.series.extend(s),
                Err(e) => out.left_out.push((k, format!("{e:#}"))),
            }
        }
        Ok(out)
    })
}

/// Rows of `bands`, `exposures`, `sources` and `measurements`. Each integration is an exposure.
pub fn tables(series: &[Series]) -> Result<Vec<(Table, RecordBatch)>> {
    let mut bands: BTreeMap<&str, &str> = BTreeMap::new();
    let mut stars: BTreeMap<(&str, &str), Vec<&Series>> = BTreeMap::new();
    for s in series {
        bands.insert(&s.band, &s.unit);
        stars.entry((&s.target, &s.band)).or_default().push(s);
    }
    let head = Table::Bands.batch(vec![
        ("dataset", same(DATASET, bands.len())),
        ("band", strings(bands.keys())),
        ("native_unit", strings(bands.values())),
        ("ujy_per_native", f64s(bands.values().map(|u| per_unit(u.split(',').next().unwrap_or_default()).unwrap_or(f64::NAN)))),
    ])?;
    let source = |target: &str| id::hash(&format!("{DATASET}|{target}"));
    let star: Vec<_> = stars
        .iter()
        .map(|((target, band), s)| {
            let mut f: Vec<f64> = s.iter().flat_map(|s| s.flux.iter().copied()).collect();
            let t: Vec<f64> = s.iter().flat_map(|s| s.time.iter().copied()).collect();
            let err = median(&mut s.iter().flat_map(|s| s.err.iter().copied()).collect::<Vec<_>>()) / (t.len() as f64).sqrt();
            let year = photdata::time::julian_year(t.iter().sum::<f64>() / t.len() as f64);
            (source(target), *band, s[0].ra, s[0].dec, year, median(&mut f), err)
        })
        .collect();
    let sources = Table::Sources.batch(vec![
        ("dataset", same(DATASET, star.len())),
        ("source_id", i64s(star.iter().map(|s| s.0))),
        ("band", strings(star.iter().map(|s| s.1))),
        ("healpix29", i64s(star.iter().map(|s| sky::healpix29(s.2, s.3)))),
        ("ra", f64s(star.iter().map(|s| s.2))),
        ("dec", f64s(star.iter().map(|s| s.3))),
        ("epoch", f64s(star.iter().map(|s| s.4))),
        ("ref_flux", f64s(star.iter().map(|s| s.5))),
        ("ref_flux_err", f64s(star.iter().map(|s| s.6))),
    ])?;
    let row: Vec<(&Series, usize, String)> =
        series.iter().flat_map(|s| (0..s.time.len()).map(move |i| (s, i, format!("{}#{}#{}", s.key.rsplit('/').next().unwrap_or_default(), s.band, i + 1)))).collect();
    let n = row.len();
    let exposure: Vec<i64> = row.iter().map(|r| id::exposure(DATASET, &r.2)).collect();
    // One small cell: only the target was measured.
    let cells: Vec<Vec<i64>> = row.iter().map(|r| vec![sky::nuniq(16, sky::healpix29(r.0.ra, r.0.dec) >> 26)]).collect();
    let exposures = Table::Exposures.batch(vec![
        ("exposure_id", i64s(exposure.iter().copied())),
        ("dataset", same(DATASET, n)),
        ("band", strings(row.iter().map(|r| &r.0.band))),
        ("name", strings(row.iter().map(|r| &r.2))),
        ("instrument", strings(row.iter().map(|r| r.0.band.split('_').next().unwrap_or_default()))),
        ("healpix29", i64s(row.iter().map(|r| sky::healpix29(r.0.ra, r.0.dec)))),
        ("ra", f64s(row.iter().map(|r| r.0.ra))),
        ("dec", f64s(row.iter().map(|r| r.0.dec))),
        ("time", f64s(row.iter().map(|r| r.0.time[r.1]))),
        ("depth", f64s(row.iter().map(|r| 5.0 * r.0.err[r.1]))),
        ("cells", i64_lists(cells.iter().map(Vec::as_slice))),
        ("used", bools(std::iter::repeat_n(true, n))),
    ])?;
    let measurements = Table::Measurements.batch(vec![
        ("dataset", same(DATASET, n)),
        ("source_id", i64s(row.iter().map(|r| source(&r.0.target)))),
        ("band", strings(row.iter().map(|r| &r.0.band))),
        ("time", f64s(row.iter().map(|r| r.0.time[r.1]))),
        ("flux", f64s(row.iter().map(|r| r.0.flux[r.1]))),
        ("flux_err", f64s(row.iter().map(|r| r.0.err[r.1]))),
        ("flag", i32s(std::iter::repeat_n(0, n))),
        ("exposure_id", i64s(exposure)),
    ])?;
    Ok(vec![(Table::Bands, head), (Table::Exposures, exposures), (Table::Sources, sources), (Table::Measurements, measurements)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_columns() {
        let key = "a/jw01366-o003_t001_nirspec_f290lp-g395h-s1600a1-sub2048_whtlt.ecsv";
        assert_eq!(parts(key).unwrap(), ("jw01366_t001".into(), "NIRSPEC_F290LP-G395H".into()));
        assert_eq!(parts("jw01068-o005_t004_nircam_clear-f480m-sub400p_phot.ecsv").unwrap().1, "NIRCAM_CLEAR-F480M");
        let head = "# %ECSV 1.0\n# - {name: whitelight_flux_NRS1, unit: Jy, datatype: float64}\n# - {name: whitelight_flux_NRS2, unit: DN, datatype: float64}\n";
        let t = format!("{head}BJD_TDB_NRS1 whitelight_flux_NRS1 BJD_TDB_NRS2 whitelight_flux_NRS2\n59786.5 2 59786.5 7\n59787.5 2 59787.5 7\nnan 2 nan 7\n");
        let s = read(key, &t).unwrap();
        assert_eq!(s.len(), 1);
        assert_eq!((s[0].band.as_str(), &s[0].time[..], s[0].flux[0]), ("NIRSPEC_F290LP-G395H_NRS1", &[4589.5, 4590.5][..], 2e6));
        assert_eq!(card(&format!("{:<80}{:<80}", "TARG_X  = 1", "TARG_RA =   217.5 / deg").into_bytes(), "TARG_RA"), Some(217.5));
    }

    #[test]
    fn scatter_ignores_a_transit() {
        // Even noise of ±1e-3 has a standard deviation of 5.8e-4.
        let mut seed = 5u64;
        let mut noise = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            0.001 * ((seed >> 33) as f64 / (1u64 << 30) as f64 - 1.0)
        };
        let f: Vec<f64> = (0..4000).map(|i| if (1500..2500).contains(&i) { 0.98 } else { 1.0 } + noise()).collect();
        assert!((scatter(&f) / 0.00058 - 1.0).abs() < 0.15, "{}", scatter(&f));
    }
}
