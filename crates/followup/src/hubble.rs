//! Hubble: an index of every visit, and light curves from the catalogues of single visits.
//!
//! The archive makes a catalogue for each visit and filter (Hubble Advanced Products), with positions tied to Gaia where
//! that worked. Here the visits to one place are joined: the remaining shift of each visit and its brightness offset are
//! measured from the stars and taken out.

use crate::ecsv::{Ecsv, note};
use crate::{bucket, median};
use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use diffphot::time as clock;
use gaiaphot::remote::{get, get_range, in_io_pool};
use photdata::column::*;
use photdata::matching::Index;
use photdata::schema::Table;
use photdata::store::Store;
use photdata::{id, sky};
use rayon::prelude::*;
use std::collections::BTreeMap;

pub const DATASET: &str = "hst";
/// Section of `exposures` that holds the index.
pub const INDEX: &str = "index";

#[derive(Clone, Debug)]
pub struct Visit {
    /// Name of the catalogue in the bucket.
    pub key: String,
    pub band: String,
    pub ra: f64,
    pub dec: f64,
    pub time: f64,
    pub mjd_utc: f64,
    pub exposure_s: f64,
}

/// TAI minus UTC, seconds, during Hubble's cameras of 2002 and later.
fn leap(mjd: f64) -> f64 {
    32.0 + [53736.0, 54832.0, 56109.0, 57204.0, 57754.0].iter().filter(|d| mjd >= **d).count() as f64
}

fn barycentric(mjd_utc: f64, ra: f64, dec: f64) -> f64 {
    // `diffphot` assumes today's 37 leap seconds.
    let mjd = mjd_utc + (leap(mjd_utc) - 37.0) / 86400.0;
    clock::barycentric(mjd, clock::earth(clock::tt(mjd)), ra, dec)
}

/// Half of the detector's diagonal, degrees. A visit can cover more, if it moved between exposures.
fn reach(band: &str) -> f64 {
    let arcsec = match band.rsplit_once('_').map(|b| b.0) {
        Some("ACS_WFC") => 143.0,
        Some("WFC3_UVIS") => 115.0,
        Some("WFC3_IR") => 93.0,
        Some("ACS_SBC") => 24.0,
        _ => 20.0,
    };
    arcsec / 3600.0
}

/// `hst_12599_01_acs_wfc_f814w_jbqa01_point-cat.ecsv` to `ACS_WFC_F814W`.
fn band(key: &str) -> Option<String> {
    let n: Vec<&str> = key.rsplit('/').next()?.split('_').collect();
    (n.len() == 8).then(|| n[3..6].join("_").to_uppercase())
}

/// Read a visit from the head of its catalogue.
pub fn visit(key: &str, head: &str) -> Option<Visit> {
    let v = |k: &str| note(head, k)?.parse::<f64>().ok().filter(|v| v.is_finite());
    let (ra, dec) = (v("Aperture RA").or_else(|| v("Target RA"))?, v("Aperture DEC").or_else(|| v("Target DEC"))?);
    let exposure_s = v("Total Exposure Time")?;
    let mjd_utc = v("Exposure Start").filter(|t| (50000.0..90000.0).contains(t))? + exposure_s / 2.0 / 86400.0;
    Some(Visit { key: key.into(), band: band(key)?, ra, dec, time: barycentric(mjd_utc, ra, dec), mjd_utc, exposure_s })
}

/// Every visit and filter with a catalogue whose program code starts with `code`, such as `j8q6` or `i`. Also returns the
/// number of catalogues without a usable place or time.
pub fn index(code: &str) -> Result<(Vec<Visit>, usize)> {
    in_io_pool(|| {
        let starts: Vec<String> = match code.len() {
            0 => ["i", "j"].iter().flat_map(|c| two(c)).collect(),
            1 => two(code),
            _ => vec![code.into()],
        };
        let programs: Vec<String> = starts.par_iter().map(|s| bucket::directories(&format!("hst/public/{s}"))).collect::<Result<Vec<_>>>()?.concat();
        let names: Vec<Vec<String>> = programs
            .par_iter()
            .map(|p| {
                let mut f = bucket::files(&format!("{p}hst_"))?;
                f.retain(|k| k.ends_with("_point-cat.ecsv") && !k.contains("_total_"));
                Ok(f)
            })
            .collect::<Result<_>>()?;
        let names = names.concat();
        let all: Vec<Option<Visit>> = names
            .par_iter()
            .map(|k| {
                let (b, _) = get_range(&format!("{}{k}", bucket::URL), "0-6499")?;
                Ok(visit(k, &String::from_utf8_lossy(&b)))
            })
            .collect::<Result<_>>()?;
        let n = all.len();
        let good: Vec<Visit> = all.into_iter().flatten().collect();
        let bad = n - good.len();
        Ok((good, bad))
    })
}

fn two(first: &str) -> Vec<String> {
    ('0'..='9').chain('a'..='z').map(|c| format!("{first}{c}")).collect()
}

/// The index as rows of `exposures`. Outlines are unknown, so the cells of a circle around the pointing stand in for them.
pub fn exposures(v: &[Visit]) -> Result<RecordBatch> {
    let n = v.len();
    let cells: Vec<Vec<i64>> = v
        .par_iter()
        .map(|v| {
            let r = reach(&v.band) / f64::to_radians(22.5).cos();
            let ring: Vec<f64> = (0..8)
                .flat_map(|k| {
                    let (s, c) = (f64::from(k) * 45.0).to_radians().sin_cos();
                    <[f64; 2]>::from(sky::moved(v.ra, v.dec, r * s, r * c))
                })
                .collect();
            sky::cover(&ring)
        })
        .collect();
    let col = |f: fn(&Visit) -> f64| f64s(v.iter().map(f));
    Table::Exposures.batch(vec![
        ("exposure_id", i64s(v.iter().map(|v| id::exposure(DATASET, &v.key)))),
        ("dataset", same(DATASET, n)),
        ("band", strings(v.iter().map(|v| &v.band))),
        ("name", strings(v.iter().map(|v| &v.key))),
        ("instrument", strings(v.iter().map(|v| v.band.rsplit_once('_').map_or("", |b| b.0).replace('_', " ")))),
        ("healpix29", i64s(v.iter().map(|v| sky::healpix29(v.ra, v.dec)))),
        ("ra", col(|v| v.ra)),
        ("dec", col(|v| v.dec)),
        ("time", col(|v| v.time)),
        ("mjd_utc", col(|v| v.mjd_utc)),
        ("exposure_s", col(|v| v.exposure_s)),
        ("cells", i64_lists(cells.iter().map(Vec::as_slice))),
        ("used", bools(std::iter::repeat_n(true, n))),
    ])
}

/// The saved index.
pub fn load(store: &Store) -> Result<Vec<Visit>> {
    let mut out = Vec::new();
    for b in store.read(Table::Exposures, Some(DATASET), &["name", "band", "ra", "dec", "time", "mjd_utc", "exposure_s"], None)? {
        let (key, band) = (texts(&b, "name")?, texts(&b, "band")?);
        let n = |c| numbers(&b, c);
        let (ra, dec, time, utc, len) = (n("ra")?, n("dec")?, n("time")?, n("mjd_utc")?, n("exposure_s")?);
        for (i, (k, f)) in key.into_iter().zip(band).enumerate() {
            let (key, band) = (k.context("a visit has no name")?, f.context("a visit has no filter")?);
            out.push(Visit { key, band, ra: ra[i], dec: dec[i], time: time[i], mjd_utc: utc[i], exposure_s: len[i] });
        }
    }
    ensure!(!out.is_empty(), "no index of Hubble visits in {}; run `followup index-hubble` first", store.root.display());
    Ok(out)
}

/// Visits, by filter, that may hold a circle around a place, and were pointed at most `reach + radius` away.
pub fn near(all: &[Visit], ra: f64, dec: f64, radius: f64) -> BTreeMap<String, Vec<Visit>> {
    let mut out: BTreeMap<String, Vec<Visit>> = BTreeMap::new();
    for v in all.iter().filter(|v| sky::separation(ra, dec, v.ra, v.dec) < radius + reach(&v.band)) {
        out.entry(v.band.clone()).or_default().push(v.clone());
    }
    out
}

/// Stars of one visit.
#[derive(Clone, Debug, Default)]
pub struct Stars {
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    /// µJy within the larger aperture, and its error.
    pub flux: Vec<f64>,
    pub err: Vec<f64>,
    /// The archive doubts the brightness or the detection.
    pub doubt: Vec<bool>,
}

/// Saturated (2, 4), hot pixel (16), near a saturated star (32) or the edge (64), bleeding or cosmic ray (128).
const DOUBT: f64 = 246.0;

pub fn stars(text: &str, ra0: f64, dec0: f64, radius: f64) -> Result<Stars> {
    let t = Ecsv::parse(text)?;
    let c = |n: &str| t.numbers(n);
    let (ra, dec, mag, err, flags) = (c("RA")?, c("DEC")?, c("MagAp2")?, c("MagErrAp2")?, c("Flags")?);
    let mut out = Stars::default();
    for i in 0..t.len() {
        if !(mag[i].abs() < 90.0 && err[i] > 0.0 && err[i] < 1.0 && sky::separation(ra0, dec0, ra[i], dec[i]) < radius) {
            continue;
        }
        let f = 10f64.powf(0.4 * (23.9 - mag[i]));
        out.ra.push(ra[i]);
        out.dec.push(dec[i]);
        out.flux.push(f);
        out.err.push(f * err[i] * std::f64::consts::LN_10 / 2.5);
        out.doubt.push(!flags[i].is_finite() || flags[i] as i64 & DOUBT as i64 != 0);
    }
    Ok(out)
}

pub fn fetch(v: &[Visit], ra: f64, dec: f64, radius: f64) -> Result<Vec<Stars>> {
    in_io_pool(|| {
        v.par_iter()
            .map(|v| {
                let b = get(&format!("{}{}", bucket::URL, v.key))?;
                stars(std::str::from_utf8(&b)?, ra, dec, radius).with_context(|| v.key.clone())
            })
            .collect()
    })
}

/// Light curves of one filter.
#[derive(Clone, Debug, Default)]
pub struct Joined {
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    pub reference: Vec<f64>,
    pub reference_err: Vec<f64>,
    /// Per star: visit, flux, error, doubt.
    pub points: Vec<Vec<(usize, f64, f64, bool)>>,
    /// Per visit: shift taken out (arcsec, east and north), and factor applied to its fluxes.
    pub shift: Vec<Option<(f64, f64)>>,
    pub factor: Vec<f64>,
    /// Scatter of steady bright stars beyond their catalogue errors, relative. Already added to every error.
    pub extra: f64,
}

const ARCSEC: f64 = 1.0 / 3600.0;
/// Two detections this close are one star.
const SAME: f64 = 0.08 * ARCSEC;
/// Largest shift of a visit looked for.
const WIDEST: f64 = 0.8 * ARCSEC;

/// Shift of a visit against the list of stars, from the most common offset between them. None if none stands out.
fn shift(index: &Index, ra: &[f64], dec: &[f64], s: &Stars) -> Option<(f64, f64)> {
    let mut bright: Vec<usize> = (0..s.ra.len()).filter(|&i| !s.doubt[i]).collect();
    bright.sort_unstable_by(|&a, &b| s.flux[b].total_cmp(&s.flux[a]));
    bright.truncate(3000);
    let mut d: Vec<(f64, f64)> = Vec::new();
    for &i in &bright {
        index.near(s.ra[i], s.dec[i], WIDEST, |k, _| d.push(sky::offset(ra[k as usize], dec[k as usize], s.ra[i], s.dec[i])));
    }
    const N: usize = 41;
    let step = 2.0 * WIDEST / N as f64;
    let cell = |v: f64| (((v + WIDEST) / step) as usize).min(N - 1);
    let mut count = vec![0u32; N * N];
    d.iter().for_each(|o| count[cell(o.1) * N + cell(o.0)] += 1);
    // Neighbouring cells together, so that a peak on a border is not split.
    let block = |x: usize, y: usize| (0..9).map(|k| count[(y + k / 3 - 1) * N + x + k % 3 - 1]).sum::<u32>();
    let (n, x, y) = (1..N - 1).flat_map(|y| (1..N - 1).map(move |x| (x, y))).map(|(x, y)| (block(x, y), x, y)).max()?;
    let chance = 9.0 * d.len() as f64 / (N * N) as f64;
    if n < 5 || f64::from(n) < chance + 5.0 * chance.sqrt() {
        return None;
    }
    let middle = |k: usize| (k as f64 + 0.5) * step - WIDEST;
    let mut at = (middle(x), middle(y));
    for width in [1.5 * step, 1.0 * step, 0.7 * step] {
        let close: Vec<&(f64, f64)> = d.iter().filter(|o| (o.0 - at.0).hypot(o.1 - at.1) < width).collect();
        at = (median(&mut close.iter().map(|o| o.0).collect::<Vec<_>>()), median(&mut close.iter().map(|o| o.1).collect::<Vec<_>>()));
    }
    at.0.is_finite().then_some(at)
}

/// Join visits to one place. Keeps stars seen in at least `least` of them.
pub fn join(exposure_s: &[f64], visits: &[Stars], least: usize) -> Joined {
    let m = visits.len();
    let mut order: Vec<usize> = (0..m).collect();
    // The deepest first, since it holds the most stars.
    order.sort_by(|&a, &b| exposure_s[b].total_cmp(&exposure_s[a]).then(a.cmp(&b)));
    let mut out = Joined { shift: vec![None; m], factor: vec![1.0; m], ..Default::default() };
    for (turn, &v) in order.iter().enumerate() {
        let s = &visits[v];
        let index = Index::new(&out.ra, &out.dec, WIDEST);
        let found = if turn == 0 { Some((0.0, 0.0)) } else { shift(&index, &out.ra, &out.dec, s) };
        // A visit that cannot be lined up would only make false stars.
        let Some((e, n)) = found else { continue };
        out.shift[v] = Some((e / ARCSEC, n / ARCSEC));
        let place: Vec<(f64, f64)> = (0..s.ra.len()).map(|i| sky::moved(s.ra[i], s.dec[i], -e, -n)).collect();
        // Closest pairs first, each star used once.
        let mut close: Vec<(f64, u32, u32)> = Vec::new();
        for (i, p) in place.iter().enumerate() {
            index.near(p.0, p.1, SAME, |k, sep| close.push((sep, k, i as u32)));
        }
        close.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let (mut star, mut taken) = (vec![None; s.ra.len()], vec![false; out.ra.len()]);
        for (_, k, i) in close {
            if star[i as usize].is_none() && !taken[k as usize] {
                star[i as usize] = Some(k as usize);
                taken[k as usize] = true;
            }
        }
        for i in 0..s.ra.len() {
            let k = star[i].unwrap_or_else(|| {
                out.ra.push(place[i].0);
                out.dec.push(place[i].1);
                out.points.push(Vec::new());
                out.ra.len() - 1
            });
            out.points[k].push((v, s.flux[i], s.err[i], s.doubt[i]));
        }
    }
    let keep: Vec<bool> = out.points.iter().map(|p| p.len() >= least).collect();
    let mut k = keep.iter();
    out.ra.retain(|_| *k.next().unwrap());
    k = keep.iter();
    out.dec.retain(|_| *k.next().unwrap());
    k = keep.iter();
    out.points.retain(|_| *k.next().unwrap());

    // Brightness offsets between visits, from stars with errors below 5%.
    let middle = |p: &[(usize, f64, f64, bool)], factor: &[f64]| {
        let good: Vec<f64> = p.iter().filter(|p| !p.3).map(|p| p.1 * factor[p.0]).collect();
        median(&mut if good.is_empty() { p.iter().map(|p| p.1 * factor[p.0]).collect() } else { good })
    };
    for _ in 0..10 {
        let mut ratio: Vec<Vec<f64>> = vec![Vec::new(); m];
        for p in &out.points {
            let r = middle(p, &out.factor);
            p.iter().filter(|p| !p.3 && p.2 < 0.05 * p.1).for_each(|p| ratio[p.0].push(r / p.1));
        }
        for (f, r) in out.factor.iter_mut().zip(&mut ratio) {
            if r.len() >= 5 {
                *f = median(r);
            }
        }
    }
    for p in &mut out.points {
        for q in p.iter_mut() {
            q.1 *= out.factor[q.0];
            q.2 *= out.factor[q.0];
        }
    }
    let one = vec![1.0; m];
    // The catalogues only count photons. The real scatter of bright stars is several times larger.
    let mut beyond: Vec<f64> = Vec::new();
    for p in &out.points {
        let good: Vec<_> = p.iter().filter(|q| !q.3 && q.2 < 0.01 * q.1).copied().collect();
        if good.len() >= 5 {
            let r = middle(&good, &one);
            let spread = 1.4826 * median(&mut good.iter().map(|q| (q.1 / r - 1.0).abs()).collect::<Vec<_>>());
            let own = median(&mut good.iter().map(|q| q.2 / q.1).collect::<Vec<_>>());
            beyond.push((spread * spread - own * own).max(0.0).sqrt());
        }
    }
    if beyond.len() >= 20 {
        out.extra = median(&mut beyond);
    }
    out.points.iter_mut().flatten().for_each(|q| q.2 = q.2.hypot(out.extra * q.1));
    for p in &out.points {
        let r = middle(p, &one);
        let spread = 1.4826 * median(&mut p.iter().map(|q| (q.1 - r).abs()).collect::<Vec<_>>());
        let own = median(&mut p.iter().map(|q| q.2).collect::<Vec<_>>());
        out.reference.push(r);
        out.reference_err.push(spread.max(own) / (p.len() as f64).sqrt());
    }
    out
}

/// Rows of `bands`, `sources` and `measurements`.
pub fn tables(bands: &[(String, Vec<Visit>, Joined)]) -> Result<Vec<(Table, RecordBatch)>> {
    let n = bands.len();
    let nm = |b: &str| {
        // F814W is 814 nm, but the infrared F160W is 1600 nm.
        let v: f64 = b.rsplit_once("_F")?.1.trim_end_matches(char::is_alphabetic).parse().ok()?;
        Some(if b.starts_with("WFC3_IR") { v * 10.0 } else { v })
    };
    let head = Table::Bands.batch(vec![
        ("dataset", same(DATASET, n)),
        ("band", strings(bands.iter().map(|b| &b.0))),
        ("wavelength_nm", f64s(bands.iter().map(|b| nm(&b.0).unwrap_or(f64::NAN)))),
        ("native_unit", same("AB magnitude within 0.15 arcsec (IR: 0.45), not corrected to total light", n)),
    ])?;
    let (mut star, mut row) = (Vec::new(), Vec::new());
    for (band, visits, j) in bands {
        for k in 0..j.ra.len() {
            let cell = sky::healpix29(j.ra[k], j.dec[k]);
            let source = id::hash(&format!("{DATASET}|{band}|{cell}"));
            let epoch = j.points[k].iter().map(|p| photdata::time::julian_year(visits[p.0].time)).sum::<f64>() / j.points[k].len() as f64;
            star.push((band, source, cell, j.ra[k], j.dec[k], epoch, j.reference[k], j.reference_err[k]));
            for &(v, f, e, doubt) in &j.points[k] {
                row.push((band, source, visits[v].time, f, e, if doubt { 16 } else { 0 }, id::exposure(DATASET, &visits[v].key)));
            }
        }
    }
    let sources = Table::Sources.batch(vec![
        ("dataset", same(DATASET, star.len())),
        ("band", strings(star.iter().map(|s| s.0))),
        ("source_id", i64s(star.iter().map(|s| s.1))),
        ("healpix29", i64s(star.iter().map(|s| s.2))),
        ("ra", f64s(star.iter().map(|s| s.3))),
        ("dec", f64s(star.iter().map(|s| s.4))),
        ("epoch", f64s(star.iter().map(|s| s.5))),
        ("ref_flux", f64s(star.iter().map(|s| s.6))),
        ("ref_flux_err", f64s(star.iter().map(|s| s.7))),
    ])?;
    let measurements = Table::Measurements.batch(vec![
        ("dataset", same(DATASET, row.len())),
        ("band", strings(row.iter().map(|r| r.0))),
        ("source_id", i64s(row.iter().map(|r| r.1))),
        ("time", f64s(row.iter().map(|r| r.2))),
        ("flux", f64s(row.iter().map(|r| r.3))),
        ("flux_err", f64s(row.iter().map(|r| r.4))),
        ("flag", i32s(row.iter().map(|r| r.5))),
        ("exposure_id", i64s(row.iter().map(|r| r.6))),
    ])?;
    Ok(vec![(Table::Bands, head), (Table::Sources, sources), (Table::Measurements, measurements)])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_the_head_of_a_catalogue() {
        let head = "# %ECSV 1.0\n# - {Aperture RA: 106.0234}\n# - {Aperture DEC: -3.8446}\n# - {Exposure Start: 56181.0}\n# - {Total Exposure Time: 8640.0}\n";
        let v = visit("hst/public/jbqa/hst_12599_01/hst_12599_01_acs_wfc_f814w_jbqa01_point-cat.ecsv", head).unwrap();
        assert_eq!((v.band.as_str(), v.mjd_utc), ("ACS_WFC_F814W", 56181.05));
        // Light time across the orbit is at most 8.4 minutes, and TT is 67 s ahead then.
        assert!((v.time - (56181.05 - 55197.0)).abs() < 600.0 / 86400.0);
        assert!(visit("x/hst_1_2_acs_wfc_f814w_j_point-cat.ecsv", "# %ECSV 1.0\n").is_none());
        assert_eq!([53000.0, 53736.0, 58000.0].map(leap), [32.0, 33.0, 37.0]);
    }

    /// Visits with shifts, brightness offsets, noise and false detections, and one variable star.
    #[test]
    fn joins_shifted_visits() {
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as f64 / (1u64 << 31) as f64
        };
        let (ra0, dec0) = (80.4, -69.5);
        let star: Vec<(f64, f64, f64)> = (0..400).map(|_| (60.0 * rnd() - 30.0, 60.0 * rnd() - 30.0, 10f64.powf(2.0 * rnd()))).collect();
        let shifts: Vec<(f64, f64, f64)> = (0..12).map(|_| (0.8 * rnd() - 0.4, 0.8 * rnd() - 0.4, 0.9 + 0.2 * rnd())).collect();
        let visits: Vec<Stars> = shifts
            .iter()
            .enumerate()
            .map(|(v, s)| {
                let mut out = Stars::default();
                let mut add = |e: f64, n: f64, f: f64, doubt| {
                    let p = sky::moved(ra0, dec0, (e + s.0) * ARCSEC, (n + s.1) * ARCSEC);
                    out.ra.push(p.0);
                    out.dec.push(p.1);
                    out.flux.push(f);
                    out.err.push(0.01 * f);
                    out.doubt.push(doubt);
                };
                for (k, p) in star.iter().enumerate() {
                    let wave = if k == 5 { 1.0 + 0.3 * (v as f64).sin() } else { 1.0 };
                    add(p.0 + 0.01 * (rnd() - 0.5), p.1 + 0.01 * (rnd() - 0.5), p.2 * wave / s.2 * (1.0 + 0.02 * (rnd() - 0.5)), k == 9);
                }
                (0..100).for_each(|_| add(60.0 * rnd() - 30.0, 60.0 * rnd() - 30.0, 1.0, false));
                out
            })
            .collect();
        let j = join(&[100.0; 12], &visits, 6);
        assert!((390..=402).contains(&j.ra.len()), "{}", j.ra.len());
        for (a, b) in j.shift.iter().zip(&shifts) {
            let a = a.unwrap();
            assert!((a.0 - (b.0 - shifts[0].0)).hypot(a.1 - (b.1 - shifts[0].1)) < 0.003);
        }
        for (a, b) in j.factor.iter().zip(&shifts) {
            assert!((a / b.2 / (j.factor[0] / shifts[0].2) - 1.0).abs() < 0.003);
        }
        let at = sky::moved(ra0, dec0, (star[5].0 + shifts[0].0) * ARCSEC, (star[5].1 + shifts[0].1) * ARCSEC);
        let k = (0..j.ra.len()).find(|&k| sky::separation(at.0, at.1, j.ra[k], j.dec[k]) < SAME).unwrap();
        let p = &j.points[k];
        assert_eq!(p.len(), 12);
        let scale = p[0].1;
        assert!(p.iter().all(|q| (q.1 / scale - (1.0 + 0.3 * (q.0 as f64).sin())).abs() < 0.04));
    }

    #[test]
    fn a_visit_that_does_not_fit_is_left_out() {
        let lone = |ra: f64| Stars { ra: vec![ra], dec: vec![0.0], flux: vec![1.0], err: vec![0.1], doubt: vec![false] };
        let j = join(&[2.0, 1.0], &[lone(10.0), lone(10.0)], 1);
        assert!(j.shift[1].is_none() && j.points.len() == 1);
    }
}
