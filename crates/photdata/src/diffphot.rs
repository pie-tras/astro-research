//! Turn a `diffphot` run directory (format version 1) into the common tables.
//!
//! Runs made before `diffphot` saved outlines, observer positions and single detections still work. Their
//! exposures are placed by the stars measured, and moving objects by the positions of nearby stars.

use crate::column::*;
use crate::schema::Table;
use crate::store::{Origin, Store};
use crate::{id, sky, time};
use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::path::Path;

fn load(path: &Path) -> Result<(RecordBatch, HashMap<String, String>)> {
    let go = || -> Result<_> {
        let r = ParquetRecordBatchReaderBuilder::try_new(File::open(path)?)?;
        let notes = r.metadata().file_metadata().key_value_metadata().into_iter().flatten();
        let notes: HashMap<String, String> = notes.filter_map(|n| Some((n.key.clone(), n.value.clone()?))).collect();
        ensure!(notes.get("format_version").is_some_and(|v| v == "1"), "not format version 1");
        let schema = r.schema().clone();
        let parts = r.build()?.collect::<Result<Vec<_>, _>>()?;
        Ok((arrow::compute::concat_batches(&schema, &parts)?, notes))
    };
    go().with_context(|| path.display().to_string())
}

/// Sky positions of pixels, from the stars around them.
struct Plate {
    x: Vec<f64>,
    y: Vec<f64>,
    ra: Vec<f64>,
    dec: Vec<f64>,
}

impl Plate {
    /// Offset on the sky, in degrees, from the nearest star: `a + bx dx + by dy` for each axis. Fit to 30 stars.
    fn local(&self, x: f64, y: f64) -> Option<(usize, [[f64; 3]; 2])> {
        let mut near: Vec<(f64, usize)> = (0..self.x.len()).map(|i| ((self.x[i] - x).powi(2) + (self.y[i] - y).powi(2), i)).collect();
        let k = near.len().min(30);
        if k < 6 {
            return None;
        }
        near.select_nth_unstable_by(k - 1, |a, b| a.0.total_cmp(&b.0));
        near.truncate(k);
        let c = near.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1;
        let (mut m, mut v) = ([[0.0; 3]; 3], [[0.0; 3]; 2]);
        for &(_, i) in &near {
            let row = [1.0, self.x[i] - x, self.y[i] - y];
            let (e, n) = sky::offset(self.ra[c], self.dec[c], self.ra[i], self.dec[i]);
            for a in 0..3 {
                v[0][a] += row[a] * e;
                v[1][a] += row[a] * n;
                for b in 0..3 {
                    m[a][b] += row[a] * row[b];
                }
            }
        }
        let det = |m: &[[f64; 3]; 3]| {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        let d = det(&m);
        // Cramer's rule; the matrix is symmetric.
        let solve = |v: [f64; 3]| {
            std::array::from_fn(|k| {
                let mut w = m;
                w[k] = v;
                det(&w) / d
            })
        };
        (d.abs() > 0.0).then(|| (c, v.map(solve)))
    }
    fn at(&self, x: f64, y: f64) -> Option<(f64, f64)> {
        let (c, f) = self.local(x, y)?;
        Some(sky::moved(self.ra[c], self.dec[c], f[0][0], f[1][0]))
    }
    /// Arcsec per hour, east and north, of a motion in pixels per hour.
    fn rate(&self, x: f64, y: f64, v: (f64, f64)) -> Option<(f64, f64)> {
        let (_, f) = self.local(x, y)?;
        let r = |f: [f64; 3]| (f[1] * v.0 + f[2] * v.1) * 3600.0;
        Some((r(f[0]), r(f[1])))
    }
}

/// What was written: the number of rows of each table.
pub type Counts = Vec<(Table, usize)>;

/// Write the run's tables to the store. `run_path` is saved with the events, so that a viewer can find the images.
pub fn import(run: &Path, store: &Store, dataset: &str, section: &str, run_path: &str) -> Result<Counts> {
    let (images, notes) = load(&run.join("images.parquet"))?;
    let note = |k: &str| notes.get(k).cloned().unwrap_or_default();
    let band = note("filter");
    ensure!(note("flux_unit") == "uJy", "fluxes are not in uJy");
    let (stars, _) = load(&run.join("sources.parquet"))?;
    let (flux, _) = load(&run.join("flux.parquet"))?;
    let (events, _) = load(&run.join("events.parquet"))?;
    let (points, _) = load(&run.join("event_epochs.parquet"))?;

    // Exposures.
    let m = images.num_rows();
    ensure!(flags(&images, "epoch")?.iter().enumerate().all(|(i, e)| i as i32 == *e), "images.parquet is not in epoch order");
    let names: Vec<String> = texts(&images, "name")?.into_iter().map(|n| n.context("an image has no name")).collect::<Result<_>>()?;
    ensure!(names.iter().collect::<HashSet<_>>().len() == m, "two images have the same name");
    let exposure: Vec<i64> = names.iter().map(|n| id::exposure(dataset, n)).collect();
    let (times, utc, used) = (numbers(&images, "time")?, numbers(&images, "mjd_utc")?, truths(&images, "used")?);
    let plate = Plate { x: numbers(&stars, "x")?, y: numbers(&stars, "y")?, ra: numbers(&stars, "ra")?, dec: numbers(&stars, "dec")? };
    ensure!(!plate.x.is_empty(), "the run has no stars");
    let corners = f64_rows(&images, "corners")?;
    let star_cells: Vec<i64> = {
        const ORDER: u8 = 13;
        let mut c: Vec<i64> = plate.ra.iter().zip(&plate.dec).map(|(&r, &d)| sky::nuniq(ORDER, sky::healpix29(r, d) >> (2 * (29 - ORDER)))).collect();
        c.sort_unstable();
        c.dedup();
        c
    };
    let cells: Vec<Vec<i64>> = corners.iter().map(|c| if c.len() >= 6 { sky::cover(c) } else { star_cells.clone() }).collect();
    let field = plate.at(plate.x.iter().sum::<f64>() / plate.x.len() as f64, plate.y.iter().sum::<f64>() / plate.y.len() as f64).unwrap_or((plate.ra[0], plate.dec[0]));
    let centre: Vec<(f64, f64)> = corners
        .iter()
        .map(|c| {
            if c.len() < 6 {
                return field;
            }
            let v = c.as_chunks::<2>().0.iter().map(|p| sky::unit(p[0], p[1])).fold([0.0; 3], |s, u| [s[0] + u[0], s[1] + u[1], s[2] + u[2]]);
            (v[1].atan2(v[0]).to_degrees().rem_euclid(360.0), v[2].atan2(v[0].hypot(v[1])).to_degrees())
        })
        .collect();

    // Stars and their light curves.
    let (star_id, ref_flux, ref_err) = (ids(&stars, "source_id")?, numbers(&stars, "ref_flux")?, numbers(&stars, "ref_flux_err")?);
    let reference: HashMap<i64, f64> = star_id.iter().copied().zip(ref_flux.iter().copied()).collect();
    let (fs, fe, ff) = (ids(&flux, "source_id")?, flags(&flux, "epoch")?, flags(&flux, "flag")?);
    let (rel, rel_err) = (numbers(&flux, "g_flux")?, numbers(&flux, "g_flux_error")?);
    let mut rows = Rows::default();
    let mut errors: Vec<Vec<f64>> = vec![Vec::new(); m];
    for i in 0..fs.len() {
        let r = *reference.get(&fs[i]).with_context(|| format!("source {} is not in sources.parquet", fs[i]))?;
        rows.push(fs[i], fe[i], rel[i] * r, rel_err[i] * r, ff[i], m)?;
        if rel_err[i].is_finite() {
            errors[fe[i] as usize].push(rel_err[i] * r);
        }
    }
    // The faintest stars have errors set by the background, which is what limits the depth.
    let depth: Vec<f64> = errors
        .iter_mut()
        .map(|e| {
            e.sort_unstable_by(f64::total_cmp);
            e.get(e.len() / 10).map_or(f64::NAN, |e| 5.0 * e)
        })
        .collect();

    // Events.
    let n = events.num_rows();
    let native = ids(&events, "event_id")?;
    let kind: Vec<String> = texts(&events, "kind")?.into_iter().map(Option::unwrap_or_default).collect();
    let (ex, ey, era, edec) = (numbers(&events, "x")?, numbers(&events, "y")?, numbers(&events, "ra")?, numbers(&events, "dec")?);
    let (rx, ry, eref) = (numbers(&events, "rate_x")?, numbers(&events, "rate_y")?, numbers(&events, "ref_flux")?);
    let peak = flags(&events, "peak_epoch")?;
    let mut source = integers(&events, "source_id")?;
    let mut taken: HashSet<i64> = star_id.iter().copied().collect();
    // Something without a star becomes a source of its own, unless it moves.
    let mut fresh: Vec<(usize, i64)> = Vec::new();
    for i in (0..n).filter(|&i| kind[i] != "moving") {
        if source[i].is_none() {
            let mut k = native[i];
            while !taken.insert(k) {
                k += 1;
            }
            source[i] = Some(k);
            fresh.push((i, k));
        }
    }
    let position: Vec<i64> = era.iter().zip(&edec).map(|(&r, &d)| sky::healpix29(r, d)).collect();
    let t_peak: Vec<f64> = peak.iter().map(|&p| times.get(p as usize).copied().context("peak_epoch is not an image")).collect::<Result<_>>()?;
    let event_id: Vec<i64> = (0..n).map(|i| id::event(dataset, "diffphot", &band, source[i].unwrap_or(position[i]), t_peak[i])).collect();
    let row_of: HashMap<i64, usize> = native.iter().enumerate().map(|(i, &e)| (e, i)).collect();

    let (pe, pk, pf) = (ids(&points, "event_id")?, flags(&points, "epoch")?, flags(&points, "flag")?);
    let (px, py, pt) = (numbers(&points, "x")?, numbers(&points, "y")?, truths(&points, "detected")?);
    let (pflux, perr) = (numbers(&points, "flux")?, numbers(&points, "flux_err")?);
    let (pra, pdec) = (numbers_or_nan(&points, "ra")?, numbers_or_nan(&points, "dec")?);
    let mut span = vec![(f64::INFINITY, f64::NEG_INFINITY); n];
    let mut top = vec![(f64::NAN, f64::NAN); n];
    let new: HashMap<usize, i64> = fresh.iter().copied().collect();
    let mut moving = Vec::new();
    let mut by_epoch: Vec<Vec<usize>> = vec![Vec::new(); m];
    for j in 0..pe.len() {
        let i = *row_of.get(&pe[j]).context("event_epochs.parquet has an unknown event")?;
        let e = usize::try_from(pk[j]).ok().filter(|e| *e < m).context("event_epochs.parquet has an unknown epoch")?;
        by_epoch[e].push(j);
        if pt[j] {
            span[i] = (span[i].0.min(times[e]), span[i].1.max(times[e]));
        }
        if pk[j] == peak[i] {
            top[i] = (pflux[j], perr[j]);
        }
        if let Some(&k) = new.get(&i) {
            rows.push(k, pk[j], pflux[j], perr[j], pf[j], m)?;
        } else if kind[i] == "moving" && pf[j] & 8 == 0 {
            moving.push((j, i, e));
        }
    }

    // Single detections, and moving objects at every epoch.
    let mut found = Rows2::default();
    let mut seen: HashSet<usize> = HashSet::new();
    let old = !run.join("detections.parquet").exists();
    if !old {
        let (d, _) = load(&run.join("detections.parquet"))?;
        let (de, x, y) = (flags(&d, "epoch")?, numbers(&d, "x")?, numbers(&d, "y")?);
        let (ra, dec, snr) = (numbers(&d, "ra")?, numbers(&d, "dec")?, numbers(&d, "snr")?);
        for i in 0..de.len() {
            let e = usize::try_from(de[i]).ok().filter(|e| *e < m).context("detections.parquet has an unknown epoch")?;
            let gap = |j: usize| (px[j] - x[i]).hypot(py[j] - y[i]);
            let near = by_epoch[e].iter().copied().filter(|&j| gap(j) < 1.5).min_by(|&a, &b| gap(a).total_cmp(&gap(b)));
            let owner = near.map(|j| row_of[&pe[j]]);
            if let (Some(j), Some(i)) = (near, owner)
                && kind[i] == "moving"
            {
                seen.insert(j);
                continue;
            }
            found.push(e, ra[i], dec[i], f64::NAN, f64::NAN, snr[i], owner.map(|i| event_id[i]), false, 0);
        }
    }
    // Without a saved position, half a pixel of dither is unknown.
    for (j, i, e) in moving {
        let place = if pra[j].is_finite() { Some((pra[j], pdec[j])) } else { plate.at(px[j], py[j]) };
        let Some((ra, dec)) = place else { continue };
        let snr = pflux[j] / perr[j];
        if snr.is_finite() {
            let forced = if old { !pt[j] } else { !seen.contains(&j) };
            found.push(e, ra, dec, pflux[j], perr[j], snr, Some(event_id[i]), forced, pf[j]);
        }
    }

    let origin = Origin {
        dataset: dataset.into(),
        section: section.into(),
        software: format!("photdata {}", env!("CARGO_PKG_VERSION")),
        more: vec![("inputs".into(), names.join(","))],
    };
    let mut counts = Counts::new();
    let new_band = Table::Bands.batch(vec![
        ("dataset", same(dataset, 1)),
        ("band", same(&band, 1)),
        ("native_unit", same("uJy", 1)),
        ("ujy_per_native", f64s([1.0])),
    ])?;
    let bands_path = store.path(Table::Bands, dataset, "all")?;
    let merged_bands = if bands_path.exists() {
        let mut seen = HashSet::new();
        let mut out_ds = Vec::new();
        let mut out_band = Vec::new();
        let mut out_unit = Vec::new();
        let mut out_wave = Vec::new();
        let mut out_ujy = Vec::new();
        let mut out_err = Vec::new();
        let mut push_batch = |b: &RecordBatch| -> Result<()> {
            let ds = texts(b, "dataset")?;
            let bn = texts(b, "band")?;
            let un = texts(b, "native_unit")?;
            let wv = numbers_or_nan(b, "wavelength_nm")?;
            let uj = numbers_or_nan(b, "ujy_per_native")?;
            let sc = numbers_or_nan(b, "scale_error")?;
            for i in 0..b.num_rows() {
                let d = ds[i].clone().unwrap_or_default();
                let n = bn[i].clone().unwrap_or_default();
                if seen.insert((d.clone(), n.clone())) {
                    out_ds.push(d);
                    out_band.push(n);
                    out_unit.push(un[i].clone().unwrap_or_default());
                    out_wave.push(wv[i]);
                    out_ujy.push(uj[i]);
                    out_err.push(sc[i]);
                }
            }
            Ok(())
        };
        push_batch(&new_band)?;
        for b in crate::store::read(&bands_path, Table::Bands, &["dataset", "band", "native_unit", "wavelength_nm", "ujy_per_native", "scale_error"], None)? {
            push_batch(&b)?;
        }
        Table::Bands.sorted(&Table::Bands.batch(vec![
            ("dataset", strings(out_ds)),
            ("band", strings(out_band)),
            ("native_unit", strings(out_unit)),
            ("wavelength_nm", f64s(out_wave)),
            ("ujy_per_native", f64s(out_ujy)),
            ("scale_error", f64s(out_err)),
        ])?)?
    } else {
        new_band
    };
    let bands_origin = Origin { section: "all".into(), more: Vec::new(), ..origin.clone() };
    store.write(Table::Bands, &bands_origin, &merged_bands)?;
    counts.push((Table::Bands, merged_bands.num_rows()));
    let mut put = |t: Table, columns| -> Result<()> {
        let b = t.batch(columns)?;
        store.write(t, &origin, &b)?;
        counts.push((t, b.num_rows()));
        Ok(())
    };
    let obs = |k| numbers_or_nan(&images, k);
    let version = if images.column_by_name("input_version").is_some() { texts(&images, "input_version")? } else { vec![None; m] };
    put(Table::Exposures, vec![
        ("exposure_id", i64s(exposure.iter().copied())),
        ("dataset", same(dataset, m)),
        ("band", same(&band, m)),
        ("name", strings(&names)),
        ("instrument", same(&note("instrument"), m)),
        ("healpix29", i64s(centre.iter().map(|c| sky::healpix29(c.0, c.1)))),
        ("ra", f64s(centre.iter().map(|c| c.0))),
        ("dec", f64s(centre.iter().map(|c| c.1))),
        ("time", f64s(times.iter().copied())),
        ("mjd_utc", f64s(utc.iter().copied())),
        ("exposure_s", f64s(numbers(&images, "exposure_s")?)),
        ("corners", f64_lists(corners.iter().map(|c| &c[..]))),
        ("cells", i64_lists(cells.iter().map(|c| &c[..]))),
        ("depth", f64s(depth)),
        ("used", bools(used)),
        ("obs_x", f64s(obs("obs_x")?)),
        ("obs_y", f64s(obs("obs_y")?)),
        ("obs_z", f64s(obs("obs_z")?)),
        ("input_version", string_opt(version)),
    ])?;
    let epoch = time::julian_year(times.iter().sum::<f64>() / m as f64);
    let (ra, dec): (Vec<f64>, Vec<f64>) = plate.ra.iter().copied().zip(plate.dec.iter().copied()).chain(fresh.iter().map(|&(i, _)| (era[i], edec[i]))).unzip();
    let total = ra.len();
    let none = || std::iter::repeat_n(f64::NAN, fresh.len());
    put(Table::Sources, vec![
        ("dataset", same(dataset, total)),
        ("source_id", i64s(star_id.iter().copied().chain(fresh.iter().map(|f| f.1)))),
        ("healpix29", i64s(ra.iter().zip(&dec).map(|(&r, &d)| sky::healpix29(r, d)))),
        ("ra", f64s(ra)),
        ("dec", f64s(dec)),
        ("epoch", f64s(vec![epoch; total])),
        ("band", same(&band, total)),
        ("ref_flux", f64s(ref_flux.into_iter().chain(none()))),
        ("ref_flux_err", f64s(ref_err.into_iter().chain(none()))),
    ])?;
    let k = rows.id.len();
    put(Table::Measurements, vec![
        ("dataset", same(dataset, k)),
        ("source_id", i64s(rows.id)),
        ("band", same(&band, k)),
        ("time", f64s(rows.epoch.iter().map(|&e| times[e]))),
        ("flux", f64s(rows.flux)),
        ("flux_err", f64s(rows.err)),
        ("flag", i32s(rows.flag)),
        ("exposure_id", i64s(rows.epoch.iter().map(|&e| exposure[e]))),
    ])?;
    let k = found.epoch.len();
    put(Table::Detections, vec![
        ("dataset", same(dataset, k)),
        ("band", same(&band, k)),
        ("exposure_id", i64s(found.epoch.iter().map(|&e| exposure[e]))),
        ("healpix29", i64s(found.ra.iter().zip(&found.dec).map(|(&r, &d)| sky::healpix29(r, d)))),
        ("ra", f64s(found.ra)),
        ("dec", f64s(found.dec)),
        ("time", f64s(found.epoch.iter().map(|&e| times[e]))),
        ("mjd_utc", f64s(found.epoch.iter().map(|&e| utc[e]))),
        ("flux", f64s(found.flux)),
        ("flux_err", f64s(found.err)),
        ("snr", f64s(found.snr)),
        ("event_id", i64_opt(found.event)),
        ("forced", bools(found.forced)),
        ("flag", i32s(found.flag)),
    ])?;
    let edge = |i: usize, v: f64| if v.is_finite() { v } else { t_peak[i] };
    let rate: Vec<(f64, f64)> = (0..n).map(|i| if rx[i].is_finite() { plate.rate(ex[i], ey[i], (rx[i], ry[i])).unwrap_or((f64::NAN, f64::NAN)) } else { (f64::NAN, f64::NAN) }).collect();
    put(Table::Events, vec![
        ("event_id", i64s(event_id)),
        ("dataset", same(dataset, n)),
        ("band", same(&band, n)),
        ("search", same("diffphot", n)),
        ("kind", strings(&kind)),
        ("source_id", i64_opt(source)),
        ("healpix29", i64s(position)),
        ("ra", f64s(era)),
        ("dec", f64s(edec)),
        ("time_start", f64s(span.iter().enumerate().map(|(i, s)| edge(i, s.0)))),
        ("time_peak", f64s(t_peak.iter().copied())),
        ("time_end", f64s(span.iter().enumerate().map(|(i, s)| edge(i, s.1)))),
        ("n_points", i32s(flags(&events, "n_detections")?)),
        ("snr", f64s(numbers(&events, "snr")?.into_iter().map(f64::abs))),
        // Something without a star sits on a baseline of nothing.
        ("baseline", f64s(eref.into_iter().map(|f| if f.is_finite() { f } else { 0.0 }))),
        ("amplitude", f64s(top.iter().map(|t| t.0))),
        ("amplitude_err", f64s(top.iter().map(|t| t.1))),
        ("rate_ra", f64s(rate.iter().map(|r| r.0))),
        ("rate_dec", f64s(rate.iter().map(|r| r.1))),
        ("run_path", same(run_path, n)),
        ("native_id", strings(native.iter().map(i64::to_string))),
    ])?;
    Ok(counts)
}

/// Measurements being collected.
#[derive(Default)]
struct Rows {
    id: Vec<i64>,
    epoch: Vec<usize>,
    flux: Vec<f64>,
    err: Vec<f64>,
    flag: Vec<i32>,
}

impl Rows {
    fn push(&mut self, id: i64, epoch: i32, flux: f64, err: f64, flag: i32, images: usize) -> Result<()> {
        ensure!((0..images as i32).contains(&epoch), "epoch {epoch} is not an image");
        self.id.push(id);
        self.epoch.push(epoch as usize);
        self.flux.push(flux);
        self.err.push(err);
        self.flag.push(flag);
        Ok(())
    }
}

/// Detections being collected.
#[derive(Default)]
struct Rows2 {
    epoch: Vec<usize>,
    ra: Vec<f64>,
    dec: Vec<f64>,
    flux: Vec<f64>,
    err: Vec<f64>,
    snr: Vec<f64>,
    event: Vec<Option<i64>>,
    forced: Vec<bool>,
    flag: Vec<i32>,
}

impl Rows2 {
    #[allow(clippy::too_many_arguments)]
    fn push(&mut self, epoch: usize, ra: f64, dec: f64, flux: f64, err: f64, snr: f64, event: Option<i64>, forced: bool, flag: i32) {
        self.epoch.push(epoch);
        self.ra.push(ra);
        self.dec.push(dec);
        self.flux.push(flux);
        self.err.push(err);
        self.snr.push(snr);
        self.event.push(event);
        self.forced.push(forced);
        self.flag.push(flag);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plate_follows_the_stars() {
        // A rotated grid of 0.11 arcsec pixels.
        let s = 0.11 / 3600.0;
        let turn = |x: f64, y: f64| (s * (0.6 * x - 0.8 * y), s * (0.8 * x + 0.6 * y));
        let mut p = Plate { x: vec![], y: vec![], ra: vec![], dec: vec![] };
        for i in 0..400 {
            let (x, y) = ((i % 20) as f64 * 200.0, (i / 20) as f64 * 200.0 + (i % 7) as f64);
            let (e, n) = turn(x, y);
            let (r, d) = sky::moved(80.0, -69.0, e, n);
            p.x.push(x);
            p.y.push(y);
            p.ra.push(r);
            p.dec.push(d);
        }
        let (e, n) = turn(1234.5, 3210.0);
        let (want, got) = (sky::moved(80.0, -69.0, e, n), p.at(1234.5, 3210.0).unwrap());
        assert!(sky::separation(want.0, want.1, got.0, got.1) * 3.6e6 < 0.1);
        let r = p.rate(1234.5, 3210.0, (10.0, 0.0)).unwrap();
        // North turns by a few thousandths of a radian across the field.
        assert!((r.0 - 0.66).abs() < 0.01 && (r.1 - 0.88).abs() < 0.01, "{r:?}");
    }
}
