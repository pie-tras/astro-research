//! Microlensing events of a dataset in the common store, as rows of its events table.

use crate::lens::{self, Band, Fit, Options, Report, Verdict};
use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use photdata::column::{f64s, flags, i32s, i64s, ids, numbers, same, strings, texts};
use photdata::schema::Table;
use photdata::store::{self, Origin, Store};
use photdata::{gaia, id, sky};
use rayon::prelude::*;
use std::collections::HashMap;

/// What was done with one section.
pub struct Done {
    pub section: String,
    pub stars: usize,
    pub lenses: usize,
}

#[derive(Default)]
struct Points {
    time: Vec<f64>,
    flux: Vec<f64>,
    err: Vec<f64>,
}

struct Star {
    id: i64,
    /// One per band asked for; empty where the star has none.
    bands: Vec<Points>,
}

/// Fit every star of a dataset and save those that look like lensing, one file per section. Sections without any of
/// the `bands` are skipped. `section` picks one.
///
/// The file is named after the section with `-microlensing` added, so that it stands beside other searches' events.
pub fn save(store: &Store, dataset: &str, section: Option<&str>, bands: &[String], opt: Options) -> Result<Vec<Done>> {
    ensure!(!bands.is_empty() && bands.iter().enumerate().all(|(i, b)| !bands[..i].contains(b)), "bands must be given once each");
    let mut done = Vec::new();
    for path in store.files(Table::Measurements, Some(dataset))? {
        let name = path.file_stem().context("a file without a name")?.to_string_lossy().into_owned();
        if section.is_some_and(|s| s != name) {
            continue;
        }
        let stars = read(&path, bands)?;
        if stars.is_empty() {
            continue;
        }
        let found: Vec<(&Star, Report)> = stars
            .par_iter()
            .filter_map(|s| {
                let curves: Vec<Band> = s.bands.iter().map(|b| Band { time: &b.time, flux: &b.flux, err: &b.err }).collect();
                Some((s, lens::classify(&curves, opt)?)).filter(|r| r.1.verdict == Verdict::Lens)
            })
            .collect();
        let places = places(store, dataset, &name, &found)?;
        let origin = Origin {
            dataset: dataset.into(),
            section: format!("{name}-microlensing"),
            software: format!("gaiaphot {}", env!("CARGO_PKG_VERSION")),
            more: vec![("settings".into(), serde_json::json!({ "bands": bands, "limb_darkening": opt.gamma, "min_improvement": opt.min_improvement }).to_string())],
        };
        // Also when nothing was found, to replace the file of an earlier run.
        store.write(Table::Events, &origin, &table(dataset, bands, opt.gamma, &found, &places)?)?;
        done.push(Done { section: name, stars: stars.len(), lenses: found.len() });
    }
    ensure!(!done.is_empty(), "no measurements of {dataset} in {} in {}", bands.join(", "), store.root.display());
    Ok(done)
}

fn read(path: &std::path::Path, bands: &[String]) -> Result<Vec<Star>> {
    let mut out: Vec<Star> = Vec::new();
    for b in store::read(path, Table::Measurements, &["source_id", "band", "time", "flux", "flux_err", "flag"], None)? {
        let (id, band, flag) = (ids(&b, "source_id")?, texts(&b, "band")?, flags(&b, "flag")?);
        let (t, f, e) = (numbers(&b, "time")?, numbers(&b, "flux")?, numbers(&b, "flux_err")?);
        for i in 0..b.num_rows() {
            let Some(k) = bands.iter().position(|x| band[i].as_ref() == Some(x)) else { continue };
            if flag[i] != 0 || !(f[i].is_finite() && e[i] > 0.0) {
                continue;
            }
            // The table is sorted by source.
            if out.last().is_none_or(|s| s.id != id[i]) {
                out.push(Star { id: id[i], bands: bands.iter().map(|_| Points::default()).collect() });
            }
            let p = &mut out.last_mut().unwrap().bands[k];
            p.time.push(t[i]);
            p.flux.push(f[i]);
            p.err.push(e[i]);
        }
    }
    Ok(out)
}

/// Position of each star and its error, from the section's sources. Gaia's light curve files may come without them.
fn places(store: &Store, dataset: &str, section: &str, found: &[(&Star, Report)]) -> Result<Vec<[f64; 4]>> {
    let mut known: HashMap<i64, [f64; 4]> = HashMap::new();
    let path = store.path(Table::Sources, dataset, section)?;
    if path.exists() {
        let want: Vec<i64> = found.iter().map(|f| f.0.id).collect();
        for b in store::read(&path, Table::Sources, &["ra", "dec", "ra_err", "dec_err"], Some(("source_id", &want)))? {
            let (id, ra, dec) = (ids(&b, "source_id")?, numbers(&b, "ra")?, numbers(&b, "dec")?);
            let (ra_err, dec_err) = (numbers(&b, "ra_err")?, numbers(&b, "dec_err")?);
            known.extend((0..id.len()).map(|i| (id[i], [ra[i], dec[i], ra_err[i], dec_err[i]])));
        }
    }
    let place = |f: &(&Star, Report)| match known.get(&f.0.id) {
        Some(p) => Ok(*p),
        None if dataset == gaia::DR4 => {
            let (ra, dec) = gaia::cell_position(f.0.id);
            Ok([ra, dec, gaia::CELL_ERR, gaia::CELL_ERR])
        }
        None => anyhow::bail!("source {} is not in {}", f.0.id, path.display()),
    };
    found.iter().map(place).collect()
}

/// The points during the event, where the fit exceeds a tenth of its peak: first, nearest to the peak, last, and count.
fn span(star: &Star, fit: &Fit, gamma: f64) -> (f64, f64, f64, usize) {
    let excess = |t: f64| lens::magnification(fit.u0.hypot((t - fit.t0) / fit.te), fit.rho.unwrap_or(0.0), gamma) - 1.0;
    let least = 0.1 * excess(fit.t0);
    let all = || star.bands.iter().flat_map(|b| &b.time).copied();
    let nearest = all().min_by(|a, b| (a - fit.t0).abs().total_cmp(&(b - fit.t0).abs())).unwrap_or(fit.t0);
    all().filter(|&t| excess(t) > least).fold((nearest, nearest, nearest, 0), |s, t| (s.0.min(t), nearest, s.2.max(t), s.3 + 1))
}

/// The fit in the form that `correlate lenses` reads. Errors are scaled up when the star scatters more than they say.
fn params(r: &Report, bands: &[String], gamma: f64) -> serde_json::Value {
    let (f, unit) = (r.best(), r.noise.max(1.0));
    let size = if f.rho.is_some() { 4 } else { 3 };
    let cov: Vec<Vec<f64>> = f.covariance[..size].iter().map(|row| row[..size].iter().map(|c| c * unit).collect()).collect();
    let mut p = serde_json::json!({
        "t0": f.t0, "te": f.te, "u0": f.u0, "cov": cov, "bands": bands, "limb_darkening": gamma,
        "source_flux": f.source_flux, "blend_flux": f.blend_flux, "noise": r.noise, "preference": r.preference, "misfit": r.misfit,
    });
    if let Some(rho) = f.rho {
        p["rho"] = rho.into();
    }
    p
}

fn table(dataset: &str, bands: &[String], gamma: f64, found: &[(&Star, Report)], places: &[[f64; 4]]) -> Result<RecordBatch> {
    let n = found.len();
    let spans: Vec<_> = found.iter().map(|(s, r)| span(s, r.best(), gamma)).collect();
    // Fluxes are those of the first band in which the star was seen.
    let seen: Vec<usize> = found.iter().map(|(s, _)| s.bands.iter().position(|b| !b.time.is_empty()).unwrap_or(0)).collect();
    let real = |g: &dyn Fn(usize, &Fit, &Report) -> f64| f64s(found.iter().enumerate().map(|(i, (_, r))| g(i, r.best(), r)));
    Table::Events.batch(vec![
        ("event_id", i64s((0..n).map(|i| id::event(dataset, "microlensing", &bands[seen[i]], found[i].0.id, spans[i].1)))),
        ("dataset", same(dataset, n)),
        ("band", strings(seen.iter().map(|&k| &bands[k]))),
        ("search", same("microlensing", n)),
        ("kind", same("microlensing", n)),
        ("source_id", i64s(found.iter().map(|f| f.0.id))),
        ("healpix29", i64s(places.iter().map(|p| sky::healpix29(p[0], p[1])))),
        ("ra", f64s(places.iter().map(|p| p[0]))),
        ("dec", f64s(places.iter().map(|p| p[1]))),
        ("ra_err", f64s(places.iter().map(|p| p[2]))),
        ("dec_err", f64s(places.iter().map(|p| p[3]))),
        ("time_start", f64s(spans.iter().map(|s| s.0))),
        ("time_peak", f64s(spans.iter().map(|s| s.1))),
        ("time_end", f64s(spans.iter().map(|s| s.2))),
        ("duration", real(&|_, f, _| 2.0 * f.te)),
        ("n_points", i32s(spans.iter().map(|s| s.3 as i32))),
        ("snr", real(&|_, f, r| ((r.chi2_constant - f.chi2) / r.noise.max(1.0)).max(0.0).sqrt())),
        ("baseline", real(&|i, f, _| f.source_flux[seen[i]] + f.blend_flux[seen[i]])),
        ("amplitude", real(&|i, f, _| f.source_flux[seen[i]] * (lens::magnification(f.u0, f.rho.unwrap_or(0.0), gamma) - 1.0))),
        ("params", strings(found.iter().map(|(_, r)| params(r, bands, gamma).to_string()))),
        // The shape is right, but nothing independent confirms it.
        ("vet_status", same("unconfirmed", n)),
    ])
}
