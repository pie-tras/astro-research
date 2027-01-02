//! Thin bindings: the same numpy arrays go to astropy and to these functions.
use ::gaiaphot::{bls, catalog, clip, events, ffa, lens, lightcurve, ls, mag, vet};
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;

type Vec64<'py> = Bound<'py, PyArray1<f64>>;
type In<'py> = PyReadonlyArray1<'py, f64>;

/// Run with the GIL detached, on all cores or on one. One core needs its own pool, because the kernels start parallel loops themselves.
fn on<R: Send>(py: Python<'_>, parallel: bool, f: impl FnOnce() -> R + Send) -> R {
    static ONE: std::sync::LazyLock<rayon::ThreadPool> =
        std::sync::LazyLock::new(|| rayon::ThreadPoolBuilder::new().num_threads(1).build().expect("a thread"));
    py.detach(|| if parallel { f() } else { ONE.install(f) })
}

fn same_len(lens: &[usize]) -> PyResult<()> {
    if lens.windows(2).all(|w| w[0] == w[1]) { Ok(()) } else { Err(PyValueError::new_err("arrays differ in length")) }
}

fn bounds(b: &[i64], max: usize) -> PyResult<Vec<usize>> {
    if !b.is_sorted() || b.first().is_some_and(|&x| x < 0) || b.last().is_some_and(|&x| x as usize > max) {
        return Err(PyValueError::new_err("bounds must be increasing and within the arrays"));
    }
    Ok(b.iter().map(|&x| x as usize).collect())
}

#[pyfunction]
#[pyo3(signature = (flux, err, zero_point, parallel=true))]
fn flux_to_mag<'py>(py: Python<'py>, flux: In, err: In, zero_point: f64, parallel: bool) -> PyResult<(Vec64<'py>, Vec64<'py>)> {
    if !zero_point.is_finite() {
        return Err(PyValueError::new_err("zero_point must be finite"));
    }
    let (f, e) = (flux.as_slice()?, err.as_slice()?);
    same_len(&[f.len(), e.len()])?;
    let (m, me) = py.detach(|| {
        let mut m = vec![0.0; f.len()];
        let mut me = vec![0.0; f.len()];
        if parallel {
            mag::flux_to_mag_par(f, e, zero_point, &mut m, &mut me);
        } else {
            mag::flux_to_mag(f, e, zero_point, &mut m, &mut me);
        }
        (m, me)
    });
    Ok((m.into_pyarray(py), me.into_pyarray(py)))
}

/// Clip along the last axis of a 2-D array. Returns mean, median, std and surviving count.
#[pyfunction]
#[pyo3(signature = (data, sigma=3.0, maxiters=5, parallel=true))]
fn sigma_clipped_stats<'py>(
    py: Python<'py>, data: PyReadonlyArray2<f64>, sigma: f64, maxiters: usize, parallel: bool,
) -> PyResult<(Vec64<'py>, Vec64<'py>, Vec64<'py>, Vec64<'py>)> {
    if !(sigma > 0.0 && sigma.is_finite()) {
        return Err(PyValueError::new_err("sigma must be finite and positive"));
    }
    let (rows, width) = data.as_array().dim();
    if rows == 0 || width == 0 {
        let empty = || PyArray1::zeros(py, 0, false);
        return Ok((empty(), empty(), empty(), empty()));
    }
    let d = data.as_slice()?;
    let out: Vec<clip::Clipped> = py.detach(|| {
        let one = |s: &mut Vec<f64>, row: &[f64]| clip::sigma_clipped_stats(row, sigma, maxiters, s);
        if parallel {
            d.par_chunks(width).map_init(Vec::new, one).collect()
        } else {
            let mut s = Vec::new();
            d.chunks(width).map(|r| one(&mut s, r)).collect()
        }
    });
    let col = |f: fn(&clip::Clipped) -> f64| out.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok((col(|c| c.mean), col(|c| c.median), col(|c| c.std), col(|c| c.n as f64)))
}

#[pyfunction]
#[pyo3(signature = (t, y, dy, f0, df, n, parallel=true))]
#[allow(clippy::too_many_arguments)]
fn lombscargle<'py>(
    py: Python<'py>, t: In, y: In, dy: In, f0: f64, df: f64, n: usize, parallel: bool,
) -> PyResult<Vec64<'py>> {
    if !f0.is_finite() || !(df > 0.0 && df.is_finite()) {
        return Err(PyValueError::new_err("f0 must be finite and df must be finite and positive"));
    }
    if n > 0 && !(f0 + df * (n - 1) as f64).is_finite() {
        return Err(PyValueError::new_err("frequency grid exceeds finite float range"));
    }
    let (t, y, dy) = (t.as_slice()?, y.as_slice()?, dy.as_slice()?);
    same_len(&[t.len(), y.len(), dy.len()])?;
    if n == 0 {
        return Ok(PyArray1::zeros(py, 0, false));
    }
    let out = py.detach(|| {
        let (p, grid) = (ls::Prepared::new(t, y, dy), ls::Grid { f0, df, n });
        thread_local!(static WS: std::cell::RefCell<ls::Workspace> = Default::default());
        WS.with_borrow_mut(|ws| {
            if parallel {
                return ls::power_par(&p, grid, ws);
            }
            let mut o = vec![0.0; n];
            ls::power_into(&p, grid, ws, &mut o);
            o
        })
    });
    Ok(out.into_pyarray(py))
}

/// Baluev (2008) false-alarm probability matching `astropy.timeseries.LombScargle.false_alarm_probability`.
#[pyfunction]
fn fap_baluev(py: Python<'_>, power: f64, fmax: f64, t: In, dy: In) -> PyResult<f64> {
    if !power.is_finite() || power < 0.0 || power > 1.0 + 1e-6 {
        return Err(PyValueError::new_err("power must be finite and in [0, 1]"));
    }
    if !(fmax > 0.0 && fmax.is_finite()) {
        return Err(PyValueError::new_err("fmax must be finite and positive"));
    }
    let (ts, dys) = (t.as_slice()?, dy.as_slice()?);
    same_len(&[ts.len(), dys.len()])?;
    if ts.len() < 4 {
        return Err(PyValueError::new_err("at least 4 observations are required for Baluev FAP"));
    }
    if ts.iter().any(|x| !x.is_finite()) || dys.iter().any(|e| !(e.is_finite() && *e > 0.0)) {
        return Err(PyValueError::new_err("t must be finite and dy must be finite and positive"));
    }
    Ok(py.detach(|| ls::fap_baluev(power, fmax, ts, dys)))
}

/// Auto frequency grid matching astropy's `autofrequency(samples_per_peak, maximum_frequency=fmax)`.
/// Returns `(f0, df, n)`.
#[pyfunction]
#[pyo3(signature = (t, fmax, samples_per_peak=5.0))]
fn ls_grid(t: In, fmax: f64, samples_per_peak: f64) -> PyResult<(f64, f64, usize)> {
    if !(fmax > 0.0 && fmax.is_finite()) || !(samples_per_peak > 0.0 && samples_per_peak.is_finite()) {
        return Err(PyValueError::new_err("fmax and samples_per_peak must be finite and positive"));
    }
    let ts = t.as_slice()?;
    if ts.len() < 2 || ts.iter().any(|x| !x.is_finite()) {
        return Err(PyValueError::new_err("t must contain at least 2 finite values"));
    }
    let g = ls::Grid::auto(ts, samples_per_peak, fmax);
    Ok((g.f0, g.df, g.n))
}

/// Returns power, depth, depth_err, depth_snr, log_likelihood, duration, transit_time.
#[pyfunction]
#[pyo3(signature = (t, y, dy, periods, durations, oversample=10, objective="likelihood", keep_last_bin=false, parallel=true, wrap=false))]
#[allow(clippy::too_many_arguments)]
fn box_least_squares<'py>(
    py: Python<'py>, t: In, y: In, dy: In, periods: In, durations: In, oversample: usize, objective: &str,
    keep_last_bin: bool, parallel: bool, wrap: bool,
) -> PyResult<Vec<Vec64<'py>>> {
    let objective = match objective {
        "likelihood" => bls::Objective::LogLikelihood,
        "snr" => bls::Objective::Snr,
        _ => return Err(PyValueError::new_err("objective must be 'likelihood' or 'snr'")),
    };
    let (ts, ys, dys, ps, ds) = (t.as_slice()?, y.as_slice()?, dy.as_slice()?, periods.as_slice()?, durations.as_slice()?);
    if ps.is_empty() || ds.is_empty() {
        return Err(PyValueError::new_err("periods and durations must be non-empty"));
    }
    if ps.iter().any(|p| !(p.is_finite() && *p > 0.0)) || ds.iter().any(|d| !(d.is_finite() && *d > 0.0)) {
        return Err(PyValueError::new_err("periods and durations must be finite and positive"));
    }
    let cfg = bls::Config { durations: ds, oversample, objective, keep_last_bin, wrap };
    let out = py.detach(|| {
        if parallel {
            bls::power_par(ts, ys, dys, ps, cfg)
        } else {
            bls::power(ts, ys, dys, ps, cfg)
        }
    }).map_err(PyValueError::new_err)?;
    let col = |f: fn(&bls::BoxFit) -> f64| out.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok(vec![
        col(|b| b.power), col(|b| b.depth), col(|b| b.depth_err), col(|b| b.depth_snr),
        col(|b| b.log_likelihood), col(|b| b.duration), col(|b| b.transit_time),
    ])
}

/// Fast Folding Algorithm transit search for regularly sampled (possibly gapped) light curves.
/// Returns a dict with `periods`, `snr`, `best_period`, `depth`, `depth_err`, `depth_snr`,
/// `duration`, `transit_time`, and `dt`.
#[pyfunction]
#[pyo3(signature = (t, y, dy, period_min, period_max, durations, dt=None, refine_top=5, parallel=true))]
#[allow(clippy::too_many_arguments)]
fn fast_fold<'py>(
    py: Python<'py>, t: In, y: In, dy: In, period_min: f64, period_max: f64, durations: In,
    dt: Option<f64>, refine_top: usize, parallel: bool,
) -> PyResult<Bound<'py, PyDict>> {
    if !(period_min > 0.0 && period_min.is_finite()) || !(period_max >= period_min && period_max.is_finite()) {
        return Err(PyValueError::new_err("period_min and period_max must be finite with 0 < period_min <= period_max"));
    }
    if let Some(dt_val) = dt
        && !(dt_val > 0.0 && dt_val.is_finite())
    {
        return Err(PyValueError::new_err("dt must be finite and positive"));
    }
    let (ts, ys, dys, ds) = (t.as_slice()?, y.as_slice()?, dy.as_slice()?, durations.as_slice()?);
    same_len(&[ts.len(), ys.len(), dys.len()])?;
    if ds.is_empty() || ds.iter().any(|d| !(d.is_finite() && *d > 0.0)) {
        return Err(PyValueError::new_err("durations must be non-empty, finite, and positive"));
    }
    let cfg = ffa::Config { period_min, period_max, durations: ds, dt, refine_top };
    let out = py.detach(|| {
        if parallel {
            ffa::search_par(ts, ys, dys, cfg)
        } else {
            ffa::search(ts, ys, dys, cfg)
        }
    }).map_err(PyValueError::new_err)?;
    let d = PyDict::new(py);
    d.set_item("periods", out.periods.into_pyarray(py))?;
    d.set_item("snr", out.snr.into_pyarray(py))?;
    d.set_item("best_period", out.best_period)?;
    d.set_item("depth", out.best.depth)?;
    d.set_item("depth_err", out.best.depth_err)?;
    d.set_item("depth_snr", out.best.depth_snr)?;
    d.set_item("duration", out.best.duration)?;
    d.set_item("transit_time", out.best.transit_time)?;
    d.set_item("dt", out.dt)?;
    Ok(d)
}

/// Returns n, mean_mag, mean_mag_err, clipped mean / median / std, chi2_red, frequency, power, fap.
#[pyfunction]
#[pyo3(signature = (t, flux, err, offsets, zero_point, fmax, samples_per_peak=5.0))]
#[allow(clippy::too_many_arguments)]
fn summarize<'py>(
    py: Python<'py>, t: In, flux: In, err: In, offsets: PyReadonlyArray1<i64>, zero_point: f64, fmax: f64,
    samples_per_peak: f64,
) -> PyResult<Vec<Vec64<'py>>> {
    if !zero_point.is_finite() {
        return Err(PyValueError::new_err("zero_point must be finite"));
    }
    if !(fmax > 0.0 && fmax.is_finite()) || !(samples_per_peak > 0.0 && samples_per_peak.is_finite()) {
        return Err(PyValueError::new_err("fmax and samples_per_peak must be finite and positive"));
    }
    let (t, f, e) = (t.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[t.len(), f.len(), e.len()])?;
    let off = bounds(offsets.as_slice()?, t.len())?;
    let opt = lightcurve::Options { zero_point, sigma: 3.0, maxiters: 5, fmax, samples_per_peak };
    let out = py.detach(|| lightcurve::summarize(t, f, e, &off, opt));
    let col = |f: fn(&lightcurve::Summary) -> f64| out.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok(vec![
        col(|s| s.n as f64), col(|s| s.mean_mag), col(|s| s.mean_mag_err), col(|s| s.clipped.mean),
        col(|s| s.clipped.median), col(|s| s.clipped.std), col(|s| s.chi2_red), col(|s| s.peak.freq),
        col(|s| s.peak.power), col(|s| s.peak.fap),
    ])
}

/// One-time boxes. `groups` are point bounds and `sources` are group bounds. Returns source, start,
/// width, level, height, snr, outside_chi2 of each event, then the error scale of each source.
#[pyfunction]
#[pyo3(signature = (flux, err, groups, sources, max_width=3, side=0, min_outside=4, threshold=7.0, scale_errors=true, parallel=true))]
#[allow(clippy::too_many_arguments)]
fn single_events<'py>(
    py: Python<'py>, flux: In, err: In, groups: PyReadonlyArray1<i64>, sources: PyReadonlyArray1<i64>, max_width: usize,
    side: usize, min_outside: usize, threshold: f64, scale_errors: bool, parallel: bool,
) -> PyResult<(Vec<Vec64<'py>>, Vec64<'py>)> {
    let (f, e) = (flux.as_slice()?, err.as_slice()?);
    same_len(&[f.len(), e.len()])?;
    let groups = bounds(groups.as_slice()?, f.len())?;
    let sources = bounds(sources.as_slice()?, groups.len().saturating_sub(1))?;
    if max_width == 0 || min_outside == 0 {
        return Err(PyValueError::new_err("max_width and min_outside must be at least 1"));
    }
    if !threshold.is_finite() {
        return Err(PyValueError::new_err("threshold must be finite"));
    }
    let opt = events::Options { max_width, side, min_outside, threshold, scale_errors };
    let out = on(py, parallel, || events::find(f, e, &groups, &sources, opt));
    let rows: Vec<(usize, &events::Event)> =
        out.iter().enumerate().flat_map(|(i, (_, v))| v.iter().map(move |x| (i, x))).collect();
    let col = |g: fn(&(usize, &events::Event)) -> f64| rows.iter().map(g).collect::<Vec<_>>().into_pyarray(py);
    Ok((
        vec![
            col(|r| r.0 as f64), col(|r| r.1.start as f64), col(|r| r.1.width as f64), col(|r| r.1.level),
            col(|r| r.1.height), col(|r| r.1.snr), col(|r| r.1.outside_chi2),
        ],
        out.iter().map(|(s, _)| s.error_scale).collect::<Vec<_>>().into_pyarray(py),
    ))
}

/// Magnification of a disc of radius `rho` with linear limb darkening `gamma` at each `u`.
#[pyfunction]
#[pyo3(signature = (u, rho, gamma=0.0, parallel=true))]
fn lens_magnification<'py>(py: Python<'py>, u: In, rho: f64, gamma: f64, parallel: bool) -> PyResult<Vec64<'py>> {
    if !(rho >= 0.0 && rho.is_finite()) || !gamma.is_finite() {
        return Err(PyValueError::new_err("rho must be finite and non-negative, and gamma must be finite"));
    }
    let u = u.as_slice()?;
    let out: Vec<f64> = py.detach(|| {
        let f = |&u: &f64| lens::magnification(u, rho, gamma);
        if parallel { u.par_iter().map(f).collect() } else { u.iter().map(f).collect() }
    });
    Ok(out.into_pyarray(py))
}

/// Fit lensing and flare shapes. `bands` are point bounds of the light curves and `stars` are bounds
/// in `bands`. With `difference_flux`, the lensed star may be brighter than all the light there is, as the
/// zero of difference images means nothing. Returns one dict per star, or None for one with too few points.
#[pyfunction]
#[pyo3(signature = (t, flux, err, bands, stars, gamma=0.0, parallel=true, difference_flux=false))]
#[allow(clippy::too_many_arguments)]
fn microlens<'py>(
    py: Python<'py>, t: In, flux: In, err: In, bands: PyReadonlyArray1<i64>, stars: PyReadonlyArray1<i64>, gamma: f64,
    parallel: bool, difference_flux: bool,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    if !gamma.is_finite() {
        return Err(PyValueError::new_err("gamma must be finite"));
    }
    let (t, f, e) = (t.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[t.len(), f.len(), e.len()])?;
    let bands = bounds(bands.as_slice()?, t.len())?;
    let stars = bounds(stars.as_slice()?, bands.len().saturating_sub(1))?;
    let out = on(py, parallel, || {
        let curves: Vec<Vec<lens::Band>> = stars
            .windows(2)
            .map(|s| {
                bands[s[0]..=s[1]].windows(2).map(|b| lens::Band { time: &t[b[0]..b[1]], flux: &f[b[0]..b[1]], err: &e[b[0]..b[1]] }).collect()
            })
            .collect();
        let mut opt = lens::Options { gamma, ..Default::default() };
        if difference_flux {
            opt.max_source = f64::INFINITY;
        }
        lens::classify_all(&curves, opt)
    });
    let fit = |f: &lens::Fit| -> PyResult<Bound<'py, PyDict>> {
        let d = PyDict::new(py);
        d.set_item("t0", f.t0)?;
        d.set_item("te", f.te)?;
        d.set_item("u0", f.u0)?;
        d.set_item("rho", f.rho)?;
        d.set_item("covariance", f.covariance.map(|r| r.to_vec()).to_vec())?;
        d.set_item("source_flux", &f.source_flux)?;
        d.set_item("blend_flux", &f.blend_flux)?;
        d.set_item("chi2", f.chi2)?;
        d.set_item("n", f.n)?;
        Ok(d)
    };
    out.iter()
        .map(|r| {
            let Some(r) = r else { return Ok(None) };
            let d = PyDict::new(py);
            d.set_item("verdict", r.verdict.name())?;
            d.set_item("point", fit(&r.point)?)?;
            d.set_item("disc", r.disc.as_ref().map(&fit).transpose()?)?;
            d.set_item("flare_peak", r.flare.peak)?;
            d.set_item("flare_width", r.flare.width)?;
            d.set_item("flare_rise", r.flare.rise)?;
            d.set_item("flare_height", &r.flare.height)?;
            d.set_item("flare_chi2", r.flare.chi2)?;
            d.set_item("constant_chi2", r.chi2_constant)?;
            d.set_item("elsewhere", r.elsewhere)?;
            d.set_item("at_limit", r.at_limit)?;
            d.set_item("whole", r.whole)?;
            d.set_item("noise", r.noise)?;
            d.set_item("preference", r.preference)?;
            d.set_item("points", r.points)?;
            d.set_item("misfit", r.misfit)?;
            Ok(Some(d))
        })
        .collect()
}

/// Search whole light curves as `gaiaphot events` does, then measure each event for the filter.
/// Returns a dictionary of columns. Pass empty arrays for BP, RP, CCD counts or flags to leave them out.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn vetted_events<'py>(
    py: Python<'py>, offsets: PyReadonlyArray1<i64>, time: In, flux: In, err: In, bp: In, bp_err: In, rp: In, rp_err: In,
    n_ccd: PyReadonlyArray1<i32>, window: PyReadonlyArray1<i32>, transit: PyReadonlyArray1<i64>, gap: f64, max_width: usize, side: usize, threshold: f64,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    if !(gap > 0.0 && gap.is_finite()) {
        return Err(PyValueError::new_err("gap must be finite and positive"));
    }
    if max_width == 0 {
        return Err(PyValueError::new_err("max_width must be at least 1"));
    }
    if !threshold.is_finite() {
        return Err(PyValueError::new_err("threshold must be finite"));
    }
    let (time, flux, err) = (time.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[time.len(), flux.len(), err.len()])?;
    let n = time.len();
    let offsets = bounds(offsets.as_slice()?, n)?;
    if offsets.first() != Some(&0) || offsets.last() != Some(&n) {
        return Err(PyValueError::new_err("offsets must rise from 0 to the number of points"));
    }
    let (bp, bp_err, rp, rp_err) = (bp.as_slice()?, bp_err.as_slice()?, rp.as_slice()?, rp_err.as_slice()?);
    let (n_ccd, window, transit) = (n_ccd.as_slice()?, window.as_slice()?, transit.as_slice()?);
    for (name, len) in [
        ("bp", bp.len()),
        ("bp_err", bp_err.len()),
        ("rp", rp.len()),
        ("rp_err", rp_err.len()),
        ("n_ccd", n_ccd.len()),
        ("window", window.len()),
        ("transit", transit.len()),
    ] {
        if len != 0 && len != n {
            return Err(PyValueError::new_err(format!("{name} must be empty or match time length")));
        }
    }
    let (found, m) = py.detach(|| {
        let (mut groups, mut sources) = (vec![0], vec![0]);
        for w in offsets.windows(2) {
            groups.extend(events::split_at_gaps(&time[w[0]..w[1]], gap).iter().skip(1).map(|g| w[0] + g));
            sources.push(groups.len() - 1);
        }
        let found = events::find(flux, err, &groups, &sources, events::Options { max_width, side, threshold, ..Default::default() });
        let curves = vet::Curves {
            offsets: &offsets, time, flux, err,
            bp: [bp, bp_err], rp: [rp, rp_err],
            n_ccd, window, transit,
        };
        let m = vet::measure(&curves, &found, &vet::Limits::default());
        (found, m)
    });
    let rows: Vec<(usize, &events::Event, &vet::Measures)> = found
        .iter().zip(&m).enumerate()
        .flat_map(|(i, ((_, e), m))| e.iter().zip(m).map(move |(e, m)| (i, e, m)))
        .collect();
    let d = pyo3::types::PyDict::new(py);
    type Get = fn(&(usize, &events::Event, &vet::Measures)) -> f64;
    let columns: [(&str, Get); 26] = [
        ("star", |r| r.0 as f64), ("start", |r| r.1.start as f64), ("width", |r| r.1.width as f64),
        ("level", |r| r.1.level), ("height", |r| r.1.height), ("snr", |r| r.1.snr), ("chi2", |r| r.1.outside_chi2),
        ("points", |r| r.2.points as f64), ("g", |r| r.2.g.height), ("g_err", |r| r.2.g.err),
        ("bp", |r| r.2.bp.height), ("bp_err", |r| r.2.bp.err), ("rp", |r| r.2.rp.height), ("rp_err", |r| r.2.rp.err),
        ("outside", |r| r.2.outside as f64), ("outliers", |r| r.2.outliers as f64), ("chance_colour", |r| r.2.chance_colour as f64), ("n_ccd", |r| r.2.n_ccd as f64),
        ("other_window", |r| f64::from(u8::from(r.2.other_window))), ("shared_2s", |r| r.2.shared[0]), ("shared_10s", |r| r.2.shared[1]),
        ("beside_bright", |r| r.2.beside_bright as f64), ("row", |r| f64::from(r.2.row)),
        ("status", |r| f64::from(vet::judge(r.2, &vet::Limits::default()).status as u8)),
        ("reasons", |r| f64::from(vet::judge(r.2, &vet::Limits::default()).reasons)),
        ("version", |_| f64::from(vet::VERSION)),
    ];
    for (name, f) in columns {
        d.set_item(name, rows.iter().map(f).collect::<Vec<_>>().into_pyarray(py))?;
    }
    Ok(d)
}

#[pyfunction]
fn separation<'py>(py: Python<'py>, ra0: f64, dec0: f64, ra: In, dec: In) -> PyResult<Vec64<'py>> {
    if !(ra0.is_finite() && dec0.is_finite()) {
        return Err(PyValueError::new_err("ra0 and dec0 must be finite"));
    }
    let (r, d) = (ra.as_slice()?, dec.as_slice()?);
    same_len(&[r.len(), d.len()])?;
    let out: Vec<f64> = py.detach(|| r.par_iter().zip(d).map(|(&r, &d)| catalog::separation(ra0, dec0, r, d)).collect());
    Ok(out.into_pyarray(py))
}

#[pymodule]
fn gaiaphot(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(flux_to_mag, m)?)?;
    m.add_function(wrap_pyfunction!(sigma_clipped_stats, m)?)?;
    m.add_function(wrap_pyfunction!(lombscargle, m)?)?;
    m.add_function(wrap_pyfunction!(fap_baluev, m)?)?;
    m.add_function(wrap_pyfunction!(ls_grid, m)?)?;
    m.add_function(wrap_pyfunction!(box_least_squares, m)?)?;
    m.add_function(wrap_pyfunction!(fast_fold, m)?)?;
    m.add_function(wrap_pyfunction!(summarize, m)?)?;
    m.add_function(wrap_pyfunction!(single_events, m)?)?;
    m.add_function(wrap_pyfunction!(lens_magnification, m)?)?;
    m.add_function(wrap_pyfunction!(microlens, m)?)?;
    m.add_function(wrap_pyfunction!(vetted_events, m)?)?;
    m.add_function(wrap_pyfunction!(separation, m)?)
}
