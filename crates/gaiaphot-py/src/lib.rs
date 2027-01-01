//! Thin bindings: the same numpy arrays go to astropy and to these functions.
use ::gaiaphot::{anomalous_lens, bls, catalog, clip, events, ffa, lens, lightcurve, ls, mag, vet};
use numpy::{IntoPyArray, PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;

type Vec64<'py> = Bound<'py, PyArray1<f64>>;
type In<'py> = PyReadonlyArray1<'py, f64>;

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
    let (f, e) = (flux.as_slice()?, err.as_slice()?);
    same_len(&[f.len(), e.len()])?;
    // numpy's allocator asks for huge pages, which a plain Vec does not.
    let (m, me) = (PyArray1::zeros(py, f.len(), false), PyArray1::zeros(py, f.len(), false));
    {
        let (mut mw, mut mew) = (m.readwrite(), me.readwrite());
        let (mo, meo) = (mw.as_slice_mut()?, mew.as_slice_mut()?);
        if parallel {
            mag::flux_to_mag_par(f, e, zero_point, mo, meo);
        } else {
            mag::flux_to_mag(f, e, zero_point, mo, meo);
        }
    }
    Ok((m, me))
}

/// Clip along the last axis of a 2-D array. Returns mean, median, std and surviving count.
#[pyfunction]
#[pyo3(signature = (data, sigma=3.0, maxiters=5, parallel=true))]
fn sigma_clipped_stats<'py>(
    py: Python<'py>, data: PyReadonlyArray2<f64>, sigma: f64, maxiters: usize, parallel: bool,
) -> PyResult<(Vec64<'py>, Vec64<'py>, Vec64<'py>, Vec64<'py>)> {
    let width = data.as_array().ncols().max(1);
    let d = data.as_slice()?;
    let one = |s: &mut Vec<f64>, row: &[f64]| clip::sigma_clipped_stats(row, sigma, maxiters, s);
    let out: Vec<clip::Clipped> = if parallel {
        d.par_chunks(width).map_init(Vec::new, one).collect()
    } else {
        let mut s = Vec::new();
        d.chunks(width).map(|r| one(&mut s, r)).collect()
    };
    let col = |f: fn(&clip::Clipped) -> f64| out.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok((col(|c| c.mean), col(|c| c.median), col(|c| c.std), col(|c| c.n as f64)))
}

#[pyfunction]
#[pyo3(signature = (t, y, dy, f0, df, n, parallel=true))]
#[allow(clippy::too_many_arguments)]
fn lombscargle<'py>(
    py: Python<'py>, t: In, y: In, dy: In, f0: f64, df: f64, n: usize, parallel: bool,
) -> PyResult<Vec64<'py>> {
    let (t, y, dy) = (t.as_slice()?, y.as_slice()?, dy.as_slice()?);
    same_len(&[t.len(), y.len(), dy.len()])?;
    let (p, grid) = (ls::Prepared::new(t, y, dy), ls::Grid { f0, df, n });
    thread_local!(static WS: std::cell::RefCell<ls::Workspace> = Default::default());
    let out = WS.with_borrow_mut(|ws| {
        if parallel {
            return ls::power_par(&p, grid, ws);
        }
        let mut o = vec![0.0; n];
        ls::power_into(&p, grid, ws, &mut o);
        o
    });
    Ok(out.into_pyarray(py))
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
    let cfg = bls::Config { durations: durations.as_slice()?, oversample, objective, keep_last_bin, wrap };
    let f = if parallel { bls::power_par } else { bls::power };
    let out = f(t.as_slice()?, y.as_slice()?, dy.as_slice()?, periods.as_slice()?, cfg).map_err(PyValueError::new_err)?;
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
    let cfg = ffa::Config { period_min, period_max, durations: durations.as_slice()?, dt, refine_top };
    let f = if parallel { ffa::search_par } else { ffa::search };
    let out = f(t.as_slice()?, y.as_slice()?, dy.as_slice()?, cfg).map_err(PyValueError::new_err)?;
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
    let (t, f, e) = (t.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[t.len(), f.len(), e.len()])?;
    let off: Vec<usize> = offsets.as_slice()?.iter().map(|&o| o as usize).collect();
    if !off.is_sorted() || off.last().is_some_and(|&o| o > t.len()) {
        return Err(PyValueError::new_err("offsets must be increasing and within the arrays"));
    }
    let opt = lightcurve::Options { zero_point, sigma: 3.0, maxiters: 5, fmax, samples_per_peak };
    let out = lightcurve::summarize(t, f, e, &off, opt);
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
    let opt = events::Options { max_width, side, min_outside, threshold, scale_errors };
    let run = || events::find(f, e, &groups, &sources, opt);
    let out = if parallel { run() } else { rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(run) };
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
    let u = u.as_slice()?;
    let f = |&u: &f64| lens::magnification(u, rho, gamma);
    let out: Vec<f64> = if parallel { u.par_iter().map(f).collect() } else { u.iter().map(f).collect() };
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
    let (t, f, e) = (t.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[t.len(), f.len(), e.len()])?;
    let bands = bounds(bands.as_slice()?, t.len())?;
    let stars = bounds(stars.as_slice()?, bands.len().saturating_sub(1))?;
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
    let run = || lens::classify_all(&curves, opt);
    let out = if parallel { run() } else { rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(run) };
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
    let offsets: Vec<usize> = offsets.as_slice()?.iter().map(|&x| x as usize).collect();
    let (time, flux, err) = (time.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[time.len(), flux.len(), err.len()])?;
    if !offsets.is_sorted() || offsets.first() != Some(&0) || offsets.last() != Some(&time.len()) {
        return Err(PyValueError::new_err("offsets must rise from 0 to the number of points"));
    }
    let (mut groups, mut sources) = (vec![0], vec![0]);
    for w in offsets.windows(2) {
        groups.extend(events::split_at_gaps(&time[w[0]..w[1]], gap).iter().skip(1).map(|g| w[0] + g));
        sources.push(groups.len() - 1);
    }
    let found = events::find(flux, err, &groups, &sources, events::Options { max_width, side, threshold, ..Default::default() });
    let curves = vet::Curves {
        offsets: &offsets, time, flux, err,
        bp: [bp.as_slice()?, bp_err.as_slice()?], rp: [rp.as_slice()?, rp_err.as_slice()?],
        n_ccd: n_ccd.as_slice()?, window: window.as_slice()?, transit: transit.as_slice()?,
    };
    let m = vet::measure(&curves, &found, &vet::Limits::default());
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
    let (r, d) = (ra.as_slice()?, dec.as_slice()?);
    same_len(&[r.len(), d.len()])?;
    let out: Vec<f64> = r.par_iter().zip(d).map(|(&r, &d)| catalog::separation(ra0, dec0, r, d)).collect();
    Ok(out.into_pyarray(py))
}

/// Magnification of a time-varying-mass point lens whose mass drops smoothly from 1 to `f_rem`.
#[pyfunction]
#[pyo3(signature = (t, t0, te, u0, t_drop, tau_drop, f_rem=0.0, parallel=true))]
#[allow(clippy::too_many_arguments)]
fn mass_drop_magnification<'py>(
    py: Python<'py>, t: In, t0: f64, te: f64, u0: f64, t_drop: f64, tau_drop: f64, f_rem: f64, parallel: bool,
) -> PyResult<Vec64<'py>> {
    let ts = t.as_slice()?;
    let f = |&ti: &f64| anomalous_lens::mass_drop_magnification(ti, t0, te, u0, t_drop, tau_drop, f_rem);
    let out: Vec<f64> = if parallel { ts.par_iter().map(f).collect() } else { ts.iter().map(f).collect() };
    Ok(out.into_pyarray(py))
}

/// Second-stage anomalous microlensing screening (binary/planetary caustics, mass-drop/truncated
/// lenses, and multi-peak flares separated from single lenses and variables).
#[pyfunction]
#[pyo3(signature = (t, flux, err, bands, stars, gamma=0.0, parallel=true, difference_flux=false, anomaly_margin=25.0, max_flare_rise=3.5))]
#[allow(clippy::too_many_arguments)]
fn anomalous_microlens<'py>(
    py: Python<'py>, t: In, flux: In, err: In, bands: PyReadonlyArray1<i64>, stars: PyReadonlyArray1<i64>,
    gamma: f64, parallel: bool, difference_flux: bool, anomaly_margin: f64, max_flare_rise: f64,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let (t, f, e) = (t.as_slice()?, flux.as_slice()?, err.as_slice()?);
    same_len(&[t.len(), f.len(), e.len()])?;
    let bands = bounds(bands.as_slice()?, t.len())?;
    let stars = bounds(stars.as_slice()?, bands.len().saturating_sub(1))?;
    let curves: Vec<Vec<lens::Band>> = stars
        .windows(2)
        .map(|s| {
            bands[s[0]..=s[1]]
                .windows(2)
                .map(|b| lens::Band { time: &t[b[0]..b[1]], flux: &f[b[0]..b[1]], err: &e[b[0]..b[1]] })
                .collect()
        })
        .collect();
    let mut opt = anomalous_lens::Options {
        base: lens::Options { gamma, ..Default::default() },
        anomaly_margin,
        max_flare_rise,
        ..Default::default()
    };
    if difference_flux {
        opt.base.max_source = f64::INFINITY;
    }
    let run = || anomalous_lens::classify_all(&curves, opt);
    let out = if parallel { run() } else { rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(run) };
    out.iter()
        .map(|r| {
            let Some(r) = r else { return Ok(None) };
            let d = PyDict::new(py);
            d.set_item("verdict", r.verdict.name())?;
            d.set_item("base_verdict", r.base.verdict.name())?;
            d.set_item("quiet_outside", r.quiet_outside)?;
            d.set_item("whole", r.base.whole)?;
            d.set_item("noise", r.base.noise)?;
            d.set_item("misfit", r.base.misfit)?;
            d.set_item("elsewhere", r.base.elsewhere)?;
            d.set_item("base_preference", r.base.preference)?;
            d.set_item("lens_bic", r.lens_bic)?;
            d.set_item("flare_bic", r.flare_bic)?;
            d.set_item("mass_drop_bic", r.mass_drop_bic)?;
            d.set_item("caustic_bic", r.caustic_bic)?;
            d.set_item("anomaly_preference", r.anomaly_preference)?;
            d.set_item("anomaly_gain", r.anomaly_gain)?;
            d.set_item("physical_flare_chi2", r.physical_flare_chi2)?;
            if let Some(md) = &r.mass_drop {
                let m = PyDict::new(py);
                m.set_item("t0", md.t0)?;
                m.set_item("te", md.te)?;
                m.set_item("u0", md.u0)?;
                m.set_item("t_drop", md.t_drop)?;
                m.set_item("tau_drop", md.tau_drop)?;
                m.set_item("f_rem", md.f_rem)?;
                m.set_item("chi2", md.chi2)?;
                d.set_item("mass_drop", m)?;
            } else {
                d.set_item("mass_drop", py.None())?;
            }
            if let Some(c) = &r.caustic {
                let m = PyDict::new(py);
                m.set_item("t0", c.t0)?;
                m.set_item("te", c.te)?;
                m.set_item("u0", c.u0)?;
                m.set_item("t1", c.t1)?;
                m.set_item("w1", c.w1)?;
                m.set_item("t2", c.t2)?;
                m.set_item("w2", c.w2)?;
                m.set_item("chi2", c.chi2)?;
                m.set_item("double_horn", c.double_horn)?;
                d.set_item("caustic", m)?;
            } else {
                d.set_item("caustic", py.None())?;
            }
            if let Some(df) = &r.double_flare {
                let m = PyDict::new(py);
                m.set_item("peak1", df.peak1)?;
                m.set_item("width1", df.width1)?;
                m.set_item("rise1", df.rise1)?;
                m.set_item("peak2", df.peak2)?;
                m.set_item("width2", df.width2)?;
                m.set_item("rise2", df.rise2)?;
                m.set_item("chi2", df.chi2)?;
                d.set_item("double_flare", m)?;
            } else {
                d.set_item("double_flare", py.None())?;
            }
            Ok(Some(d))
        })
        .collect()
}

#[pymodule]
fn gaiaphot(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(flux_to_mag, m)?)?;
    m.add_function(wrap_pyfunction!(sigma_clipped_stats, m)?)?;
    m.add_function(wrap_pyfunction!(lombscargle, m)?)?;
    m.add_function(wrap_pyfunction!(box_least_squares, m)?)?;
    m.add_function(wrap_pyfunction!(fast_fold, m)?)?;
    m.add_function(wrap_pyfunction!(summarize, m)?)?;
    m.add_function(wrap_pyfunction!(single_events, m)?)?;
    m.add_function(wrap_pyfunction!(lens_magnification, m)?)?;
    m.add_function(wrap_pyfunction!(microlens, m)?)?;
    m.add_function(wrap_pyfunction!(mass_drop_magnification, m)?)?;
    m.add_function(wrap_pyfunction!(anomalous_microlens, m)?)?;
    m.add_function(wrap_pyfunction!(vetted_events, m)?)?;
    m.add_function(wrap_pyfunction!(separation, m)?)
}
