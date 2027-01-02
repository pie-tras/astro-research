//! Thin bindings: the same numpy arrays go to astropy, photutils and numpy, and to these functions.
use ::diffphot::aperture::{self, Radii, Scratch};
use ::diffphot::fits::Image;
use ::diffphot::psf::{self, BackgroundMode, BuildOptions, ForcedOptions, PsfGrid};
use ::diffphot::wcs::{Tan, Wcs};
use ::diffphot::{detect, fits, frame, kernel, phase, resample, time};
use numpy::ndarray::{Array2, Array4};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyArray4, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, LazyLock, Mutex};

type Vec64<'py> = Bound<'py, PyArray1<f64>>;
type Map<'py> = Bound<'py, PyArray2<f32>>;
type In2<'py> = PyReadonlyArray2<'py, f32>;

static POOLS: LazyLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = LazyLock::new(|| Mutex::new(HashMap::new()));

fn err(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn check_image_shape(ny: usize, nx: usize) -> PyResult<()> {
    if nx == 0 || ny == 0 {
        return Err(err("image dimensions must be positive"));
    }
    Ok(())
}

fn map(py: Python<'_>, v: Vec<f32>, nx: usize) -> PyResult<Map<'_>> {
    if nx == 0 {
        return Err(err("map width must be positive"));
    }
    let ny = v.len() / nx;
    if ny == 0 || nx.checked_mul(ny) != Some(v.len()) {
        return Err(err("map data length must be a non-empty multiple of width"));
    }
    Ok(Array2::from_shape_vec((ny, nx), v).map_err(err)?.into_pyarray(py))
}

fn image(a: &In2) -> PyResult<Image> {
    let (ny, nx) = a.as_array().dim();
    check_image_shape(ny, nx)?;
    Ok(Image { nx, ny, data: a.as_slice()?.to_vec() })
}

fn get_pool(threads: usize) -> PyResult<Arc<rayon::ThreadPool>> {
    let mut pools = POOLS.lock().map_err(|_| err("thread pool cache lock poisoned"))?;
    if let Some(pool) = pools.get(&threads) {
        return Ok(Arc::clone(pool));
    }
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(err)?);
    pools.insert(threads, Arc::clone(&pool));
    Ok(pool)
}

/// Run with the GIL detached: `0` uses Rayon's global thread pool, and `n` a cached pool of `n` threads. One thread needs a pool too,
/// because the kernels start parallel loops themselves, and the one-core timings against astropy depend on it.
fn on<R: Send>(py: Python<'_>, threads: usize, f: impl FnOnce() -> R + Send) -> PyResult<R> {
    match threads {
        0 => Ok(py.detach(f)),
        n => {
            let pool = get_pool(n)?;
            Ok(py.detach(|| pool.install(f)))
        }
    }
}

/// Flux, error, background per pixel and flag of circular apertures with an annulus.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn photometry<'py>(
    py: Python<'py>, data: In2, sigma: In2, x: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>, r_ap: f64, r_in: f64, r_out: f64, threads: usize,
) -> PyResult<(Vec64<'py>, Vec64<'py>, Vec64<'py>, Bound<'py, PyArray1<i32>>)> {
    let (ny, nx) = data.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    check_image_shape(ny, nx)?;
    if (sy, sx) != (ny, nx) {
        return Err(err("sigma shape must match data shape"));
    }
    let (d, s, x, y) = (data.as_slice()?, sigma.as_slice()?, x.as_slice()?, y.as_slice()?);
    if x.len() != y.len() {
        return Err(err("x and y arrays differ in length"));
    }
    if !(r_ap > 0.0 && r_ap.is_finite()) || !(r_in >= r_ap && r_in.is_finite()) || !(r_out > r_in && r_out.is_finite()) {
        return Err(err("radii must be finite with 0 < r_ap <= r_in < r_out"));
    }
    let r = Radii { ap: r_ap, inner: r_in, outer: r_out };
    let p: Vec<_> = on(py, threads, || {
        x.par_iter().zip(y).with_min_len(64).map_init(Scratch::default, |w, (x, y)| aperture::measure(nx, ny, |i| d[i], |i| s[i], *x, *y, r, w)).collect()
    })?;
    let col = |f: fn(&aperture::Phot) -> f64| p.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok((col(|p| p.flux), col(|p| p.err), col(|p| p.background), p.iter().map(|p| p.flag).collect::<Vec<_>>().into_pyarray(py)))
}

/// Crowded-field simultaneous forced ePSF photometry on `(ny, nx)` image with a single oversampled
/// ePSF kernel `(side, side)` (`side = 2 * half_size * oversample + 1`).
///
/// Returns `(flux, err, background, chi2_red, flux_fraction, dx, dy, group_size, flag)`.
#[pyfunction]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn psf_photometry<'py>(
    py: Python<'py>,
    data: In2,
    sigma: In2,
    epsf: In2,
    oversample: usize,
    x: PyReadonlyArray1<f64>,
    y: PyReadonlyArray1<f64>,
    fit_radius: f64,
    group_radius: f64,
    bg_mode: &str,
    bg_inner: f64,
    bg_outer: f64,
    fit_centroids: bool,
    box_half: Option<usize>,
    threads: usize,
) -> PyResult<(
    Vec64<'py>,
    Vec64<'py>,
    Vec64<'py>,
    Vec64<'py>,
    Vec64<'py>,
    Vec64<'py>,
    Vec64<'py>,
    Bound<'py, PyArray1<i32>>,
    Bound<'py, PyArray1<i32>>,
)> {
    let (ny, nx) = data.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    let (ey, ex) = epsf.as_array().dim();
    check_image_shape(ny, nx)?;
    if (sy, sx) != (ny, nx) {
        return Err(err("sigma shape must match data shape"));
    }
    let Some(two_o) = oversample.checked_mul(2) else {
        return Err(err("oversample is too large"));
    };
    if ey != ex || oversample == 0 || ey < 3 || !(ey - 1).is_multiple_of(two_o) {
        return Err(err("epsf must be square with side = 2 * half_size * oversample + 1"));
    }
    let half_size = (ey - 1) / two_o;
    let (d, s, ep, xs, ys) = (data.as_slice()?, sigma.as_slice()?, epsf.as_slice()?, x.as_slice()?, y.as_slice()?);
    if xs.len() != ys.len() {
        return Err(err("x and y arrays differ in length"));
    }
    if !(fit_radius > 0.0 && fit_radius.is_finite() && fit_radius <= 1024.0) || !(group_radius >= 0.0 && group_radius.is_finite()) {
        return Err(err("fit_radius must be in (0, 1024] and group_radius finite non-negative"));
    }
    if let Some(h) = box_half
        && (h == 0 || h > 1024)
    {
        return Err(err("box_half must be in [1, 1024]"));
    }
    let background = match bg_mode {
        "zero" => BackgroundMode::Zero,
        "joint" => BackgroundMode::JointConstant,
        "annulus" => {
            if !(bg_inner > 0.0 && bg_inner.is_finite() && bg_outer > bg_inner && bg_outer.is_finite()) {
                return Err(err("annulus background requires finite 0 < bg_inner < bg_outer"));
            }
            BackgroundMode::Annulus { inner: bg_inner, outer: bg_outer }
        }
        _ => return Err(err("bg_mode must be 'zero', 'joint', or 'annulus'")),
    };
    let grid = PsfGrid::from_cells((nx, ny), (1, 1), half_size, oversample, vec![ep.to_vec()], false).map_err(err)?;
    let positions: Vec<(f64, f64)> = xs.iter().copied().zip(ys.iter().copied()).collect();
    let mut opt = ForcedOptions::for_fwhm(1.4, background);
    opt.fit_radius = fit_radius;
    opt.group_radius = group_radius;
    opt.fit_centroids = fit_centroids;
    opt.box_half = box_half;

    let out = on(py, threads, || psf::measure_forced(nx, ny, d, s, &grid, &positions, &opt))?;
    let col = |f: fn(&psf::PsfPhot) -> f64| out.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok((
        col(|p| p.flux),
        col(|p| p.err),
        col(|p| p.background),
        col(|p| p.chi2_red),
        col(|p| p.flux_fraction),
        col(|p| p.dx),
        col(|p| p.dy),
        out.iter().map(|p| p.group_size as i32).collect::<Vec<_>>().into_pyarray(py),
        out.iter().map(|p| p.flag).collect::<Vec<_>>().into_pyarray(py),
    ))
}

/// Build a spatially varying Anderson–King empirical ePSF from one image and catalog positions `(x, y)`.
/// Returns a float32 array of shape `(gy, gx, side, side)`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn build_epsf<'py>(
    py: Python<'py>,
    data: In2,
    sigma: In2,
    x: PyReadonlyArray1<f64>,
    y: PyReadonlyArray1<f64>,
    fwhm: f64,
    gx: usize,
    gy: usize,
    half_size: usize,
    oversample: usize,
    threads: usize,
) -> PyResult<Bound<'py, PyArray4<f32>>> {
    let (ny, nx) = data.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    check_image_shape(ny, nx)?;
    if (sy, sx) != (ny, nx) {
        return Err(err("sigma shape must match data shape"));
    }
    let (d, s, xs, ys) = (data.as_slice()?, sigma.as_slice()?, x.as_slice()?, y.as_slice()?);
    if xs.len() != ys.len() {
        return Err(err("x and y arrays differ in length"));
    }
    if !(fwhm > 0.0 && fwhm.is_finite()) {
        return Err(err("fwhm must be finite and positive"));
    }
    if gx == 0 || gy == 0 || half_size == 0 || oversample == 0 {
        return Err(err("gx, gy, half_size, and oversample must be positive"));
    }
    let side = half_size
        .checked_mul(2)
        .and_then(|v| v.checked_mul(oversample))
        .and_then(|v| v.checked_add(1))
        .ok_or_else(|| err("epsf dimensions overflow"))?;
    let total = gx
        .checked_mul(gy)
        .and_then(|v| v.checked_mul(side))
        .and_then(|v| v.checked_mul(side))
        .ok_or_else(|| err("epsf array size overflow"))?;
    let catalog: Vec<(f64, f64)> = xs.iter().copied().zip(ys.iter().copied()).collect();
    let mut opt = BuildOptions::for_detector(nx, ny, fwhm);
    opt.grid = (gx, gy);
    opt.half_size = half_size;
    opt.oversample = oversample;

    let grid = on(py, threads, || PsfGrid::build_single(nx, ny, d, s, &catalog, opt))?.map_err(err)?;
    let out_side = grid.side();
    let mut flat = Vec::with_capacity(total);
    for c in grid.cells {
        flat.extend_from_slice(&c);
    }
    Ok(Array4::from_shape_vec((grid.gy, grid.gx, out_side, out_side), flat).map_err(err)?.into_pyarray(py))
}

/// A Roman level 2 image with bad pixels as NaN, and its error.
#[pyfunction]
fn read_roman<'py>(py: Python<'py>, path: PathBuf, threads: usize) -> PyResult<(Map<'py>, Map<'py>)> {
    let f = on(py, threads, || frame::roman(&path))?.map_err(|e| err(format!("{e:#}")))?;
    Ok((map(py, f.image.data, f.image.nx)?, map(py, f.sigma, f.image.nx)?))
}

fn load_wcs(path: &std::path::Path, header: bool) -> PyResult<Wcs> {
    let w = if header {
        fits::read(path).and_then(|(h, _)| Ok(Wcs::Tan(Tan::from_header(&h)?)))
    } else {
        frame::roman(path).map(|f| f.wcs)
    };
    w.map_err(|e| err(format!("{e:#}")))
}

/// Sky position of pixels, from a Roman (`fits=False`) or FITS file.
#[pyfunction]
fn pixel_to_sky<'py>(py: Python<'py>, path: PathBuf, fits: bool, x: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>) -> PyResult<(Vec64<'py>, Vec64<'py>)> {
    let (xs, ys) = (x.as_slice()?, y.as_slice()?);
    if xs.len() != ys.len() {
        return Err(err("x and y arrays differ in length"));
    }
    let v: Vec<(f64, f64)> = py.detach(|| -> PyResult<_> {
        let w = load_wcs(&path, fits)?;
        Ok(xs.iter().zip(ys).map(|(x, y)| w.to_world(*x, *y)).collect())
    })?;
    Ok((v.iter().map(|p| p.0).collect::<Vec<_>>().into_pyarray(py), v.iter().map(|p| p.1).collect::<Vec<_>>().into_pyarray(py)))
}

/// One FITS image on the pixel grid of another.
#[pyfunction]
fn regrid<'py>(py: Python<'py>, source: PathBuf, target: PathBuf, threads: usize) -> PyResult<Map<'py>> {
    let o = on(py, threads, || -> PyResult<_> {
        let (h, im) = fits::read(&source).map_err(err)?;
        let (g, to) = fits::read(&target).map_err(err)?;
        check_image_shape(im.ny, im.nx)?;
        check_image_shape(to.ny, to.nx)?;
        let (a, b) = (Wcs::Tan(Tan::from_header(&h).map_err(err)?), Wcs::Tan(Tan::from_header(&g).map_err(err)?));
        Ok(resample::to_grid(&im, &a, &b, to.nx, to.ny))
    })??;
    map(py, o.data, o.nx)
}

#[pyfunction]
fn snr_map<'py>(py: Python<'py>, data: In2, sigma: In2, fwhm: f64, threads: usize) -> PyResult<Map<'py>> {
    let (ny, nx) = data.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    check_image_shape(ny, nx)?;
    if (sy, sx) != (ny, nx) {
        return Err(err("sigma shape must match data shape"));
    }
    if !(fwhm > 0.0 && fwhm.is_finite()) {
        return Err(err("fwhm must be finite and positive"));
    }
    let (d, s) = (data.as_slice()?, sigma.as_slice()?);
    let o = on(py, threads, || detect::snr_map(d, |i| s[i], nx, fwhm))?;
    map(py, o, nx)
}

/// Sigma-clipped medians of square boxes.
#[pyfunction]
fn background_mesh<'py>(py: Python<'py>, data: In2, cell: usize, threads: usize) -> PyResult<Map<'py>> {
    let (ny, nx) = data.as_array().dim();
    check_image_shape(ny, nx)?;
    if cell == 0 {
        return Err(err("cell must be positive"));
    }
    let d = data.as_slice()?;
    let o = on(py, threads, || detect::mesh(d, nx, cell))?;
    map(py, o, nx.div_ceil(cell))
}

/// Fit the phase model to a (frame, y, x) stack. Returns the reference and the residuals as (y x, frame).
#[pyfunction]
fn phase_model<'py>(
    py: Python<'py>, stack: PyReadonlyArray3<f32>, sigma: In2, fx: PyReadonlyArray1<f64>, fy: PyReadonlyArray1<f64>, degree: usize, threads: usize,
) -> PyResult<(Map<'py>, Map<'py>)> {
    let (n, ny, nx) = stack.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    if n == 0 || nx == 0 || ny == 0 {
        return Err(err("stack dimensions must be positive"));
    }
    if (sy, sx) != (ny, nx) {
        return Err(err("sigma shape must match (ny, nx)"));
    }
    // `diffphot::phase` uses fixed-size buffers of `MAX_TERMS = 21` (degree 5).
    if phase::terms(degree) > phase::MAX_TERMS {
        return Err(err("degree must be at most 5"));
    }
    let (d, s, fxs, fys) = (stack.as_slice()?, sigma.as_slice()?, fx.as_slice()?, fy.as_slice()?);
    if fxs.len() != n || fys.len() != n {
        return Err(err("fx and fy must match stack frame count"));
    }
    let off: Vec<(f64, f64)> = fxs.iter().copied().zip(fys.iter().copied()).collect();
    let (reference, out) = on(py, threads, || {
        let fit = phase::Fit::new(&off, degree);
        let mut reference = vec![0f32; nx * ny];
        let mut out = vec![0f32; n * nx * ny];
        reference.par_chunks_mut(nx).zip(out.par_chunks_mut(nx * n)).enumerate().for_each_init(
            || (vec![0f32; nx * n], phase::Work::default()),
            |(v, w), (y, (r, o))| {
                for e in 0..n {
                    for (x, p) in d[(e * ny + y) * nx..][..nx].iter().enumerate() {
                        v[x * n + e] = *p;
                    }
                }
                fit.fit_batch(v, &s[y * nx..][..nx], w, r, o);
            },
        );
        (reference, out)
    })?;
    Ok((map(py, reference, nx)?, map(py, out, n)?))
}

/// Match `reference` to `data` and subtract it. Returns the difference, and the central kernel with its background.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn match_and_subtract<'py>(
    py: Python<'py>, data: In2, sigma: In2, reference: In2, x: Vec<usize>, y: Vec<usize>, half: usize, stamp: usize, degree: usize, threads: usize,
) -> PyResult<(Map<'py>, Vec64<'py>, f64, (usize, usize))> {
    let (ny, nx) = data.as_array().dim();
    let (sy, sx) = sigma.as_array().dim();
    let (ry, rx) = reference.as_array().dim();
    check_image_shape(ny, nx)?;
    if (sy, sx) != (ny, nx) || (ry, rx) != (ny, nx) {
        return Err(err("sigma and reference shapes must match data shape"));
    }
    if x.len() != y.len() {
        return Err(err("x and y arrays differ in length"));
    }
    if stamp < half {
        return Err(err("stamp must be at least half"));
    }
    if degree > 6 {
        return Err(err("degree must be at most 6"));
    }
    let Some(reach) = half.checked_add(stamp) else {
        return Err(err("half + stamp overflows"));
    };
    let (im, r, s) = (image(&data)?, image(&reference)?, sigma.as_slice()?);
    let at: Vec<(usize, usize)> = x
        .into_iter()
        .zip(y)
        .filter(|&(px, py)| px >= reach && py >= reach && px < nx.saturating_sub(reach) && py < ny.saturating_sub(reach))
        .collect();
    let o = on(py, threads, || {
        let k = kernel::fit(&im, s, &r, &at, kernel::Options { half, stamp, degree })?;
        let d = k.subtract(&im, s, &r).0;
        Some((d, k.kernel(im.nx as f64 / 2.0, im.ny as f64 / 2.0), k.stamps))
    })?;
    let (d, (k, b), stamps) = o.ok_or_else(|| err("too few usable stamps"))?;
    Ok((map(py, d.data, d.nx)?, k.into_pyarray(py), b, stamps))
}

/// Barycentric TDB days since JD 2455197.5 for an observer at the Earth's centre.
#[pyfunction]
fn barycentric(mjd_utc: f64, ra: f64, dec: f64) -> PyResult<f64> {
    if !(mjd_utc.is_finite() && ra.is_finite() && dec.is_finite()) {
        return Err(err("mjd_utc, ra, and dec must be finite"));
    }
    Ok(time::barycentric(mjd_utc, time::earth(time::tt(mjd_utc)), ra, dec))
}

#[pymodule]
fn diffphot(m: &Bound<'_, PyModule>) -> PyResult<()> {
    for f in [
        wrap_pyfunction!(photometry, m)?,
        wrap_pyfunction!(psf_photometry, m)?,
        wrap_pyfunction!(build_epsf, m)?,
        wrap_pyfunction!(read_roman, m)?,
        wrap_pyfunction!(pixel_to_sky, m)?,
        wrap_pyfunction!(regrid, m)?,
        wrap_pyfunction!(snr_map, m)?,
        wrap_pyfunction!(background_mesh, m)?,
        wrap_pyfunction!(phase_model, m)?,
        wrap_pyfunction!(match_and_subtract, m)?,
        wrap_pyfunction!(barycentric, m)?,
    ] {
        m.add_function(f)?;
    }
    Ok(())
}
