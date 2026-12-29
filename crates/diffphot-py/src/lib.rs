//! Thin bindings: the same numpy arrays go to astropy, photutils and numpy, and to these functions.
use ::diffphot::aperture::{self, Radii, Scratch};
use ::diffphot::fits::Image;
use ::diffphot::wcs::{Tan, Wcs};
use ::diffphot::{detect, fits, frame, kernel, phase, resample, time};
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rayon::prelude::*;
use std::path::PathBuf;

type Vec64<'py> = Bound<'py, PyArray1<f64>>;
type Map<'py> = Bound<'py, PyArray2<f32>>;
type In2<'py> = PyReadonlyArray2<'py, f32>;

fn err(e: impl std::fmt::Display) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn map(py: Python<'_>, v: Vec<f32>, nx: usize) -> PyResult<Map<'_>> {
    let ny = v.len() / nx;
    Ok(Array2::from_shape_vec((ny, nx), v).map_err(err)?.into_pyarray(py))
}

fn image(a: &In2) -> PyResult<Image> {
    let s = a.as_array();
    Ok(Image { nx: s.ncols(), ny: s.nrows(), data: a.as_slice()?.to_vec() })
}

/// Run in a pool of the given size, so that one binary gives both one-core and many-core timings.
fn on<R: Send>(threads: usize, f: impl FnOnce() -> R + Send) -> PyResult<R> {
    Ok(rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(err)?.install(f))
}

/// Flux, error, background per pixel and flag of circular apertures with an annulus.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn photometry<'py>(
    py: Python<'py>, data: In2, sigma: In2, x: PyReadonlyArray1<f64>, y: PyReadonlyArray1<f64>, r_ap: f64, r_in: f64, r_out: f64, threads: usize,
) -> PyResult<(Vec64<'py>, Vec64<'py>, Vec64<'py>, Bound<'py, PyArray1<i32>>)> {
    let (ny, nx) = data.as_array().dim();
    let (d, s, x, y) = (data.as_slice()?, sigma.as_slice()?, x.as_slice()?, y.as_slice()?);
    if s.len() != d.len() || x.len() != y.len() {
        return Err(err("arrays differ in length"));
    }
    let r = Radii { ap: r_ap, inner: r_in, outer: r_out };
    let p: Vec<_> = on(threads, || {
        x.par_iter().zip(y).with_min_len(64).map_init(Scratch::default, |w, (x, y)| aperture::measure(nx, ny, |i| d[i], |i| s[i], *x, *y, r, w)).collect()
    })?;
    let col = |f: fn(&aperture::Phot) -> f64| p.iter().map(f).collect::<Vec<_>>().into_pyarray(py);
    Ok((col(|p| p.flux), col(|p| p.err), col(|p| p.background), p.iter().map(|p| p.flag).collect::<Vec<_>>().into_pyarray(py)))
}

/// A Roman level 2 image with bad pixels as NaN, and its error.
#[pyfunction]
fn read_roman<'py>(py: Python<'py>, path: PathBuf, threads: usize) -> PyResult<(Map<'py>, Map<'py>)> {
    let f = on(threads, || frame::roman(&path))?.map_err(|e| err(format!("{e:#}")))?;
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
    let w = load_wcs(&path, fits)?;
    let v: Vec<(f64, f64)> = x.as_slice()?.iter().zip(y.as_slice()?).map(|(x, y)| w.to_world(*x, *y)).collect();
    Ok((v.iter().map(|p| p.0).collect::<Vec<_>>().into_pyarray(py), v.iter().map(|p| p.1).collect::<Vec<_>>().into_pyarray(py)))
}

/// One FITS image on the pixel grid of another.
#[pyfunction]
fn regrid<'py>(py: Python<'py>, source: PathBuf, target: PathBuf, threads: usize) -> PyResult<Map<'py>> {
    let (h, im) = fits::read(&source).map_err(err)?;
    let (g, to) = fits::read(&target).map_err(err)?;
    let (a, b) = (Wcs::Tan(Tan::from_header(&h).map_err(err)?), Wcs::Tan(Tan::from_header(&g).map_err(err)?));
    let o = on(threads, || resample::to_grid(&im, &a, &b, to.nx, to.ny))?;
    map(py, o.data, o.nx)
}

#[pyfunction]
fn snr_map<'py>(py: Python<'py>, data: In2, sigma: In2, fwhm: f64, threads: usize) -> PyResult<Map<'py>> {
    let nx = data.as_array().ncols();
    let (d, s) = (data.as_slice()?, sigma.as_slice()?);
    let o = on(threads, || detect::snr_map(d, |i| s[i], nx, fwhm))?;
    map(py, o, nx)
}

/// Sigma-clipped medians of square boxes.
#[pyfunction]
fn background_mesh<'py>(py: Python<'py>, data: In2, cell: usize, threads: usize) -> PyResult<Map<'py>> {
    let nx = data.as_array().ncols();
    let d = data.as_slice()?;
    let o = on(threads, || detect::mesh(d, nx, cell))?;
    map(py, o, nx.div_ceil(cell))
}

/// Fit the phase model to a (frame, y, x) stack. Returns the reference and the residuals as (y x, frame).
#[pyfunction]
fn phase_model<'py>(
    py: Python<'py>, stack: PyReadonlyArray3<f32>, sigma: In2, fx: PyReadonlyArray1<f64>, fy: PyReadonlyArray1<f64>, degree: usize, threads: usize,
) -> PyResult<(Map<'py>, Map<'py>)> {
    let (n, ny, nx) = stack.as_array().dim();
    let (d, s) = (stack.as_slice()?, sigma.as_slice()?);
    let off: Vec<(f64, f64)> = fx.as_slice()?.iter().copied().zip(fy.as_slice()?.iter().copied()).collect();
    if off.len() != n || s.len() != nx * ny {
        return Err(err("arrays differ in length"));
    }
    let fit = phase::Fit::new(&off, degree);
    let mut reference = vec![0f32; nx * ny];
    let mut out = vec![0f32; n * nx * ny];
    on(threads, || {
        reference.par_chunks_mut(nx).zip(out.par_chunks_mut(nx * n)).enumerate().for_each_init(
            || (vec![0f32; nx * n], phase::Work::default()),
            |(v, w), (y, (r, o))| {
                for e in 0..n {
                    for (x, p) in d[(e * ny + y) * nx..][..nx].iter().enumerate() {
                        v[x * n + e] = *p;
                    }
                }
                for x in 0..nx {
                    r[x] = fit.pixel(&v[x * n..][..n], s[y * nx + x], w, &mut o[x * n..][..n]);
                }
            },
        )
    })?;
    Ok((map(py, reference, nx)?, map(py, out, n)?))
}

/// Match `reference` to `data` and subtract it. Returns the difference, and the central kernel with its background.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn match_and_subtract<'py>(
    py: Python<'py>, data: In2, sigma: In2, reference: In2, x: Vec<usize>, y: Vec<usize>, half: usize, stamp: usize, degree: usize, threads: usize,
) -> PyResult<(Map<'py>, Vec64<'py>, f64, (usize, usize))> {
    let (im, r, s) = (image(&data)?, image(&reference)?, sigma.as_slice()?);
    let at: Vec<(usize, usize)> = x.into_iter().zip(y).collect();
    let o = on(threads, || {
        let k = kernel::fit(&im, s, &r, &at, kernel::Options { half, stamp, degree })?;
        let d = k.subtract(&im, s, &r).0;
        Some((d, k.kernel(im.nx as f64 / 2.0, im.ny as f64 / 2.0), k.stamps))
    })?;
    let (d, (k, b), stamps) = o.ok_or_else(|| err("too few usable stamps"))?;
    Ok((map(py, d.data, d.nx)?, k.into_pyarray(py), b, stamps))
}

/// Barycentric TDB days since JD 2455197.5 for an observer at the Earth's centre.
#[pyfunction]
fn barycentric(mjd_utc: f64, ra: f64, dec: f64) -> f64 {
    time::barycentric(mjd_utc, time::earth(time::tt(mjd_utc)), ra, dec)
}

#[pymodule]
fn diffphot(m: &Bound<'_, PyModule>) -> PyResult<()> {
    for f in [
        wrap_pyfunction!(photometry, m)?,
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
