//! Thin bindings: the same numpy arrays go to astropy and to these functions.
use ::photdata::{matching, sky, time, ztf};
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use rayon::prelude::*;

type Out<'py, T> = Bound<'py, PyArray1<T>>;
type In<'py> = PyReadonlyArray1<'py, f64>;

fn same_len(lens: &[usize]) -> PyResult<()> {
    if lens.windows(2).all(|w| w[0] == w[1]) { Ok(()) } else { Err(PyValueError::new_err("arrays differ in length")) }
}

/// Every pair within `radius` degrees: rows of the first list, rows of the second, separation in degrees.
#[pyfunction]
fn pairs<'py>(py: Python<'py>, ra1: In, dec1: In, ra2: In, dec2: In, radius: f64) -> PyResult<(Out<'py, u32>, Out<'py, u32>, Out<'py, f64>)> {
    let (r1, d1, r2, d2) = (ra1.as_slice()?, dec1.as_slice()?, ra2.as_slice()?, dec2.as_slice()?);
    same_len(&[r1.len(), d1.len()])?;
    same_len(&[r2.len(), d2.len()])?;
    let p = matching::pairs(r1, d1, r2, d2, radius);
    let a: Vec<u32> = p.iter().map(|p| p.a).collect();
    let b: Vec<u32> = p.iter().map(|p| p.b).collect();
    let s: Vec<f64> = p.iter().map(|p| p.sep).collect();
    Ok((a.into_pyarray(py), b.into_pyarray(py), s.into_pyarray(py)))
}

/// Positions after some years of proper motion, in mas per year.
#[pyfunction]
fn propagate<'py>(py: Python<'py>, ra: In, dec: In, pm_ra: In, pm_dec: In, years: f64) -> PyResult<(Out<'py, f64>, Out<'py, f64>)> {
    let (r, d, a, b) = (ra.as_slice()?, dec.as_slice()?, pm_ra.as_slice()?, pm_dec.as_slice()?);
    same_len(&[r.len(), d.len(), a.len(), b.len()])?;
    let (r, d): (Vec<f64>, Vec<f64>) = (0..r.len()).into_par_iter().map(|i| matching::propagate(r[i], d[i], a[i], b[i], years)).unzip();
    Ok((r.into_pyarray(py), d.into_pyarray(py)))
}

#[pyfunction]
fn healpix29<'py>(py: Python<'py>, ra: In, dec: In) -> PyResult<Out<'py, i64>> {
    let (r, d) = (ra.as_slice()?, dec.as_slice()?);
    same_len(&[r.len(), d.len()])?;
    let h: Vec<i64> = r.par_iter().zip(d).map(|(&r, &d)| sky::healpix29(r, d)).collect();
    Ok(h.into_pyarray(py))
}

#[pyfunction]
fn tcb_to_tdb<'py>(py: Python<'py>, t: In) -> PyResult<Out<'py, f64>> {
    Ok(t.as_slice()?.iter().map(|&t| time::tcb_to_tdb(t)).collect::<Vec<_>>().into_pyarray(py))
}

/// Heliocentric MJD in UTC to TDB days since JD 2455197.5 at the barycentre.
#[pyfunction]
fn heliocentric_to_tdb<'py>(py: Python<'py>, hmjd: In, ra: f64, dec: f64) -> PyResult<Out<'py, f64>> {
    let n = sky::unit(ra, dec);
    Ok(hmjd.as_slice()?.iter().map(|&t| time::heliocentric_to_tdb(t, n)).collect::<Vec<_>>().into_pyarray(py))
}

/// Heliocentric MJD in UTC to MJD in UTC at the centre of the Earth.
#[pyfunction]
fn heliocentric_to_utc<'py>(py: Python<'py>, hmjd: In, ra: f64, dec: f64) -> PyResult<Out<'py, f64>> {
    let n = sky::unit(ra, dec);
    Ok(hmjd.as_slice()?.iter().map(|&t| time::heliocentric_to_utc(t, n)).collect::<Vec<_>>().into_pyarray(py))
}

/// Decode one of ZTF's light curve files into arrays, end to end. The points of star i are offsets[i] to offsets[i + 1].
#[pyfunction]
#[pyo3(signature = (path, min_points = 1))]
fn read_ztf<'py>(py: Python<'py>, path: &str, min_points: usize) -> PyResult<Bound<'py, PyDict>> {
    let bad = |e: String| PyValueError::new_err(e);
    let tile = path.parse().map_err(|e| bad(format!("{e:#}")))?;
    let file = std::fs::read(path).map_err(|e| bad(format!("{path}: {e}")))?;
    let f = py.detach(|| ztf::File::read(tile, file.into(), min_points)).map_err(|e| bad(format!("{e:#}")))?;
    let d = PyDict::new(py);
    d.set_item("source_id", f.id.into_pyarray(py))?;
    d.set_item("offsets", f.offsets.into_pyarray(py))?;
    for (name, v) in [("ra", f.ra), ("dec", f.dec), ("hmjd", f.hmjd), ("time", f.time), ("flux", f.flux), ("flux_err", f.flux_err)] {
        d.set_item(name, v.into_pyarray(py))?;
    }
    d.set_item("flag", f.flag.into_pyarray(py))?;
    d.set_item("catflags", f.catflags.into_pyarray(py))?;
    d.set_item("clrcoeff", f.clrcoeff.into_pyarray(py))?;
    Ok(d)
}

#[pymodule]
fn photdata(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(pairs, m)?)?;
    m.add_function(wrap_pyfunction!(propagate, m)?)?;
    m.add_function(wrap_pyfunction!(healpix29, m)?)?;
    m.add_function(wrap_pyfunction!(tcb_to_tdb, m)?)?;
    m.add_function(wrap_pyfunction!(heliocentric_to_tdb, m)?)?;
    m.add_function(wrap_pyfunction!(heliocentric_to_utc, m)?)?;
    m.add_function(wrap_pyfunction!(read_ztf, m)?)
}
