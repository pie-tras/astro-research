//! Thin bindings: the same numpy arrays go to astropy and to these functions.
use ::photdata::{matching, sky, time};
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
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

#[pymodule]
fn photdata(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(pairs, m)?)?;
    m.add_function(wrap_pyfunction!(propagate, m)?)?;
    m.add_function(wrap_pyfunction!(healpix29, m)?)?;
    m.add_function(wrap_pyfunction!(tcb_to_tdb, m)?)
}
