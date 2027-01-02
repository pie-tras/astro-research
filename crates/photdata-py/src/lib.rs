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

fn check_coords(ra: &[f64], dec: &[f64], name: &str) -> PyResult<()> {
    if ra.iter().zip(dec).any(|(&r, &d)| !r.is_finite() || !d.is_finite() || d.abs() > 90.0) {
        return Err(PyValueError::new_err(format!("{name} coordinates must be finite with |dec| <= 90")));
    }
    Ok(())
}

/// Every pair within `radius` degrees: rows of the first list, rows of the second, separation in degrees.
#[pyfunction]
fn pairs<'py>(py: Python<'py>, ra1: In, dec1: In, ra2: In, dec2: In, radius: f64) -> PyResult<(Out<'py, u32>, Out<'py, u32>, Out<'py, f64>)> {
    if !(radius > 0.0 && radius.is_finite()) {
        return Err(PyValueError::new_err("radius must be finite and positive"));
    }
    let (r1, d1, r2, d2) = (ra1.as_slice()?, dec1.as_slice()?, ra2.as_slice()?, dec2.as_slice()?);
    same_len(&[r1.len(), d1.len()])?;
    same_len(&[r2.len(), d2.len()])?;
    let (a, b, s) = py.detach(|| {
        let p = matching::pairs(r1, d1, r2, d2, radius);
        let a: Vec<u32> = p.iter().map(|p| p.a).collect();
        let b: Vec<u32> = p.iter().map(|p| p.b).collect();
        let s: Vec<f64> = p.iter().map(|p| p.sep).collect();
        (a, b, s)
    });
    Ok((a.into_pyarray(py), b.into_pyarray(py), s.into_pyarray(py)))
}

/// Match two catalogues with proper-motion propagation and empirical chance estimation.
/// Returns a dict containing `anchor`, `other`, `separation`, `probability`, `relation`,
/// `anchors`, `matched`, `expected_false`, `shifted_false`, `offset`, and `median`.
#[pyfunction]
#[pyo3(signature = (ra1, dec1, epoch1, pm_ra1, pm_dec1, flux1, ra2, dec2, epoch2, radius=1.5, accept=0.5, blend=0.6))]
#[allow(clippy::too_many_arguments)]
fn matched<'py>(
    py: Python<'py>,
    ra1: In,
    dec1: In,
    epoch1: In,
    pm_ra1: In,
    pm_dec1: In,
    flux1: In,
    ra2: In,
    dec2: In,
    epoch2: In,
    radius: f64,
    accept: f64,
    blend: f64,
) -> PyResult<Bound<'py, PyDict>> {
    if !(radius > 0.0 && radius.is_finite() && radius <= 60.0) {
        return Err(PyValueError::new_err("radius must be finite and in (0, 60] arcsec"));
    }
    if !(accept.is_finite() && (0.0..=1.0).contains(&accept)) {
        return Err(PyValueError::new_err("accept must be finite and in [0, 1]"));
    }
    if !(blend >= 0.0 && blend.is_finite() && blend <= radius) {
        return Err(PyValueError::new_err("blend must be finite and in [0, radius]"));
    }
    let (r1, d1, e1, pr1, pd1, f1) = (
        ra1.as_slice()?,
        dec1.as_slice()?,
        epoch1.as_slice()?,
        pm_ra1.as_slice()?,
        pm_dec1.as_slice()?,
        flux1.as_slice()?,
    );
    let (r2, d2, e2) = (ra2.as_slice()?, dec2.as_slice()?, epoch2.as_slice()?);
    same_len(&[r1.len(), d1.len(), e1.len(), pr1.len(), pd1.len(), f1.len()])?;
    same_len(&[r2.len(), d2.len(), e2.len()])?;
    if !r1.is_empty() && !r2.is_empty() {
        check_coords(r1, d1, "anchor")?;
        check_coords(r2, d2, "other")?;
        if e1.iter().any(|x| !x.is_finite()) {
            return Err(PyValueError::new_err("anchor epochs must be finite"));
        }
    }
    let out = py.detach(|| {
        let anchor = matching::Catalog {
            dataset: "anchor".into(),
            band: String::new(),
            id: (0..r1.len() as i64).collect(),
            ra: r1.to_vec(),
            dec: d1.to_vec(),
            epoch: e1.to_vec(),
            pm_ra: pr1.to_vec(),
            pm_dec: pd1.to_vec(),
            flux: f1.to_vec(),
        };
        let other = matching::Catalog {
            dataset: "other".into(),
            band: String::new(),
            id: (0..r2.len() as i64).collect(),
            ra: r2.to_vec(),
            dec: d2.to_vec(),
            epoch: e2.to_vec(),
            pm_ra: vec![f64::NAN; r2.len()],
            pm_dec: vec![f64::NAN; r2.len()],
            flux: vec![f64::NAN; r2.len()],
        };
        matching::matched(&anchor, &other, matching::Options { radius, accept, blend })
    }).map_err(|e| PyValueError::new_err(format!("{e:#}")))?;

    let d = PyDict::new(py);
    let anchor_idx: Vec<i64> = out.links.iter().map(|l| l.anchor as i64).collect();
    let other_idx: Vec<i64> = out.links.iter().map(|l| l.other as i64).collect();
    let separation: Vec<f64> = out.links.iter().map(|l| l.separation).collect();
    let probability: Vec<f64> = out.links.iter().map(|l| l.probability).collect();
    let relation: Vec<&str> = out
        .links
        .iter()
        .map(|l| match l.relation {
            matching::Relation::Match => "match",
            matching::Relation::Blend => "blend",
        })
        .collect();
    d.set_item("anchor", anchor_idx.into_pyarray(py))?;
    d.set_item("other", other_idx.into_pyarray(py))?;
    d.set_item("separation", separation.into_pyarray(py))?;
    d.set_item("probability", probability.into_pyarray(py))?;
    d.set_item("relation", relation)?;
    d.set_item("anchors", out.anchors)?;
    d.set_item("matched", out.matched)?;
    d.set_item("expected_false", out.expected_false)?;
    d.set_item("shifted_false", out.shifted_false)?;
    d.set_item("offset", out.offset)?;
    d.set_item("median", out.median)?;
    Ok(d)
}

/// Positions after some years of proper motion, in mas per year.
#[pyfunction]
fn propagate<'py>(py: Python<'py>, ra: In, dec: In, pm_ra: In, pm_dec: In, years: f64) -> PyResult<(Out<'py, f64>, Out<'py, f64>)> {
    if !years.is_finite() {
        return Err(PyValueError::new_err("years must be finite"));
    }
    let (r, d, a, b) = (ra.as_slice()?, dec.as_slice()?, pm_ra.as_slice()?, pm_dec.as_slice()?);
    same_len(&[r.len(), d.len(), a.len(), b.len()])?;
    let (r, d): (Vec<f64>, Vec<f64>) = py.detach(|| (0..r.len()).into_par_iter().map(|i| matching::propagate(r[i], d[i], a[i], b[i], years)).unzip());
    Ok((r.into_pyarray(py), d.into_pyarray(py)))
}

#[pyfunction]
fn healpix29<'py>(py: Python<'py>, ra: In, dec: In) -> PyResult<Out<'py, i64>> {
    let (r, d) = (ra.as_slice()?, dec.as_slice()?);
    same_len(&[r.len(), d.len()])?;
    let h: Vec<i64> = py.detach(|| -> PyResult<_> {
        check_coords(r, d, "healpix29")?;
        Ok(r.par_iter().zip(d).map(|(&r, &d)| sky::healpix29(r, d)).collect())
    })?;
    Ok(h.into_pyarray(py))
}

#[pyfunction]
fn tcb_to_tdb<'py>(py: Python<'py>, t: In) -> PyResult<Out<'py, f64>> {
    let ts = t.as_slice()?;
    let out: Vec<f64> = py.detach(|| ts.iter().map(|&t| time::tcb_to_tdb(t)).collect());
    Ok(out.into_pyarray(py))
}

/// Heliocentric MJD in UTC to TDB days since JD 2455197.5 at the barycentre.
#[pyfunction]
fn heliocentric_to_tdb<'py>(py: Python<'py>, hmjd: In, ra: f64, dec: f64) -> PyResult<Out<'py, f64>> {
    if !(ra.is_finite() && dec.is_finite()) {
        return Err(PyValueError::new_err("ra and dec must be finite"));
    }
    let ts = hmjd.as_slice()?;
    let out: Vec<f64> = py.detach(|| {
        let n = sky::unit(ra, dec);
        ts.iter().map(|&t| time::heliocentric_to_tdb(t, n)).collect()
    });
    Ok(out.into_pyarray(py))
}

/// Heliocentric MJD in UTC to MJD in UTC at the centre of the Earth.
#[pyfunction]
fn heliocentric_to_utc<'py>(py: Python<'py>, hmjd: In, ra: f64, dec: f64) -> PyResult<Out<'py, f64>> {
    if !(ra.is_finite() && dec.is_finite()) {
        return Err(PyValueError::new_err("ra and dec must be finite"));
    }
    let ts = hmjd.as_slice()?;
    let out: Vec<f64> = py.detach(|| {
        let n = sky::unit(ra, dec);
        ts.iter().map(|&t| time::heliocentric_to_utc(t, n)).collect()
    });
    Ok(out.into_pyarray(py))
}

/// Decode one of ZTF's light curve files into arrays, end to end. The points of star i are offsets[i] to offsets[i + 1].
#[pyfunction]
#[pyo3(signature = (path, min_points = 1))]
fn read_ztf<'py>(py: Python<'py>, path: &str, min_points: usize) -> PyResult<Bound<'py, PyDict>> {
    let bad = |e: String| PyValueError::new_err(e);
    let tile = path.parse().map_err(|e| bad(format!("{e:#}")))?;
    let f = py.detach(|| -> PyResult<_> {
        let file = std::fs::read(path).map_err(|e| bad(format!("{path}: {e}")))?;
        ztf::File::read(tile, file.into(), min_points).map_err(|e| bad(format!("{e:#}")))
    })?;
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
    m.add_function(wrap_pyfunction!(matched, m)?)?;
    m.add_function(wrap_pyfunction!(propagate, m)?)?;
    m.add_function(wrap_pyfunction!(healpix29, m)?)?;
    m.add_function(wrap_pyfunction!(tcb_to_tdb, m)?)?;
    m.add_function(wrap_pyfunction!(heliocentric_to_tdb, m)?)?;
    m.add_function(wrap_pyfunction!(heliocentric_to_utc, m)?)?;
    m.add_function(wrap_pyfunction!(read_ztf, m)?)
}
