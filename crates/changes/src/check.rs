//! Ordinary reasons for a star to vanish or change, from the catalogue entries around it.

use anyhow::{Context, Result};
use arrow::array::{Array, AsArray, Float64Array, Int64Array};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use gaiaphot::catalog;

#[derive(Clone, Copy, Debug)]
pub struct Entry {
    pub source: i64,
    pub ra: f64,
    pub dec: f64,
    pub g_mag: f64,
    /// Passes used to measure the position.
    pub passes: f64,
}

/// The catalogue around the given stars. Sorted by number.
pub struct Catalogue(Vec<Entry>);

impl Catalogue {
    /// Downloads a few megabytes for each star.
    pub fn around(stars: &[i64]) -> Result<Catalogue> {
        let mut out = Vec::new();
        if stars.is_empty() {
            return Ok(Catalogue(out));
        }
        for b in catalog::dr4_around(stars, &["source_id", "ra", "dec", "phot_g_mean_mag", "astrometric_matched_transits"])? {
            let column = |n: &str| b.column_by_name(n).with_context(|| format!("no column {n}"));
            let number = |n: &str| -> Result<Float64Array> { Ok(cast(column(n)?, &DataType::Float64)?.as_primitive::<Float64Type>().clone()) };
            let id: Int64Array = cast(column("source_id")?, &DataType::Int64)?.as_primitive::<Int64Type>().clone();
            let c = [number("ra")?, number("dec")?, number("phot_g_mean_mag")?, number("astrometric_matched_transits")?];
            let get = |k: usize, i: usize| if c[k].is_null(i) { f64::NAN } else { c[k].value(i) };
            out.extend((0..b.num_rows()).map(|i| Entry { source: id.value(i), ra: get(0, i), dec: get(1, i), g_mag: get(2, i), passes: get(3, i) }));
        }
        out.sort_by_key(|e| e.source);
        Ok(Catalogue(out))
    }

    /// The ordinary reason, or None if there is nothing to be seen here. `enough` is a number of passes with
    /// a position that a star which truly vanished cannot have.
    pub fn explain(&self, source: i64, enough: f64) -> Option<String> {
        let Ok(i) = self.0.binary_search_by_key(&source, |e| e.source) else {
            // Its light curve was published, but its number was given up, mostly for a second entry of the star.
            return Some("number not in the catalogue".into());
        };
        let e = self.0[i];
        let near = |o: &Entry| {
            let d = 3600.0 * catalog::separation(e.ra, e.dec, o.ra, o.dec);
            let fainter = o.g_mag - e.g_mag;
            (o.source != source && ((d < 3.0 && fainter < 1.5) || (d < 5.0 && fainter < -2.0))).then_some((d, o.source))
        };
        if let Some((d, o)) = self.0.iter().filter(|o| (o.dec - e.dec).abs() < 0.01).filter_map(near).min_by(|a, b| a.0.total_cmp(&b.0)) {
            return Some(format!("neighbour {o} at {d:.1} arcsec"));
        }
        (e.passes >= enough).then(|| "position still measured".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn knows_the_ordinary_reasons() {
        let e = |source, arcsec: f64, g_mag, passes| Entry { source, ra: 10.0, dec: 20.0 + arcsec / 3600.0, g_mag, passes };
        let c = Catalogue(vec![e(1, 0.0, 17.0, 40.0), e(2, 2.0, 18.0, 60.0), e(3, 100.0, 17.0, 40.0), e(4, 102.0, 20.0, 9.0), e(5, 200.0, 17.0, 40.0), e(6, 204.0, 14.0, 60.0)]);
        assert_eq!(c.explain(1, 50.0).unwrap(), "neighbour 2 at 2.0 arcsec");
        assert_eq!(c.explain(3, 50.0), None);
        assert_eq!(c.explain(3, 40.0).unwrap(), "position still measured");
        assert!(c.explain(5, 50.0).unwrap().contains("neighbour 6"));
        assert!(c.explain(7, 50.0).unwrap().contains("not in the catalogue"));
    }
}
