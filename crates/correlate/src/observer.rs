//! Where a telescope was, for datasets whose tables do not say.
//!
//! Gaia's tables hold no position, and ground surveys rarely publish one. `observers.csv` has Gaia and the centre of the Earth
//! every 5 days from July 2014 to January 2025, when Gaia stopped observing, and the Earth alone until the end of 2035. It is
//! made by `python/observers.py` from JPL Horizons. In between, the curve through both positions and velocities is within 50 km
//! of Horizons. A telescope on the ground is up to 6,400 km from the Earth's centre, 0.4% of the way to Gaia.

use crate::orbit::V3;
use std::sync::LazyLock;

/// Time (TDB, days since JD 2455197.5), then position and velocity of Gaia and of the Earth.
static TABLE: LazyLock<Vec<[f64; 13]>> = LazyLock::new(|| {
    let rows = include_str!("observers.csv").lines().filter(|l| l.starts_with(|c: char| c.is_ascii_digit()));
    rows.map(|l| {
        let mut v = l.split(',').map(|x| if x.is_empty() { f64::NAN } else { x.parse().expect("a number") });
        std::array::from_fn(|_| v.next().expect("13 columns"))
    })
    .collect()
});

/// Names, or their first part before `_`, of datasets taken from the ground.
const GROUND: [&str; 6] = ["rome", "ukirt", "ogle", "moa", "kmtnet", "ztf"];

/// Barycentric position of a dataset's telescope, au, or None if the dataset or the time is not covered.
pub fn position(dataset: &str, time: f64) -> Option<V3> {
    let column = match dataset.split('_').next()? {
        "gaia" => 1,
        s if GROUND.contains(&s) => 7,
        _ => return None,
    };
    at(column, time)
}

/// Barycentric position of the centre of the Earth, au, or None if the time is not covered.
pub fn earth(time: f64) -> Option<V3> {
    at(7, time)
}

fn at(column: usize, time: f64) -> Option<V3> {
    let i = TABLE.partition_point(|r| r[0] <= time);
    let (a, b) = (TABLE.get(i.checked_sub(1)?)?, TABLE.get(i)?);
    if a[column].is_nan() || b[column].is_nan() {
        return None;
    }
    let h = b[0] - a[0];
    let s = (time - a[0]) / h;
    let (s2, s3) = (s * s, s * s * s);
    Some(std::array::from_fn(|k| {
        let (p, v) = (column + k, column + 3 + k);
        (2.0 * s3 - 3.0 * s2 + 1.0) * a[p] + (s3 - 2.0 * s2 + s) * h * a[v] + (3.0 * s2 - 2.0 * s3) * b[p] + (s3 - s2) * h * b[v]
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbit::{norm, sub};

    #[test]
    fn matches_horizons_between_rows() {
        // Horizons, 2016-08-06 00:00 TDB, between two rows.
        for (name, truth) in HORIZONS {
            let off = norm(sub(position(name, 2409.0).unwrap(), truth)) * 1.495978707e8;
            assert!(off < 60.0, "{name}: {off} km");
        }
    }

    #[test]
    fn gaia_is_beyond_the_earth() {
        for i in 0..380 {
            let t = 1662.0 + 10.0 * i as f64;
            let (g, e) = (position("gaia_dr4", t).unwrap(), position("rome", t).unwrap());
            let d = norm(sub(g, e));
            assert!((0.0085..0.0118).contains(&d) && norm(g) > norm(e), "{t}: {d}");
        }
    }

    #[test]
    fn unknown_places_and_times() {
        assert!(position("roman_1083", 2409.0).is_none() && position("gaia_dr4", 100.0).is_none() && position("gaia_dr4", 6000.0).is_none());
        assert!(position("gaia_dr4", 5510.0).is_some() && position("gaia_dr4", 5512.0).is_none() && earth(5512.0).is_some() && earth(9600.0).is_none());
    }

    const HORIZONS: [(&str, V3); 2] = [
        ("gaia_dr4", [0.710150068, -0.677525359, -0.294163443]),
        ("rome", [0.704964183, -0.669605163, -0.290460219]),
    ];
}
