//! Which exposures looked at a place, so that "not seen" can be told apart from "not observed".

use crate::column;
use crate::index;
use crate::schema::Table;
use crate::sky;
use crate::store::{self, Store};
use anyhow::{Result, ensure};

#[derive(Clone, Debug)]
pub struct Exposure {
    pub exposure_id: i64,
    pub dataset: String,
    pub band: String,
    pub time: f64,
    /// NaN where unknown.
    pub mjd_utc: f64,
    pub exposure_s: f64,
    pub depth: f64,
    /// Barycentric position of the telescope, au.
    pub observer: [f64; 3],
    pub corners: Vec<f64>,
    pub cells: Vec<i64>,
}

impl Exposure {
    pub fn covers(&self, ra: f64, dec: f64) -> bool {
        sky::in_cells(&self.cells, sky::healpix29(ra, dec)) && (self.corners.is_empty() || sky::inside(&self.corners, ra, dec))
    }
}

const EXPOSURE_COLUMNS: [&str; 13] =
    ["exposure_id", "dataset", "band", "time", "mjd_utc", "exposure_s", "depth", "obs_x", "obs_y", "obs_z", "corners", "cells", "used"];

fn collect_exposures(b: &arrow::array::RecordBatch, out: &mut Vec<Exposure>, keep: impl Fn(f64) -> bool) -> Result<()> {
    let id = column::ids(b, "exposure_id")?;
    let (mut set, mut band) = (column::texts(b, "dataset")?, column::texts(b, "band")?);
    let (mut corners, mut cells) = (column::f64_rows(b, "corners")?, column::i64_rows(b, "cells")?);
    let used = column::truths(b, "used")?;
    let n = |c| column::numbers(b, c);
    let (t, utc, len, depth, x, y, z) = (n("time")?, n("mjd_utc")?, n("exposure_s")?, n("depth")?, n("obs_x")?, n("obs_y")?, n("obs_z")?);
    out.extend((0..id.len()).filter(|&i| used[i] && keep(t[i])).map(|i| Exposure {
        exposure_id: id[i],
        dataset: set[i].take().unwrap_or_default(),
        band: band[i].take().unwrap_or_default(),
        time: t[i],
        mjd_utc: utc[i],
        exposure_s: len[i],
        depth: depth[i],
        observer: [x[i], y[i], z[i]],
        corners: std::mem::take(&mut corners[i]),
        cells: std::mem::take(&mut cells[i]),
    }));
    Ok(())
}

/// Every exposure that was not rejected, in time order.
pub fn exposures(store: &Store, dataset: Option<&str>) -> Result<Vec<Exposure>> {
    let mut out = Vec::new();
    for b in store.read(Table::Exposures, dataset, &EXPOSURE_COLUMNS, None)? {
        collect_exposures(&b, &mut out, |_| true)?;
    }
    out.sort_by(|a, b| a.time.total_cmp(&b.time));
    Ok(out)
}

/// Exposures covering `(ra, dec)`, optionally restricted to `time_range = Some((t_min, t_max))`.
/// Uses `_index.parquet` time bounds when present to skip out-of-range files without risking missing wide-field exposures.
pub fn exposures_at(
    store: &Store,
    dataset: Option<&str>,
    ra: f64,
    dec: f64,
    time_range: Option<(f64, f64)>,
) -> Result<Vec<Exposure>> {
    let _ = sky::try_healpix29(ra, dec)?;
    if let Some((t0, t1)) = time_range {
        ensure!(t0.is_finite() && t1.is_finite() && t0 <= t1, "invalid time range ({t0}, {t1})");
    }
    let files = store.files(Table::Exposures, dataset)?;
    let files = match time_range {
        Some((t0, t1)) => index::prune_files(store, Table::Exposures, files, |e| e.may_overlap_time(t0, t1))?,
        None => files,
    };
    let mut out = Vec::new();
    for p in files {
        for b in store::read(&p, Table::Exposures, &EXPOSURE_COLUMNS, None)? {
            collect_exposures(&b, &mut out, |t| time_range.is_none_or(|(t0, t1)| t >= t0 && t <= t1))?;
        }
    }
    out.retain(|e| e.covers(ra, dec));
    out.sort_by(|a, b| a.time.total_cmp(&b.time));
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::column::{bools, f64s, i64_lists, i64s, same};
    use crate::store::Origin;

    #[test]
    fn exposures_at_filters_by_sky_and_time_with_index() {
        let root = std::env::temp_dir().join(format!("photdata-cov-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);
        let put = |sec: &str, t: f64, cell_hp: i64| {
            let b = Table::Exposures
                .batch(vec![
                    ("exposure_id", i64s([crate::id::exposure("test", sec)])),
                    ("dataset", same("test", 1)),
                    ("band", same("r", 1)),
                    ("name", same(sec, 1)),
                    ("healpix29", i64s([cell_hp])),
                    ("ra", f64s([sky::centre(8, cell_hp >> (2 * (29 - 8))).0])),
                    ("dec", f64s([sky::centre(8, cell_hp >> (2 * (29 - 8))).1])),
                    ("time", f64s([t])),
                    ("cells", i64_lists([&[sky::nuniq(8, cell_hp >> (2 * (29 - 8)))][..]])),
                    ("used", bools([true])),
                ])
                .unwrap();
            let o = Origin { dataset: "test".into(), section: sec.into(), software: "test".into(), more: vec![] };
            store.write(Table::Exposures, &o, &b).unwrap();
        };
        let hp_here = sky::healpix29(50.0, 10.0);
        let hp_there = sky::healpix29(200.0, -40.0);
        put("early", 100.0, hp_here);
        put("mid", 200.0, hp_here);
        put("other", 200.0, hp_there);
        store.rebuild_index(Table::Exposures).unwrap();

        let all = exposures_at(&store, Some("test"), 50.0, 10.0, None).unwrap();
        assert_eq!(all.len(), 2);
        let mid = exposures_at(&store, Some("test"), 50.0, 10.0, Some((150.0, 250.0))).unwrap();
        assert_eq!(mid.len(), 1);
        assert_eq!(mid[0].time, 200.0);
        assert!(exposures_at(&store, Some("test"), f64::NAN, 0.0, None).is_err());
        assert!(exposures_at(&store, Some("test"), 50.0, 10.0, Some((300.0, 200.0))).is_err());
        std::fs::remove_dir_all(root).unwrap();
    }
}
