//! Which exposures looked at a place, so that "not seen" can be told apart from "not observed".

use crate::column;
use crate::schema::Table;
use crate::sky;
use crate::store::Store;
use anyhow::Result;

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

/// Every exposure that was not rejected, in time order.
pub fn exposures(store: &Store, dataset: Option<&str>) -> Result<Vec<Exposure>> {
    let columns =
        ["exposure_id", "dataset", "band", "time", "mjd_utc", "exposure_s", "depth", "obs_x", "obs_y", "obs_z", "corners", "cells", "used"];
    let mut out = Vec::new();
    for b in store.read(Table::Exposures, dataset, &columns, None)? {
        let id = column::ids(&b, "exposure_id")?;
        let (mut set, mut band) = (column::texts(&b, "dataset")?, column::texts(&b, "band")?);
        let (mut corners, mut cells) = (column::f64_rows(&b, "corners")?, column::i64_rows(&b, "cells")?);
        let used = column::truths(&b, "used")?;
        let n = |c| column::numbers(&b, c);
        let (t, utc, len, depth, x, y, z) = (n("time")?, n("mjd_utc")?, n("exposure_s")?, n("depth")?, n("obs_x")?, n("obs_y")?, n("obs_z")?);
        out.extend((0..id.len()).filter(|&i| used[i]).map(|i| Exposure {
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
    }
    out.sort_by(|a, b| a.time.total_cmp(&b.time));
    Ok(out)
}
