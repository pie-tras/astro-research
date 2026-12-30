//! ZTF's public light curves in the shape of the common tables.
//!
//! IRSA serves each data release as Parquet files, one per field, detector, quadrant and filter, with one row per star and
//! the light curve in lists. [`File::read`] decodes a file straight into point arrays that the searches take, without
//! writing anything. [`File::sources`], [`File::measurements`] and [`File::exposures`] make tables of it.
//!
//! The columns are described in section 12c of the release notes:
//! <https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf>

use crate::column::{self, f64s, i32s, i64_lists, i64s, same, strings};
use crate::schema::Table;
use crate::{AB_UJY, id, sky, time};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, ArrowPrimitiveType, AsArray, Float32Array, RecordBatch};
use arrow::datatypes::{Float32Type, Float64Type, Int32Type, Int64Type};
use bytes::Bytes;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReaderBuilder};
use rayon::prelude::*;
use std::fmt;
use std::str::FromStr;
use std::sync::Arc;

pub const DR24: &str = "ztf_dr24";
const URL: &str = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24";

/// Name, code in file names, and pivot wavelength in nm (SVO filter profile service).
pub const BANDS: [(&str, &str, f64); 3] = [("g", "zg", 474.6), ("r", "zr", 636.6), ("i", "zi", 782.9)];

/// Typical accuracy against Pan-STARRS that the release notes give. Detector 6 can be off by 0.1 since October 2019.
const SCALE_ERROR: f64 = 0.01;

/// `catflags` bit of an image spoilt by clouds or the Moon.
const BAD_IMAGE: i32 = 1 << 15;

/// What one file covers: a quadrant of a detector in one field and filter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Tile {
    pub field: u16,
    pub ccd: u8,
    pub quadrant: u8,
    /// Row of [`BANDS`].
    pub band: usize,
}

impl Tile {
    pub fn new(field: u16, ccd: u8, quadrant: u8, band: &str) -> Result<Tile> {
        ensure!(field > 0 && (1..=16).contains(&ccd) && (1..=4).contains(&quadrant), "no ZTF tile {field}/{ccd}/{quadrant}");
        let band = BANDS.iter().position(|b| b.0 == band).with_context(|| format!("ZTF has no filter '{band}'"))?;
        Ok(Tile { field, ccd, quadrant, band })
    }
    pub fn band(&self) -> &'static str {
        BANDS[self.band].0
    }
    pub fn file_name(&self) -> String {
        format!("ztf_{:06}_{}_c{:02}_q{}_dr24.parquet", self.field, BANDS[self.band].1, self.ccd, self.quadrant)
    }
    pub fn url(&self) -> String {
        // Fields above 1000 are the second grid, shifted to cover the gaps of the first.
        format!("{URL}/{}/field{:06}/{}", self.field / 1000, self.field, self.file_name())
    }
}

/// Name of the section, such as `f000600-c01-q1-r`.
impl fmt::Display for Tile {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "f{:06}-c{:02}-q{}-{}", self.field, self.ccd, self.quadrant, self.band())
    }
}

/// From IRSA's file name, with or without the directory.
impl FromStr for Tile {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> Result<Tile> {
        let go = || {
            let mut p = s.rsplit('/').next()?.strip_prefix("ztf_")?.split('_');
            let (field, code) = (p.next()?.parse().ok()?, p.next()?);
            let (ccd, q) = (p.next()?.strip_prefix('c')?.parse().ok()?, p.next()?.strip_prefix('q')?.parse().ok()?);
            Tile::new(field, ccd, q, BANDS.iter().find(|b| b.1 == code)?.0).ok()
        };
        go().with_context(|| format!("{s} is not the name of a ZTF light curve file"))
    }
}

/// One decoded file. The points of star `i` are `offsets[i]..offsets[i + 1]`, in order of time.
pub struct File {
    pub tile: Tile,
    /// ZTF's objectid. The same star has another one in every filter and field.
    pub id: Vec<i64>,
    /// From 32-bit numbers, so rounded to about 0.1 arcsec in right ascension.
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    pub offsets: Vec<usize>,
    /// Heliocentric UTC, as in the file, rounded to 0.9 s.
    pub hmjd: Vec<f64>,
    /// Barycentric TDB days since JD 2455197.5.
    pub time: Vec<f64>,
    /// Microjansky. NaN with a good [`Self::flag`] does not occur.
    pub flux: Vec<f64>,
    pub flux_err: Vec<f64>,
    /// 0 is good, 16 is flagged by ZTF or without an error.
    pub flag: Vec<i32>,
    pub catflags: Vec<i32>,
    /// Magnitudes to add per magnitude of g - r in the Pan-STARRS system. Changes from image to image.
    pub clrcoeff: Vec<f32>,
}

fn leaf<T: ArrowPrimitiveType>(a: &ArrayRef, name: &str) -> Result<Vec<T::Native>> {
    let a = a.as_primitive_opt::<T>().with_context(|| format!("column {name} is {}", a.data_type()))?;
    ensure!(a.null_count() == 0, "column {name} has nulls");
    Ok(a.values().to_vec())
}

/// Values of a list column, end to end, and the number in each row.
fn flat(parts: &[ArrayRef], name: &str) -> Result<(ArrayRef, Vec<usize>)> {
    let lists = parts.iter().map(|a| a.as_list_opt::<i32>().with_context(|| format!("column {name} is not a list"))).collect::<Result<Vec<_>>>()?;
    ensure!(lists.iter().all(|l| l.null_count() == 0), "column {name} has nulls");
    let len = lists.iter().flat_map(|l| l.value_offsets().windows(2).map(|w| (w[1] - w[0]) as usize)).collect();
    let values: Vec<ArrayRef> = lists.iter().map(|l| l.values().slice(l.value_offsets()[0] as usize, (l.value_offsets()[l.len()] - l.value_offsets()[0]) as usize)).collect();
    let values: Vec<&dyn Array> = values.iter().map(|v| v.as_ref()).collect();
    Ok((arrow::compute::concat(&values)?, len))
}

impl File {
    /// Decode a file that is held in memory, as downloaded. Stars with fewer than `min_points` points are left out.
    pub fn read(tile: Tile, data: Bytes, min_points: usize) -> Result<File> {
        File::decode(tile, data, min_points).with_context(|| tile.file_name())
    }

    fn decode(tile: Tile, data: Bytes, min_points: usize) -> Result<File> {
        let meta = ArrowReaderMetadata::load(&data, Default::default())?;
        let schema = meta.metadata().file_metadata().schema_descr_ptr();
        let root = |n: &str| meta.schema().index_of(n).with_context(|| format!("no column {n}"));
        // The files have one row group, so the columns are what can be decoded side by side.
        let load = |name: &str| -> Result<Vec<ArrayRef>> {
            let mask = ProjectionMask::roots(&schema, [root(name)?]);
            let r = ParquetRecordBatchReaderBuilder::new_with_metadata(data.clone(), meta.clone()).with_projection(mask).with_batch_size(1 << 13).build()?;
            r.map(|b| Ok(b?.column(0).clone())).collect()
        };
        let names = ["mag", "magerr", "hmjd", "clrcoeff", "catflags", "objectid", "objra", "objdec", "filterid", "fieldid", "rcid"];
        let mut c = names.par_iter().with_max_len(1).map(|n| load(n)).collect::<Result<Vec<_>>>()?.into_iter();
        let mut lists = Vec::new();
        for name in &names[..5] {
            lists.push(flat(&c.next().unwrap(), name)?);
        }
        let mut scalar = |name: &str| -> Result<ArrayRef> {
            let parts = c.next().unwrap();
            let parts: Vec<&dyn Array> = parts.iter().map(|v| v.as_ref()).collect();
            arrow::compute::concat(&parts).with_context(|| name.to_string())
        };
        let id = leaf::<Int64Type>(&scalar("objectid")?, "objectid")?;
        let place = |a: ArrayRef, n: &str| -> Result<Vec<f64>> { Ok(leaf::<Float32Type>(&a, n)?.into_iter().map(f64::from).collect()) };
        let (ra, dec) = (place(scalar("objra")?, "objra")?, place(scalar("objdec")?, "objdec")?);
        let rcid = (i64::from(tile.ccd) - 1) * 4 + i64::from(tile.quadrant) - 1;
        for (name, want) in [("filterid", tile.band as i64 + 1), ("fieldid", i64::from(tile.field)), ("rcid", rcid)] {
            let v = arrow::compute::cast(&scalar(name)?, &arrow::datatypes::DataType::Int64)?;
            ensure!(leaf::<Int64Type>(&v, name)?.iter().all(|&v| v == want), "{name} is not {want}, so the file does not hold what its name says");
        }
        let len = std::mem::take(&mut lists[0].1);
        ensure!(lists[1..].iter().all(|l| l.1 == len) && len.len() == id.len(), "the lists of a star differ in length");
        ensure!(id.windows(2).all(|w| w[0] < w[1]), "stars are not in order of objectid");
        let mut from = vec![0];
        len.iter().for_each(|n| from.push(from[from.len() - 1] + n));

        let keep: Vec<usize> = (0..id.len()).filter(|&i| len[i] >= min_points.max(1)).collect();
        let mut offsets = vec![0];
        keep.iter().for_each(|&i| offsets.push(offsets[offsets.len() - 1] + len[i]));
        fn cut<T: ArrowPrimitiveType>(a: &ArrayRef, name: &str, keep: &[usize], from: &[usize]) -> Result<Vec<T::Native>> {
            let v = a.as_primitive_opt::<T>().with_context(|| format!("list {name} holds {}", a.data_type()))?;
            ensure!(v.null_count() == 0, "list {name} has nulls");
            let mut out = Vec::with_capacity(keep.iter().map(|&i| from[i + 1] - from[i]).sum());
            keep.iter().for_each(|&i| out.extend_from_slice(&v.values()[from[i]..from[i + 1]]));
            Ok(out)
        }
        let mag = cut::<Float32Type>(&lists[0].0, "mag", &keep, &from)?;
        let mag_err = cut::<Float32Type>(&lists[1].0, "magerr", &keep, &from)?;
        let hmjd = cut::<Float64Type>(&lists[2].0, "hmjd", &keep, &from)?;
        let clrcoeff = cut::<Float32Type>(&lists[3].0, "clrcoeff", &keep, &from)?;
        let catflags = cut::<Int32Type>(&lists[4].0, "catflags", &keep, &from)?;
        let (ra, dec): (Vec<f64>, Vec<f64>) = keep.iter().map(|&i| (ra[i], dec[i])).unzip();
        let id: Vec<i64> = keep.iter().map(|&i| id[i]).collect();

        let n = mag.len();
        let (mut t, mut flux, mut flux_err, mut flag) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0; n]);
        let mut rest = (&mut t[..], &mut flux[..], &mut flux_err[..], &mut flag[..]);
        let mut stars = Vec::with_capacity(id.len());
        for w in offsets.windows(2) {
            let k = w[1] - w[0];
            let (a, b, c, d) = (rest.0.split_at_mut(k), rest.1.split_at_mut(k), rest.2.split_at_mut(k), rest.3.split_at_mut(k));
            stars.push((w[0], a.0, b.0, c.0, d.0));
            rest = (a.1, b.1, c.1, d.1);
        }
        stars.into_par_iter().zip(ra.par_iter().zip(&dec)).with_min_len(64).for_each(|((o, t, f, e, g), (&ra, &dec))| {
            let towards = sky::unit(ra, dec);
            for j in 0..t.len() {
                let (m, s) = (f64::from(mag[o + j]), f64::from(mag_err[o + j]));
                t[j] = time::heliocentric_to_tdb(hmjd[o + j], towards);
                f[j] = 10f64.powf(0.4 * (AB_UJY - m));
                e[j] = f[j] * s * (0.4 * std::f64::consts::LN_10);
                // The release notes call every point with a negative error bogus.
                g[j] = if catflags[o + j] == 0 && s > 0.0 && f[j].is_finite() && e[j].is_finite() { 0 } else { 16 };
            }
        });
        let sorted = offsets.par_windows(2).all(|w| t[w[0]..w[1]].is_sorted());
        ensure!(sorted, "the points of a star are not in order of time");
        Ok(File { tile, id, ra, dec, offsets, hmjd, time: t, flux, flux_err, flag, catflags, clrcoeff })
    }

    pub fn len(&self) -> usize {
        self.id.len()
    }
    pub fn is_empty(&self) -> bool {
        self.id.is_empty()
    }
    /// Leave out the stars with fewer points.
    pub fn keep(&mut self, min_points: usize) {
        let w: Vec<(usize, std::ops::Range<usize>)> = self.offsets.windows(2).map(|w| w[0]..w[1]).enumerate().filter(|(_, r)| r.len() >= min_points).collect();
        if w.len() == self.len() {
            return;
        }
        fn cut<T: Copy>(v: &mut Vec<T>, w: &[(usize, std::ops::Range<usize>)]) {
            let mut end = 0;
            for (_, r) in w {
                v.copy_within(r.clone(), end);
                end += r.len();
            }
            v.truncate(end);
        }
        [&mut self.hmjd, &mut self.time, &mut self.flux, &mut self.flux_err].into_iter().for_each(|v| cut(v, &w));
        cut(&mut self.flag, &w);
        cut(&mut self.catflags, &w);
        cut(&mut self.clrcoeff, &w);
        self.id = w.iter().map(|k| self.id[k.0]).collect();
        self.ra = w.iter().map(|k| self.ra[k.0]).collect();
        self.dec = w.iter().map(|k| self.dec[k.0]).collect();
        let mut end = 0;
        self.offsets = std::iter::once(0).chain(w.iter().map(|(_, r)| { end += r.len(); end })).collect();
    }

    fn good(&self, star: usize) -> impl Iterator<Item = usize> {
        (self.offsets[star]..self.offsets[star + 1]).filter(|&i| self.flag[i] == 0)
    }

    /// All stars of the file. `epoch` is the Julian year of the reference image that gave the positions, which the file does not say.
    pub fn sources(&self, epoch: f64) -> Result<RecordBatch> {
        let n = self.len();
        let level: Vec<(f64, f64, i32)> = (0..n)
            .into_par_iter()
            .map(|i| {
                let mut v: Vec<f64> = self.good(i).map(|k| self.flux[k]).collect();
                let k = v.len();
                let m = median(&mut v);
                v.iter_mut().for_each(|x| *x = (*x - m).abs());
                // Of the median, from the scatter that the star shows.
                (m, if k < 3 { f64::NAN } else { 1.2533 * 1.4826 * median(&mut v) / (k as f64).sqrt() }, k as i32)
            })
            .collect();
        Table::Sources.batch(vec![
            ("dataset", same(DR24, n)),
            ("band", same(self.tile.band(), n)),
            ("source_id", i64s(self.id.iter().copied())),
            ("healpix29", i64s(self.ra.iter().zip(&self.dec).map(|(&r, &d)| sky::healpix29(r, d)))),
            ("ra", f64s(self.ra.iter().copied())),
            ("dec", f64s(self.dec.iter().copied())),
            ("epoch", f64s(std::iter::repeat_n(epoch, n))),
            ("ref_flux", f64s(level.iter().map(|l| l.0))),
            ("ref_flux_err", f64s(level.iter().map(|l| l.1))),
            ("n_points", i32s(self.offsets.windows(2).map(|w| (w[1] - w[0]) as i32))),
            ("n_good", i32s(level.iter().map(|l| l.2))),
        ])
    }

    /// The light curves of the stars whose objectid is in the sorted list, or of all of them. ZTF's own flags and colour
    /// coefficients are kept in the extra columns `catflags` and `clrcoeff`.
    pub fn measurements(&self, only: Option<&[i64]>) -> Result<RecordBatch> {
        let stars: Vec<usize> = (0..self.len()).filter(|&i| only.is_none_or(|o| o.binary_search(&self.id[i]).is_ok())).collect();
        let points = || stars.iter().flat_map(|&i| self.offsets[i]..self.offsets[i + 1]);
        let n = points().count();
        let ids = stars.iter().flat_map(|&i| std::iter::repeat_n(self.id[i], self.offsets[i + 1] - self.offsets[i]));
        let pick = |v: &[f64]| f64s(points().map(|k| v[k]));
        Table::Measurements.batch(vec![
            ("dataset", same(DR24, n)),
            ("source_id", i64s(ids)),
            ("band", same(self.tile.band(), n)),
            ("time", pick(&self.time)),
            ("flux", pick(&self.flux)),
            ("flux_err", pick(&self.flux_err)),
            ("flag", i32s(points().map(|k| self.flag[k]))),
            ("catflags", i32s(points().map(|k| self.catflags[k]))),
            ("clrcoeff", Arc::new(points().map(|k| Some(self.clrcoeff[k])).collect::<Float32Array>())),
        ])
    }

    /// The images behind the light curves. ZTF lists only detections, so this is what tells a star that was
    /// too faint from one that nobody looked at. Give it a file read with every star, or it misses images and their depth.
    pub fn exposures(&self) -> Result<RecordBatch> {
        /// The images of one place are at least 30 s apart, and all stars of an image agree to 1 s.
        const GAP: f64 = 15.0 / 86400.0;
        ensure!(!self.is_empty(), "no stars");
        let mut seen: Vec<(f64, f32, bool)> = self
            .offsets
            .par_windows(2)
            .zip(self.ra.par_iter().zip(&self.dec))
            .flat_map_iter(|(w, (&ra, &dec))| {
                let towards = sky::unit(ra, dec);
                (w[0]..w[1]).map(move |k| {
                    let err = if self.flag[k] == 0 { self.flux_err[k] as f32 } else { f32::NAN };
                    (time::heliocentric_to_utc(self.hmjd[k], towards), err, self.catflags[k] & BAD_IMAGE != 0)
                })
            })
            .collect();
        seen.par_sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let groups: Vec<&[(f64, f32, bool)]> = seen.chunk_by(|a, b| b.0 - a.0 < GAP).collect();
        let corners = outline(&self.ra, &self.dec);
        let (ra, dec) = centre(&self.ra, &self.dec);
        let cells = sky::cover(&corners);
        ensure!(!cells.is_empty(), "too few stars to outline the field");
        let towards = sky::unit(ra, dec);
        // The median holds against the few points whose time was rounded the other way.
        let utc: Vec<f64> = groups.iter().map(|g| g[g.len() / 2].0).collect();
        // The smallest errors belong to the faintest stars, so five of them is about what could just be seen.
        let depth: Vec<f64> = groups
            .par_iter()
            .map(|g| {
                let mut e: Vec<f64> = g.iter().map(|s| f64::from(s.1)).filter(|e| *e > 0.0).collect();
                e.sort_unstable_by(f64::total_cmp);
                e.get(e.len() / 10).map_or(f64::NAN, |e| 5.0 * e)
            })
            .collect();
        let names: Vec<String> = utc.iter().map(|t| format!("{} at {t:.4}", self.tile)).collect();
        let n = groups.len();
        let observer: Vec<[f64; 3]> = utc.iter().map(|&t| time::earth(t)).collect();
        let axis = |k: usize| f64s(observer.iter().map(move |o| o[k]));
        let instrument = format!("ZTF c{:02} q{}", self.tile.ccd, self.tile.quadrant);
        Table::Exposures.batch(vec![
            ("exposure_id", i64s(names.iter().map(|s| id::exposure(DR24, s)))),
            ("dataset", same(DR24, n)),
            ("band", same(self.tile.band(), n)),
            ("name", strings(&names)),
            ("instrument", same(&instrument, n)),
            ("healpix29", i64s(std::iter::repeat_n(sky::healpix29(ra, dec), n))),
            ("ra", f64s(std::iter::repeat_n(ra, n))),
            ("dec", f64s(std::iter::repeat_n(dec, n))),
            ("time", f64s(utc.iter().map(|&t| time::utc_to_tdb(t, towards)))),
            ("mjd_utc", f64s(utc.iter().copied())),
            ("corners", column::f64_lists(std::iter::repeat_n(&corners[..], n))),
            ("cells", i64_lists(std::iter::repeat_n(&cells[..], n))),
            ("depth", f64s(depth)),
            ("used", column::bools(groups.iter().map(|g| 2 * g.iter().filter(|s| s.2).count() < g.len()))),
            ("obs_x", axis(0)),
            ("obs_y", axis(1)),
            ("obs_z", axis(2)),
            ("n_stars", i32s(groups.iter().map(|g| g.len() as i32))),
        ])
    }
}

pub fn bands() -> Result<RecordBatch> {
    Table::Bands.batch(vec![
        ("dataset", same(DR24, 3)),
        ("band", strings(BANDS.iter().map(|b| b.0))),
        // Magnitudes, so there is no factor to divide by.
        ("native_unit", same("mag(AB)", 3)),
        ("wavelength_nm", f64s(BANDS.iter().map(|b| b.2))),
        ("scale_error", f64s([SCALE_ERROR; 3])),
    ])
}

fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let (low, &mut hi, _) = v.select_nth_unstable_by(n / 2, f64::total_cmp);
    if n % 2 == 1 { hi } else { 0.5 * (hi + low.iter().copied().fold(f64::NEG_INFINITY, f64::max)) }
}

fn centre(ra: &[f64], dec: &[f64]) -> (f64, f64) {
    let s = ra.iter().zip(dec).fold([0.0; 3], |s, (&r, &d)| {
        let u = sky::unit(r, d);
        [s[0] + u[0], s[1] + u[1], s[2] + u[2]]
    });
    (s[1].atan2(s[0]).to_degrees().rem_euclid(360.0), s[2].atan2(s[0].hypot(s[1])).to_degrees())
}

/// Convex outline of the stars, as ra, dec, ra, dec...
fn outline(ra: &[f64], dec: &[f64]) -> Vec<f64> {
    let (r0, d0) = centre(ra, dec);
    let mut p: Vec<(f64, f64)> = ra.iter().zip(dec).map(|(&r, &d)| sky::offset(r0, d0, r, d)).collect();
    p.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let half = |points: &mut dyn Iterator<Item = &(f64, f64)>| {
        let mut h: Vec<(f64, f64)> = Vec::new();
        for &c in points {
            while let [.., a, b] = h[..] {
                if (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0) > 0.0 {
                    break;
                }
                h.pop();
            }
            h.push(c);
        }
        h.pop();
        h
    };
    let mut ring = half(&mut p.iter());
    ring.extend(half(&mut p.iter().rev()));
    ring.iter().flat_map(|&(e, n)| <[f64; 2]>::from(sky::moved(r0, d0, e, n))).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{Float32Builder, Float64Builder, Int8Array, Int16Array, Int32Builder, Int64Array, ListBuilder};

    /// A file as IRSA writes them: `points[star]` is (hmjd, mag, magerr, catflags).
    fn file(places: &[(f32, f32)], points: &[Vec<(f64, f32, f32, i32)>], field: i16) -> Bytes {
        let n = places.len();
        let (mut t, mut m, mut e, mut c, mut k) = (
            ListBuilder::new(Float64Builder::new()), ListBuilder::new(Float32Builder::new()), ListBuilder::new(Float32Builder::new()),
            ListBuilder::new(Float32Builder::new()), ListBuilder::new(Int32Builder::new()),
        );
        for p in points {
            for x in p {
                t.values().append_value(x.0);
                m.values().append_value(x.1);
                e.values().append_value(x.2);
                c.values().append_value(0.05);
                k.values().append_value(x.3);
            }
            t.append(true);
            m.append(true);
            e.append(true);
            c.append(true);
            k.append(true);
        }
        let b = RecordBatch::try_from_iter([
            ("objectid", Arc::new(Int64Array::from_iter_values((0..n as i64).map(|i| 600_201_100_000_000 + i))) as ArrayRef),
            ("filterid", Arc::new(Int8Array::from(vec![2; n]))),
            ("fieldid", Arc::new(Int16Array::from(vec![field; n]))),
            ("rcid", Arc::new(Int8Array::from(vec![0; n]))),
            ("objra", Arc::new(Float32Array::from_iter_values(places.iter().map(|p| p.0)))),
            ("objdec", Arc::new(Float32Array::from_iter_values(places.iter().map(|p| p.1)))),
            ("hmjd", Arc::new(t.finish())),
            ("mag", Arc::new(m.finish())),
            ("magerr", Arc::new(e.finish())),
            ("clrcoeff", Arc::new(c.finish())),
            ("catflags", Arc::new(k.finish())),
        ])
        .unwrap();
        let mut w = parquet::arrow::ArrowWriter::try_new(Vec::new(), b.schema(), None).unwrap();
        w.write(&b).unwrap();
        w.into_inner().unwrap().into()
    }

    const NAME: &str = "ztf_000600_zr_c01_q1_dr24.parquet";

    #[test]
    fn names() {
        let t: Tile = NAME.parse().unwrap();
        assert_eq!((t.file_name().as_str(), t.to_string().as_str()), (NAME, "f000600-c01-q1-r"));
        assert!(t.url().ends_with("lc_dr24/0/field000600/ztf_000600_zr_c01_q1_dr24.parquet"));
        assert!(Tile::new(1596, 9, 2, "g").unwrap().url().contains("/1/field001596/"));
        assert!("ztf_000600_zr_c17_q1_dr24.parquet".parse::<Tile>().is_err() && "x.parquet".parse::<Tile>().is_err());
    }

    #[test]
    fn reads_a_file() {
        let places = [(4.1f32, 24.1f32), (4.9, 24.1), (4.9, 23.3), (4.1, 23.3), (4.5, 23.7)];
        // Two images a minute apart as seen from the Earth, and a third at night's end that clouds spoilt.
        let utc = [58271.94338, 58271.94408, 58272.1];
        let row = |i: usize, use_: &[usize]| -> Vec<(f64, f32, f32, i32)> {
            let towards = sky::unit(f64::from(places[i].0), f64::from(places[i].1));
            use_.iter()
                .map(|&k| {
                    let delay = time::utc_to_heliocentric(utc[k], towards);
                    ((delay * 1e5).round() / 1e5, 16.4, if i == 1 && k == 0 { -1.0 } else { 0.02 }, if k == 2 { 1 << 15 } else { 0 })
                })
                .collect()
        };
        let points = vec![row(0, &[0, 1, 2]), row(1, &[0, 1, 2]), row(2, &[0, 1, 2]), row(3, &[0, 1, 2]), row(4, &[1])];
        let data = file(&places, &points, 600);
        let tile: Tile = NAME.parse().unwrap();
        let f = File::read(tile, data.clone(), 0).unwrap();
        assert_eq!((f.len(), f.time.len()), (5, 13));
        // AB magnitude 16.4 is 1000 microjansky.
        assert!((f.flux[0] - 1000.0).abs() < 1e-3 && (f.flux_err[0] - 18.42).abs() < 0.01);
        assert_eq!(f.flag[..6], [0, 0, 16, 16, 0, 16]);

        let m = f.measurements(Some(&[f.id[1], f.id[4]])).unwrap();
        assert_eq!(m.num_rows(), 4);
        assert_eq!(column::flags(&m, "catflags").unwrap(), [0, 0, 1 << 15, 0]);
        let s = f.sources(2018.5).unwrap();
        assert_eq!(column::flags(&s, "n_good").unwrap(), [2, 1, 2, 2, 1]);

        let x = f.exposures().unwrap();
        assert_eq!(x.num_rows(), 3);
        assert_eq!(column::flags(&x, "n_stars").unwrap(), [4, 5, 4]);
        assert_eq!(column::truths(&x, "used").unwrap(), [true, true, false]);
        for (a, b) in column::numbers(&x, "mjd_utc").unwrap().iter().zip(utc) {
            assert!((a - b).abs() < 1.1e-5, "{a} {b}");
        }
        let corners = &column::f64_rows(&x, "corners").unwrap()[0];
        assert_eq!(corners.len(), 8);
        assert!(sky::inside(corners, 4.5, 23.7) && !sky::inside(corners, 4.5, 24.3));

        let (mut a, b) = (f, File::read(tile, data, 2).unwrap());
        a.keep(2);
        assert_eq!((a.len(), &a.offsets, &a.id, &a.time, &a.flag, &a.dec), (4, &b.offsets, &b.id, &b.time, &b.flag, &b.dec));
        // A file that holds another field than its name says.
        assert!(File::read(tile, file(&places, &points, 601), 0).is_err());
    }
}
