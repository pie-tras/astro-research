//! Follow one field and detector while its images appear: fetch what is new, measure it, delete it.
//!
//! ```text
//! OUT/reference/       the phase model, built once from the first images
//! OUT/batches/00000/   one `subtract` run for each group of new images
//! OUT/other.txt        images looked at and left out, because they point elsewhere
//! ```
//!
//! A batch gets its final name only when it is complete, and the images in the batches are the record of what was
//! measured. So a run that was stopped continues where it was. [`join`] makes one set of light curves of all batches.

use crate::frame::RomanMeta;
use crate::output::{self, TableWriter, f64s, i32s, i64s};
use crate::pipeline::flux_schema;
use crate::streaming::{self, BuildRefConfig, PhotMode, RefModelMeta, SubtractConfig};
use crate::{fetch, wcs};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, UInt32Array};
use arrow::compute;
use arrow::datatypes::{Float64Type, Int32Type, Int64Type};
use arrow::record_batch::RecordBatch;
use parquet::arrow::arrow_reader::{ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder};
use std::collections::HashSet;
use std::io::{BufReader, Read, Write};
use std::path::{Path, PathBuf};

pub struct FollowConfig {
    pub program: String,
    /// Start of the file names, to keep the listing short.
    pub prefix: String,
    pub detector: String,
    pub filter: String,
    /// A position on the detector, RA and Dec. Chooses the field.
    pub near: (f64, f64),
    pub out: PathBuf,
    /// Images to wait for before the reference is built from them.
    pub ref_images: usize,
    /// Images to fetch and measure at a time.
    pub batch: usize,
    /// Stop after this many images in this run.
    pub limit: usize,
    /// Most stationary events to save from each batch, with their cutouts.
    pub max_events: usize,
}

/// Fewer new images wait for the next run. `subtract` takes its errors from the scatter in the batch: with 5 images some
/// came out a third too small, with 10 all but 1% were within about 10% of those from 35 images.
const FEWEST: usize = 10;
/// Headers to fetch before writing down what they showed.
const HEADERS: usize = 500;
/// Files that `join` reads side by side. More batches than that are joined in several rounds.
const SIDE_BY_SIDE: usize = 64;
/// An image is of the field if its middle lies this close to the position asked for, pixels.
const REACH: f64 = 2000.0;

fn file(key: &str) -> &str {
    key.rsplit('/').next().unwrap_or(key)
}

/// Finished batches in order.
fn batches(out: &Path) -> Result<Vec<PathBuf>> {
    let dir = out.join("batches");
    if !dir.exists() {
        return Ok(Vec::new());
    }
    let mut v: Vec<PathBuf> = std::fs::read_dir(&dir)?.map(|e| e.map(|e| e.path())).collect::<Result<_, _>>()?;
    v.retain(|p| p.is_dir() && p.file_name().is_some_and(|n| n.to_string_lossy().bytes().all(|b| b.is_ascii_digit())));
    v.sort();
    Ok(v)
}

fn read(path: &Path) -> Result<ParquetRecordBatchReaderBuilder<std::fs::File>> {
    let f = std::fs::File::open(path).with_context(|| path.display().to_string())?;
    ParquetRecordBatchReaderBuilder::try_new(f).with_context(|| path.display().to_string())
}

fn whole(path: &Path) -> Result<RecordBatch> {
    let r = read(path)?;
    let schema = r.schema().clone();
    Ok(compute::concat_batches(&schema, &r.build()?.collect::<Result<Vec<_>, _>>()?)?)
}

fn column<'a>(b: &'a RecordBatch, name: &str) -> Result<&'a ArrayRef> {
    b.column_by_name(name).with_context(|| format!("no column {name}"))
}

fn measured(out: &Path) -> Result<HashSet<String>> {
    let mut names = HashSet::new();
    for b in batches(out)? {
        names.extend(column(&whole(&b.join("images.parquet"))?, "name")?.as_string::<i32>().iter().flatten().map(String::from));
    }
    Ok(names)
}

fn middle(m: &RomanMeta) -> (f64, f64) {
    m.wcs.to_world(m.nx as f64 / 2.0, m.ny as f64 / 2.0)
}

/// From the middle of an image to a position, pixels.
fn distance(m: &RomanMeta, near: (f64, f64)) -> f64 {
    let (ra, dec) = middle(m);
    let (x, y) = wcs::project(ra, dec, [near.0, near.1]);
    if x.is_finite() { x.hypot(y) * 3600.0 / 0.11 } else { f64::INFINITY }
}

fn same(a: &Path, b: &Path) -> Result<bool> {
    let (a, b) = (std::fs::File::open(a)?, std::fs::File::open(b)?);
    if a.metadata()?.len() != b.metadata()?.len() {
        return Ok(false);
    }
    let (mut a, mut b) = (BufReader::with_capacity(1 << 20, a).bytes(), BufReader::with_capacity(1 << 20, b).bytes());
    loop {
        match (a.next().transpose()?, b.next().transpose()?) {
            (None, None) => return Ok(true),
            (x, y) if x != y => return Ok(false),
            _ => {}
        }
    }
}

/// Make `copy` another name of `original` if their contents are equal. Without hard links, the copy stays.
fn share(original: &Path, copy: &Path) -> Result<()> {
    if same(original, copy)? {
        let link = copy.with_extension("link");
        if std::fs::hard_link(original, &link).is_ok() {
            std::fs::rename(&link, copy)?;
        }
    }
    Ok(())
}

/// Look once for new images and measure them. Returns how many were measured.
pub fn follow(c: &FollowConfig) -> Result<usize> {
    ensure!(c.batch >= FEWEST && c.ref_images >= FEWEST, "a batch and the reference need at least {FEWEST} images");
    std::fs::create_dir_all(c.out.join("batches"))?;
    let other = c.out.join("other.txt");
    let mut known = measured(&c.out)?;
    // What points elsewhere depends on the position asked for, so that comes first in the file.
    let place = format!("# not near {} {}", c.near.0, c.near.1);
    let list = std::fs::read_to_string(&other).unwrap_or_default();
    if list.lines().next() == Some(&place) {
        known.extend(list.lines().skip(1).map(String::from));
    } else {
        std::fs::write(&other, format!("{place}\n"))?;
    }
    let mut keys = fetch::roman_keys(&c.program, &c.prefix, &c.detector, &c.filter)?;
    let listed = keys.len();
    keys.retain(|k| !known.contains(file(k)));
    eprintln!("{listed} images in the archive, {} not seen before", keys.len());

    let model_path = c.out.join("reference/model.json");
    let load = || -> Result<Option<RefModelMeta>> {
        if !model_path.exists() {
            return Ok(None);
        }
        Ok(Some(serde_json::from_str(&std::fs::read_to_string(&model_path)?)?))
    };
    let mut model = load()?;
    let leave_out = |names: &[&str]| -> Result<()> {
        let mut f = std::fs::File::options().append(true).open(&other)?;
        Ok(f.write_all(names.iter().map(|n| format!("{n}\n")).collect::<String>().as_bytes())?)
    };
    let (mut new, mut others, mut nearest): (Vec<(&String, RomanMeta)>, usize, Option<RomanMeta>) = (Vec::new(), 0, None);
    for some in keys.chunks(HEADERS) {
        let (far, here): (Vec<_>, Vec<_>) = some.iter().zip(fetch::roman_headers(some)?).partition(|(_, m)| distance(m, c.near) > REACH);
        // Written down at once, so that a lost connection does not cost what was already looked at.
        leave_out(&far.iter().map(|(k, _)| file(k)).collect::<Vec<_>>())?;
        others += far.len();
        new.extend(here);
        nearest = far.into_iter().map(|f| f.1).chain(nearest).min_by(|a, b| distance(a, c.near).total_cmp(&distance(b, c.near)));
    }
    if new.is_empty() && let Some(m) = &nearest {
        let (ra, dec) = middle(m);
        eprintln!("the nearest of the other fields has its middle at --near {ra:.3},{dec:.3}");
    }
    new.sort_by(|a, b| a.1.mjd_utc.total_cmp(&b.1.mjd_utc));
    eprintln!("{} new images of this field, {} of others", new.len(), others);

    // Leftovers of a run that was stopped.
    let images = c.out.join("images.tmp");
    let clear = || if images.exists() { std::fs::remove_dir_all(&images) } else { Ok(()) };
    clear()?;
    if model.is_none() {
        let fits = streaming::one_pointing(&new.iter().map(|n| n.1.clone()).collect::<Vec<_>>());
        let keys: Vec<&str> = new.iter().zip(&fits).filter(|f| *f.1).map(|n| n.0.0.as_str()).collect();
        if keys.len() < c.ref_images {
            eprintln!("waiting for {} images to build the reference, {} line up so far", c.ref_images, keys.len());
            return Ok(0);
        }
        let keys = &keys[..c.ref_images];
        let inputs = fetch::roman_files(keys, &images)?;
        let part = c.out.join("reference.tmp");
        if part.exists() {
            std::fs::remove_dir_all(&part)?;
        }
        streaming::build_ref(&BuildRefConfig {
            inputs,
            out: part.clone(),
            work: None,
            max_ref_images: 0,
            degree: None,
            radii: None,
            star_threshold: 30.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })?;
        std::fs::rename(&part, c.out.join("reference"))?;
        model = load()?;
    }
    let model = model.context("the reference was not saved")?;
    let (fits, rest): (Vec<_>, Vec<_>) = new.into_iter().partition(|(_, m)| model.covers(m));
    leave_out(&rest.iter().map(|(k, _)| file(k)).collect::<Vec<_>>())?;
    if !rest.is_empty() {
        eprintln!("{} images left out, they point too far from the reference", rest.len());
    }

    let mut done = 0;
    let keys: Vec<&str> = fits.iter().map(|n| n.0.as_str()).take(c.limit).collect();
    let free = batches(&c.out)?.last().and_then(|b| b.file_name()?.to_str()?.parse::<usize>().ok()).map_or(0, |n| n + 1);
    for (next, group) in (free..).zip(keys.chunks(c.batch)) {
        if group.len() < FEWEST {
            eprintln!("{} new images wait for the next run, {FEWEST} are needed", group.len());
            break;
        }
        // The images of the reference may still be there; those are not fetched again.
        let inputs = fetch::roman_files(group, &images)?;
        let part = c.out.join("batches/new.tmp");
        if part.exists() {
            std::fs::remove_dir_all(&part)?;
        }
        streaming::subtract(&SubtractConfig {
            dataset: format!("Roman {} {}", c.program, c.detector),
            inputs: inputs.clone(),
            ref_model: c.out.join("reference"),
            out: part.clone(),
            work: None,
            batch_size: None,
            threshold: 5.5,
            min_detections: 3,
            rate: None,
            max_events: Some(c.max_events),
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })?;
        // These are the same for every batch, and over a season their copies would take more room than the light curves.
        share(&c.out.join("reference/reference.fits"), &part.join("reference.fits"))?;
        if let Some(first) = batches(&c.out)?.first() {
            share(&first.join("sources.parquet"), &part.join("sources.parquet"))?;
        }
        std::fs::rename(&part, c.out.join(format!("batches/{next:05}")))?;
        done += group.len();
        for f in &inputs {
            std::fs::remove_file(f)?;
        }
        eprintln!("{done} of {} new images measured", keys.len());
    }
    clear()?;
    Ok(done)
}

/// Rows of one batch's light curves, star by star.
struct Curves {
    reader: ParquetRecordBatchReader,
    rows: Option<RecordBatch>,
    at: usize,
    /// Images in the batch.
    n: usize,
}

impl Curves {
    /// Read the next star: for each image flux, error and flag. Returns the star's id, or nothing at the end.
    fn star(&mut self, out: &mut Vec<(f64, f64, i32)>) -> Result<Option<i64>> {
        let mut id = None;
        for _ in 0..self.n {
            while self.rows.as_ref().is_none_or(|r| self.at == r.num_rows()) {
                self.rows = self.reader.next().transpose()?;
                self.at = 0;
                if self.rows.is_none() {
                    break;
                }
            }
            let Some(r) = &self.rows else {
                ensure!(id.is_none(), "a light curve is cut short");
                return Ok(None);
            };
            let here = column(r, "source_id")?.as_primitive::<Int64Type>().value(self.at);
            ensure!(*id.get_or_insert(here) == here, "star {here} does not have one row for each image");
            let val = |name: &str| -> Result<f64> {
                let a = column(r, name)?.as_primitive::<Float64Type>();
                Ok(if a.is_valid(self.at) { a.value(self.at) } else { f64::NAN })
            };
            out.push((val("g_flux")?, val("g_flux_error")?, column(r, "flag")?.as_primitive::<Int32Type>().value(self.at)));
            self.at += 1;
        }
        Ok(id)
    }
}

/// Join all batches of a followed field into `flux.parquet`, `images.parquet` and `sources.parquet` in `dir`, as `run`
/// would have written them. Returns the number of stars and images.
pub fn join(dir: &Path) -> Result<(usize, usize)> {
    let parts = batches(dir)?;
    ensure!(!parts.is_empty(), "{} has no finished batches", dir.display());
    let tables: Vec<RecordBatch> = parts.iter().map(|p| whole(&p.join("images.parquet"))).collect::<Result<_>>()?;
    let images = compute::concat_batches(&tables[0].schema(), &tables)?;
    let m = images.num_rows();
    let times = column(&images, "time")?.as_primitive::<Float64Type>().values().to_vec();
    let mut order: Vec<usize> = (0..m).collect();
    let names = column(&images, "name")?.as_string::<i32>();
    order.sort_by(|&a, &b| times[a].total_cmp(&times[b]).then_with(|| names.value(a).cmp(names.value(b))));
    let take = UInt32Array::from_iter_values(order.iter().map(|&i| i as u32));
    let columns: Vec<(&str, ArrayRef)> = images
        .schema_ref()
        .fields()
        .iter()
        .zip(images.columns())
        .map(|(f, c)| Ok((f.name().as_str(), if f.name() == "epoch" { i32s(0..m as i32) } else { compute::take(c, &take, None)? })))
        .collect::<Result<_>>()?;
    let first = read(&parts[0].join("images.parquet"))?;
    let meta: Vec<(&str, String)> = first
        .metadata()
        .file_metadata()
        .key_value_metadata()
        .into_iter()
        .flatten()
        .filter(|k| !k.key.starts_with("ARROW"))
        .filter_map(|k| Some((k.key.as_str(), k.value.clone()?)))
        .collect();

    // Rounds of joining, until few enough files are left to be read side by side.
    let scratch = crate::pipeline::TempDir::create(dir, "join")?;
    let mut files: Vec<(PathBuf, usize)> = parts.iter().zip(&tables).map(|(p, t)| (p.join("flux.parquet"), t.num_rows())).collect();
    let mut round = 0;
    while files.len() > SIDE_BY_SIDE {
        let (mut next, mut first) = (Vec::new(), 0);
        for (i, some) in files.chunks(SIDE_BY_SIDE).enumerate() {
            let n = some.iter().map(|f| f.1).sum::<usize>();
            let out = scratch.path().join(format!("{round}-{i}.parquet"));
            merge(some, &times[first..first + n], &(0..n).collect::<Vec<_>>(), &meta, &out)?;
            next.push((out, n));
            first += n;
        }
        if round > 0 {
            files.iter().try_for_each(|f| std::fs::remove_file(&f.0))?;
        }
        (files, round) = (next, round + 1);
    }
    let at = |n: &str| scratch.path().join(n);
    let stars = merge(&files, &times, &order, &meta, &at("flux.parquet"))?;
    std::fs::copy(parts[0].join("sources.parquet"), at("sources.parquet"))?;
    output::table(&at("images.parquet"), &meta, columns)?;
    for n in ["sources.parquet", "images.parquet", "flux.parquet"] {
        std::fs::rename(at(n), dir.join(n))?;
    }
    Ok((stars, m))
}

/// Put the light curves of several files side by side, each given with its number of images. `times` holds the images of
/// one file after the other, and `order` the order to write them in. Returns the number of stars.
fn merge(files: &[(PathBuf, usize)], times: &[f64], order: &[usize], meta: &[(&str, String)], out: &Path) -> Result<usize> {
    let m = times.len();
    let mut curves: Vec<Curves> = files
        .iter()
        .map(|(p, n)| Ok(Curves { reader: read(p)?.with_batch_size(8192).build()?, rows: None, at: 0, n: *n }))
        .collect::<Result<_>>()?;
    let mut w = TableWriter::create(out, meta, flux_schema())?;
    let (mut ids, mut rows, mut star) = (Vec::new(), Vec::new(), Vec::with_capacity(m));
    let mut stars = 0;
    loop {
        star.clear();
        let mut id = None;
        for (i, c) in curves.iter_mut().enumerate() {
            let got = c.star(&mut star)?;
            ensure!(i == 0 || got == id, "{} has other stars than the first batch", files[i].0.display());
            id = got;
        }
        if let Some(id) = id {
            ids.push(id);
            rows.extend(order.iter().map(|&i| star[i]));
            stars += 1;
        }
        if !ids.is_empty() && (id.is_none() || rows.len() >= output::ROW_GROUP_ROWS) {
            w.write(vec![
                i64s(ids.iter().flat_map(|&i| std::iter::repeat_n(i, m))),
                i32s((0..ids.len()).flat_map(|_| 0..m as i32)),
                f64s((0..ids.len()).flat_map(|_| order.iter().map(|&i| times[i]))),
                f64s(rows.iter().map(|r| r.0)),
                f64s(rows.iter().map(|r| r.1)),
                i32s(rows.iter().map(|r| r.2)),
            ])?;
            ids.clear();
            rows.clear();
        }
        if id.is_none() {
            break;
        }
    }
    w.finish()?;
    Ok(stars)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn batch(dir: &Path, name: &str, times: &[f64], stars: &[i64]) {
        let d = dir.join("batches").join(name);
        std::fs::create_dir_all(&d).unwrap();
        let meta = [("format_version", "1".to_string())];
        let n = times.len();
        let names = times.iter().map(|t| Some(format!("image{t}")));
        output::table(&d.join("images.parquet"), &meta, vec![("epoch", i32s(0..n as i32)), ("name", output::strings(names)), ("time", f64s(times.iter().copied()))]).unwrap();
        output::table(&d.join("sources.parquet"), &meta, vec![("source_id", i64s(stars.iter().copied()))]).unwrap();
        let all = || stars.iter().flat_map(|&s| (0..n).map(move |e| (s, e)));
        let mut w = TableWriter::create(&d.join("flux.parquet"), &meta, flux_schema()).unwrap();
        w.write(vec![
            i64s(all().map(|r| r.0)),
            i32s(all().map(|r| r.1 as i32)),
            f64s(all().map(|r| times[r.1])),
            f64s(all().map(|r| if times[r.1] == 4.0 { f64::NAN } else { r.0 as f64 + times[r.1] / 10.0 })),
            f64s(all().map(|_| 0.1)),
            i32s(all().map(|r| i32::from(times[r.1] == 4.0))),
        ])
        .unwrap();
        w.finish().unwrap();
    }

    #[test]
    fn joins_batches_in_time_order() {
        let dir = std::env::temp_dir().join(format!("diffphot-join-{}", std::process::id()));
        batch(&dir, "00000", &[1.0, 2.0, 5.0], &[7, 3]);
        batch(&dir, "00001", &[3.0, 4.0], &[7, 3]);
        // Left by a run that was stopped.
        std::fs::create_dir_all(dir.join("batches/new.tmp")).unwrap();
        assert_eq!(join(&dir).unwrap(), (2, 5));
        let f = whole(&dir.join("flux.parquet")).unwrap();
        let col = |n: &str| column(&f, n).unwrap().clone();
        assert_eq!(col("source_id").as_primitive::<Int64Type>().values().to_vec(), [7, 7, 7, 7, 7, 3, 3, 3, 3, 3]);
        let (time, flux) = (col("g_obs_time"), col("g_flux"));
        for i in 0..10 {
            let t = (i % 5 + 1) as f64;
            assert_eq!(time.as_primitive::<Float64Type>().value(i), t);
            assert_eq!(flux.is_null(i), t == 4.0);
            if t != 4.0 {
                assert_eq!(flux.as_primitive::<Float64Type>().value(i), if i < 5 { 7.0 } else { 3.0 } + t / 10.0);
            }
        }
        assert_eq!(measured(&dir).unwrap().len(), 5);
        // More batches than are read side by side.
        for i in 0..SIDE_BY_SIDE {
            batch(&dir, &format!("1{i:04}"), &[100.0 - i as f64], &[7, 3]);
        }
        let n = 5 + SIDE_BY_SIDE;
        assert_eq!(join(&dir).unwrap(), (2, n));
        let f = whole(&dir.join("flux.parquet")).unwrap();
        let (time, flux) = (column(&f, "g_obs_time").unwrap().as_primitive::<Float64Type>(), column(&f, "g_flux").unwrap().as_primitive::<Float64Type>());
        for i in 0..2 * n {
            let t = time.value(i);
            assert!(i % n == 0 || t > time.value(i - 1));
            assert!(t == 4.0 || flux.value(i) == if i < n { 7.0 } else { 3.0 } + t / 10.0);
        }
        assert!(std::fs::read_dir(&dir).unwrap().all(|e| !e.unwrap().file_name().to_string_lossy().starts_with("join")));
        // Batches measured against another reference cannot be joined.
        batch(&dir, "00002", &[6.0], &[7, 4]);
        assert!(join(&dir).is_err());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
