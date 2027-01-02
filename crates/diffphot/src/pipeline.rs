//! From image files to the run directory: subtract, find, measure, save.

use crate::align::{self, Offset};
use crate::aperture::{self, Phot, Radii};
use crate::detect::{self, Detection};
use crate::events::{self, Hit, Track};
use crate::fits::{self, Image};
use crate::frame::{self, Frame};
use crate::output::{self, ROW_GROUP_ROWS, TableWriter, bools, f64s, i32_opt, i32s, i64_opt, i64s, strings};
use crate::wcs::{Tan, Wcs};
use crate::{kernel, phase, resample, vet};
use anyhow::{Context, Result, bail, ensure};
use arrow::datatypes::DataType;
use half::f16;
use half::slice::HalfFloatSliceExt;
use memmap2::MmapMut;
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

/// Largest static cutout side in pixels before switching a moving track to epoch-centered per-plane stamps.
pub(crate) const MAX_STATIC_CUTOUT_SIDE: usize = 128;

/// RAII temporary directory removed automatically on scope exit, error, or panic.
pub struct TempDir(PathBuf);

impl TempDir {
    pub fn create(base: &Path, tag: &str) -> Result<TempDir> {
        static SEQ: AtomicU64 = AtomicU64::new(0);
        let seq = SEQ.fetch_add(1, Ordering::Relaxed);
        let path = base.join(format!("{tag}-{}-{seq}", std::process::id()));
        std::fs::create_dir_all(&path).with_context(|| path.display().to_string())?;
        Ok(TempDir(path))
    }

    pub fn path(&self) -> &Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[derive(Debug, Clone)]
pub struct Config {
    pub dataset: String,
    pub inputs: Vec<PathBuf>,
    /// Reference image for ground-based data. Roman images make their own.
    pub reference: Option<PathBuf>,
    /// Part of the reference to use: RA, Dec, and width in pixels.
    pub region: Option<(f64, f64, usize)>,
    pub out: PathBuf,
    pub work: PathBuf,
    pub degree: Option<usize>,
    pub radii: Option<Radii>,
    pub threshold: f64,
    pub star_threshold: f64,
    pub max_stars: usize,
    pub max_events: usize,
    pub min_detections: usize,
    /// Speeds of moving objects to look for, pixels per hour.
    pub rate: Option<(f64, f64)>,
    pub save_frames: bool,
    /// Optional maximum median opposite-sign residual share allowed for fixed events.
    pub max_opposite_share: Option<f64>,
    /// Artificial stars to add to the images, to test what the pipeline recovers.
    pub inject: Vec<Fake>,
}

/// An artificial star: sky position, flux in microjansky, and the UTC MJD range in which it shines.
#[derive(Debug, Clone, Copy)]
pub struct Fake {
    pub ra: f64,
    pub dec: f64,
    pub flux: f64,
    pub start: f64,
    pub end: f64,
}

/// Add Gaussian stars, integrated over each pixel, before anything else touches the image.
pub(crate) fn inject(f: &mut Frame, fakes: &[Fake], fwhm: f64) {
    let (nx, ny) = (f.image.nx, f.image.ny);
    for s in fakes.iter().filter(|s| (s.start..=s.end).contains(&f.mjd_utc)) {
        let Some((x, y)) = f.wcs.to_pixel(s.ra, s.dec, (nx as f64 / 2.0, ny as f64 / 2.0)) else { continue };
        stamp(x, y, fwhm, s.flux / f.ujy, (nx, ny), |i, v| f.image.data[i] += v);
    }
}

/// Add artificial stars to an image whose pixels are `shift` away from the reference grid, where its stars really are.
/// The header's position would put them off by its error.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fakes_on_grid(fakes: &[Fake], wcs: &Wcs, mjd_utc: f64, shift: (i32, i32), offset: &Offset, fwhm: f64, ujy: f64, (nx, ny): (usize, usize), mut add: impl FnMut(usize, f32)) {
    for s in fakes.iter().filter(|s| (s.start..=s.end).contains(&mjd_utc)) {
        let Some((x, y)) = wcs.to_pixel(s.ra, s.dec, (nx as f64 / 2.0, ny as f64 / 2.0)) else { continue };
        let (x, y) = offset.place(x, y);
        stamp(x + shift.0 as f64, y + shift.1 as f64, fwhm, s.flux / ujy, (nx, ny), &mut add);
    }
}

/// The light of a round star in each pixel near it.
fn stamp(x: f64, y: f64, fwhm: f64, flux: f64, (nx, ny): (usize, usize), mut add: impl FnMut(usize, f32)) {
    let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
    let share = |p: i64, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
    let r = (3.0 * fwhm).ceil() as i64;
    for j in (y as i64 - r).max(0)..=(y as i64 + r).min(ny as i64 - 1) {
        for i in (x as i64 - r).max(0)..=(x as i64 + r).min(nx as i64 - 1) {
            add(j as usize * nx + i as usize, (flux * share(i, x) * share(j, y)) as f32);
        }
    }
}

/// Phase fit for one tile, with the offsets that the images have there.
pub(crate) fn tile_fit(offsets: &[Offset], degree: usize, (x0, y0, w, h): (usize, usize, usize, usize)) -> phase::Fit {
    let (x, y) = (x0 as f64 + w as f64 / 2.0, y0 as f64 + h as f64 / 2.0);
    phase::Fit::new(&offsets.iter().map(|o| o.at(x, y)).collect::<Vec<_>>(), degree)
}

/// Phase fits for scattered pixels, one for each cell of `CELL` pixels.
pub(crate) struct CellFits(std::collections::HashMap<(usize, usize), phase::Fit>);

const CELL: usize = 128;

impl CellFits {
    /// `pixels` are (y, x).
    pub(crate) fn new(offsets: &[Offset], degree: usize, pixels: impl Iterator<Item = (usize, usize)>) -> CellFits {
        let cells: std::collections::HashSet<(usize, usize)> = pixels.map(|(y, x)| (y / CELL, x / CELL)).collect();
        CellFits(cells.into_iter().map(|(j, i)| ((j, i), tile_fit(offsets, degree, (i * CELL, j * CELL, CELL, CELL)))).collect())
    }

    pub(crate) fn at(&self, y: usize, x: usize) -> &phase::Fit {
        &self.0[&(y / CELL, x / CELL)]
    }
}

/// A scratch plane on disk, mapped into memory. Half precision halves the disk traffic, which limits the speed; its
/// rounding is at most 1/2000 of a pixel's value, well under the noise of these images.
pub(crate) struct Plane(MmapMut);

impl Plane {
    pub(crate) fn save(path: &Path, data: &[f32]) -> Result<Plane> {
        let mut half = vec![f16::ZERO; data.len()];
        half.par_chunks_mut(1 << 16).zip(data.par_chunks(1 << 16)).for_each(|(h, d)| h.convert_from_f32_slice(d));
        // SAFETY: f16 is two plain bytes.
        let bytes = unsafe { std::slice::from_raw_parts(half.as_ptr().cast::<u8>(), std::mem::size_of_val(&half[..])) };
        std::fs::write(path, bytes).with_context(|| path.display().to_string())?;
        Plane::open(path)
    }
    pub(crate) fn open(path: &Path) -> Result<Plane> {
        let f = std::fs::File::open(path).with_context(|| path.display().to_string())?;
        // SAFETY: the scratch files belong to this process, which does not change them once they are read. The map is
        // private: writing to it copies the page in memory.
        Ok(Plane(unsafe { memmap2::MmapOptions::new().map_copy(&f)? }))
    }
    pub(crate) fn half(&self) -> &[f16] {
        // SAFETY: a mapping is page-aligned and any bit pattern is a valid f16.
        let (a, v, b) = unsafe { self.0.align_to::<f16>() };
        assert!(a.is_empty() && b.is_empty());
        v
    }
    pub(crate) fn set(&mut self, i: usize, v: f32) {
        self.0[2 * i..2 * i + 2].copy_from_slice(&f16::from_f32(v).to_bits().to_ne_bytes());
    }
    pub(crate) fn add(&mut self, i: usize, v: f32) {
        let old = self.half()[i].to_f32();
        self.set(i, old + v);
    }
    pub(crate) fn full(&self) -> Vec<f32> {
        let h = self.half();
        let mut out = vec![0f32; h.len()];
        out.par_chunks_mut(1 << 16).zip(h.par_chunks(1 << 16)).for_each(|(o, h)| h.convert_to_f32_slice(o));
        out
    }
}

/// Writable `f16` planes that threads fill in disjoint tiles or rows.
pub(crate) struct Shared(*mut f16, usize);
// SAFETY: callers only access disjoint ranges concurrently.
unsafe impl Sync for Shared {}
impl Shared {
    /// SAFETY: no two live slices may overlap.
    #[allow(clippy::mut_from_ref)]
    unsafe fn tile_row(&self, y: usize, x0: usize, w: usize, nx: usize) -> &mut [f16] {
        assert!(y * nx + x0 + w <= self.1);
        unsafe { std::slice::from_raw_parts_mut(self.0.add(y * nx + x0), w) }
    }
}

/// Writable `f32` planes that threads fill in disjoint tiles.
pub(crate) struct SharedF32(pub(crate) *mut f32, pub(crate) usize);
// SAFETY: callers only access disjoint ranges concurrently.
unsafe impl Sync for SharedF32 {}
impl SharedF32 {
    /// SAFETY: no two live slices may overlap.
    #[allow(clippy::mut_from_ref)]
    pub(crate) unsafe fn slice(&self, off: usize, len: usize) -> &mut [f32] {
        assert!(off + len <= self.1);
        unsafe { std::slice::from_raw_parts_mut(self.0.add(off), len) }
    }
}

/// Choose cache-friendly 2-D tile dimensions `(tx, ty)` so each thread's `3 * tx * ty * n` scratch stays ~4 MiB.
pub(crate) fn tile_shape(nx: usize, ny: usize, n: usize) -> (usize, usize) {
    let max_px = (4 * 1024 * 1024 / (12 * n.max(1))).clamp(64, 8192);
    let ty0 = 32usize.min(ny).max(1);
    let tx = (max_px / ty0).clamp(16, 256);
    let tx = (tx / 16 * 16).max(16).min(nx).max(1);
    let ty = (max_px / tx).clamp(1, 32).min(ny).max(1);
    (tx, ty)
}

/// Disjoint `(x0, y0, tw, th)` rectangles covering `nx x ny`.
pub(crate) fn tiles(nx: usize, ny: usize, tx: usize, ty: usize) -> Vec<(usize, usize, usize, usize)> {
    let mut out = Vec::with_capacity(nx.div_ceil(tx) * ny.div_ceil(ty));
    for y0 in (0..ny).step_by(ty) {
        let th = ty.min(ny - y0);
        for x0 in (0..nx).step_by(tx) {
            let tw = tx.min(nx - x0);
            out.push((x0, y0, tw, th));
        }
    }
    out
}

struct Epoch {
    name: String,
    mjd_utc: f64,
    time: f64,
    exposure: f64,
    fwhm: Option<f64>,
    /// Whole-pixel shift from reference to detector, and the sub-pixel rest.
    shift: (i32, i32),
    offset: Offset,
    /// Outline on the sky: RA and Dec of each corner in turn.
    corners: Vec<f64>,
    /// Barycentric position of the telescope, km.
    observer: [f64; 3],
    /// Version of the calibration that made the image.
    version: Option<String>,
    /// Microjansky per image unit.
    ujy: f64,
    planes: Option<Planes>,
    /// Scatter of the significance map; multiplies the pixel errors.
    noise: f64,
    /// Throughput relative to the other epochs, from the stars.
    scale: f64,
}

struct Planes {
    science: Plane,
    sigma: Plane,
    diff: Option<Plane>,
    diff_path: PathBuf,
}

impl Planes {
    fn diff(&self) -> &Plane {
        self.diff.as_ref().expect("diff plane is not mapped yet")
    }

    fn diff_mut(&mut self) -> &mut Plane {
        self.diff.as_mut().expect("diff plane is not mapped yet")
    }
}

struct Stack {
    instrument: String,
    filter: String,
    nx: usize,
    ny: usize,
    reference: Image,
    ref_sigma: Vec<f32>,
    /// Scatter over time of each pixel's residual, in units of its error, at least 1.
    excess: Vec<f32>,
    /// Error that grows with the reference's own brightness, for detection. Infinite next to saturated stars.
    residue: Vec<f32>,
    epochs: Vec<Epoch>,
    wcs: Tan,
    ujy: f64,
    fwhm: f64,
    /// Degree of the phase model, if the reference came from one.
    degree: Option<usize>,
}

pub fn run(c: &Config) -> Result<()> {
    ensure!(c.inputs.len() >= 5, "need at least 5 images, got {}", c.inputs.len());
    std::fs::create_dir_all(c.out.join("cutouts"))?;
    std::fs::create_dir_all(&c.work)?;
    let start = Instant::now();
    let roman = c.inputs[0].extension().is_some_and(|e| e == "asdf");
    let mut s = if roman { roman_stack(c)? } else { ground_stack(c)? };
    let done = s.epochs.iter().filter(|e| e.planes.is_some()).count();
    eprintln!("subtracted {done} of {} images of {} x {} in {:.1?}", s.epochs.len(), s.nx, s.ny, start.elapsed());
    ensure!(done >= 5, "too few usable images");
    let t = Instant::now();
    let hits = find(&mut s, c);
    eprintln!("{} detections in single images in {:.1?}", hits.len(), t.elapsed());
    measure_and_save(&mut s, hits, c, roman)
}

// ---- Roman: per-pixel model of the dither phase ----

/// Five reference anchor points (centre and four inset corners) used to measure whole-pixel shifts and roll spread.
pub(crate) fn alignment_points(nx: usize, ny: usize) -> [(f64, f64); 5] {
    let m = 100.0f64.min(nx as f64 / 4.0).min(ny as f64 / 4.0);
    [(nx as f64 / 2.0, ny as f64 / 2.0), (m, m), (nx as f64 - m, m), (m, ny as f64 - m), (nx as f64 - m, ny as f64 - m)]
}

/// Alignment of one exposure relative to the reference pointing.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Alignment {
    pub(crate) shift: (i32, i32),
    pub(crate) offset: Offset,
    pub(crate) spread: f64,
}

impl Alignment {
    /// Whether the image lies close enough to the reference, `nx` pixels wide, and is not rotated against it.
    pub(crate) fn near(&self, nx: usize) -> bool {
        let far = (self.shift.0 as f64 + self.offset.mid.0).abs().max((self.shift.1 as f64 + self.offset.mid.1).abs());
        self.spread <= MAX_SPREAD && far <= nx as f64 / 2.0
    }
}

/// Whole-pixel shift, sub-pixel dither offset with its slope over the field, and max corner spread (px) relative to `points`/`sky`.
pub(crate) fn align_wcs(wcs: &Wcs, points: [(f64, f64); 5], sky: [(f64, f64); 5], name: &str) -> Result<Alignment> {
    let mut d = [(0.0, 0.0); 5];
    for ((d, p), s) in d.iter_mut().zip(points).zip(sky) {
        let q = wcs.to_pixel(s.0, s.1, p).with_context(|| format!("{name}: bad WCS"))?;
        *d = (q.0 - p.0, q.1 - p.1);
    }
    let m = (d.iter().map(|d| d.0).sum::<f64>() / 5.0, d.iter().map(|d| d.1).sum::<f64>() / 5.0);
    let spread = d.iter().map(|d| (d.0 - m.0).hypot(d.1 - m.1)).fold(0.0, f64::max);
    let shift = (m.0.round() as i32, m.1.round() as i32);
    // The first point is the middle of the field and the others lie around it symmetrically.
    let (nx, ny) = (2.0 * points[0].0, 2.0 * points[0].1);
    let mut offset = Offset::new((m.0 - shift.0 as f64, m.1 - shift.1 as f64), nx as usize, ny as usize);
    let uv = points.map(|p| (2.0 * p.0 / nx - 1.0, 2.0 * p.1 / ny - 1.0));
    let slope = |u: &dyn Fn(usize) -> f64, v: &dyn Fn(usize) -> f64| (0..5).map(|i| u(i) * v(i)).sum::<f64>() / (0..5).map(|i| u(i) * u(i)).sum::<f64>();
    offset.slope = [slope(&|i| uv[i].0, &|i| d[i].0), slope(&|i| uv[i].1, &|i| d[i].0), slope(&|i| uv[i].0, &|i| d[i].1), slope(&|i| uv[i].1, &|i| d[i].1)];
    Ok(Alignment { shift, offset, spread })
}

/// Largest change of the offset over the field, pixels. It is followed across the field, but the whole-pixel shift is
/// the same everywhere, so the phase model must still hold where the offset reaches beyond half a pixel.
pub(crate) const MAX_SPREAD: f64 = 0.2;

fn roman_stack(c: &Config) -> Result<Stack> {
    let first = frame::roman(&c.inputs[typical_pointing(&c.inputs)?])?;
    let (nx, ny) = (first.image.nx, first.image.ny);
    let points = alignment_points(nx, ny);
    let sky = points.map(|(x, y)| first.wcs.to_world(x, y));
    let load = |(i, path): (usize, &PathBuf)| -> Result<Epoch> {
        let f = frame::roman(path)?;
        ensure!((f.image.nx, f.image.ny) == (nx, ny) && f.filter == first.filter && f.instrument == first.instrument, "{}: another size, filter or detector", f.name);
        let Alignment { shift, offset, spread } = align_wcs(&f.wcs, points, sky, &f.name)?;
        let mut e = epoch(&f, sky[0], shift, offset);
        let mx = (shift.0 as f64 + offset.mid.0).abs().max((shift.1 as f64 + offset.mid.1).abs());
        if spread > MAX_SPREAD || mx > nx as f64 / 2.0 {
            eprintln!("{}: left out, it is rotated or far away from the others", f.name);
            return Ok(e);
        }
        let science = shifted(&f.image.data, nx, shift, f32::NAN);
        let sigma = shifted(&f.sigma, nx, shift, 0.0);
        let at = |k: &str| c.work.join(format!("{i:05}.{k}"));
        std::fs::File::create(at("diff"))?.set_len((nx * ny * 2) as u64)?;
        e.planes = Some(Planes { science: Plane::save(&at("sci"), &science)?, sigma: Plane::save(&at("err"), &sigma)?, diff: None, diff_path: at("diff") });
        Ok(e)
    };
    let mut epochs = c.inputs.par_iter().enumerate().map(load).collect::<Result<Vec<_>>>()?;
    let (wcs, worst) = Tan::fit(&first.wcs, nx, ny)?;
    eprintln!("TAN-SIP fit to the Roman WCS: largest error {worst:.1e} px");
    let fwhm = frame::roman_fwhm(&first.filter);
    // In time order, which the phase model expects.
    epochs.sort_by(|a, b| a.time.total_cmp(&b.time));
    let degree = {
        let planes: Vec<(&[f16], &[f16])> = epochs.iter().filter_map(|e| e.planes.as_ref()).map(|p| (p.science.half(), p.sigma.half())).collect();
        let (sci, sig): (Vec<_>, Vec<_>) = planes.into_iter().unzip();
        let mut offsets: Vec<Offset> = epochs.iter().filter(|e| e.planes.is_some()).map(|e| e.offset).collect();
        let n = offsets.len();
        ensure!(n >= 5, "only {n} images line up");
        let degree = c.degree.unwrap_or_else(|| phase::auto_degree(&offsets.iter().map(|o| o.mid).collect::<Vec<_>>()));
        ensure!(degree <= 5 && phase::terms(degree) + 3 <= n, "degree {degree} needs more images");
        eprintln!("reference: degree {degree} in the dither phase, {} terms, {n} images", phase::terms(degree));
        let t = Instant::now();
        let moved = align::refine(&sci, &sig, nx, ny, &mut offsets, degree);
        eprintln!("positions corrected by up to {moved:.3} px in {:.1?}", t.elapsed());
        epochs.iter_mut().filter(|e| e.planes.is_some()).zip(offsets).for_each(|(e, o)| e.offset = o);
        degree
    };
    if !c.inject.is_empty() {
        let sky = Wcs::Tan(wcs.clone());
        epochs.par_iter_mut().for_each(|e| {
            if let Some(p) = &mut e.planes {
                fakes_on_grid(&c.inject, &sky, e.mjd_utc, (0, 0), &e.offset, fwhm, e.ujy, (nx, ny), |i, v| p.science.add(i, v));
            }
        });
    }
    let (mut offsets, mut sci, mut sig, mut maps) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for e in &epochs {
        if let Some(p) = &e.planes {
            offsets.push(e.offset);
            sci.push(p.science.half());
            sig.push(p.sigma.half());
            let f = std::fs::File::options().read(true).write(true).open(&p.diff_path)?;
            // SAFETY: nothing reads the difference planes until this map is dropped.
            maps.push(unsafe { MmapMut::map_mut(&f)? });
        }
    }
    let n = offsets.len();
    let out: Vec<Shared> = maps.iter_mut().map(|m| Shared(m.as_mut_ptr().cast(), nx * ny)).collect();
    let mut reference = Image::new(nx, ny, f32::NAN);
    let mut ref_sigma = vec![0f32; nx * ny];
    let mut excess = vec![1f32; nx * ny];
    let gain = (phase::terms(degree) as f32 / n as f32).sqrt();
    let (tx, ty) = tile_shape(nx, ny, n);
    let tile_list = tiles(nx, ny, tx, ty);
    let max_tile_px = tx * ty;
    let ref_out = SharedF32(reference.data.as_mut_ptr(), nx * ny);
    let rs_out = SharedF32(ref_sigma.as_mut_ptr(), nx * ny);
    let ex_out = SharedF32(excess.as_mut_ptr(), nx * ny);
    tile_list.into_par_iter().for_each_init(
        || {
            (
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px],
                vec![0f32; max_tile_px],
                vec![0f32; tx],
                phase::Work::default(),
                Vec::new(),
            )
        },
        |(val, err, res, floors, rtile, line, w, tmp), (x0, y0, tw, th)| {
            let npix = tw * th;
            let (val, err, res) = (&mut val[..npix * n], &mut err[..npix * n], &mut res[..npix * n]);
            let (floors, rtile, line) = (&mut floors[..npix], &mut rtile[..npix], &mut line[..tw]);
            for (e, s) in sci.iter().enumerate() {
                for dy in 0..th {
                    s[(y0 + dy) * nx + x0..][..tw].convert_to_f32_slice(line);
                    scatter_row(line, &mut val[dy * tw * n..(dy + 1) * tw * n], e, n);
                }
            }
            for (e, s) in sig.iter().enumerate() {
                for dy in 0..th {
                    s[(y0 + dy) * nx + x0..][..tw].convert_to_f32_slice(line);
                    scatter_row(line, &mut err[dy * tw * n..(dy + 1) * tw * n], e, n);
                }
            }
            for p in 0..npix {
                let s = &err[p * n..(p + 1) * n];
                let good = s.iter().filter(|s| **s > 0.0 && s.is_finite());
                floors[p] = good.clone().sum::<f32>() / good.count().max(1) as f32;
            }
            let fit = tile_fit(&offsets, degree, (x0, y0, tw, th));
            fit.fit_batch(val, floors, w, rtile, res);
            for dy in 0..th {
                let row_off = (y0 + dy) * nx + x0;
                // SAFETY: tiles partition `nx x ny` into strictly disjoint rectangles.
                unsafe {
                    ref_out.slice(row_off, tw).copy_from_slice(&rtile[dy * tw..(dy + 1) * tw]);
                    let rs = rs_out.slice(row_off, tw);
                    let ex = ex_out.slice(row_off, tw);
                    for dx in 0..tw {
                        let p = dy * tw + dx;
                        rs[dx] = floors[p] * gain;
                        let s = &err[p * n..(p + 1) * n];
                        ex[dx] = temporal(&res[p * n..(p + 1) * n], |i| s[i], tmp);
                    }
                }
            }
            for (e, o) in out.iter().enumerate() {
                for dy in 0..th {
                    // SAFETY: each tile covers disjoint `(y, x0..x0+tw)` ranges, and each epoch has its own map.
                    let dst = unsafe { o.tile_row(y0 + dy, x0, tw, nx) };
                    let row_res = &res[dy * tw * n..(dy + 1) * tw * n];
                    line.iter_mut().zip(row_res.chunks_exact(n)).for_each(|(l, r)| *l = r[e]);
                    dst.convert_from_f32_slice(line);
                }
            }
        },
    );
    drop(out);
    for m in &maps {
        m.flush()?;
    }
    drop(maps);
    // Map the finished planes again: whether an older private map shows what was written since is not specified.
    for p in epochs.iter_mut().filter_map(|e| e.planes.as_mut()) {
        p.diff = Some(Plane::open(&p.diff_path)?);
    }
    // A single defect near the frame's edge can lack a scatter; treat its neighbours normally.
    excess.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = 1.0);
    let bg = detect::background(&reference.data, nx, 64);
    let flat: Vec<f32> = reference.data.iter().zip(&bg).map(|(a, b)| a - b).collect();
    let residue = residue(&flat, nx, 0.01, 0);
    Ok(Stack { instrument: first.instrument, filter: first.filter, nx, ny, reference, ref_sigma, excess, residue, epochs, wcs, ujy: first.ujy, fwhm, degree: Some(degree) })
}

/// The image whose corners lie closest to the median position of all images' corners. The grid of the reference
/// is taken from it, so that one image with a poor WCS cannot spoil the run.
pub(crate) fn typical_pointing_meta(metas: &[frame::RomanMeta]) -> usize {
    let (xmax, ymax) = ((metas[0].nx - 1) as f64, (metas[0].ny - 1) as f64);
    let at = [(0.0, 0.0), (xmax, 0.0), (0.0, ymax), (xmax, ymax)];
    let corners: Vec<[(f64, f64); 4]> = metas.par_iter().map(|m| at.map(|(x, y)| m.wcs.to_world(x, y))).collect();
    let origin = corners[0].map(|c| [c.0, c.1]);
    let flat: Vec<[f64; 8]> = corners
        .iter()
        .map(|c| {
            let p: [(f64, f64); 4] = std::array::from_fn(|k| crate::wcs::project(c[k].0, c[k].1, origin[k]));
            std::array::from_fn(|k| if k % 2 == 0 { p[k / 2].0 } else { p[k / 2].1 })
        })
        .collect();
    let mid: [f64; 8] = std::array::from_fn(|k| {
        let mut v: Vec<f64> = flat.iter().map(|f| f[k]).collect();
        v.sort_unstable_by(f64::total_cmp);
        v[v.len() / 2]
    });
    let off = |f: &[f64; 8]| f.iter().zip(&mid).map(|(a, b)| (a - b).powi(2)).sum::<f64>();
    (0..flat.len()).min_by(|&a, &b| off(&flat[a]).total_cmp(&off(&flat[b]))).unwrap()
}

fn typical_pointing(inputs: &[PathBuf]) -> Result<usize> {
    let metas: Vec<frame::RomanMeta> = inputs.par_iter().map(|p| frame::roman_meta(p)).collect::<Result<_>>()?;
    Ok(typical_pointing_meta(&metas))
}

/// Outer corners of an image, in order around it.
pub(crate) fn outline(w: &Wcs, nx: usize, ny: usize) -> Vec<f64> {
    let (x, y) = (nx as f64 - 0.5, ny as f64 - 0.5);
    [(-0.5, -0.5), (x, -0.5), (x, y), (-0.5, y)].iter().flat_map(|p| <[f64; 2]>::from(w.to_world(p.0, p.1))).collect()
}

fn epoch(f: &Frame, sky: (f64, f64), shift: (i32, i32), offset: Offset) -> Epoch {
    Epoch {
        name: f.name.clone(),
        mjd_utc: f.mjd_utc,
        time: crate::time::barycentric(f.mjd_utc, f.observer, sky.0, sky.1),
        exposure: f.exposure,
        fwhm: f.fwhm,
        shift,
        offset,
        corners: outline(&f.wcs, f.image.nx, f.image.ny),
        observer: f.observer,
        version: f.version.clone(),
        ujy: f.ujy,
        planes: None,
        noise: 1.0,
        scale: 1.0,
    }
}

/// `out(x, y) = data(x + shift.0, y + shift.1)`.
pub(crate) fn shifted(data: &[f32], nx: usize, shift: (i32, i32), fill: f32) -> Vec<f32> {
    let ny = data.len() / nx;
    let mut out = vec![fill; data.len()];
    let (dx, dy) = (shift.0 as i64, shift.1 as i64);
    let a = (-dx).clamp(0, nx as i64) as usize;
    let b = (nx as i64 - dx.max(0)).clamp(0, nx as i64) as usize;
    if a < b {
        for (y, o) in out.chunks_exact_mut(nx).enumerate() {
            let s = y as i64 + dy;
            if s >= 0 && s < ny as i64 {
                o[a..b].copy_from_slice(&data[(s * nx as i64 + a as i64 + dx) as usize..][..b - a]);
            }
        }
    }
    out
}

/// Put a row into column `e` of a pixel by epoch table.
pub(crate) fn scatter_row(row: &[f32], table: &mut [f32], e: usize, n: usize) {
    for (v, t) in row.iter().zip(table.chunks_exact_mut(n)) {
        t[e] = *v;
    }
}

/// Robust scatter over time of a pixel's residual over its error, at least 1.
pub(crate) fn temporal(d: &[f32], sigma: impl Fn(usize) -> f32, tmp: &mut Vec<f32>) -> f32 {
    tmp.clear();
    tmp.extend(d.iter().enumerate().map(|(i, d)| (d / sigma(i)).abs()).filter(|v| v.is_finite()));
    if tmp.len() < 3 {
        return f32::NAN;
    }
    let m = tmp.len() / 2;
    (1.4826 * *tmp.select_nth_unstable_by(m, f32::total_cmp).1).max(1.0)
}

/// Subtraction leaves an error of about `fraction` of the brightest neighbouring reference pixel. With a matching
/// kernel (`reach` > 0) it spreads over the kernel's width, at a third of that. Pixels within `reach` of a clump of masked ones, which is a saturated star, are given no weight at all.
pub(crate) fn residue(flat: &[f32], nx: usize, fraction: f32, reach: usize) -> Vec<f32> {
    let ny = flat.len() / nx;
    let mut out = vec![0f32; flat.len()];
    out.par_chunks_mut(nx).enumerate().for_each(|(y, o)| {
        for (x, o) in o.iter_mut().enumerate() {
            let mut top = 0f32;
            for j in y.saturating_sub(1)..(y + 2).min(ny) {
                for v in &flat[j * nx + x.saturating_sub(1)..j * nx + (x + 2).min(nx)] {
                    top = top.max(*v);
                }
            }
            *o = fraction * top;
        }
    });
    if reach > 0 {
        let wide = widest(&widest(flat, nx, 6, 1), nx, 6, nx);
        out.iter_mut().zip(&wide).for_each(|(o, w)| *o = o.max(fraction / 3.0 * w));
        let bad = |x: usize, y: usize| flat[y * nx + x].is_nan();
        for y in 1..ny - 1 {
            for x in 1..nx - 1 {
                if bad(x, y) && bad(x - 1, y) && bad(x + 1, y) && bad(x, y - 1) && bad(x, y + 1) {
                    for j in y.saturating_sub(reach)..(y + reach + 1).min(ny) {
                        out[j * nx + x.saturating_sub(reach)..j * nx + (x + reach + 1).min(nx)].fill(f32::INFINITY);
                    }
                }
            }
        }
    }
    out
}

/// Largest value within `r` steps of `stride` along a row or column; NaN is ignored.
fn widest(v: &[f32], nx: usize, r: usize, stride: usize) -> Vec<f32> {
    (0..v.len())
        .into_par_iter()
        .map(|i| {
            let (at, n) = if stride == 1 { (i % nx, nx) } else { (i / nx, v.len() / nx) };
            (at.saturating_sub(r)..(at + r + 1).min(n)).map(|k| v[i + k * stride - at * stride]).fold(0f32, f32::max)
        })
        .collect()
}

// ---- Ground: match the reference's point spread function ----

fn ground_stack(c: &Config) -> Result<Stack> {
    let path = c.reference.as_ref().context("ground-based images need --reference")?;
    let (mut reference, mut wcs, ujy, ref_fwhm) = frame::ztf_reference(path)?;
    if let Some((ra, dec, width)) = c.region {
        let w = Wcs::Tan(wcs.clone());
        let (x, y) = w.to_pixel(ra, dec, (reference.nx as f64 / 2.0, reference.ny as f64 / 2.0)).context("the region is not on the reference")?;
        let place = |p: f64, n: usize| (p.round() as i64 - width as i64 / 2).clamp(0, n.saturating_sub(width) as i64) as usize;
        let (x0, y0) = (place(x, reference.nx), place(y, reference.ny));
        let (w, h) = (width.min(reference.nx), width.min(reference.ny));
        let data = (y0..y0 + h).flat_map(|y| reference.data[y * reference.nx + x0..][..w].iter().copied()).collect();
        reference = Image { nx: w, ny: h, data };
        wcs.crpix = [wcs.crpix[0] - x0 as f64, wcs.crpix[1] - y0 as f64];
    }
    let (nx, ny) = (reference.nx, reference.ny);
    let to = Wcs::Tan(wcs.clone());
    let centre = to.to_world(nx as f64 / 2.0, ny as f64 / 2.0);
    // The reference's own noise, from its scatter after smoothing out structure.
    let bg_map = detect::background(&reference.data, nx, 64);
    let flat: Vec<f32> = reference.data.iter().zip(&bg_map).map(|(a, b)| a - b).collect();
    let noise = detect::scatter(&flat) as f32;
    let ref_sigma = vec![noise; nx * ny];
    let stars = detect::stars(&reference.data, |_| noise, nx, ref_fwhm, 50.0);
    let opt = kernel::Options::default();
    let at = stamp_places(&reference, &stars, opt);
    eprintln!("{} stars in the reference, {} stamps for the kernel", stars.len(), at.len());
    let frames: Vec<(Epoch, String)> = c
        .inputs
        .par_iter()
        .enumerate()
        .map(|(i, path)| -> Result<(Epoch, String)> {
            let mut f = frame::ztf(path)?;
            let width = f.fwhm.unwrap_or(ref_fwhm);
            inject(&mut f, &c.inject, width);
            let mut e = epoch(&f, centre, (0, 0), Offset::default());
            if c.region.is_some() {
                e.corners = outline(&to, nx, ny);
            }
            let science = resample::to_grid(&f.image, &f.wcs, &to, nx, ny);
            // Errors vary slowly, so take them from the resampled image rather than resampling them.
            let sigma = resample::to_grid(&Image { nx: f.image.nx, ny: f.image.ny, data: f.sigma }, &f.wcs, &to, nx, ny).data;
            let Some(k) = kernel::fit(&science, &sigma, &reference, &at, opt) else {
                eprintln!("{}: left out, too few good stars to match", f.name);
                return Ok((e, f.filter));
            };
            let (diff, err) = k.subtract(&science, &sigma, &reference);
            let scale = k.scale(nx as f64 / 2.0, ny as f64 / 2.0) as f32;
            let bg = k.kernel(nx as f64 / 2.0, ny as f64 / 2.0).1 as f32;
            let science: Vec<f32> = science.data.iter().zip(&bg_map).map(|(v, r)| (v - bg) / scale - r).collect();
            let at = |k: &str| c.work.join(format!("{i:05}.{k}"));
            e.planes = Some(Planes { science: Plane::save(&at("sci"), &science)?, sigma: Plane::save(&at("err"), &err)?, diff: Some(Plane::save(&at("diff"), &diff.data)?), diff_path: at("diff") });
            Ok((e, f.filter))
        })
        .collect::<Result<_>>()?;
    let filter = frames[0].1.clone();
    ensure!(frames.iter().all(|f| f.1 == filter), "the images are in different filters");
    let mut epochs: Vec<Epoch> = frames.into_iter().map(|f| f.0).collect();
    epochs.sort_by(|a, b| a.time.total_cmp(&b.time));
    let mut excess = vec![1f32; nx * ny];
    {
        let p: Vec<(&[f16], &[f16])> = epochs.iter().filter_map(|e| e.planes.as_ref()).map(|p| (p.diff().half(), p.sigma.half())).collect();
        let n = p.len();
        excess.par_chunks_mut(nx).enumerate().for_each_init(
            || (vec![0f32; nx * n], vec![0f32; nx * n], vec![0f32; nx], Vec::new()),
            |(d, s, line, tmp), (y, ex)| {
                for (e, (a, b)) in p.iter().enumerate() {
                    a[y * nx..][..nx].convert_to_f32_slice(line);
                    scatter_row(line, d, e, n);
                    b[y * nx..][..nx].convert_to_f32_slice(line);
                    scatter_row(line, s, e, n);
                }
                for (x, ex) in ex.iter_mut().enumerate() {
                    let s = &s[x * n..][..n];
                    *ex = temporal(&d[x * n..][..n], |i| s[i], tmp);
                    if !ex.is_finite() {
                        *ex = 1.0;
                    }
                }
            },
        );
    }
    let residue = residue(&flat, nx, 0.03, 15);
    // Show the reference without its sky, like the science images.
    reference.data.iter_mut().zip(&bg_map).for_each(|(v, b)| *v -= b);
    Ok(Stack { instrument: "ZTF".into(), filter, nx, ny, reference, ref_sigma, excess, residue, epochs, wcs, ujy, fwhm: ref_fwhm, degree: None })
}

/// The brightest star with a clean stamp in each cell of a 24 x 24 mesh.
fn stamp_places(r: &Image, stars: &[Detection], o: kernel::Options) -> Vec<(usize, usize)> {
    let reach = o.half + o.stamp;
    let mut taken = std::collections::HashSet::new();
    let mut out = Vec::new();
    for s in stars {
        let (x, y) = (s.x.round() as usize, s.y.round() as usize);
        let cell = (x * 24 / r.nx, y * 24 / r.ny);
        if taken.contains(&cell) || x < reach || y < reach || x + reach >= r.nx || y + reach >= r.ny {
            continue;
        }
        if (y - reach..=y + reach).all(|j| r.data[j * r.nx + x - reach..=j * r.nx + x + reach].iter().all(|v| v.is_finite())) {
            taken.insert(cell);
            out.push((x, y));
        }
    }
    out
}

// ---- Detection ----

fn find(s: &mut Stack, c: &Config) -> Vec<Hit> {
    let (nx, ny, excess, residue, ref_fwhm) = (s.nx, s.ny, &s.excess, &s.residue, s.fwhm);
    let found: Vec<Vec<Hit>> = s
        .epochs
        .par_iter_mut()
        .enumerate()
        .map(|(i, e)| {
            let Some(p) = &e.planes else { return Vec::new() };
            let (d, err) = (&p.diff().full()[..], p.sigma.full());
            let mut snr = detect::snr_map(d, |i| (err[i] * excess[i]).hypot(residue[i]), nx, e.fwhm.unwrap_or(ref_fwhm));
            e.noise = detect::scatter(&snr);
            snr.iter_mut().for_each(|v| *v /= e.noise as f32);
            detect::groups(&snr, nx, 3.0, c.threshold as f32, 400)
                .iter()
                .filter(|h| star_like(d, nx, ny, h))
                .map(|h| Hit::new(i, h, &e.offset, e.shift))
                .collect()
        })
        .collect();
    // Reject images much noisier than the rest, or with a flood of detections.
    let typical = |mut v: Vec<f64>| {
        v.sort_unstable_by(f64::total_cmp);
        v.get(v.len() / 2).copied().unwrap_or(0.0)
    };
    let noise = typical(s.epochs.iter().filter(|e| e.planes.is_some()).map(|e| e.noise).collect());
    let count = typical(s.epochs.iter().zip(&found).filter(|(e, _)| e.planes.is_some()).map(|(_, f)| f.len() as f64).collect());
    let mut hits = Vec::new();
    for (e, f) in s.epochs.iter_mut().zip(found) {
        if e.planes.is_some() && (e.noise > 3.0 * noise || f.len() as f64 > 20.0 * count + 200.0) {
            eprintln!("{}: left out, noise {:.1} and {} detections against {noise:.1} and {count}", e.name, e.noise, f.len());
            e.planes = None;
        } else {
            hits.extend(f);
        }
    }
    hits
}

/// Not a cosmic ray or bad pixel: the light is not all in one pixel, and few neighbours are masked.
pub(crate) fn star_like(d: &[f32], nx: usize, ny: usize, h: &Detection) -> bool {
    let (x, y) = (h.x.round() as usize, h.y.round() as usize);
    if x < 2 || y < 2 || x + 2 >= nx || y + 2 >= ny {
        return false;
    }
    let (mut top, mut sum, mut bad) = (0f64, 0f64, 0);
    for j in y - 1..=y + 1 {
        for v in &d[j * nx + x - 1..=j * nx + x + 1] {
            if v.is_finite() {
                let v = *v as f64 * h.snr.signum();
                top = top.max(v);
                sum += v;
            } else {
                bad += 1;
            }
        }
    }
    bad <= 2 && top < 0.65 * sum
}

// ---- Photometry and output ----

pub(crate) struct Star {
    pub(crate) d: Detection,
    pub(crate) ra: f64,
    pub(crate) dec: f64,
    pub(crate) flux: f64,
    pub(crate) err: f64,
}

/// Measurements of many positions over all epochs, position by epoch.
fn light_curves(s: &Stack, r: Radii, n: usize, place: impl Fn(usize, usize) -> (f64, f64) + Sync) -> Vec<Phot> {
    let m = s.epochs.len();
    let by_epoch: Vec<Vec<Phot>> = s
        .epochs
        .par_iter()
        .enumerate()
        .map(|(e, ep)| {
            let Some(p) = &ep.planes else {
                return vec![Phot { flux: f64::NAN, err: f64::NAN, background: f64::NAN, flag: aperture::REJECTED }; n];
            };
            let (d, sig) = (p.diff().half(), p.sigma.half());
            let one = |w: &mut aperture::Scratch, i: usize| {
                let (x, y) = place(i, e);
                let mut q = aperture::measure(s.nx, s.ny, |i| d[i].to_f32(), |i| sig[i].to_f32(), x, y, r, w);
                q.err *= ep.noise.max(1.0);
                q
            };
            (0..n).into_par_iter().with_min_len(256).map_init(aperture::Scratch::default, one).collect()
        })
        .collect();
    let mut out = Vec::with_capacity(n * m);
    for i in 0..n {
        out.extend(by_epoch.iter().map(|v| v[i]));
    }
    out
}

/// Scatter that the errors do not explain, as a fraction of a star's flux, against log flux. From the stars themselves.
pub(crate) struct Floor(Vec<(f64, f64)>);

impl Floor {
    pub(crate) fn star_sample(ref_flux: f64, mut fluxes: Vec<f64>, mut errs: Vec<f64>) -> Option<(f64, f64)> {
        if fluxes.len() < 5 || !(ref_flux > 0.0) {
            return None;
        }
        let mid = fluxes.len() / 2;
        let centre = *fluxes.select_nth_unstable_by(mid, f64::total_cmp).1;
        for f in &mut fluxes {
            *f = (*f - centre).abs();
        }
        let scatter = 1.4826 * *fluxes.select_nth_unstable_by(mid, f64::total_cmp).1;
        let err = *errs.select_nth_unstable_by(mid, f64::total_cmp).1;
        Some((ref_flux.log10(), (scatter * scatter - err * err) / (ref_flux * ref_flux)))
    }

    pub(crate) fn from_samples(mut v: Vec<(f64, f64)>) -> Floor {
        v.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let size = (v.len() / 20).clamp(20, 500);
        Floor(
            v.chunks(size)
                .filter(|c| c.len() >= size / 2)
                .map(|c| {
                    let mut e: Vec<f64> = c.iter().map(|p| p.1).collect();
                    e.sort_unstable_by(f64::total_cmp);
                    (c[c.len() / 2].0, e[e.len() / 2].max(0.0).sqrt())
                })
                .collect(),
        )
    }

    fn new(stars: &[Star], curves: &[Phot], m: usize) -> Floor {
        let v: Vec<(f64, f64)> = stars
            .par_iter()
            .zip(curves.par_chunks(m))
            .filter_map(|(s, c)| {
                let (fluxes, errs): (Vec<f64>, Vec<f64>) = c.iter().filter(|p| p.flag == 0).map(|p| (p.flux, p.err)).unzip();
                Floor::star_sample(s.flux, fluxes, errs)
            })
            .collect();
        Floor::from_samples(v)
    }

    pub(crate) fn at(&self, flux: f64) -> f64 {
        if self.0.is_empty() || !(flux > 0.0) {
            return 0.0;
        }
        let x = flux.log10();
        let i = self.0.partition_point(|p| p.0 < x);
        match (i.checked_sub(1).map(|i| self.0[i]), self.0.get(i)) {
            (Some(a), Some(b)) => a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0).max(1e-12),
            (Some(a), None) => a.1,
            (None, Some(b)) => b.1,
            _ => 0.0,
        }
    }
}

pub(crate) enum Place {
    Fixed(f64, f64),
    Moving(Track),
}

pub(crate) struct Event {
    pub(crate) path: Place,
    pub(crate) star: Option<usize>,
    pub(crate) snr: f64,
    pub(crate) peak: usize,
    /// Found because its light curve drifts, not by detections in single images.
    pub(crate) slow: bool,
}

/// An object that crosses only a few pixels an hour is itself in many of the images its reference is made from. Fit the
/// pixels it crosses again, leaving out the images that have it within `reach`, and correct the difference images.
fn without_movers(s: &mut Stack, tracks: &[Track], degree: usize, reach: f64) {
    if tracks.is_empty() {
        return;
    }
    let (nx, ny) = (s.nx, s.ny);
    let live: Vec<usize> = (0..s.epochs.len()).filter(|&e| s.epochs[e].planes.is_some()).collect();
    let offsets: Vec<Offset> = live.iter().map(|&e| s.epochs[e].offset).collect();
    // The object's place in each image, with half its trail added to the reach.
    let spots: Vec<Vec<(f64, f64, f64)>> = live
        .iter()
        .map(|&e| {
            let ep = &s.epochs[e];
            let trail = ep.exposure / 86400.0 / 2.0;
            tracks.iter().map(|t| (t.at(ep.time), t.vx.hypot(t.vy) * trail)).map(|((x, y), l)| (ep.offset.place(x, y), reach + l)).map(|((x, y), r)| (x, y, r)).collect()
        })
        .collect();
    let near = |k: usize, x: usize, y: usize| spots[k].iter().any(|p| (x as f64 - p.0).hypot(y as f64 - p.1) <= p.2);
    let mut pixels = std::collections::BTreeSet::new();
    for p in spots.iter().flatten() {
        for y in (p.1 - p.2).max(0.0) as usize..((p.1 + p.2).max(0.0) as usize + 2).min(ny) {
            for x in (p.0 - p.2).max(0.0) as usize..((p.0 + p.2).max(0.0) as usize + 2).min(nx) {
                pixels.insert((y, x));
            }
        }
    }
    let pixels: Vec<(usize, usize)> = pixels.into_iter().collect();
    let fits = CellFits::new(&offsets, degree, pixels.iter().copied());
    let n = live.len();
    let updates: Vec<(usize, f32, Vec<f32>)> = {
        let sci: Vec<&[f16]> = live.iter().map(|&e| s.epochs[e].planes.as_ref().unwrap().science.half()).collect();
        let sig: Vec<&[f16]> = live.iter().map(|&e| s.epochs[e].planes.as_ref().unwrap().sigma.half()).collect();
        pixels
            .par_iter()
            .map_init(
                || (phase::Work::default(), vec![0f32; n], vec![0f32; n], vec![0f32; n]),
                |(w, all, kept, out), &(y, x)| {
                    let i = y * nx + x;
                    let mut sum_s = 0.0f32;
                    for k in 0..n {
                        let v = sci[k][i].to_f32();
                        all[k] = v;
                        kept[k] = if near(k, x, y) { f32::NAN } else { v };
                        sum_s += sig[k][i].to_f32();
                    }
                    let c = fits.at(y, x).model(kept, sum_s / n as f32, w, out)?;
                    let diffs: Vec<f32> = all.iter().zip(out.iter()).map(|(a, m)| a - m).collect();
                    Some((i, c, diffs))
                },
            )
            .flatten()
            .collect()
    };
    for &(i, c, _) in &updates {
        s.reference.data[i] = c;
    }
    let mut diffs_planes: Vec<(usize, &mut Plane)> = s
        .epochs
        .iter_mut()
        .filter_map(|e| e.planes.as_mut().map(|p| p.diff_mut()))
        .enumerate()
        .collect();
    diffs_planes.par_iter_mut().for_each(|(k, plane)| {
        for (i, _, diffs) in &updates {
            plane.set(*i, diffs[*k]);
        }
    });
}

/// Add up an event's difference images, each weighted by the change it shows, and keep the event if the sum looks
/// like a point source at its place. Flickering pixels, dipoles and the residue of bright neighbours do not.
fn keep_star_shaped(s: &Stack, found: Vec<Event>, curves: &[Phot], radii: Radii) -> Vec<Event> {
    const R: i64 = 3;
    const W: usize = 7;
    let m = s.epochs.len();
    let sigma2 = (s.fwhm / 2.3548).powi(2);
    let ok: Vec<bool> = found
        .par_iter()
        .map(|e| {
            let Place::Fixed(x, y) = e.path else { return true };
            let (cx, cy) = (x.round() as i64, y.round() as i64);
            if cx < R || cy < R || cx + R >= s.nx as i64 || cy + R >= s.ny as i64 {
                return false;
            }
            let own: Vec<Phot>;
            let c = match e.star {
                Some(i) => &curves[i * m..][..m],
                None => {
                    own = light_curves(s, radii, 1, |_, k| s.epochs[k].offset.place(x, y));
                    &own
                }
            };
            let good = |p: &&Phot| p.flag & !aperture::MASKED == 0 && p.err > 0.0 && p.flux.is_finite();
            let mut v: Vec<f64> = c.iter().filter(good).map(|p| p.flux).collect();
            if v.len() < 3 {
                return false;
            }
            v.sort_unstable_by(f64::total_cmp);
            let mid = v[v.len() / 2];
            let (mut sum, mut plain) = ([0f64; W * W], [0f64; W * W]);
            let (mut total, mut count) = (0.0, 0.0);
            for (p, k) in s.epochs.iter().zip(c).filter(|(_, k)| good(k)) {
                let Some(p) = &p.planes else { continue };
                // Two sigma or less is mostly noise, and would add the noise's own shape.
                let z = (k.flux - mid) / k.err;
                let w = if z.abs() > 2.0 { z / k.err } else { 0.0 };
                total += w;
                count += 1.0;
                for (i, (a, b)) in sum.iter_mut().zip(&mut plain).enumerate() {
                    let at = (cy - R + (i / W) as i64) as usize * s.nx + (cx - R + (i % W) as i64) as usize;
                    let d = p.diff().half()[at].to_f64();
                    if d.is_finite() {
                        *a += w * d;
                        *b += d;
                    }
                }
            }
            // Take out the constant part, so that only the change remains.
            let v: Vec<f64> = sum.iter().zip(&plain).map(|(a, b)| a - total / count * b).collect();
            let mut edge: Vec<f64> = (0..W * W).filter(|i| i % W == 0 || i % W == W - 1 || i / W == 0 || i / W == W - 1).map(|i| v[i]).collect();
            edge.sort_unstable_by(f64::total_cmp);
            let bg = edge[edge.len() / 2];
            let (mut vg, mut vv, mut gg, mut top, mut near) = (0.0, 0.0, 0.0, 0f64, 0.0);
            for (i, v) in v.iter().enumerate() {
                let (px, py) = (cx - R + (i % W) as i64, cy - R + (i / W) as i64);
                let v = v - bg;
                let g = (-((px as f64 - x).powi(2) + (py as f64 - y).powi(2)) / (2.0 * sigma2)).exp();
                vg += v * g;
                vv += v * v;
                gg += g * g;
                if (px - cx).abs() <= 1 && (py - cy).abs() <= 1 {
                    top = top.max(v);
                    near += v;
                }
            }
            vg / (vv * gg).sqrt() > 0.75 && top < 0.65 * near
        })
        .collect();
    let mut ok = ok.into_iter();
    found.into_iter().filter(|_| ok.next().unwrap()).collect()
}

fn measure_and_save(s: &mut Stack, hits: Vec<Hit>, c: &Config, roman: bool) -> Result<()> {
    let (nx, ny, m) = (s.nx, s.ny, s.epochs.len());
    let radii = c.radii.unwrap_or(if roman { Radii { ap: 2.5, inner: 5.0, outer: 9.0 } } else { Radii { ap: 3.0, inner: 7.0, outer: 13.0 } });
    let wcs = Wcs::Tan(s.wcs.clone());
    let times: Vec<f64> = s.epochs.iter().map(|e| e.time).collect();

    let t = Instant::now();
    let floor_sigma = &s.ref_sigma;
    let mut found = detect::stars(&s.reference.data, |i| floor_sigma[i], nx, s.fwhm, c.star_threshold as f32);
    // A bad pixel that stays in place through every image looks like a star, but only one pixel wide. That shows only
    // above the sky, which Roman images still contain.
    let sky = detect::background(&s.reference.data, nx, 32);
    let flat: Vec<f32> = s.reference.data.par_iter().zip(&sky).map(|(d, b)| d - b).collect();
    drop(sky);
    found.retain(|d| star_like(&flat, nx, ny, d));
    drop(flat);
    // Keep the most significant stars, and any other star that something was detected on.
    let radius = if roman { 1.0 } else { 0.6 * s.fwhm };
    let mut busy: std::collections::HashMap<(i32, i32), Vec<(f64, f64)>> = Default::default();
    hits.iter().for_each(|h| busy.entry(((h.x / 2.0).floor() as i32, (h.y / 2.0).floor() as i32)).or_default().push((h.x, h.y)));
    let count = |d: &Detection| {
        let (a, b) = ((d.x / 2.0).floor() as i32, (d.y / 2.0).floor() as i32);
        let cells = (-1..=1).flat_map(|i| (-1..=1).map(move |j| (a + i, b + j)));
        cells.filter_map(|k| busy.get(&k)).flatten().filter(|p| (p.0 - d.x).hypot(p.1 - d.y) <= radius).count()
    };
    let total = found.len();
    let mut rank = 0;
    found.retain(|d| {
        rank += 1;
        rank <= c.max_stars || count(d) >= c.min_detections
    });
    eprintln!("{total} stars in the reference, measuring {}", found.len());
    let mut stars: Vec<Star> = found
        .par_iter()
        .map_init(aperture::Scratch::default, |w, d| {
            let p = aperture::measure(nx, ny, |i| s.reference.data[i], |i| s.ref_sigma[i], d.x, d.y, radii, w);
            let (ra, dec) = wcs.to_world(d.x, d.y);
            Star { d: *d, ra, dec, flux: p.flux, err: p.err }
        })
        .filter(|s| s.flux > 0.0)
        .collect();
    stars.sort_by(|a, b| b.flux.total_cmp(&a.flux));
    let offsets: Vec<Offset> = s.epochs.iter().map(|e| e.offset).collect();
    let mut curves = light_curves(s, radii, stars.len(), |i, e| offsets[e].place(stars[i].d.x, stars[i].d.y));

    // Differential photometry: divide out changes common to the brightest stars.
    let bright = stars.len().min(2000);
    for (e, ep) in s.epochs.iter_mut().enumerate() {
        let mut r: Vec<f64> = (0..bright).map(|i| (&curves[i * m + e], &stars[i])).filter(|(p, _)| p.flag == 0).map(|(p, s)| p.flux / s.flux).collect();
        if r.len() >= 50 {
            r.sort_unstable_by(f64::total_cmp);
            ep.scale = 1.0 + r[r.len() / 2];
        }
    }
    let rescale = |p: &mut Phot, reference: f64, scale: f64| {
        p.flux = (p.flux + reference) / scale - reference;
        p.err /= scale;
    };
    for (i, c) in curves.chunks_mut(m).enumerate() {
        c.iter_mut().zip(&s.epochs).for_each(|(p, e)| rescale(p, stars[i].flux, e.scale));
    }
    let floor = Floor::new(&stars, &curves, m);
    for (st, c) in stars.iter().zip(curves.chunks_mut(m)) {
        let f = floor.at(st.flux) * st.flux;
        c.iter_mut().for_each(|p| p.err = p.err.hypot(f));
    }
    eprintln!("{} stars x {m} epochs measured in {:.1?}", stars.len(), t.elapsed());

    let t = Instant::now();
    let found = group(s, &hits, &stars, &curves, &times, c, radius);
    eprintln!("{} events in {:.1?}", found.len(), t.elapsed());

    let c_threshold = c.threshold;
    let mut found = keep_star_shaped(s, found, &curves, radii);
    eprintln!("{} of them look like a star in the images that show the change", found.len());

    if let Some(degree) = s.degree {
        let tracks: Vec<Track> = found.iter().filter_map(|e| if let Place::Moving(t) = e.path { Some(t) } else { None }).collect();
        without_movers(s, &tracks, degree, radii.ap + 1.0);
    }

    // Forced photometry of every event at every epoch.
    let spot = |e: &Event, k: usize| match &e.path {
        Place::Fixed(x, y) => offsets[k].place(*x, *y),
        Place::Moving(t) => {
            let (x, y) = t.at(times[k]);
            offsets[k].place(x, y)
        }
    };
    let mut ev_curves = light_curves(s, radii, found.len(), |i, k| spot(&found[i], k));
    let mut ev_ref = Vec::new();
    let mut work = aperture::Scratch::default();
    for (e, c) in found.iter().zip(ev_curves.chunks_mut(m)) {
        let r = match (&e.path, e.star) {
            (Place::Fixed(..), Some(i)) => (stars[i].flux, stars[i].err),
            // The light under a transient matters for the noise, though it is not its reference flux.
            (Place::Fixed(x, y), None) => {
                let p = aperture::measure(nx, ny, |i| s.reference.data[i], |i| s.ref_sigma[i], *x, *y, radii, &mut work);
                (p.flux.max(0.0), f64::NAN)
            }
            _ => (0.0, f64::NAN),
        };
        let f = floor.at(r.0) * r.0;
        for (p, ep) in c.iter_mut().zip(&s.epochs) {
            rescale(p, r.0, ep.scale);
            p.err = p.err.hypot(f);
        }
        ev_ref.push(if e.star.is_some() { r } else { (f64::NAN, f64::NAN) });
    }

    // From here on, a detection is an epoch whose forced photometry passes the threshold.
    let detected: Vec<Vec<bool>> = ev_curves.chunks(m).map(|c| c.iter().map(|p| p.flag == 0 && (p.flux / p.err).abs() >= c_threshold).collect()).collect();
    for (e, c) in found.iter_mut().zip(ev_curves.chunks(m)) {
        let best = c.iter().enumerate().filter(|(_, p)| p.flag == 0 && p.err > 0.0).map(|(k, p)| (k, (p.flux / p.err).abs())).max_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((k, snr)) = best {
            (e.peak, e.snr) = (k, snr);
        }
    }
    // A slow change need not pass the threshold in any one image, so it is not asked for detections. Its single-image
    // significance is low, which puts it last in line for the space that `max_events` leaves.
    let enough = |i: usize| found[i].slow || detected[i].iter().filter(|v| **v).count() >= c.min_detections;
    // Moving objects are few and what their search is for, so the limit does not drop them.
    let moving = |e: &Event| matches!(e.path, Place::Moving(_));
    let mut order: Vec<usize> = (0..found.len()).filter(|&i| moving(&found[i]) || enough(i)).collect();
    order.sort_by(|&a, &b| found[b].snr.total_cmp(&found[a].snr));
    let mut opp_all = vec![f64::NAN; found.len()];
    {
        const MARGIN: usize = 20;
        let computed: Vec<(usize, f64)> = order
            .par_iter()
            .copied()
            .filter(|&i| !moving(&found[i]))
            .map(|i| {
                let c_row = &ev_curves[i * m..][..m];
                let mut strongest: Vec<(usize, f64, f64)> = (0..m)
                    .filter(|&k| detected[i][k] && s.epochs[k].planes.is_some() && c_row[k].err > 0.0 && c_row[k].err.is_finite() && c_row[k].flux.is_finite())
                    .map(|k| (k, (c_row[k].flux / c_row[k].err).abs(), c_row[k].flux))
                    .collect();
                strongest.sort_by(|a, b| b.1.total_cmp(&a.1));
                strongest.truncate(vet::TOP_EPOCHS);
                let mut samples = Vec::with_capacity(strongest.len());
                let mut stamp = Vec::new();
                for (k, abs_snr, flux) in strongest {
                    let (cx, cy) = spot(&found[i], k);
                    let x0 = (cx.round() - MARGIN as f64).max(0.0) as usize;
                    let y0 = (cy.round() - MARGIN as f64).max(0.0) as usize;
                    let x1 = ((cx.round() + MARGIN as f64).max(0.0) as usize + 1).min(nx);
                    let y1 = ((cy.round() + MARGIN as f64).max(0.0) as usize + 1).min(ny);
                    if x0 >= x1 || y0 >= y1 {
                        continue;
                    }
                    let (w, h) = (x1 - x0, y1 - y0);
                    stamp.clear();
                    let diff_half = s.epochs[k].planes.as_ref().unwrap().diff().half();
                    for y in y0..y1 {
                        stamp.extend(diff_half[y * nx + x0..][..w].iter().map(|v| v.to_f32()));
                    }
                    let share = vet::opposite_share(&stamp, w, h, cx - x0 as f64, cy - y0 as f64, radii.ap, flux);
                    samples.push((abs_snr, share));
                }
                (i, vet::median_opposite_share(&samples))
            })
            .collect();
        for (i, share) in computed {
            opp_all[i] = share;
        }
    }
    if let Some(limit) = c.max_opposite_share {
        let before = order.len();
        order.retain(|&i| moving(&found[i]) || !(opp_all[i].is_finite() && opp_all[i] > limit));
        let rejected = before - order.len();
        eprintln!("rejected {rejected} fixed events with opposite_share > {limit}");
    }
    let total = order.len();
    let mut fixed = 0;
    order.retain(|&i| {
        fixed += usize::from(!moving(&found[i]));
        moving(&found[i]) || fixed <= c.max_events
    });
    if order.len() < total {
        eprintln!("saving the strongest {} of {total} events; raise --max-events for the rest", order.len());
    }
    let ev_curves: Vec<Phot> = order.iter().flat_map(|&i| ev_curves[i * m..][..m].to_vec()).collect();
    let ev_ref: Vec<(f64, f64)> = order.iter().map(|&i| ev_ref[i]).collect();
    let detected: Vec<Vec<bool>> = order.iter().map(|&i| detected[i].clone()).collect();
    let opp_shares: Vec<f64> = order.iter().map(|&i| opp_all[i]).collect();
    let mut old: Vec<Option<Event>> = found.into_iter().map(Some).collect();
    let found: Vec<Event> = order.iter().map(|&i| old[i].take().unwrap()).collect();
    eprintln!("{} events saved", found.len());

    let t = Instant::now();
    let scale = wcs.pixel_scale_arcsec(nx as f64 / 2.0, ny as f64 / 2.0);
    let meta = [
        ("format_version", "1".to_string()),
        ("dataset", c.dataset.clone()),
        ("instrument", s.instrument.clone()),
        ("filter", s.filter.clone()),
        ("flux_unit", "uJy".to_string()),
        ("pixel_scale_arcsec", format!("{scale:.6}")),
    ];
    let at = |n: &str| c.out.join(n);
    let mut bytes = Vec::new();
    fits::hdu(&mut bytes, None, &[nx, ny], &s.reference.data, &s.wcs.cards(0.0, 0.0));
    fits::write(&at("reference.fits"), &bytes)?;
    let mut frames = vec![(None, None); m];
    if c.save_frames {
        std::fs::create_dir_all(at("frames"))?;
        for (i, e) in s.epochs.iter().enumerate() {
            let Some(p) = &e.planes else { continue };
            let cards = s.wcs.cards(-e.offset.mid.0, -e.offset.mid.1);
            let save = |kind: &str, d: &[f32]| -> Result<Option<String>> {
                let name = format!("frames/{i:05}_{kind}.fits");
                let mut b = Vec::new();
                fits::hdu(&mut b, None, &[nx, ny], d, &cards);
                fits::write(&at(&name), &b)?;
                Ok(Some(name))
            };
            frames[i] = (save("sci", &p.science.full())?, save("diff", &p.diff().full())?);
        }
    }
    let ep = &s.epochs;
    output::table(
        &at("images.parquet"),
        &meta,
        vec![
            ("epoch", i32s(0..m as i32)),
            ("name", strings(ep.iter().map(|e| Some(e.name.clone())))),
            ("time", f64s(times.iter().copied())),
            ("mjd_utc", f64s(ep.iter().map(|e| e.mjd_utc))),
            ("exposure_s", f64s(ep.iter().map(|e| e.exposure))),
            ("fwhm_px", f64s(ep.iter().map(|e| e.fwhm.unwrap_or(f64::NAN)))),
            ("used", bools(ep.iter().map(|e| e.planes.is_some()))),
            ("science_path", strings(frames.iter().map(|f| f.0.clone()))),
            ("diff_path", strings(frames.iter().map(|f| f.1.clone()))),
            ("noise", f64s(ep.iter().map(|e| e.noise))),
            ("throughput", f64s(ep.iter().map(|e| e.scale))),
            ("obs_x", f64s(ep.iter().map(|e| e.observer[0] / crate::time::AU_KM))),
            ("obs_y", f64s(ep.iter().map(|e| e.observer[1] / crate::time::AU_KM))),
            ("obs_z", f64s(ep.iter().map(|e| e.observer[2] / crate::time::AU_KM))),
            ("corners", output::f64_lists(ep.iter().map(|e| &e.corners[..]))),
            ("input_version", strings(ep.iter().map(|e| e.version.clone()))),
        ],
    )?;
    write_detections_stream(&at("detections.parquet"), &meta, &hits, &wcs, |e| ep[e].offset)?;
    save_stars(&at("sources.parquet"), &at("flux.parquet"), &meta, &stars, &curves, &times, radii, s.ujy)?;
    save_events(s, &found, &detected, &ev_curves, &ev_ref, &opp_shares, &stars, &times, radii, &wcs, c, &meta, &spot)?;
    eprintln!("saved to {} in {:.1?}", c.out.display(), t.elapsed());
    Ok(())
}

pub(crate) fn flux_schema() -> arrow::datatypes::SchemaRef {
    output::schema(&[
        ("source_id", DataType::Int64),
        ("epoch", DataType::Int32),
        ("g_obs_time", DataType::Float64),
        ("g_flux", DataType::Float64),
        ("g_flux_error", DataType::Float64),
        ("flag", DataType::Int32),
    ])
}

pub(crate) fn detections_schema() -> arrow::datatypes::SchemaRef {
    output::schema(&[
        ("epoch", DataType::Int32),
        ("x", DataType::Float64),
        ("y", DataType::Float64),
        ("ra", DataType::Float64),
        ("dec", DataType::Float64),
        ("snr", DataType::Float64),
    ])
}

pub(crate) fn event_epochs_schema() -> arrow::datatypes::SchemaRef {
    output::schema(&[
        ("event_id", DataType::Int64),
        ("epoch", DataType::Int32),
        ("time", DataType::Float64),
        ("mjd_utc", DataType::Float64),
        ("x", DataType::Float64),
        ("y", DataType::Float64),
        ("r_ap", DataType::Float64),
        ("r_in", DataType::Float64),
        ("r_out", DataType::Float64),
        ("flux", DataType::Float64),
        ("flux_err", DataType::Float64),
        ("rel_flux", DataType::Float64),
        ("rel_flux_err", DataType::Float64),
        ("detected", DataType::Boolean),
        ("flag", DataType::Int32),
        ("plane", DataType::Int32),
        ("ra", DataType::Float64),
        ("dec", DataType::Float64),
    ])
}

pub(crate) fn write_detections_stream(
    path: &Path, meta: &[(&str, String)], hits: &[Hit], wcs: &Wcs, offset_of: impl Fn(usize) -> Offset + Sync,
) -> Result<()> {
    let mut w = TableWriter::create(path, meta, detections_schema())?;
    for chunk in hits.chunks(ROW_GROUP_ROWS) {
        let sky: Vec<(f64, f64)> = chunk.par_iter().map(|h| wcs.to_world(h.x, h.y)).collect();
        w.write(vec![
            i32s(chunk.iter().map(|h| h.epoch as i32)),
            f64s(chunk.iter().map(|h| offset_of(h.epoch).place(h.x, h.y).0)),
            f64s(chunk.iter().map(|h| offset_of(h.epoch).place(h.x, h.y).1)),
            f64s(sky.iter().map(|p| p.0)),
            f64s(sky.iter().map(|p| p.1)),
            f64s(chunk.iter().map(|h| h.snr)),
        ])?;
    }
    w.finish()
}

/// Lag-1 autocorrelation score for slow variability of one star's good epochs.
pub(crate) fn star_drift_score(good: &[(usize, f64, f64)]) -> (f64, f64, usize) {
    if good.len() < 20 {
        return (f64::NAN, 0.0, 0);
    }
    let w: f64 = good.iter().map(|&(_, _, e)| e.powi(-2)).sum();
    let mean = good.iter().map(|&(_, f, e)| f * e.powi(-2)).sum::<f64>() / w;
    let u: Vec<f64> = good.iter().map(|&(_, f, e)| ((f - mean) / e).clamp(-10.0, 10.0)).collect();
    let v = u.windows(2).map(|w| w[0] * w[1]).sum::<f64>() / ((u.len() - 1) as f64).sqrt();
    let (k, top) = u.iter().enumerate().fold((0, 0.0f64), |a, (i, u)| if u.abs() > a.1 { (i, u.abs()) } else { a });
    (v, top, good[k].0)
}

/// Turn detections and precomputed slow-drift scores into events, strongest first.
#[allow(clippy::too_many_arguments)]
pub(crate) fn group_from_scores(
    hits: &[Hit], stars: &[Star], score: &[(f64, f64, usize)], times: &[f64],
    rate: Option<(f64, f64)>, exposure_s: f64, min_detections: usize, radius: f64,
) -> Vec<Event> {
    let mut used = vec![false; hits.len()];
    let mut out: Vec<Event> = Vec::new();
    let mut grid: std::collections::HashMap<(i32, i32), Vec<usize>> = Default::default();
    for (i, s) in stars.iter().enumerate() {
        grid.entry(((s.d.x / 4.0) as i32, (s.d.y / 4.0) as i32)).or_default().push(i);
    }
    let star_at = |x: f64, y: f64| {
        let (a, b) = ((x / 4.0) as i32, (y / 4.0) as i32);
        let d = |i: &usize| (stars[*i].d.x - x).hypot(stars[*i].d.y - y);
        (-1..=1)
            .flat_map(|i| (-1..=1).map(move |j| (a + i, b + j)))
            .filter_map(|k| grid.get(&k))
            .flatten()
            .copied()
            .filter(|i| d(i) <= radius)
            .min_by(|a, b| d(a).total_cmp(&d(b)))
    };
    // First, because a slow object lingers long enough in one place to pass for a stationary one.
    if let Some(rate) = rate {
        let trail = exposure_s / 86400.0;
        for (t, g) in events::moving(hits, &mut used, times, rate, 1.0, trail, min_detections.max(6)) {
            let p = *g.iter().max_by(|&&a, &&b| hits[a].snr.total_cmp(&hits[b].snr)).unwrap();
            out.push(Event { path: Place::Moving(t), star: None, snr: hits[p].snr, peak: hits[p].epoch, slow: false });
        }
    }
    for g in events::stationary(hits, &mut used, radius, min_detections) {
        let w: f64 = g.iter().map(|&i| hits[i].snr.abs()).sum();
        let (x, y) = g.iter().fold((0.0, 0.0), |a, &i| (a.0 + hits[i].x * hits[i].snr.abs() / w, a.1 + hits[i].y * hits[i].snr.abs() / w));
        let p = *g.iter().max_by(|&&a, &&b| hits[a].snr.abs().total_cmp(&hits[b].snr.abs())).unwrap();
        let star = star_at(x, y);
        let (x, y) = star.map_or((x, y), |i| (stars[i].d.x, stars[i].d.y));
        out.push(Event { path: Place::Fixed(x, y), star, snr: hits[p].snr.abs(), peak: hits[p].epoch, slow: false });
    }
    let known: std::collections::HashSet<usize> = out.iter().filter_map(|e| e.star).collect();
    let mut finite: Vec<f64> = score.iter().map(|s| s.0).filter(|v| v.is_finite()).collect();
    if finite.len() >= 50 {
        finite.sort_unstable_by(f64::total_cmp);
        let q = |f: f64| finite[(f * (finite.len() - 1) as f64) as usize];
        let (mid, width) = (q(0.5), ((q(0.8413) - q(0.1587)) / 2.0).max(1.0));
        for (i, (v, _, peak)) in score.iter().enumerate() {
            let z = (v - mid) / width;
            if z > 8.0 && !known.contains(&i) {
                out.push(Event { path: Place::Fixed(stars[i].d.x, stars[i].d.y), star: Some(i), snr: z, peak: *peak, slow: true });
            }
        }
    }
    out.sort_by(|a, b| b.snr.total_cmp(&a.snr));
    // Two groups can settle on one star; keep the stronger.
    let mut seen = std::collections::HashSet::new();
    out.retain(|e| e.star.is_none_or(|i| seen.insert(i)));
    out
}

/// Turn detections, and stars that vary, into events, strongest first.
fn group(s: &Stack, hits: &[Hit], stars: &[Star], curves: &[Phot], times: &[f64], c: &Config, radius: f64) -> Vec<Event> {
    let m = s.epochs.len();
    // Slow changes too faint for any single image: neighbouring epochs of a constant star are not correlated.
    let score: Vec<(f64, f64, usize)> = stars
        .par_iter()
        .zip(curves.par_chunks(m))
        .map(|(_, c)| {
            let good: Vec<(usize, f64, f64)> = c.iter().enumerate().filter(|(_, p)| p.flag == 0).map(|(e, p)| (e, p.flux, p.err)).collect();
            star_drift_score(&good)
        })
        .collect();
    group_from_scores(hits, stars, &score, times, c.rate, s.epochs[0].exposure, c.min_detections, radius)
}

pub(crate) fn write_sources_table(
    sources: &Path, meta: &[(&str, String)], stars: &[Star], ids: &[i64], keep: &[usize], r: Radii, ujy: f64,
) -> Result<()> {
    let col = |f: &dyn Fn(&Star) -> f64| f64s(keep.iter().map(|&i| f(&stars[i])));
    let same = |v: f64| f64s(keep.iter().map(move |_| v));
    output::table(
        sources,
        meta,
        vec![
            ("source_id", i64s(keep.iter().map(|&i| ids[i]))),
            ("ra", col(&|s| s.ra)),
            ("dec", col(&|s| s.dec)),
            ("x", col(&|s| s.d.x)),
            ("y", col(&|s| s.d.y)),
            ("ref_flux", col(&|s| s.flux * ujy)),
            ("ref_flux_err", col(&|s| s.err * ujy)),
            ("r_ap", same(r.ap)),
            ("r_in", same(r.inner)),
            ("r_out", same(r.outer)),
        ],
    )
}

#[allow(clippy::too_many_arguments)]
fn save_stars(sources: &Path, flux: &Path, meta: &[(&str, String)], stars: &[Star], curves: &[Phot], times: &[f64], r: Radii, ujy: f64) -> Result<()> {
    let id: Vec<i64> = stars.iter().map(|s| output::position_id(s.ra, s.dec)).collect();
    // One row per identifier, in case two stars share one.
    let mut seen = std::collections::HashSet::new();
    let keep: Vec<usize> = (0..stars.len()).filter(|&i| seen.insert(id[i])).collect();
    write_sources_table(sources, meta, stars, &id, &keep, r, ujy)?;
    let m = times.len();
    let mut w = TableWriter::create(flux, meta, flux_schema())?;
    if m == 0 || keep.is_empty() {
        return w.finish();
    }
    let stars_per_batch = (ROW_GROUP_ROWS / m).max(1);
    for star_chunk in keep.chunks(stars_per_batch) {
        let rows = || star_chunk.iter().flat_map(|&i| (0..m).map(move |e| (i, e)));
        let good = |i: usize, e: usize, v: f64| if curves[i * m + e].flag == 0 { v } else { f64::NAN };
        w.write(vec![
            i64s(rows().map(|(i, _)| id[i])),
            i32s(rows().map(|(_, e)| e as i32)),
            f64s(rows().map(|(_, e)| times[e])),
            f64s(rows().map(|(i, e)| good(i, e, 1.0 + curves[i * m + e].flux / stars[i].flux))),
            f64s(rows().map(|(i, e)| good(i, e, curves[i * m + e].err / stars[i].flux))),
            i32s(rows().map(|(i, e)| curves[i * m + e].flag)),
        ])?;
    }
    w.finish()
}

#[allow(clippy::too_many_arguments)]
fn save_events(
    s: &Stack, found: &[Event], detected: &[Vec<bool>], curves: &[Phot], refs: &[(f64, f64)], opp_shares: &[f64], stars: &[Star], times: &[f64], r: Radii, wcs: &Wcs,
    c: &Config, meta: &[(&str, String)], spot: &(dyn Fn(&Event, usize) -> (f64, f64) + Sync),
) -> Result<()> {
    let m = times.len();
    let u = s.ujy;
    let home = |e: &Event| match &e.path {
        Place::Fixed(x, y) => (*x, *y),
        Place::Moving(t) => t.at(times[e.peak]),
    };
    let sky: Vec<(f64, f64)> = found.iter().map(&home).map(|(x, y)| wcs.to_world(x, y)).collect();
    let mut taken = std::collections::HashSet::new();
    let id: Vec<i64> = sky
        .iter()
        .map(|p| {
            let mut i = output::position_id(p.0, p.1);
            while !taken.insert(i) {
                i += 1;
            }
            i
        })
        .collect();
    let mut plane = vec![None; m];
    s.epochs.iter().enumerate().filter(|(_, e)| e.planes.is_some()).enumerate().for_each(|(k, (e, _))| plane[e] = Some(k as i32));
    let rate = |e: &Event, f: fn(&Track) -> f64| match &e.path {
        Place::Moving(t) => f(t) / 24.0,
        _ => f64::NAN,
    };
    output::table(
        &c.out.join("events.parquet"),
        meta,
        vec![
            ("event_id", i64s(id.iter().copied())),
            ("kind", strings(found.iter().map(|e| {
                Some(match (&e.path, e.star) {
                    (Place::Moving(_), _) => "moving",
                    (_, Some(_)) => "variable",
                    _ => "transient",
                }.to_string())
            }))),
            ("ra", f64s(sky.iter().map(|p| p.0))),
            ("dec", f64s(sky.iter().map(|p| p.1))),
            ("x", f64s(found.iter().map(|e| home(e).0))),
            ("y", f64s(found.iter().map(|e| home(e).1))),
            ("snr", f64s(found.iter().map(|e| e.snr))),
            ("n_detections", i32s(detected.iter().map(|d| d.iter().filter(|v| **v).count() as i32))),
            ("peak_epoch", i32s(found.iter().map(|e| e.peak as i32))),
            ("ref_flux", f64s(refs.iter().map(|r| r.0 * u))),
            ("ref_flux_err", f64s(refs.iter().map(|r| r.1 * u))),
            ("rate_x", f64s(found.iter().map(|e| rate(e, |t| t.vx)))),
            ("rate_y", f64s(found.iter().map(|e| rate(e, |t| t.vy)))),
            ("source_id", i64_opt(found.iter().map(|e| e.star.map(|i| output::position_id(stars[i].ra, stars[i].dec))))),
            ("cutout_path", strings(id.iter().map(|i| Some(format!("cutouts/{i}.fits"))))),
            ("opposite_share", f64s(opp_shares.iter().copied())),
        ],
    )?;
    // Rows sorted by event_id, then epoch, streamed in bounded row groups.
    let mut order: Vec<usize> = (0..found.len()).collect();
    order.sort_by_key(|&i| id[i]);
    let p = |i: usize, e: usize| &curves[i * m + e];
    let place = |i: usize, e: usize| {
        let (x, y) = spot(&found[i], e);
        // The offset changes so slowly over the field that taking it at the image's position makes no difference.
        let o = s.epochs[e].offset.at(x, y);
        wcs.to_world(x - o.0, y - o.1)
    };
    let rf = |i: usize| if refs[i].0 > 0.0 { refs[i].0 } else { f64::NAN };
    let mut ew = TableWriter::create(&c.out.join("event_epochs.parquet"), meta, event_epochs_schema())?;
    if m > 0 && !order.is_empty() {
        let events_per_batch = (ROW_GROUP_ROWS / m).max(1);
        for ev_chunk in order.chunks(events_per_batch) {
            let rows = || ev_chunk.iter().flat_map(|&i| (0..m).map(move |e| (i, e)));
            ew.write(vec![
                i64s(rows().map(|(i, _)| id[i])),
                i32s(rows().map(|(_, e)| e as i32)),
                f64s(rows().map(|(_, e)| times[e])),
                f64s(rows().map(|(_, e)| s.epochs[e].mjd_utc)),
                f64s(rows().map(|(i, e)| spot(&found[i], e).0)),
                f64s(rows().map(|(i, e)| spot(&found[i], e).1)),
                f64s(rows().map(|_| r.ap)),
                f64s(rows().map(|_| r.inner)),
                f64s(rows().map(|_| r.outer)),
                f64s(rows().map(|(i, e)| p(i, e).flux * u)),
                f64s(rows().map(|(i, e)| p(i, e).err * u)),
                f64s(rows().map(|(i, e)| 1.0 + p(i, e).flux / rf(i))),
                f64s(rows().map(|(i, e)| p(i, e).err / rf(i))),
                bools(rows().map(|(i, e)| detected[i][e])),
                i32s(rows().map(|(i, e)| p(i, e).flag)),
                i32_opt(rows().map(|(_, e)| plane[e])),
                f64s(rows().map(|(i, e)| place(i, e).0)),
                f64s(rows().map(|(i, e)| place(i, e).1)),
            ])?;
        }
    }
    ew.finish()?;
    let live_epochs: Vec<usize> = (0..m).filter(|&k| s.epochs[k].planes.is_some()).collect();
    found.par_iter().zip(&id).try_for_each(|(e, id)| {
        const MARGIN: usize = 20;
        let (mut a, mut b) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
        for &k in &live_epochs {
            let (x, y) = spot(e, k);
            a = (a.0.min(x), a.1.min(y));
            b = (b.0.max(x), b.1.max(y));
        }
        let lo = |v: f64| (v.round() - MARGIN as f64).max(0.0) as usize;
        let hi = |v: f64, n: usize| ((v.round() + MARGIN as f64).max(0.0) as usize + 1).min(n);
        let (x0, y0, x1, y1) = (lo(a.0), lo(a.1), hi(b.0, s.nx), hi(b.1, s.ny));
        if x0 >= x1 || y0 >= y1 {
            bail!("event {id} is off the image");
        }
        let per_plane = matches!(e.path, Place::Moving(_)) && (x1 - x0).max(y1 - y0) > MAX_STATIC_CUTOUT_SIDE;
        let n = live_epochs.len();
        if per_plane {
            let (w, h) = ((2 * MARGIN + 1).min(s.nx), (2 * MARGIN + 1).min(s.ny));
            let clamp_origin = |x: f64, y: f64| {
                let ox = (x.round() as i64 - MARGIN as i64).clamp(0, (s.nx - w) as i64) as usize;
                let oy = (y.round() as i64 - MARGIN as i64).clamp(0, (s.ny - h) as i64) as usize;
                (ox, oy)
            };
            let (px, py) = spot(e, e.peak);
            let (rx0, ry0) = clamp_origin(px, py);
            let mut ref_cards = s.wcs.cards(rx0 as f64, ry0 as f64);
            ref_cards.push(("X0".into(), rx0.to_string()));
            ref_cards.push(("Y0".into(), ry0.to_string()));
            let mut cube_cards = ref_cards.clone();
            cube_cards.push(("PERPLANE".into(), "T".into()));
            let mut r = Vec::with_capacity(w * h);
            (ry0..ry0 + h).for_each(|y| r.extend_from_slice(&s.reference.data[y * s.nx + rx0..][..w]));
            let (mut sci, mut diff, mut offsets) = (Vec::with_capacity(w * h * n), Vec::with_capacity(w * h * n), Vec::with_capacity(2 * n));
            for &k in &live_epochs {
                let (cx, cy) = spot(e, k);
                let (ox, oy) = clamp_origin(cx, cy);
                offsets.push(ox as f32);
                offsets.push(oy as f32);
                let p = s.epochs[k].planes.as_ref().unwrap();
                for (plane_ref, out) in [(&p.science, &mut sci), (p.diff(), &mut diff)] {
                    (oy..oy + h).for_each(|y| out.extend(plane_ref.half()[y * s.nx + ox..][..w].iter().map(|v| v.to_f32())));
                }
            }
            let mut f = Vec::new();
            fits::hdu(&mut f, None, &[], &[], &[]);
            fits::hdu(&mut f, Some("REF"), &[w, h], &r, &ref_cards);
            fits::hdu(&mut f, Some("SCI"), &[w, h, n], &sci, &cube_cards);
            fits::hdu(&mut f, Some("DIFF"), &[w, h, n], &diff, &cube_cards);
            fits::hdu(&mut f, Some("OFFSETS"), &[2, n], &offsets, &[]);
            fits::write(&c.out.join(format!("cutouts/{id}.fits")), &f)
        } else {
            let (w, h) = (x1 - x0, y1 - y0);
            let cut = |d: &[f32], out: &mut Vec<f32>| (y0..y1).for_each(|y| out.extend_from_slice(&d[y * s.nx + x0..][..w]));
            let mut cards = s.wcs.cards(x0 as f64, y0 as f64);
            cards.push(("X0".into(), x0.to_string()));
            cards.push(("Y0".into(), y0.to_string()));
            let (mut r, mut sci, mut diff) = (Vec::new(), Vec::new(), Vec::new());
            cut(&s.reference.data, &mut r);
            for p in s.epochs.iter().filter_map(|e| e.planes.as_ref()) {
                for (p, out) in [(&p.science, &mut sci), (p.diff(), &mut diff)] {
                    (y0..y1).for_each(|y| out.extend(p.half()[y * s.nx + x0..][..w].iter().map(|v| v.to_f32())));
                }
            }
            let mut f = Vec::new();
            fits::hdu(&mut f, None, &[], &[], &[]);
            fits::hdu(&mut f, Some("REF"), &[w, h], &r, &cards);
            fits::hdu(&mut f, Some("SCI"), &[w, h, n], &sci, &cards);
            fits::hdu(&mut f, Some("DIFF"), &[w, h, n], &diff, &cards);
            fits::write(&c.out.join(format!("cutouts/{id}.fits")), &f)
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs hold three planes per image open, so they must not use up the limit on open files, often 1024.
    #[test]
    fn planes_hold_no_open_files() {
        let path = std::env::temp_dir().join(format!("diffphot-plane-{}", std::process::id()));
        let p = Plane::save(&path, &[1.5; 4096]).unwrap();
        let open = std::fs::read_dir("/proc/self/fd").map(|d| d.flatten().filter(|f| std::fs::read_link(f.path()).is_ok_and(|t| t == path)).count());
        std::fs::remove_file(&path).unwrap();
        assert!(p.full().iter().all(|v| *v == 1.5));
        assert_eq!(open.unwrap_or(0), 0);
    }

    /// A pixel that is always bright stands out from its neighbours only once the sky is taken away.
    #[test]
    fn hot_pixels_are_not_stars() {
        let n = 128;
        let mut d = vec![2f32; n * n];
        d[40 * n + 40] += 3.0;
        for j in 0..n {
            for i in 0..n {
                let r2 = (i as f32 - 90.0).powi(2) + (j as f32 - 90.0).powi(2);
                d[j * n + i] += 3.0 * (-r2 / (2.0 * 0.68 * 0.68)).exp();
            }
        }
        let at = |x: f64, y: f64| Detection { x, y, snr: 50.0, pixels: 1 };
        let sky = detect::background(&d, n, 32);
        let flat: Vec<f32> = d.iter().zip(&sky).map(|(d, b)| d - b).collect();
        assert!(star_like(&d, n, n, &at(40.0, 40.0)), "the sky hides it");
        assert!(!star_like(&flat, n, n, &at(40.0, 40.0)));
        assert!(star_like(&flat, n, n, &at(90.0, 90.0)));
    }
}
