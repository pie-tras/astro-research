//! From image files to the run directory: subtract, find, measure, save.

use crate::aperture::{self, Phot, Radii};
use crate::detect::{self, Detection};
use crate::events::{self, Hit, Track};
use crate::fits::{self, Image};
use crate::frame::{self, Frame};
use crate::output::{self, bools, f64s, i32_opt, i32s, i64_opt, i64s, strings};
use crate::wcs::{Tan, Wcs};
use crate::{kernel, phase, resample};
use anyhow::{Context, Result, bail, ensure};
use half::f16;
use half::slice::HalfFloatSliceExt;
use memmap2::MmapMut;
use rayon::prelude::*;
use std::path::{Path, PathBuf};
use std::time::Instant;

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
fn inject(f: &mut Frame, fakes: &[Fake], fwhm: f64) {
    let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
    let (nx, ny) = (f.image.nx as i64, f.image.ny as i64);
    for s in fakes.iter().filter(|s| (s.start..=s.end).contains(&f.mjd_utc)) {
        let Some((x, y)) = f.wcs.to_pixel(s.ra, s.dec, (nx as f64 / 2.0, ny as f64 / 2.0)) else { continue };
        let share = |p: i64, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        let r = (3.0 * fwhm).ceil() as i64;
        for j in (y as i64 - r).max(0)..=(y as i64 + r).min(ny - 1) {
            for i in (x as i64 - r).max(0)..=(x as i64 + r).min(nx - 1) {
                f.image.data[(j * nx + i) as usize] += (s.flux / f.ujy * share(i, x) * share(j, y)) as f32;
            }
        }
    }
}

/// A scratch plane on disk, mapped into memory. Half precision halves the disk traffic, which limits the speed; its
/// rounding is at most 1/2000 of a pixel's value, well under the noise of these images.
struct Plane(MmapMut);

impl Plane {
    fn save(path: &Path, data: &[f32]) -> Result<Plane> {
        let mut half = vec![f16::ZERO; data.len()];
        half.par_chunks_mut(1 << 16).zip(data.par_chunks(1 << 16)).for_each(|(h, d)| h.convert_from_f32_slice(d));
        // SAFETY: f16 is two plain bytes.
        let bytes = unsafe { std::slice::from_raw_parts(half.as_ptr().cast::<u8>(), std::mem::size_of_val(&half[..])) };
        std::fs::write(path, bytes).with_context(|| path.display().to_string())?;
        Plane::open(path)
    }
    fn open(path: &Path) -> Result<Plane> {
        let f = std::fs::File::open(path).with_context(|| path.display().to_string())?;
        // SAFETY: the scratch files belong to this process, which does not change them once they are read. The map is
        // private: writing to it copies the page in memory.
        Ok(Plane(unsafe { memmap2::MmapOptions::new().map_copy(&f)? }))
    }
    fn half(&self) -> &[f16] {
        // SAFETY: a mapping is page-aligned and any bit pattern is a valid f16.
        let (a, v, b) = unsafe { self.0.align_to::<f16>() };
        assert!(a.is_empty() && b.is_empty());
        v
    }
    fn set(&mut self, i: usize, v: f32) {
        self.0[2 * i..2 * i + 2].copy_from_slice(&f16::from_f32(v).to_bits().to_ne_bytes());
    }
    fn full(&self) -> Vec<f32> {
        let h = self.half();
        let mut out = vec![0f32; h.len()];
        out.par_chunks_mut(1 << 16).zip(h.par_chunks(1 << 16)).for_each(|(o, h)| h.convert_to_f32_slice(o));
        out
    }
}

/// Writable planes that threads fill in separate rows.
struct Shared(*mut f16, usize);
// SAFETY: `row` is only called with distinct rows from different threads.
unsafe impl Sync for Shared {}
impl Shared {
    /// SAFETY: no two live slices may cover the same row.
    #[allow(clippy::mut_from_ref)]
    unsafe fn row(&self, y: usize, nx: usize) -> &mut [f16] {
        assert!((y + 1) * nx <= self.1);
        unsafe { std::slice::from_raw_parts_mut(self.0.add(y * nx), nx) }
    }
}

struct Epoch {
    name: String,
    mjd_utc: f64,
    time: f64,
    exposure: f64,
    fwhm: Option<f64>,
    /// Whole-pixel shift from reference to detector, and the sub-pixel rest.
    shift: (i32, i32),
    offset: (f64, f64),
    /// Outline on the sky: RA and Dec of each corner in turn.
    corners: Vec<f64>,
    /// Barycentric position of the telescope, km.
    observer: [f64; 3],
    /// Version of the calibration that made the image.
    version: Option<String>,
    planes: Option<Planes>,
    /// Scatter of the significance map; multiplies the pixel errors.
    noise: f64,
    /// Throughput relative to the other epochs, from the stars.
    scale: f64,
}

struct Planes {
    science: Plane,
    sigma: Plane,
    diff: Plane,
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

fn roman_stack(c: &Config) -> Result<Stack> {
    let first = frame::roman(&c.inputs[typical_pointing(&c.inputs)?])?;
    let (nx, ny) = (first.image.nx, first.image.ny);
    let points = [(nx as f64 / 2.0, ny as f64 / 2.0), (100.0, 100.0), (nx as f64 - 100.0, 100.0), (100.0, ny as f64 - 100.0), (nx as f64 - 100.0, ny as f64 - 100.0)];
    let sky = points.map(|(x, y)| first.wcs.to_world(x, y));
    let load = |(i, path): (usize, &PathBuf)| -> Result<Epoch> {
        let mut f = frame::roman(path)?;
        inject(&mut f, &c.inject, frame::roman_fwhm(&first.filter));
        ensure!((f.image.nx, f.image.ny) == (nx, ny) && f.filter == first.filter && f.instrument == first.instrument, "{}: another size, filter or detector", f.name);
        let mut d = [(0.0, 0.0); 5];
        for ((d, p), s) in d.iter_mut().zip(points).zip(sky) {
            let q = f.wcs.to_pixel(s.0, s.1, p).with_context(|| format!("{}: bad WCS", f.name))?;
            *d = (q.0 - p.0, q.1 - p.1);
        }
        let m = (d.iter().map(|d| d.0).sum::<f64>() / 5.0, d.iter().map(|d| d.1).sum::<f64>() / 5.0);
        let spread = d.iter().map(|d| (d.0 - m.0).hypot(d.1 - m.1)).fold(0.0, f64::max);
        let shift = (m.0.round() as i32, m.1.round() as i32);
        let mut e = epoch(&f, sky[0], shift, (m.0 - shift.0 as f64, m.1 - shift.1 as f64));
        if spread > 0.1 || m.0.abs().max(m.1.abs()) > nx as f64 / 2.0 {
            eprintln!("{}: left out, it is rotated or far away from the others", f.name);
            return Ok(e);
        }
        let science = shifted(&f.image.data, nx, shift, f32::NAN);
        let sigma = shifted(&f.sigma, nx, shift, 0.0);
        let at = |k: &str| c.work.join(format!("{i:05}.{k}"));
        std::fs::File::create(at("diff"))?.set_len((nx * ny * 2) as u64)?;
        e.planes = Some(Planes { science: Plane::save(&at("sci"), &science)?, sigma: Plane::save(&at("err"), &sigma)?, diff: Plane::open(&at("diff"))? });
        Ok(e)
    };
    let mut epochs = c.inputs.par_iter().enumerate().map(load).collect::<Result<Vec<_>>>()?;
    let (mut offsets, mut sci, mut sig, mut maps) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for (i, e) in epochs.iter().enumerate() {
        if let Some(p) = &e.planes {
            offsets.push(e.offset);
            sci.push(p.science.half());
            sig.push(p.sigma.half());
            let f = std::fs::File::options().read(true).write(true).open(c.work.join(format!("{i:05}.diff")))?;
            // SAFETY: nothing reads the difference planes until this map is dropped.
            maps.push(unsafe { MmapMut::map_mut(&f)? });
        }
    }
    let n = offsets.len();
    ensure!(n >= 5, "only {n} images line up");
    let degree = c.degree.unwrap_or_else(|| phase::auto_degree(&offsets));
    ensure!(degree <= 5 && phase::terms(degree) + 3 <= n, "degree {degree} needs more images");
    eprintln!("reference: degree {degree} in the dither phase, {} terms, {n} images", phase::terms(degree));
    let fit = phase::Fit::new(&offsets, degree);
    let out: Vec<Shared> = maps.iter_mut().map(|m| Shared(m.as_mut_ptr().cast(), nx * ny)).collect();
    let mut reference = Image::new(nx, ny, f32::NAN);
    let mut ref_sigma = vec![0f32; nx * ny];
    let mut excess = vec![1f32; nx * ny];
    let gain = (phase::terms(degree) as f32 / n as f32).sqrt();
    let rows = reference.data.par_chunks_mut(nx).zip(ref_sigma.par_chunks_mut(nx)).zip(excess.par_chunks_mut(nx));
    rows.enumerate().for_each_init(
        || (vec![0f32; nx * n], vec![0f32; nx * n], vec![0f32; nx * n], vec![0f32; nx], phase::Work::default(), Vec::new()),
        |(val, err, res, line, w, tmp), (y, ((r, rs), ex))| {
            for (e, s) in sci.iter().enumerate() {
                s[y * nx..][..nx].convert_to_f32_slice(line);
                scatter_row(line, val, e, n);
            }
            for (e, s) in sig.iter().enumerate() {
                s[y * nx..][..nx].convert_to_f32_slice(line);
                scatter_row(line, err, e, n);
            }
            for x in 0..nx {
                let (v, s, d) = (&val[x * n..][..n], &err[x * n..][..n], &mut res[x * n..][..n]);
                let good = s.iter().filter(|s| **s > 0.0 && s.is_finite());
                let floor = good.clone().sum::<f32>() / good.count().max(1) as f32;
                r[x] = fit.pixel(v, floor, w, d);
                rs[x] = floor * gain;
                ex[x] = temporal(d, |i| s[i], tmp);
            }
            for (e, o) in out.iter().enumerate() {
                // SAFETY: each row is handled by one thread, and each epoch has its own map.
                let o = unsafe { o.row(y, nx) };
                line.iter_mut().zip(res.chunks_exact(n)).for_each(|(l, r)| *l = r[e]);
                o.convert_from_f32_slice(line);
            }
        },
    );
    drop(out);
    drop(maps);
    // Map the finished planes again: whether an older private map shows what was written since is not specified.
    for (i, e) in epochs.iter_mut().enumerate() {
        if let Some(p) = &mut e.planes {
            p.diff = Plane::open(&c.work.join(format!("{i:05}.diff")))?;
        }
    }
    // A single defect near the frame's edge can lack a scatter; treat its neighbours normally.
    excess.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = 1.0);
    epochs.sort_by(|a, b| a.time.total_cmp(&b.time));
    let bg = detect::background(&reference.data, nx, 64);
    let flat: Vec<f32> = reference.data.iter().zip(&bg).map(|(a, b)| a - b).collect();
    let residue = residue(&flat, nx, 0.01, 0);
    let (wcs, worst) = Tan::fit(&first.wcs, nx, ny)?;
    eprintln!("TAN-SIP fit to the Roman WCS: largest error {worst:.1e} px");
    let fwhm = frame::roman_fwhm(&first.filter);
    Ok(Stack { instrument: first.instrument, filter: first.filter, nx, ny, reference, ref_sigma, excess, residue, epochs, wcs, ujy: first.ujy, fwhm, degree: Some(degree) })
}

/// The image whose corners lie closest to the median position of all images' corners. The grid of the reference
/// is taken from it, so that one image with a poor WCS cannot spoil the run.
fn typical_pointing(inputs: &[PathBuf]) -> Result<usize> {
    let at = [(0.0, 0.0), (4087.0, 0.0), (0.0, 4087.0), (4087.0, 4087.0)];
    let corners: Vec<[(f64, f64); 4]> = inputs.par_iter().map(|p| frame::roman_wcs(p).map(|w| at.map(|(x, y)| w.to_world(x, y)))).collect::<Result<_>>()?;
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
    Ok((0..flat.len()).min_by(|&a, &b| off(&flat[a]).total_cmp(&off(&flat[b]))).unwrap())
}

/// Outer corners of an image, in order around it.
fn outline(w: &Wcs, nx: usize, ny: usize) -> Vec<f64> {
    let (x, y) = (nx as f64 - 0.5, ny as f64 - 0.5);
    [(-0.5, -0.5), (x, -0.5), (x, y), (-0.5, y)].iter().flat_map(|p| <[f64; 2]>::from(w.to_world(p.0, p.1))).collect()
}

fn epoch(f: &Frame, sky: (f64, f64), shift: (i32, i32), offset: (f64, f64)) -> Epoch {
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
        planes: None,
        noise: 1.0,
        scale: 1.0,
    }
}

/// `out(x, y) = data(x + shift.0, y + shift.1)`.
fn shifted(data: &[f32], nx: usize, shift: (i32, i32), fill: f32) -> Vec<f32> {
    let ny = data.len() / nx;
    let mut out = vec![fill; data.len()];
    let (dx, dy) = (shift.0 as i64, shift.1 as i64);
    let (a, b) = ((-dx).max(0) as usize, (nx as i64 - dx.max(0)) as usize);
    for (y, o) in out.chunks_exact_mut(nx).enumerate() {
        let s = y as i64 + dy;
        if s >= 0 && s < ny as i64 {
            o[a..b].copy_from_slice(&data[(s * nx as i64 + a as i64 + dx) as usize..][..b - a]);
        }
    }
    out
}

/// Put a row into column `e` of a pixel by epoch table.
fn scatter_row(row: &[f32], table: &mut [f32], e: usize, n: usize) {
    for (v, t) in row.iter().zip(table.chunks_exact_mut(n)) {
        t[e] = *v;
    }
}

/// Robust scatter over time of a pixel's residual over its error, at least 1.
fn temporal(d: &[f32], sigma: impl Fn(usize) -> f32, tmp: &mut Vec<f32>) -> f32 {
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
fn residue(flat: &[f32], nx: usize, fraction: f32, reach: usize) -> Vec<f32> {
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
            let mut e = epoch(&f, centre, (0, 0), (0.0, 0.0));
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
            e.planes = Some(Planes { science: Plane::save(&at("sci"), &science)?, sigma: Plane::save(&at("err"), &err)?, diff: Plane::save(&at("diff"), &diff.data)? });
            Ok((e, f.filter))
        })
        .collect::<Result<_>>()?;
    let filter = frames[0].1.clone();
    ensure!(frames.iter().all(|f| f.1 == filter), "the images are in different filters");
    let mut epochs: Vec<Epoch> = frames.into_iter().map(|f| f.0).collect();
    epochs.sort_by(|a, b| a.time.total_cmp(&b.time));
    let mut excess = vec![1f32; nx * ny];
    {
        let p: Vec<(&[f16], &[f16])> = epochs.iter().filter_map(|e| e.planes.as_ref()).map(|p| (p.diff.half(), p.sigma.half())).collect();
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
            let (d, err) = (&p.diff.full()[..], p.sigma.full());
            let mut snr = detect::snr_map(d, |i| (err[i] * excess[i]).hypot(residue[i]), nx, e.fwhm.unwrap_or(ref_fwhm));
            e.noise = detect::scatter(&snr);
            snr.iter_mut().for_each(|v| *v /= e.noise as f32);
            detect::groups(&snr, nx, 3.0, c.threshold as f32, 400)
                .iter()
                .filter(|h| star_like(d, nx, ny, h))
                .map(|h| Hit::new(i, h, e.offset, e.shift))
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
fn star_like(d: &[f32], nx: usize, ny: usize, h: &Detection) -> bool {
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

struct Star {
    d: Detection,
    ra: f64,
    dec: f64,
    flux: f64,
    err: f64,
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
            let (d, sig) = (p.diff.half(), p.sigma.half());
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
struct Floor(Vec<(f64, f64)>);

impl Floor {
    fn new(stars: &[Star], curves: &[Phot], m: usize) -> Floor {
        let mut v: Vec<(f64, f64)> = stars
            .par_iter()
            .zip(curves.par_chunks(m))
            .filter_map(|(s, c)| {
                let good: Vec<&Phot> = c.iter().filter(|p| p.flag == 0).collect();
                if good.len() < 5 || s.flux <= 0.0 {
                    return None;
                }
                let med = |mut v: Vec<f64>| {
                    v.sort_unstable_by(f64::total_cmp);
                    v[v.len() / 2]
                };
                let centre = med(good.iter().map(|p| p.flux).collect());
                let scatter = 1.4826 * med(good.iter().map(|p| (p.flux - centre).abs()).collect());
                let err = med(good.iter().map(|p| p.err).collect());
                Some((s.flux.log10(), (scatter * scatter - err * err) / (s.flux * s.flux)))
            })
            .collect();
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
    fn at(&self, flux: f64) -> f64 {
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

enum Place {
    Fixed(f64, f64),
    Moving(Track),
}

struct Event {
    path: Place,
    star: Option<usize>,
    snr: f64,
    peak: usize,
    /// Found because its light curve drifts, not by detections in single images.
    slow: bool,
}

/// An object that crosses only a few pixels an hour is itself in many of the images its reference is made from. Fit the
/// pixels it crosses again, leaving out the images that have it within `reach`, and correct the difference images.
fn without_movers(s: &mut Stack, tracks: &[Track], degree: usize, reach: f64) {
    let (nx, ny) = (s.nx, s.ny);
    let live: Vec<usize> = (0..s.epochs.len()).filter(|&e| s.epochs[e].planes.is_some()).collect();
    let offsets: Vec<(f64, f64)> = live.iter().map(|&e| s.epochs[e].offset).collect();
    let fit = phase::Fit::new(&offsets, degree);
    // The object's place in each image, with half its trail added to the reach.
    let spots: Vec<Vec<(f64, f64, f64)>> = live
        .iter()
        .map(|&e| {
            let ep = &s.epochs[e];
            let trail = ep.exposure / 86400.0 / 2.0;
            tracks.iter().map(|t| (t.at(ep.time), t.vx.hypot(t.vy) * trail)).map(|((x, y), l)| (x + ep.offset.0, y + ep.offset.1, reach + l)).collect()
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
    let n = live.len();
    let (mut w, mut out) = (phase::Work::default(), vec![0f32; n]);
    for (y, x) in pixels {
        let i = y * nx + x;
        let all: Vec<f32> = live.iter().map(|&e| s.epochs[e].planes.as_ref().unwrap().science.half()[i].to_f32()).collect();
        let kept: Vec<f32> = all.iter().enumerate().map(|(k, v)| if near(k, x, y) { f32::NAN } else { *v }).collect();
        let sigma: f32 = live.iter().map(|&e| s.epochs[e].planes.as_ref().unwrap().sigma.half()[i].to_f32()).sum::<f32>() / n as f32;
        let Some(c) = fit.model(&kept, sigma, &mut w, &mut out) else { continue };
        s.reference.data[i] = c;
        for (k, &e) in live.iter().enumerate() {
            s.epochs[e].planes.as_mut().unwrap().diff.set(i, all[k] - out[k]);
        }
    }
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
                    own = light_curves(s, radii, 1, |_, k| (x + s.epochs[k].offset.0, y + s.epochs[k].offset.1));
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
                    let d = p.diff.half()[at].to_f64();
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
    let offsets: Vec<(f64, f64)> = s.epochs.iter().map(|e| e.offset).collect();
    let mut curves = light_curves(s, radii, stars.len(), |i, e| (stars[i].d.x + offsets[e].0, stars[i].d.y + offsets[e].1));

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
        Place::Fixed(x, y) => (x + offsets[k].0, y + offsets[k].1),
        Place::Moving(t) => {
            let (x, y) = t.at(times[k]);
            (x + offsets[k].0, y + offsets[k].1)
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
            let cards = s.wcs.cards(-e.offset.0, -e.offset.1);
            let save = |kind: &str, d: &[f32]| -> Result<Option<String>> {
                let name = format!("frames/{i:05}_{kind}.fits");
                let mut b = Vec::new();
                fits::hdu(&mut b, None, &[nx, ny], d, &cards);
                fits::write(&at(&name), &b)?;
                Ok(Some(name))
            };
            frames[i] = (save("sci", &p.science.full())?, save("diff", &p.diff.full())?);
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
    let sky: Vec<(f64, f64)> = hits.par_iter().map(|h| wcs.to_world(h.x, h.y)).collect();
    output::table(
        &at("detections.parquet"),
        &meta,
        vec![
            ("epoch", i32s(hits.iter().map(|h| h.epoch as i32))),
            ("x", f64s(hits.iter().map(|h| h.x + ep[h.epoch].offset.0))),
            ("y", f64s(hits.iter().map(|h| h.y + ep[h.epoch].offset.1))),
            ("ra", f64s(sky.iter().map(|p| p.0))),
            ("dec", f64s(sky.iter().map(|p| p.1))),
            ("snr", f64s(hits.iter().map(|h| h.snr))),
        ],
    )?;
    save_stars(&at("sources.parquet"), &at("flux.parquet"), &meta, &stars, &curves, &times, radii, s.ujy)?;
    save_events(s, &found, &detected, &ev_curves, &ev_ref, &stars, &times, radii, &wcs, c, &meta, &spot)?;
    eprintln!("saved to {} in {:.1?}", c.out.display(), t.elapsed());
    Ok(())
}

/// Turn detections, and stars that vary, into events, strongest first.
fn group(s: &Stack, hits: &[Hit], stars: &[Star], curves: &[Phot], times: &[f64], c: &Config, radius: f64) -> Vec<Event> {
    let m = s.epochs.len();
    let mut used = vec![false; hits.len()];
    let mut out: Vec<Event> = Vec::new();
    let mut grid: std::collections::HashMap<(i32, i32), Vec<usize>> = Default::default();
    for (i, s) in stars.iter().enumerate() {
        grid.entry(((s.d.x / 4.0) as i32, (s.d.y / 4.0) as i32)).or_default().push(i);
    }
    let star_at = |x: f64, y: f64| {
        let (a, b) = ((x / 4.0) as i32, (y / 4.0) as i32);
        let d = |i: &usize| (stars[*i].d.x - x).hypot(stars[*i].d.y - y);
        (-1..=1).flat_map(|i| (-1..=1).map(move |j| (a + i, b + j))).filter_map(|k| grid.get(&k)).flatten().copied().filter(|i| d(i) <= radius).min_by(|a, b| d(a).total_cmp(&d(b)))
    };
    // First, because a slow object lingers long enough in one place to pass for a stationary one.
    if let Some(rate) = c.rate {
        let trail = s.epochs[0].exposure / 86400.0;
        for (t, g) in events::moving(hits, &mut used, times, rate, 1.0, trail, c.min_detections.max(6)) {
            let p = *g.iter().max_by(|&&a, &&b| hits[a].snr.total_cmp(&hits[b].snr)).unwrap();
            out.push(Event { path: Place::Moving(t), star: None, snr: hits[p].snr, peak: hits[p].epoch, slow: false });
        }
    }
    for g in events::stationary(hits, &mut used, radius, c.min_detections) {
        let w: f64 = g.iter().map(|&i| hits[i].snr.abs()).sum();
        let (x, y) = g.iter().fold((0.0, 0.0), |a, &i| (a.0 + hits[i].x * hits[i].snr.abs() / w, a.1 + hits[i].y * hits[i].snr.abs() / w));
        let p = *g.iter().max_by(|&&a, &&b| hits[a].snr.abs().total_cmp(&hits[b].snr.abs())).unwrap();
        let star = star_at(x, y);
        let (x, y) = star.map_or((x, y), |i| (stars[i].d.x, stars[i].d.y));
        out.push(Event { path: Place::Fixed(x, y), star, snr: hits[p].snr.abs(), peak: hits[p].epoch, slow: false });
    }
    let known: std::collections::HashSet<usize> = out.iter().filter_map(|e| e.star).collect();
    // Slow changes too faint for any single image: neighbouring epochs of a constant star are not correlated.
    let score: Vec<(f64, f64, usize)> = stars
        .par_iter()
        .zip(curves.par_chunks(m))
        .map(|(_, c)| {
            let good: Vec<(usize, &Phot)> = c.iter().enumerate().filter(|(_, p)| p.flag == 0).collect();
            if good.len() < 20 {
                return (f64::NAN, 0.0, 0);
            }
            let w: f64 = good.iter().map(|(_, p)| p.err.powi(-2)).sum();
            let mean = good.iter().map(|(_, p)| p.flux * p.err.powi(-2)).sum::<f64>() / w;
            let u: Vec<f64> = good.iter().map(|(_, p)| ((p.flux - mean) / p.err).clamp(-10.0, 10.0)).collect();
            let v = u.windows(2).map(|w| w[0] * w[1]).sum::<f64>() / ((u.len() - 1) as f64).sqrt();
            let (k, top) = u.iter().enumerate().fold((0, 0.0f64), |a, (i, u)| if u.abs() > a.1 { (i, u.abs()) } else { a });
            (v, top, good[k].0)
        })
        .collect();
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

#[allow(clippy::too_many_arguments)]
fn save_stars(sources: &Path, flux: &Path, meta: &[(&str, String)], stars: &[Star], curves: &[Phot], times: &[f64], r: Radii, ujy: f64) -> Result<()> {
    let id: Vec<i64> = stars.iter().map(|s| output::position_id(s.ra, s.dec)).collect();
    // One row per identifier, in case two stars share one.
    let mut seen = std::collections::HashSet::new();
    let keep: Vec<usize> = (0..stars.len()).filter(|&i| seen.insert(id[i])).collect();
    let col = |f: &dyn Fn(&Star) -> f64| f64s(keep.iter().map(|&i| f(&stars[i])));
    let same = |v: f64| f64s(keep.iter().map(move |_| v));
    output::table(
        sources,
        meta,
        vec![
            ("source_id", i64s(keep.iter().map(|&i| id[i]))),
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
    )?;
    let m = times.len();
    let rows = || keep.iter().flat_map(|&i| (0..m).map(move |e| (i, e)));
    let good = |i: usize, e: usize, v: f64| if curves[i * m + e].flag == 0 { v } else { f64::NAN };
    output::table(
        flux,
        meta,
        vec![
            ("source_id", i64s(rows().map(|(i, _)| id[i]))),
            ("epoch", i32s(rows().map(|(_, e)| e as i32))),
            ("g_obs_time", f64s(rows().map(|(_, e)| times[e]))),
            ("g_flux", f64s(rows().map(|(i, e)| good(i, e, 1.0 + curves[i * m + e].flux / stars[i].flux)))),
            ("g_flux_error", f64s(rows().map(|(i, e)| good(i, e, curves[i * m + e].err / stars[i].flux)))),
            ("flag", i32s(rows().map(|(i, e)| curves[i * m + e].flag))),
        ],
    )
}


#[allow(clippy::too_many_arguments)]
fn save_events(
    s: &Stack, found: &[Event], detected: &[Vec<bool>], curves: &[Phot], refs: &[(f64, f64)], stars: &[Star], times: &[f64], r: Radii, wcs: &Wcs,
    c: &Config, meta: &[(&str, String)], spot: &(dyn Fn(&Event, usize) -> (f64, f64) + Sync),
) -> Result<()> {
    let m = times.len();
    let u = s.ujy;
    let home = |e: &Event| match &e.path {
        Place::Fixed(x, y) => (*x, *y),
        Place::Moving(t) => t.at(times[e.peak]),
    };
    let sky: Vec<(f64, f64)> = found.iter().map(|e| home(e)).map(|(x, y)| wcs.to_world(x, y)).collect();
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
        ],
    )?;
    // Rows sorted by event_id, then epoch.
    let mut order: Vec<usize> = (0..found.len()).collect();
    order.sort_by_key(|&i| id[i]);
    let rows = || order.iter().flat_map(|&i| (0..m).map(move |e| (i, e)));
    let p = |i: usize, e: usize| &curves[i * m + e];
    let place = |i: usize, e: usize| {
        let (x, y) = spot(&found[i], e);
        wcs.to_world(x - s.epochs[e].offset.0, y - s.epochs[e].offset.1)
    };
    let rf = |i: usize| if refs[i].0 > 0.0 { refs[i].0 } else { f64::NAN };
    output::table(
        &c.out.join("event_epochs.parquet"),
        meta,
        vec![
            ("event_id", i64s(rows().map(|(i, _)| id[i]))),
            ("epoch", i32s(rows().map(|(_, e)| e as i32))),
            ("time", f64s(rows().map(|(_, e)| times[e]))),
            ("mjd_utc", f64s(rows().map(|(_, e)| s.epochs[e].mjd_utc))),
            ("x", f64s(rows().map(|(i, e)| spot(&found[i], e).0))),
            ("y", f64s(rows().map(|(i, e)| spot(&found[i], e).1))),
            ("r_ap", f64s(rows().map(|_| r.ap))),
            ("r_in", f64s(rows().map(|_| r.inner))),
            ("r_out", f64s(rows().map(|_| r.outer))),
            ("flux", f64s(rows().map(|(i, e)| p(i, e).flux * u))),
            ("flux_err", f64s(rows().map(|(i, e)| p(i, e).err * u))),
            ("rel_flux", f64s(rows().map(|(i, e)| 1.0 + p(i, e).flux / rf(i)))),
            ("rel_flux_err", f64s(rows().map(|(i, e)| p(i, e).err / rf(i)))),
            ("detected", bools(rows().map(|(i, e)| detected[i][e]))),
            ("flag", i32s(rows().map(|(i, e)| p(i, e).flag))),
            ("plane", i32_opt(rows().map(|(_, e)| plane[e]))),
            ("ra", f64s(rows().map(|(i, e)| place(i, e).0))),
            ("dec", f64s(rows().map(|(i, e)| place(i, e).1))),
        ],
    )?;
    found.par_iter().zip(&id).try_for_each(|(e, id)| {
        const MARGIN: f64 = 20.0;
        let (mut a, mut b) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
        for k in (0..m).filter(|&k| s.epochs[k].planes.is_some()) {
            let (x, y) = spot(e, k);
            a = (a.0.min(x), a.1.min(y));
            b = (b.0.max(x), b.1.max(y));
        }
        let lo = |v: f64| (v.round() - MARGIN).max(0.0) as usize;
        let hi = |v: f64, n: usize| ((v.round() + MARGIN).max(0.0) as usize + 1).min(n);
        let (x0, y0, x1, y1) = (lo(a.0), lo(a.1), hi(b.0, s.nx), hi(b.1, s.ny));
        if x0 >= x1 || y0 >= y1 {
            bail!("event {id} is off the image");
        }
        let (w, h) = (x1 - x0, y1 - y0);
        let cut = |d: &[f32], out: &mut Vec<f32>| (y0..y1).for_each(|y| out.extend_from_slice(&d[y * s.nx + x0..][..w]));
        let mut cards = s.wcs.cards(x0 as f64, y0 as f64);
        cards.push(("X0".into(), x0.to_string()));
        cards.push(("Y0".into(), y0.to_string()));
        let (mut r, mut sci, mut diff) = (Vec::new(), Vec::new(), Vec::new());
        cut(&s.reference.data, &mut r);
        for p in s.epochs.iter().filter_map(|e| e.planes.as_ref()) {
            for (p, out) in [(&p.science, &mut sci), (&p.diff, &mut diff)] {
                (y0..y1).for_each(|y| out.extend(p.half()[y * s.nx + x0..][..w].iter().map(|v| v.to_f32())));
            }
        }
        let n = sci.len() / (w * h);
        let mut f = Vec::new();
        fits::hdu(&mut f, None, &[], &[], &[]);
        fits::hdu(&mut f, Some("REF"), &[w, h], &r, &cards);
        fits::hdu(&mut f, Some("SCI"), &[w, h, n], &sci, &cards);
        fits::hdu(&mut f, Some("DIFF"), &[w, h, n], &diff, &cards);
        fits::write(&c.out.join(format!("cutouts/{id}.fits")), &f)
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
