//! Two-stage streaming Roman difference imaging (`build-ref` -> `subtract`).
//!
//! Stage A (`build_ref`) selects a stratified subset of exposures across dither phase and time, fits the
//! per-pixel dither-phase polynomial in cache-friendly 2-D tiles, and persists the full coefficient cube,
//! reference image, noise maps, and reference star catalog.
//!
//! Stage B (`subtract`) memory-maps the persisted model read-only and streams arbitrarily many exposures
//! in bounded parallel batches with zero full-frame scratch files, bounded-RAM shard-transposed star
//! photometry (`flux.parquet` grouped contiguously by `source_id`), streamed Parquet row groups, and
//! stamp-only event photometry and compact epoch-centered cutouts.

use crate::align::{self, Offset};
use crate::aperture::{self, Phot, Radii};
use crate::detect::{self, Detection};
use crate::events::{Hit, Track};
use crate::fits::{self, Image};
use crate::frame::{self, Frame, RomanMeta};
use crate::output::{self, ROW_GROUP_ROWS, TableWriter, bools, f64s, i32_opt, i32s, i64_opt, i64s, strings};
use crate::pipeline::{
    Alignment, CellFits, Event, Fake, Floor, MAX_SPREAD, MAX_STATIC_CUTOUT_SIDE, Place, Plane, SharedF32, Star, TempDir, align_wcs, alignment_points,
    fakes_on_grid, flux_schema, group_from_scores, outline, residue, scatter_row, shifted, star_drift_score, star_like,
    temporal, tile_fit, tile_shape, tiles, typical_pointing_meta, write_detections_stream, write_sources_table,
};
use crate::psf::{self, BackgroundMode, BuildOptions, ForcedOptions, PsfGrid};
use crate::wcs::{Distortion, Tan, Wcs};
use crate::{phase, vet};
use anyhow::{Context, Result, bail, ensure};
use arrow::array::{Array, AsArray};
use arrow::datatypes::{Float64Type, Int64Type};
use half::f16;
use half::slice::HalfFloatSliceExt;
use memmap2::{Mmap, MmapMut};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::time::Instant;

const DEFAULT_ROMAN_RADII: Radii = Radii { ap: 2.5, inner: 5.0, outer: 9.0 };
const IN_MEM_PLANE_LIMIT: usize = 256 * 1024 * 1024;
const FLUX_SHARD_TARGET_BYTES: usize = 128 * 1024 * 1024;
const MAX_FLUX_SHARDS: usize = 64;
const STAMP7_MEM_LIMIT: usize = 256 * 1024 * 1024;
const REFIT_MEM_LIMIT: usize = 128 * 1024 * 1024;
const CUTOUT_EVENT_CHUNK: usize = 512;

/// Photometry mode for catalog star measurements in `build-ref` and `subtract`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum PhotMode {
    /// Circular aperture with sigma-clipped annulus background (default).
    #[default]
    Aperture,
    /// Spatially varying empirical ePSF with crowded-field simultaneous deblending and masked-pixel (`w = 0`) recovery.
    Psf,
}

impl PhotMode {
    pub fn as_str(self) -> &'static str {
        match self {
            PhotMode::Aperture => "aperture",
            PhotMode::Psf => "psf",
        }
    }
}

#[derive(Debug, Clone)]
pub struct BuildRefConfig {
    pub inputs: Vec<PathBuf>,
    pub out: PathBuf,
    pub work: Option<PathBuf>,
    /// Maximum number of exposures used to fit the dither-phase model (`0` uses all usable exposures).
    pub max_ref_images: usize,
    pub degree: Option<usize>,
    pub radii: Option<Radii>,
    pub star_threshold: f64,
    /// Optional explicit cap on reference stars (`None` = unbounded).
    pub max_stars: Option<usize>,
    pub phot_mode: PhotMode,
    pub inject: Vec<Fake>,
}

#[derive(Debug, Clone)]
pub struct SubtractConfig {
    pub dataset: String,
    pub inputs: Vec<PathBuf>,
    pub ref_model: PathBuf,
    pub out: PathBuf,
    pub work: Option<PathBuf>,
    /// Number of exposures processed concurrently per streaming batch.
    pub batch_size: Option<usize>,
    pub threshold: f64,
    pub min_detections: usize,
    pub rate: Option<(f64, f64)>,
    /// Optional explicit cap on stationary events (`None` = unbounded).
    pub max_events: Option<usize>,
    pub save_frames: bool,
    /// Optional maximum median opposite-sign residual share allowed for fixed events.
    pub max_opposite_share: Option<f64>,
    /// Half-width in pixels of event cutouts (`20` produces `41 x 41` stamps).
    pub cutout_half: usize,
    pub phot_mode: PhotMode,
    pub inject: Vec<Fake>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct SavedTan {
    crval: [f64; 2],
    crpix: [f64; 2],
    cd: [f64; 4],
    tpv: Option<[Vec<f64>; 2]>,
    sip: Option<[Vec<f64>; 2]>,
}

impl SavedTan {
    fn from_tan(t: &Tan) -> SavedTan {
        let (tpv, sip) = match &t.distortion {
            Distortion::None => (None, None),
            Distortion::Tpv(c) => (Some([c[0].to_vec(), c[1].to_vec()]), None),
            Distortion::Sip(c) => (None, Some([c[0].to_vec(), c[1].to_vec()])),
        };
        SavedTan { crval: t.crval, crpix: t.crpix, cd: t.cd, tpv, sip }
    }

    fn to_tan(&self) -> Result<Tan> {
        let distortion = match (&self.tpv, &self.sip) {
            (Some([a, b]), None) => {
                let c = [a.as_slice().try_into().context("bad TPV_1 length")?, b.as_slice().try_into().context("bad TPV_2 length")?];
                Distortion::Tpv(Box::new(c))
            }
            (None, Some([a, b])) => {
                let c = [a.as_slice().try_into().context("bad SIP_A length")?, b.as_slice().try_into().context("bad SIP_B length")?];
                Distortion::Sip(Box::new(c))
            }
            (None, None) => Distortion::None,
            _ => bail!("invalid WCS distortion in model.json"),
        };
        Ok(Tan { crval: self.crval, crpix: self.crpix, cd: self.cd, distortion })
    }
}

/// Persisted metadata of a built Roman reference model (`<ref_dir>/model.json`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RefModelMeta {
    pub version: u32,
    pub instrument: String,
    pub filter: String,
    pub nx: usize,
    pub ny: usize,
    pub degree: usize,
    pub n_terms: usize,
    pub n_ref: usize,
    pub ujy: f64,
    pub fwhm: f64,
    pub r_ap: f64,
    pub r_in: f64,
    pub r_out: f64,
    wcs: SavedTan,
    pub points: [(f64, f64); 5],
    pub sky: [(f64, f64); 5],
    pub stars_detected: usize,
    pub stars_measured: usize,
    pub stars_dropped: usize,
    #[serde(default)]
    pub ref_names: Vec<String>,
    #[serde(default)]
    pub phot_mode: PhotMode,
    #[serde(default)]
    pub has_epsf: bool,
}

impl RefModelMeta {
    /// Whether `subtract` can use an image with this header.
    pub fn covers(&self, m: &RomanMeta) -> bool {
        (m.nx, m.ny) == (self.nx, self.ny)
            && m.filter == self.filter
            && m.instrument == self.instrument
            && align_wcs(&m.wcs, self.points, self.sky, &m.name).is_ok_and(|a| a.near(self.nx))
    }

    fn radii(&self) -> Radii {
        Radii { ap: self.r_ap, inner: self.r_in, outer: self.r_out }
    }
}

struct MmapF32(Mmap);

impl MmapF32 {
    fn open(path: &Path, expected_len: usize) -> Result<MmapF32> {
        let f = File::open(path).with_context(|| path.display().to_string())?;
        // SAFETY: persisted reference model files are immutable while mapped read-only by `subtract`.
        let map = unsafe { Mmap::map(&f)? };
        ensure!(map.len() == expected_len * 4, "{}: expected {} bytes, got {}", path.display(), expected_len * 4, map.len());
        Ok(MmapF32(map))
    }

    fn slice(&self) -> &[f32] {
        // SAFETY: mmap is page-aligned and every 4-byte pattern is a valid f32.
        let (a, v, b) = unsafe { self.0.align_to::<f32>() };
        assert!(a.is_empty() && b.is_empty());
        v
    }
}

fn write_f32_file(path: &Path, data: &[f32]) -> Result<()> {
    let mut f = BufWriter::new(File::create(path).with_context(|| path.display().to_string())?);
    #[cfg(target_endian = "little")]
    {
        // SAFETY: native little-endian f32 slice has plain byte layout.
        let bytes = unsafe { std::slice::from_raw_parts(data.as_ptr().cast::<u8>(), std::mem::size_of_val(data)) };
        f.write_all(bytes)?;
    }
    #[cfg(not(target_endian = "little"))]
    {
        for &v in data {
            f.write_all(&v.to_le_bytes())?;
        }
    }
    f.flush()?;
    Ok(())
}

/// Select up to `max_k` usable exposures stratified evenly across 2-D dither phase `(fx, fy)` and time.
pub(crate) fn select_stratified(items: &[(usize, f64, (f64, f64))], max_k: usize) -> Vec<usize> {
    if max_k == 0 || items.len() <= max_k {
        let mut all: Vec<(usize, f64)> = items.iter().map(|&(idx, t, _)| (idx, t)).collect();
        all.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
        return all.into_iter().map(|(i, _)| i).collect();
    }
    const GRID: usize = 5;
    let mut bins: Vec<Vec<(usize, f64)>> = vec![Vec::new(); GRID * GRID];
    for &(idx, t, (fx, fy)) in items {
        let bx = ((fx + 0.5) * GRID as f64).floor().clamp(0.0, (GRID - 1) as f64) as usize;
        let by = ((fy + 0.5) * GRID as f64).floor().clamp(0.0, (GRID - 1) as f64) as usize;
        bins[by * GRID + bx].push((idx, t));
    }
    for b in &mut bins {
        b.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    }
    // Fair water-filling across populated phase cells so rare dither phases are never starved.
    let mut quotas = vec![0usize; bins.len()];
    let mut rem = max_k;
    while rem > 0 {
        let active: Vec<usize> = (0..bins.len()).filter(|&b| quotas[b] < bins[b].len()).collect();
        if active.is_empty() {
            break;
        }
        let share = (rem / active.len()).max(1);
        let mut progressed = false;
        for b in active {
            if rem == 0 {
                break;
            }
            let add = share.min(bins[b].len() - quotas[b]).min(rem);
            quotas[b] += add;
            rem -= add;
            progressed |= add > 0;
        }
        if !progressed {
            break;
        }
    }
    let mut picked: Vec<(usize, f64)> = Vec::with_capacity(max_k);
    for (bin, &q) in bins.iter().zip(&quotas) {
        if q == 0 {
            continue;
        }
        let l = bin.len();
        for j in 0..q {
            let pos = ((j * 2 + 1) * l) / (2 * q);
            picked.push(bin[pos.min(l - 1)]);
        }
    }
    picked.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    picked.into_iter().map(|(i, _)| i).collect()
}

enum RefPlanes {
    InMem(Vec<Vec<f16>>, Vec<Vec<f16>>),
    OnDisk(Vec<Plane>, Vec<Plane>),
}

impl RefPlanes {
    fn add(&mut self, slot: usize, i: usize, v: f32) {
        match self {
            RefPlanes::InMem(sci, _) => sci[slot][i] = f16::from_f32(sci[slot][i].to_f32() + v),
            RefPlanes::OnDisk(sci, _) => sci[slot].add(i, v),
        }
    }

    fn slices(&self) -> (Vec<&[f16]>, Vec<&[f16]>) {
        match self {
            RefPlanes::InMem(sci, sig) => (sci.iter().map(Vec::as_slice).collect(), sig.iter().map(Vec::as_slice).collect()),
            RefPlanes::OnDisk(sci, sig) => (sci.iter().map(Plane::half).collect(), sig.iter().map(Plane::half).collect()),
        }
    }
}

/// Which of these images `build_ref` can put into one reference: those that line up with the typical pointing.
pub fn one_pointing(metas: &[RomanMeta]) -> Vec<bool> {
    if metas.is_empty() {
        return Vec::new();
    }
    let first = &metas[typical_pointing_meta(metas)];
    let points = alignment_points(first.nx, first.ny);
    let sky = points.map(|(x, y)| first.wcs.to_world(x, y));
    metas.iter().map(|m| (m.nx, m.ny) == (first.nx, first.ny) && align_wcs(&m.wcs, points, sky, &m.name).is_ok_and(|a| a.near(first.nx))).collect()
}

/// Stage A: build and persist a reusable Roman dither-phase reference model in `c.out`.
pub fn build_ref(c: &BuildRefConfig) -> Result<RefModelMeta> {
    ensure!(c.inputs.len() >= 5, "need at least 5 images, got {}", c.inputs.len());
    ensure!(c.inputs.iter().all(|p| p.extension().is_some_and(|e| e == "asdf")), "build-ref expects Roman .asdf images");
    std::fs::create_dir_all(&c.out).with_context(|| c.out.display().to_string())?;
    let start = Instant::now();

    let metas: Vec<RomanMeta> = c.inputs.par_iter().map(|p| frame::roman_meta(p)).collect::<Result<_>>()?;
    let anchor_idx = typical_pointing_meta(&metas);
    let first = &metas[anchor_idx];
    let (nx, ny) = (first.nx, first.ny);
    let points = alignment_points(nx, ny);
    let sky = points.map(|(x, y)| first.wcs.to_world(x, y));

    let aligned: Vec<Option<(usize, Alignment)>> = metas
        .par_iter()
        .enumerate()
        .map(|(i, m)| -> Result<_> {
            ensure!((m.nx, m.ny) == (nx, ny) && m.filter == first.filter && m.instrument == first.instrument, "{}: another size, filter or detector", m.name);
            let a = align_wcs(&m.wcs, points, sky, &m.name)?;
            let mx = (a.shift.0 as f64 + a.offset.mid.0).abs().max((a.shift.1 as f64 + a.offset.mid.1).abs());
            if a.spread > MAX_SPREAD || mx > nx as f64 / 2.0 {
                eprintln!("{}: left out of reference, rotated or far from pointing", m.name);
                return Ok(None);
            }
            Ok(Some((i, a)))
        })
        .collect::<Result<_>>()?;
    let usable: Vec<(usize, Alignment)> = aligned.into_iter().flatten().collect();
    ensure!(usable.len() >= 5, "only {} images line up", usable.len());

    let stratify_in: Vec<(usize, f64, (f64, f64))> = usable.iter().map(|&(i, a)| (i, metas[i].mjd_utc, a.offset.mid)).collect();
    let chosen_inputs = select_stratified(&stratify_in, c.max_ref_images);
    let align_by_input: std::collections::HashMap<usize, Alignment> = usable.iter().copied().collect();
    let mut offsets: Vec<Offset> = chosen_inputs.iter().map(|i| align_by_input[i].offset).collect();
    let n = chosen_inputs.len();
    let degree = c.degree.unwrap_or_else(|| phase::auto_degree(&offsets.iter().map(|o| o.mid).collect::<Vec<_>>()));
    ensure!(degree <= 5 && phase::terms(degree) + 3 <= n, "degree {degree} needs more images (got {n})");
    let k = phase::terms(degree);
    let fwhm = frame::roman_fwhm(&first.filter);
    eprintln!("build-ref: fitting degree {degree} ({k} terms) from {n} of {} usable images ({nx} x {ny})", usable.len());

    let work_base = c.work.as_deref().unwrap_or(&c.out);
    let scratch = TempDir::create(work_base, ".diffphot-ref")?;
    let use_mem = n.saturating_mul(nx).saturating_mul(ny).saturating_mul(4) <= IN_MEM_PLANE_LIMIT;
    let mut planes = if use_mem {
        let loaded: Vec<(Vec<f16>, Vec<f16>)> = chosen_inputs
            .par_iter()
            .map(|&idx| -> Result<_> {
                let f = frame::roman(&c.inputs[idx])?;
                let shift = align_by_input[&idx].shift;
                let sci = shifted(&f.image.data, nx, shift, f32::NAN);
                let sig = shifted(&f.sigma, nx, shift, 0.0);
                let mut sh = vec![f16::ZERO; sci.len()];
                let mut eh = vec![f16::ZERO; sig.len()];
                sh.convert_from_f32_slice(&sci);
                eh.convert_from_f32_slice(&sig);
                Ok((sh, eh))
            })
            .collect::<Result<_>>()?;
        let (sci, sig): (Vec<_>, Vec<_>) = loaded.into_iter().unzip();
        RefPlanes::InMem(sci, sig)
    } else {
        let loaded: Vec<(Plane, Plane)> = chosen_inputs
            .par_iter()
            .enumerate()
            .map(|(slot, &idx)| -> Result<_> {
                let f = frame::roman(&c.inputs[idx])?;
                let shift = align_by_input[&idx].shift;
                let sci = shifted(&f.image.data, nx, shift, f32::NAN);
                let sig = shifted(&f.sigma, nx, shift, 0.0);
                let sp = Plane::save(&scratch.path().join(format!("{slot:05}.sci")), &sci)?;
                let ep = Plane::save(&scratch.path().join(format!("{slot:05}.err")), &sig)?;
                Ok((sp, ep))
            })
            .collect::<Result<_>>()?;
        let (sci, sig): (Vec<_>, Vec<_>) = loaded.into_iter().unzip();
        RefPlanes::OnDisk(sci, sig)
    };
    {
        let (sci, sig) = planes.slices();
        let t = Instant::now();
        let moved = align::refine(&sci, &sig, nx, ny, &mut offsets, degree);
        eprintln!("positions corrected by up to {moved:.3} px in {:.1?}", t.elapsed());
    }
    let (tan_wcs, worst) = Tan::fit(&first.wcs, nx, ny)?;
    eprintln!("TAN-SIP fit to the Roman WCS: largest error {worst:.1e} px");
    let wcs = Wcs::Tan(tan_wcs.clone());
    if !c.inject.is_empty() {
        for (slot, &idx) in chosen_inputs.iter().enumerate() {
            fakes_on_grid(&c.inject, &wcs, metas[idx].mjd_utc, (0, 0), &offsets[slot], fwhm, metas[idx].ujy, (nx, ny), |i, v| planes.add(slot, i, v));
        }
    }
    let (sci, sig) = planes.slices();

    let npix = nx * ny;
    let coef_path = c.out.join("coef.f32");
    let coef_file = OpenOptions::new().read(true).write(true).create(true).truncate(true).open(&coef_path).with_context(|| coef_path.display().to_string())?;
    coef_file.set_len((k * npix * 4) as u64)?;
    // SAFETY: `coef.f32` belongs exclusively to this process and tile workers write strictly disjoint rectangles.
    let mut coef_map = unsafe { MmapMut::map_mut(&coef_file)? };
    let coef_shared = SharedF32(coef_map.as_mut_ptr().cast(), k * npix);

    let mut reference = Image::new(nx, ny, f32::NAN);
    let mut ref_sigma = vec![0f32; npix];
    let mut excess = vec![1f32; npix];
    let gain = (k as f32 / n as f32).sqrt();
    let (tx, ty) = tile_shape(nx, ny, n);
    let tile_list = tiles(nx, ny, tx, ty);
    let max_tile_px = tx * ty;
    let ref_out = SharedF32(reference.data.as_mut_ptr(), npix);
    let rs_out = SharedF32(ref_sigma.as_mut_ptr(), npix);
    let ex_out = SharedF32(excess.as_mut_ptr(), npix);

    tile_list.into_par_iter().for_each_init(
        || {
            (
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px * n],
                vec![0f32; max_tile_px],
                vec![0f32; max_tile_px],
                vec![0f32; k * max_tile_px],
                vec![0f32; tx],
                phase::Work::default(),
                Vec::new(),
            )
        },
        |(val, err, res, floors, rtile, ctile, line, w, tmp), (x0, y0, tw, th)| {
            let tpix = tw * th;
            let (val, err, res) = (&mut val[..tpix * n], &mut err[..tpix * n], &mut res[..tpix * n]);
            let (floors, rtile, ctile, line) = (&mut floors[..tpix], &mut rtile[..tpix], &mut ctile[..k * tpix], &mut line[..tw]);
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
            for p in 0..tpix {
                let s = &err[p * n..(p + 1) * n];
                let good = s.iter().filter(|s| **s > 0.0 && s.is_finite());
                floors[p] = good.clone().sum::<f32>() / good.count().max(1) as f32;
            }
            let fit = tile_fit(&offsets, degree, (x0, y0, tw, th));
            fit.fit_batch_coefs(val, floors, w, rtile, res, ctile);
            for dy in 0..th {
                let row_off = (y0 + dy) * nx + x0;
                // SAFETY: tiles cover strictly disjoint rectangles of every plane.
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
                    for t in 0..k {
                        let src = &ctile[t * tpix + dy * tw..][..tw];
                        coef_shared.slice(t * npix + row_off, tw).copy_from_slice(src);
                    }
                }
            }
        },
    );
    coef_map.flush()?;
    drop(coef_map);
    drop(planes);

    excess.iter_mut().filter(|v| !v.is_finite()).for_each(|v| *v = 1.0);
    let bg = detect::background(&reference.data, nx, 64);
    let flat64: Vec<f32> = reference.data.iter().zip(&bg).map(|(a, b)| a - b).collect();
    let res_map = residue(&flat64, nx, 0.01, 0);
    drop(bg);
    drop(flat64);

    let radii = c.radii.unwrap_or(DEFAULT_ROMAN_RADII);

    let mut found = detect::stars(&reference.data, |i| ref_sigma[i], nx, fwhm, c.star_threshold as f32);
    let sky32 = detect::background(&reference.data, nx, 32);
    let flat32: Vec<f32> = reference.data.par_iter().zip(&sky32).map(|(d, b)| d - b).collect();
    drop(sky32);
    found.retain(|d| star_like(&flat32, nx, ny, d));
    let stars_detected = found.len();
    if let Some(cap) = c.max_stars {
        found.truncate(cap);
    }

    // Build and persist a spatially varying empirical ePSF so any `subtract` run can use `--phot psf`.
    let cat_xy: Vec<(f64, f64)> = found.iter().map(|d| (d.x, d.y)).collect();
    let epsf = PsfGrid::build_single(nx, ny, &flat32, &ref_sigma, &cat_xy, BuildOptions::for_detector(nx, ny, fwhm))?;
    epsf.save(&c.out)?;
    eprintln!(
        "build-ref: ePSF {}x{} grid (half={} O={}, cell_stars={:?})",
        epsf.gx, epsf.gy, epsf.half_size, epsf.oversample, epsf.cell_stars
    );

    let mut stars: Vec<Star> = match c.phot_mode {
        PhotMode::Aperture => found
            .par_iter()
            .map_init(aperture::Scratch::default, |w, d| {
                let p = aperture::measure(nx, ny, |i| reference.data[i], |i| ref_sigma[i], d.x, d.y, radii, w);
                let (ra, dec) = wcs.to_world(d.x, d.y);
                Star { d: *d, ra, dec, flux: p.flux, err: p.err }
            })
            .filter(|s| s.flux > 0.0)
            .collect(),
        PhotMode::Psf => {
            let psf_opt = ForcedOptions::for_fwhm(fwhm, BackgroundMode::JointConstant);
            let measured = psf::measure_forced(nx, ny, &flat32, &ref_sigma, &epsf, &cat_xy, &psf_opt);
            found
                .iter()
                .zip(measured)
                .filter(|&(_, p)| p.flag == 0 && p.flux > 0.0 && p.flux.is_finite())
                .map(|(d, p)| {
                    let (ra, dec) = wcs.to_world(d.x, d.y);
                    Star { d: *d, ra, dec, flux: p.flux, err: p.err }
                })
                .collect()
        }
    };
    drop(flat32);
    stars.sort_by(|a, b| b.flux.total_cmp(&a.flux));
    let ids: Vec<i64> = stars.iter().map(|s| output::position_id(s.ra, s.dec)).collect();
    let mut seen = std::collections::HashSet::new();
    let keep: Vec<usize> = (0..stars.len()).filter(|&i| seen.insert(ids[i])).collect();
    let stars_measured = keep.len();
    let stars_dropped = stars_detected.saturating_sub(stars_measured);
    eprintln!("build-ref: {stars_detected} stars detected, {stars_measured} kept ({stars_dropped} dropped, phot={})", c.phot_mode.as_str());

    let pixel_scale = wcs.pixel_scale_arcsec(nx as f64 / 2.0, ny as f64 / 2.0);
    let pq_meta = [
        ("format_version", "1".to_string()),
        ("dataset", "reference".to_string()),
        ("instrument", first.instrument.clone()),
        ("filter", first.filter.clone()),
        ("flux_unit", "uJy".to_string()),
        ("phot_mode", c.phot_mode.as_str().to_string()),
        ("pixel_scale_arcsec", format!("{pixel_scale:.6}")),
        ("stars_detected", stars_detected.to_string()),
        ("stars_measured", stars_measured.to_string()),
        ("stars_dropped", stars_dropped.to_string()),
    ];
    write_sources_table(&c.out.join("sources.parquet"), &pq_meta, &stars, &ids, &keep, radii, first.ujy)?;

    let mut ref_fits = Vec::new();
    fits::hdu(&mut ref_fits, None, &[nx, ny], &reference.data, &tan_wcs.cards(0.0, 0.0));
    fits::write(&c.out.join("reference.fits"), &ref_fits)?;
    write_f32_file(&c.out.join("ref_sigma.f32"), &ref_sigma)?;
    write_f32_file(&c.out.join("excess.f32"), &excess)?;
    write_f32_file(&c.out.join("residue.f32"), &res_map)?;

    let model = RefModelMeta {
        version: 1,
        instrument: first.instrument.clone(),
        filter: first.filter.clone(),
        nx,
        ny,
        degree,
        n_terms: k,
        n_ref: n,
        ujy: first.ujy,
        fwhm,
        r_ap: radii.ap,
        r_in: radii.inner,
        r_out: radii.outer,
        wcs: SavedTan::from_tan(&tan_wcs),
        points,
        sky,
        stars_detected,
        stars_measured,
        stars_dropped,
        ref_names: chosen_inputs.iter().map(|&idx| metas[idx].name.clone()).collect(),
        phot_mode: c.phot_mode,
        has_epsf: true,
    };
    let json = serde_json::to_string_pretty(&model)?;
    std::fs::write(c.out.join("model.json"), json)?;
    eprintln!("build-ref finished in {:.1?}, saved to {}", start.elapsed(), c.out.display());
    Ok(model)
}

fn load_sources(path: &Path, ujy: f64) -> Result<(Vec<Star>, Vec<i64>)> {
    let reader = ParquetRecordBatchReaderBuilder::try_new(File::open(path).with_context(|| path.display().to_string())?)?.build()?;
    let (mut stars, mut ids) = (Vec::new(), Vec::new());
    for batch in reader {
        let b = batch?;
        let col_i64 = |name: &str| -> Result<&[i64]> {
            Ok(b.column_by_name(name).with_context(|| format!("missing {name}"))?.as_primitive::<Int64Type>().values())
        };
        let col_f64 = |name: &str| -> Result<Vec<f64>> {
            let a = b.column_by_name(name).with_context(|| format!("missing {name}"))?.as_primitive::<Float64Type>();
            Ok((0..b.num_rows()).map(|i| if a.is_valid(i) { a.value(i) } else { f64::NAN }).collect())
        };
        let sid = col_i64("source_id")?;
        let (ra, dec, x, y, rf, re) = (col_f64("ra")?, col_f64("dec")?, col_f64("x")?, col_f64("y")?, col_f64("ref_flux")?, col_f64("ref_flux_err")?);
        for i in 0..b.num_rows() {
            ids.push(sid[i]);
            stars.push(Star {
                d: Detection { x: x[i], y: y[i], snr: 0.0, pixels: 1 },
                ra: ra[i],
                dec: dec[i],
                flux: rf[i] / ujy,
                err: re[i] / ujy,
            });
        }
    }
    Ok((stars, ids))
}

// ---- Bounded-RAM shard-transposed star photometry ----

#[derive(Clone, Copy)]
struct PackedPhot {
    flux: f32,
    err: f32,
    flag: u32,
}

impl PackedPhot {
    const REJECTED: PackedPhot = PackedPhot { flux: f32::NAN, err: f32::NAN, flag: aperture::REJECTED as u32 };

    fn from_phot(p: Phot) -> PackedPhot {
        PackedPhot { flux: p.flux as f32, err: p.err as f32, flag: p.flag as u32 }
    }

    fn to_bytes(self) -> [u8; 12] {
        let mut b = [0u8; 12];
        b[0..4].copy_from_slice(&self.flux.to_le_bytes());
        b[4..8].copy_from_slice(&self.err.to_le_bytes());
        b[8..12].copy_from_slice(&self.flag.to_le_bytes());
        b
    }

    fn from_bytes(b: &[u8]) -> PackedPhot {
        PackedPhot {
            flux: f32::from_le_bytes(b[0..4].try_into().unwrap()),
            err: f32::from_le_bytes(b[4..8].try_into().unwrap()),
            flag: u32::from_le_bytes(b[8..12].try_into().unwrap()),
        }
    }
}

enum FluxBackend {
    InMem(Vec<PackedPhot>),
    Sharded {
        ranges: Vec<Range<usize>>,
        paths: Vec<PathBuf>,
        writers: Vec<BufWriter<File>>,
        _dir: TempDir,
    },
}

pub(crate) struct FluxStore {
    n_stars: usize,
    n_epochs: usize,
    backend: FluxBackend,
}

impl FluxStore {
    pub(crate) fn create(n_stars: usize, n_epochs: usize, work_base: &Path, mem_limit: usize) -> Result<FluxStore> {
        let total_bytes = n_stars.saturating_mul(n_epochs).saturating_mul(12);
        if n_stars == 0 || n_epochs == 0 || total_bytes <= mem_limit {
            return Ok(FluxStore {
                n_stars,
                n_epochs,
                backend: FluxBackend::InMem(vec![PackedPhot::REJECTED; n_stars * n_epochs]),
            });
        }
        let n_shards = total_bytes.div_ceil(mem_limit.max(1)).clamp(1, MAX_FLUX_SHARDS).min(n_stars);
        let dir = TempDir::create(work_base, ".diffphot-flux")?;
        let step = n_stars.div_ceil(n_shards);
        let (mut ranges, mut paths, mut writers) = (Vec::with_capacity(n_shards), Vec::with_capacity(n_shards), Vec::with_capacity(n_shards));
        for s in 0..n_shards {
            let start = s * step;
            let end = (start + step).min(n_stars);
            if start >= end {
                break;
            }
            let p = dir.path().join(format!("shard-{s:03}.bin"));
            let f = File::create(&p).with_context(|| p.display().to_string())?;
            ranges.push(start..end);
            paths.push(p);
            writers.push(BufWriter::with_capacity(64 * 1024, f));
        }
        Ok(FluxStore {
            n_stars,
            n_epochs,
            backend: FluxBackend::Sharded { ranges, paths, writers, _dir: dir },
        })
    }

    pub(crate) fn push_epoch(&mut self, epoch: usize, phots: Option<&[Phot]>) -> Result<()> {
        if self.n_stars == 0 {
            return Ok(());
        }
        match &mut self.backend {
            FluxBackend::InMem(mem) => match phots {
                Some(ps) => {
                    assert_eq!(ps.len(), self.n_stars);
                    for (s, &p) in ps.iter().enumerate() {
                        mem[s * self.n_epochs + epoch] = PackedPhot::from_phot(p);
                    }
                }
                None => {
                    for s in 0..self.n_stars {
                        mem[s * self.n_epochs + epoch] = PackedPhot::REJECTED;
                    }
                }
            },
            FluxBackend::Sharded { ranges, writers, .. } => {
                for (r, w) in ranges.iter().zip(writers.iter_mut()) {
                    match phots {
                        Some(ps) => {
                            for &p in &ps[r.clone()] {
                                w.write_all(&PackedPhot::from_phot(p).to_bytes())?;
                            }
                        }
                        None => {
                            let rej = PackedPhot::REJECTED.to_bytes();
                            for _ in r.clone() {
                                w.write_all(&rej)?;
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    pub(crate) fn finish_writes(&mut self) -> Result<()> {
        if let FluxBackend::Sharded { writers, .. } = &mut self.backend {
            for w in writers.iter_mut() {
                w.flush()?;
            }
            writers.clear();
        }
        Ok(())
    }

    pub(crate) fn num_shards(&self) -> usize {
        match &self.backend {
            FluxBackend::InMem(_) => usize::from(self.n_stars > 0),
            FluxBackend::Sharded { ranges, .. } => ranges.len(),
        }
    }

    pub(crate) fn shard_range(&self, shard: usize) -> Range<usize> {
        match &self.backend {
            FluxBackend::InMem(_) => 0..self.n_stars,
            FluxBackend::Sharded { ranges, .. } => ranges[shard].clone(),
        }
    }

    /// Read one star shard transposed into star-major `[shard_stars, n_epochs]` layout, applying final `used` mask.
    fn read_shard(&self, shard: usize, used: &[bool]) -> Result<Vec<PackedPhot>> {
        let m = self.n_epochs;
        match &self.backend {
            FluxBackend::InMem(mem) => {
                let mut out = mem.clone();
                for s in 0..self.n_stars {
                    for (e, &u) in used.iter().enumerate() {
                        if !u {
                            out[s * m + e] = PackedPhot::REJECTED;
                        }
                    }
                }
                Ok(out)
            }
            FluxBackend::Sharded { ranges, paths, .. } => {
                let ns = ranges[shard].len();
                let mut out = vec![PackedPhot::REJECTED; ns * m];
                let mut reader = BufReader::with_capacity(256 * 1024, File::open(&paths[shard])?);
                let mut raw = vec![0u8; ns * 12];
                for (e, &u) in used.iter().enumerate() {
                    reader.read_exact(&mut raw)?;
                    if !u {
                        continue;
                    }
                    for s in 0..ns {
                        out[s * m + e] = PackedPhot::from_bytes(&raw[s * 12..(s + 1) * 12]);
                    }
                }
                Ok(out)
            }
        }
    }
}

// ---- Streaming cutout writer ----

struct CutoutSpec {
    path: PathBuf,
    w: usize,
    h: usize,
    sci_data_off: u64,
    diff_data_off: u64,
    plane_bytes: u64,
    total_len: u64,
    /// Static origin `(x0, y0)` if `per_plane` is empty, otherwise per-live-plane origins.
    static_origin: (usize, usize),
    plane_origins: Vec<(usize, usize)>,
}

impl CutoutSpec {
    fn origin(&self, plane: usize) -> (usize, usize) {
        self.plane_origins.get(plane).copied().unwrap_or(self.static_origin)
    }
}

#[allow(clippy::too_many_arguments)]
fn prepare_cutout(
    path: PathBuf, e: &Event, peak_xy: (f64, f64), live_epochs: &[usize], spot: &(dyn Fn(&Event, usize) -> (f64, f64) + Sync),
    reference: &Image, wcs: &Tan, half: usize,
) -> Result<CutoutSpec> {
    let (nx, ny) = (reference.nx, reference.ny);
    let n = live_epochs.len();
    let (mut a, mut b) = ((f64::MAX, f64::MAX), (f64::MIN, f64::MIN));
    for &k in live_epochs {
        let (x, y) = spot(e, k);
        a = (a.0.min(x), a.1.min(y));
        b = (b.0.max(x), b.1.max(y));
    }
    let lo = |v: f64| (v.round() - half as f64).max(0.0) as usize;
    let hi = |v: f64, lim: usize| ((v.round() + half as f64).max(0.0) as usize + 1).min(lim);
    let (x0, y0, x1, y1) = (lo(a.0), lo(a.1), hi(b.0, nx), hi(b.1, ny));
    ensure!(x0 < x1 && y0 < y1, "cutout {} is off the image", path.display());

    let per_plane = matches!(e.path, Place::Moving(_)) && (x1 - x0).max(y1 - y0) > MAX_STATIC_CUTOUT_SIDE;
    let (w, h, rx0, ry0, plane_origins, offsets_f32) = if per_plane {
        let (w, h) = ((2 * half + 1).min(nx), (2 * half + 1).min(ny));
        let clamp = |x: f64, y: f64| {
            let ox = (x.round() as i64 - half as i64).clamp(0, (nx - w) as i64) as usize;
            let oy = (y.round() as i64 - half as i64).clamp(0, (ny - h) as i64) as usize;
            (ox, oy)
        };
        let (rx0, ry0) = clamp(peak_xy.0, peak_xy.1);
        let mut origins = Vec::with_capacity(n);
        let mut off_f32 = Vec::with_capacity(2 * n);
        for &k in live_epochs {
            let (cx, cy) = spot(e, k);
            let (ox, oy) = clamp(cx, cy);
            origins.push((ox, oy));
            off_f32.push(ox as f32);
            off_f32.push(oy as f32);
        }
        (w, h, rx0, ry0, origins, Some(off_f32))
    } else {
        (x1 - x0, y1 - y0, x0, y0, Vec::new(), None)
    };

    let mut ref_cards = wcs.cards(rx0 as f64, ry0 as f64);
    ref_cards.push(("X0".into(), rx0.to_string()));
    ref_cards.push(("Y0".into(), ry0.to_string()));
    let mut cube_cards = ref_cards.clone();
    if per_plane {
        cube_cards.push(("PERPLANE".into(), "T".into()));
    }
    let mut rdata = Vec::with_capacity(w * h);
    for y in ry0..ry0 + h {
        rdata.extend_from_slice(&reference.data[y * nx + rx0..][..w]);
    }

    let plane_bytes = (w * h * 4) as u64;
    let cube_bytes = plane_bytes * n as u64;
    let cube_padded = cube_bytes.next_multiple_of(2880);

    let mut head = Vec::new();
    fits::hdu(&mut head, None, &[], &[], &[]);
    fits::hdu(&mut head, Some("REF"), &[w, h], &rdata, &ref_cards);
    fits::hdu_header(&mut head, Some("SCI"), &[w, h, n], &cube_cards);
    let sci_data_off = head.len() as u64;

    let mut diff_head = Vec::new();
    fits::hdu_header(&mut diff_head, Some("DIFF"), &[w, h, n], &cube_cards);
    let diff_head_off = sci_data_off + cube_padded;
    let diff_data_off = diff_head_off + diff_head.len() as u64;
    let tail_off = diff_data_off + cube_padded;

    let mut off_hdu = Vec::new();
    if let Some(off) = &offsets_f32 {
        fits::hdu(&mut off_hdu, Some("OFFSETS"), &[2, n], off, &[]);
    }
    let total_len = tail_off + off_hdu.len() as u64;

    let mut f = OpenOptions::new().read(true).write(true).create(true).truncate(true).open(&path).with_context(|| path.display().to_string())?;
    f.set_len(total_len)?;
    f.write_all(&head)?;
    f.seek(SeekFrom::Start(diff_head_off))?;
    f.write_all(&diff_head)?;
    if !off_hdu.is_empty() {
        f.seek(SeekFrom::Start(tail_off))?;
        f.write_all(&off_hdu)?;
    }

    Ok(CutoutSpec { path, w, h, sci_data_off, diff_data_off, plane_bytes, total_len, static_origin: (rx0, ry0), plane_origins })
}

struct EpochInfo {
    path: PathBuf,
    name: String,
    mjd_utc: f64,
    time: f64,
    exposure: f64,
    shift: (i32, i32),
    offset: Offset,
    corners: Vec<f64>,
    observer: [f64; 3],
    version: Option<String>,
    usable: bool,
    noise: f64,
    scale: f64,
    frame_paths: (Option<String>, Option<String>),
    diff_data_off: Option<u64>,
}

/// Read an image again and put the artificial stars where pass 1 did.
fn load_frame(ep: &EpochInfo, model: &RefModelMeta, fakes: &[Fake], wcs: &Wcs) -> Result<Frame> {
    let mut f = frame::roman(&ep.path)?;
    fakes_on_grid(fakes, wcs, ep.mjd_utc, ep.shift, &ep.offset, model.fwhm, f.ujy, (model.nx, model.ny), |i, v| f.image.data[i] += v);
    Ok(f)
}

/// Sparse row-indexed (CSR) override of dither-phase polynomial coefficients for pixels crossed by moving objects.
///
/// Kept in memory rather than mutating the shared read-only `--ref-model` cube on disk, and applied on top of
/// `phase::eval_box` during Pass 2 forced photometry and cutout extraction.
struct CoefOverrides {
    k: usize,
    row_offsets: Vec<usize>,
    xs: Vec<u32>,
    coefs: Vec<f32>,
}

impl CoefOverrides {
    fn empty(ny: usize, k: usize) -> CoefOverrides {
        CoefOverrides { k, row_offsets: vec![0; ny + 1], xs: Vec::new(), coefs: Vec::new() }
    }

    fn is_empty(&self) -> bool {
        self.xs.is_empty()
    }

    fn from_sorted(ny: usize, k: usize, entries: &[(usize, usize, [f32; phase::MAX_TERMS])]) -> CoefOverrides {
        let mut row_offsets = vec![0usize; ny + 1];
        let mut xs = Vec::with_capacity(entries.len());
        let mut coefs = Vec::with_capacity(entries.len() * k);
        for &(y, x, ref c) in entries {
            row_offsets[y + 1] += 1;
            xs.push(x as u32);
            coefs.extend_from_slice(&c[..k]);
        }
        for y in 0..ny {
            row_offsets[y + 1] += row_offsets[y];
        }
        CoefOverrides { k, row_offsets, xs, coefs }
    }

    /// Overwrite `out_diff` inside `[x0..x0+w, y0..y0+h]` for any pixels refitted without moving objects.
    fn apply_box(&self, (x0, y0): (usize, usize), (w, h): (usize, usize), basis: &[f32], out_sci: &[f32], out_diff: &mut [f32]) {
        if self.is_empty() {
            return;
        }
        let x1 = (x0 + w) as u32;
        for dy in 0..h {
            let y = y0 + dy;
            let start = self.row_offsets[y];
            let end = self.row_offsets[y + 1];
            if start == end {
                continue;
            }
            let row_xs = &self.xs[start..end];
            let mut idx = row_xs.partition_point(|&rx| rx < x0 as u32);
            while idx < row_xs.len() && row_xs[idx] < x1 {
                let entry = start + idx;
                let dx = row_xs[idx] as usize - x0;
                let c = &self.coefs[entry * self.k..(entry + 1) * self.k];
                let mut pred = c[0] * basis[0];
                for t in 1..self.k {
                    pred = c[t].mul_add(basis[t], pred);
                }
                let pos = dy * w + dx;
                out_diff[pos] = out_sci[pos] - pred;
                idx += 1;
            }
        }
    }

    /// Patch overridden pixels in a saved full-frame `frames/{e:05}_diff.fits` file.
    fn patch_saved_diff(
        &self, path: &Path, data_off: u64, (nx, ny): (usize, usize), shift: (i32, i32), basis: &dyn Fn(f64, f64) -> Vec<f32>, sci: &[f32],
    ) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        let mut f = OpenOptions::new().write(true).open(path).with_context(|| path.display().to_string())?;
        let mut run_vals: Vec<f32> = Vec::new();
        let mut run_be: Vec<u8> = Vec::new();
        let (dx, dy) = (shift.0 as i64, shift.1 as i64);
        for y in 0..ny {
            let start = self.row_offsets[y];
            let end = self.row_offsets[y + 1];
            if start == end {
                continue;
            }
            let sy = y as i64 + dy;
            let srow = (sy >= 0 && sy < ny as i64).then(|| &sci[sy as usize * nx..][..nx]);
            let mut i = start;
            while i < end {
                let x_start = self.xs[i] as usize;
                let basis = basis(x_start as f64, y as f64);
                run_vals.clear();
                let mut x_prev = x_start;
                loop {
                    let x = self.xs[i] as usize;
                    let sx = x as i64 + dx;
                    let s = match srow {
                        Some(row) if sx >= 0 && sx < nx as i64 => row[sx as usize],
                        _ => f32::NAN,
                    };
                    let c = &self.coefs[i * self.k..(i + 1) * self.k];
                    let mut pred = c[0] * basis[0];
                    for t in 1..self.k {
                        pred = c[t].mul_add(basis[t], pred);
                    }
                    run_vals.push(s - pred);
                    i += 1;
                    if i >= end || self.xs[i] as usize != x_prev + 1 {
                        break;
                    }
                    x_prev += 1;
                }
                run_be.clear();
                fits::be_bytes(&run_vals, &mut run_be);
                f.seek(SeekFrom::Start(data_off + (y * nx + x_start) as u64 * 4))?;
                f.write_all(&run_be)?;
            }
        }
        Ok(())
    }
}

/// Refit the dither-phase polynomial at pixels crossed by detected moving objects, masking out every exposure where a
/// mover lies within `reach` (plus half its exposure trail), matching `pipeline::without_movers` with bounded memory.
#[allow(clippy::too_many_arguments)]
fn refit_without_movers(
    tracks: &[Track], epochs: &[EpochInfo], live_epochs: &[usize], model: &RefModelMeta, fakes: &[Fake], wcs: &Wcs,
    batch_size: usize, reach: f64, reference_data: &mut [f32],
) -> Result<CoefOverrides> {
    let (nx, ny, k) = (model.nx, model.ny, model.n_terms);
    if tracks.is_empty() {
        return Ok(CoefOverrides::empty(ny, k));
    }
    let min_needed = k + 3;
    // Prefer the exact reference-model exposures present in this run so refitted pixels match surrounding pixels'
    // basis; fall back to a stratified subset of live epochs when subtracting a disjoint exposure slice.
    let ref_set: std::collections::HashSet<&str> = model.ref_names.iter().map(String::as_str).collect();
    let in_ref: Vec<usize> = if ref_set.is_empty() {
        Vec::new()
    } else {
        live_epochs.iter().copied().filter(|&e| ref_set.contains(epochs[e].name.as_str())).collect()
    };
    let fit_epochs: Vec<usize> = if in_ref.len() >= min_needed {
        in_ref
    } else {
        let items: Vec<(usize, f64, (f64, f64))> = live_epochs.iter().map(|&e| (e, epochs[e].mjd_utc, epochs[e].offset.mid)).collect();
        select_stratified(&items, model.n_ref.max(200))
    };
    if fit_epochs.len() < min_needed {
        eprintln!(
            "warning: skipping moving-object reference refit: degree {} needs at least {min_needed} usable images, got {}",
            model.degree,
            fit_epochs.len()
        );
        return Ok(CoefOverrides::empty(ny, k));
    }

    let track_spots = |e: usize| -> Vec<(f64, f64, f64)> {
        let ep = &epochs[e];
        let trail = ep.exposure / 86400.0 / 2.0;
        tracks
            .iter()
            .map(|t| {
                let (x, y) = t.at(ep.time);
                let l = t.vx.hypot(t.vy) * trail;
                let (x, y) = ep.offset.place(x, y);
                (x, y, reach + l)
            })
            .collect()
    };

    // Collect every pixel within reach of any moving track at any live epoch (sorted by `(y, x)`).
    let mut pixel_set = std::collections::BTreeSet::new();
    for &e in live_epochs {
        for (cx, cy, r) in track_spots(e) {
            if cx + r < 0.0 || cy + r < 0.0 || cx - r >= nx as f64 || cy - r >= ny as f64 {
                continue;
            }
            let y0 = (cy - r).floor().max(0.0) as usize;
            let y1 = ((cy + r).ceil() as usize + 1).min(ny);
            let x0 = (cx - r).floor().max(0.0) as usize;
            let x1 = ((cx + r).ceil() as usize + 1).min(nx);
            for y in y0..y1 {
                let dy = y as f64 - cy;
                for x in x0..x1 {
                    if (x as f64 - cx).hypot(dy) <= r {
                        pixel_set.insert((y, x));
                    }
                }
            }
        }
    }
    let pixels: Vec<(usize, usize)> = pixel_set.into_iter().collect();
    if pixels.is_empty() {
        return Ok(CoefOverrides::empty(ny, k));
    }

    let t0 = Instant::now();
    let n_fit = fit_epochs.len();
    let spots_fit: Vec<Vec<(f64, f64, f64)>> = fit_epochs.iter().map(|&e| track_spots(e)).collect();
    let fit_offsets: Vec<Offset> = fit_epochs.iter().map(|&e| epochs[e].offset).collect();
    let fits = CellFits::new(&fit_offsets, model.degree, pixels.iter().copied());

    let chunk_px = (REFIT_MEM_LIMIT / (n_fit * 4).max(1)).max(1024);
    let mut updated: Vec<(usize, usize, [f32; phase::MAX_TERMS])> = Vec::with_capacity(pixels.len());

    for chunk in pixels.chunks(chunk_px) {
        let np = chunk.len();
        let mut vals = vec![f32::NAN; np * n_fit];
        let mut sum_sig = vec![0.0f64; np];
        let mut cnt_sig = vec![0u32; np];

        for batch_start in (0..n_fit).step_by(batch_size) {
            let batch_end = (batch_start + batch_size).min(n_fit);
            let batch_samples: Vec<(Vec<f32>, Vec<f32>)> = (batch_start..batch_end)
                .into_par_iter()
                .map(|fi| -> Result<_> {
                    let e = fit_epochs[fi];
                    let ep = &epochs[e];
                    let f = load_frame(ep, model, fakes, wcs)?;
                    let (dx, dy) = (ep.shift.0 as i64, ep.shift.1 as i64);
                    let sp = &spots_fit[fi];
                    let mut v_col = vec![f32::NAN; np];
                    let mut s_col = vec![0.0f32; np];
                    for (p, &(y, x)) in chunk.iter().enumerate() {
                        let (sx, sy) = (x as i64 + dx, y as i64 + dy);
                        if sx >= 0 && sx < nx as i64 && sy >= 0 && sy < ny as i64 {
                            let idx = sy as usize * nx + sx as usize;
                            s_col[p] = f.sigma[idx];
                            let masked = sp.iter().any(|&(cx, cy, r)| (x as f64 - cx).hypot(y as f64 - cy) <= r);
                            if !masked {
                                v_col[p] = f.image.data[idx];
                            }
                        }
                    }
                    Ok((v_col, s_col))
                })
                .collect::<Result<_>>()?;

            for (bi, (v_col, s_col)) in batch_samples.into_iter().enumerate() {
                let fi = batch_start + bi;
                for p in 0..np {
                    vals[p * n_fit + fi] = v_col[p];
                    let s = s_col[p];
                    if s > 0.0 && s.is_finite() {
                        sum_sig[p] += s as f64;
                        cnt_sig[p] += 1;
                    }
                }
            }
        }

        let chunk_updates: Vec<Option<(usize, usize, [f32; phase::MAX_TERMS])>> = (0..np)
            .into_par_iter()
            .map_init(
                || (phase::Work::default(), vec![0.0f32; n_fit]),
                |(w, res), p| {
                    let floor = if cnt_sig[p] > 0 { (sum_sig[p] / cnt_sig[p] as f64) as f32 } else { 0.0 };
                    let mut c = [0.0f32; phase::MAX_TERMS];
                    let c0 = fits.at(chunk[p].0, chunk[p].1).pixel_coefs(&vals[p * n_fit..(p + 1) * n_fit], floor, w, res, &mut c[..k]);
                    if c0.is_finite() && c[..k].iter().all(|v| v.is_finite()) {
                        let (y, x) = chunk[p];
                        Some((y, x, c))
                    } else {
                        None
                    }
                },
            )
            .collect();

        for item in chunk_updates.into_iter().flatten() {
            reference_data[item.0 * nx + item.1] = item.2[0];
            updated.push(item);
        }
    }

    eprintln!(
        "refit {} of {} pixels without {} moving object(s) from {n_fit} images in {:.1?}",
        updated.len(),
        pixels.len(),
        tracks.len(),
        t0.elapsed()
    );
    Ok(CoefOverrides::from_sorted(ny, k, &updated))
}

/// Stage B: stream Roman exposures against a persisted `build-ref` model with bounded RAM and zero full-frame scratch.
pub fn subtract(c: &SubtractConfig) -> Result<()> {
    ensure!(c.inputs.len() >= 5, "need at least 5 images, got {}", c.inputs.len());
    ensure!(c.inputs.iter().all(|p| p.extension().is_some_and(|e| e == "asdf")), "subtract expects Roman .asdf images");
    let ref_canon = std::fs::canonicalize(&c.ref_model)
        .with_context(|| format!("missing reference model directory {}", c.ref_model.display()))?;
    if c.out.exists() {
        let out_canon = std::fs::canonicalize(&c.out).with_context(|| c.out.display().to_string())?;
        ensure!(out_canon != ref_canon, "--out must be a different directory from --ref-model ({})", ref_canon.display());
    }
    let start = Instant::now();

    let model: RefModelMeta = serde_json::from_str(
        &std::fs::read_to_string(c.ref_model.join("model.json")).with_context(|| format!("missing model.json in {}", c.ref_model.display()))?,
    )?;
    ensure!(model.version == 1, "unsupported reference model version {}", model.version);
    let (nx, ny) = (model.nx, model.ny);
    let npix = nx * ny;
    let tan_wcs = model.wcs.to_tan()?;
    let wcs = Wcs::Tan(tan_wcs.clone());
    let radii = model.radii();

    let (_, mut reference) = fits::read(&c.ref_model.join("reference.fits"))?;
    ensure!(reference.nx == nx && reference.ny == ny, "reference.fits shape mismatch");
    let (stars, star_ids) = load_sources(&c.ref_model.join("sources.parquet"), model.ujy)?;
    let coef_map = MmapF32::open(&c.ref_model.join("coef.f32"), model.n_terms * npix)?;
    let ref_sigma_map = MmapF32::open(&c.ref_model.join("ref_sigma.f32"), npix)?;
    let excess_map = MmapF32::open(&c.ref_model.join("excess.f32"), npix)?;
    let residue_map = MmapF32::open(&c.ref_model.join("residue.f32"), npix)?;
    let (coefs, ref_sigma, excess, res_map) = (coef_map.slice(), ref_sigma_map.slice(), excess_map.slice(), residue_map.slice());

    // Pre-scan headers in parallel to sort chronologically and check alignment without unpacking pixel arrays.
    let mut epochs: Vec<EpochInfo> = c
        .inputs
        .par_iter()
        .map(|path| -> Result<EpochInfo> {
            let m = frame::roman_meta(path)?;
            let time = crate::time::barycentric(m.mjd_utc, m.observer, model.sky[0].0, model.sky[0].1);
            let corners = outline(&m.wcs, m.nx, m.ny);
            let same_setup = (m.nx, m.ny) == (nx, ny) && m.filter == model.filter && m.instrument == model.instrument;
            let (shift, offset, usable) = if same_setup {
                let a = align_wcs(&m.wcs, model.points, model.sky, &m.name)?;
                let mx = (a.shift.0 as f64 + a.offset.mid.0).abs().max((a.shift.1 as f64 + a.offset.mid.1).abs());
                if a.spread > MAX_SPREAD || mx > nx as f64 / 2.0 {
                    eprintln!("{}: left out, rotated or far from reference", m.name);
                    (a.shift, a.offset, false)
                } else {
                    (a.shift, a.offset, true)
                }
            } else {
                eprintln!("{}: left out, different size, filter or detector", m.name);
                ((0, 0), Offset::default(), false)
            };
            Ok(EpochInfo {
                path: path.clone(),
                name: m.name,
                mjd_utc: m.mjd_utc,
                time,
                exposure: m.exposure,
                shift,
                offset,
                corners,
                observer: m.observer,
                version: m.version,
                usable,
                noise: 1.0,
                scale: 1.0,
                frame_paths: (None, None),
                diff_data_off: None,
            })
        })
        .collect::<Result<_>>()?;
    epochs.sort_by(|a, b| a.time.total_cmp(&b.time).then_with(|| a.name.cmp(&b.name)));
    let m = epochs.len();
    let times: Vec<f64> = epochs.iter().map(|e| e.time).collect();

    std::fs::create_dir_all(&c.out).with_context(|| c.out.display().to_string())?;
    let out_canon = std::fs::canonicalize(&c.out).with_context(|| c.out.display().to_string())?;
    ensure!(out_canon != ref_canon, "--out must be a different directory from --ref-model ({})", ref_canon.display());
    std::fs::create_dir_all(c.out.join("cutouts"))?;
    if c.save_frames {
        std::fs::create_dir_all(c.out.join("frames"))?;
    }

    if c.phot_mode != model.phot_mode {
        eprintln!(
            "subtract: note --phot {} differs from build-ref --phot {}; reference and difference fluxes may have a slight aperture-correction/blending mismatch",
            c.phot_mode.as_str(),
            model.phot_mode.as_str()
        );
    }
    let epsf: Option<PsfGrid> = match c.phot_mode {
        PhotMode::Aperture => None,
        PhotMode::Psf => {
            let grid = if c.ref_model.join("epsf.json").exists() {
                let loaded = PsfGrid::load(&c.ref_model)?;
                ensure!(
                    loaded.nx == nx && loaded.ny == ny,
                    "epsf.json dimensions ({}x{}) do not match reference ({nx}x{ny})",
                    loaded.nx,
                    loaded.ny
                );
                loaded
            } else {
                eprintln!("subtract: no epsf.json in {}, falling back to analytic Gaussian ePSF (fwhm={:.2})", c.ref_model.display(), model.fwhm);
                let half = ((3.5 * model.fwhm).ceil() as usize).clamp(4, 9);
                PsfGrid::gaussian(nx, ny, model.fwhm, half, 4)?
            };
            Some(grid)
        }
    };
    let psf_opt = ForcedOptions::for_fwhm(model.fwhm, BackgroundMode::Annulus { inner: radii.inner, outer: radii.outer });

    let work_base = c.work.as_deref().unwrap_or(&c.out);
    let mut flux_store = FluxStore::create(stars.len(), m, work_base, FLUX_SHARD_TARGET_BYTES)?;
    let batch_size = c.batch_size.unwrap_or_else(|| rayon::current_num_threads().clamp(4, 16)).max(1);
    let bright = stars.len().min(2000);
    let mut epoch_hits: Vec<Vec<Hit>> = vec![Vec::new(); m];

    // Pass 1: stream exposures in bounded parallel batches.
    for batch_start in (0..m).step_by(batch_size) {
        let batch_end = (batch_start + batch_size).min(m);
        struct BatchOut {
            offset: Offset,
            hits: Vec<Hit>,
            phots: Option<Vec<Phot>>,
            noise: f64,
            scale: f64,
            frame_paths: (Option<String>, Option<String>),
            diff_data_off: Option<u64>,
        }
        let results: Vec<BatchOut> = (batch_start..batch_end)
            .into_par_iter()
            .map(|e| -> Result<BatchOut> {
                let ep = &epochs[e];
                if !ep.usable {
                    return Ok(BatchOut {
                        offset: ep.offset,
                        hits: Vec::new(),
                        phots: None,
                        noise: 1.0,
                        scale: 1.0,
                        frame_paths: (None, None),
                        diff_data_off: None,
                    });
                }
                let mut f = frame::roman(&ep.path)?;
                let offset = align::locate(coefs, nx, ny, model.degree, &f.image.data, &f.sigma, ep.shift, ep.offset);
                fakes_on_grid(&c.inject, &wcs, ep.mjd_utc, ep.shift, &offset, model.fwhm, f.ujy, (nx, ny), |i, v| f.image.data[i] += v);
                let mut diff = vec![0f32; npix];
                phase::eval_frame(coefs, nx, ny, ep.shift, &|x, y| offset.basis(x, y, model.degree), &f.image.data, &mut diff);
                let sigma = shifted(&f.sigma, nx, ep.shift, 0.0);

                let mut snr = detect::snr_map(&diff, |i| (sigma[i] * excess[i]).hypot(res_map[i]), nx, model.fwhm);
                let noise = detect::scatter(&snr);
                let inv_noise = 1.0 / noise as f32;
                snr.iter_mut().for_each(|v| *v *= inv_noise);
                let hits: Vec<Hit> = detect::groups(&snr, nx, 3.0, c.threshold as f32, 400)
                    .iter()
                    .filter(|h| star_like(&diff, nx, ny, h))
                    .map(|h| Hit::new(e, h, &offset, ep.shift))
                    .collect();

                let noise_mult = noise.max(1.0);
                let mut phots: Vec<Phot> = if let Some(ref psf_grid) = epsf {
                    let pos: Vec<(f64, f64)> = stars.iter().map(|s| offset.place(s.d.x, s.d.y)).collect();
                    psf::measure_forced(nx, ny, &diff, &sigma, psf_grid, &pos, &psf_opt)
                        .into_iter()
                        .map(|p| {
                            let mut q = p.into_phot();
                            q.err *= noise_mult;
                            q
                        })
                        .collect()
                } else {
                    stars
                        .par_iter()
                        .with_min_len(256)
                        .map_init(aperture::Scratch::default, |w, s| {
                            let (x, y) = offset.place(s.d.x, s.d.y);
                            let mut q = aperture::measure(nx, ny, |i| diff[i], |i| sigma[i], x, y, radii, w);
                            q.err *= noise_mult;
                            q
                        })
                        .collect()
                };

                let mut ratios: Vec<f64> = (0..bright)
                    .filter(|&i| phots[i].flag == 0)
                    .map(|i| phots[i].flux / stars[i].flux)
                    .collect();
                let scale = if ratios.len() >= 50 {
                    ratios.sort_unstable_by(f64::total_cmp);
                    1.0 + ratios[ratios.len() / 2]
                } else {
                    1.0
                };
                for (p, s) in phots.iter_mut().zip(&stars) {
                    p.flux = (p.flux + s.flux) / scale - s.flux;
                    p.err /= scale;
                }

                let (frame_paths, diff_data_off) = if c.save_frames {
                    let cards = tan_wcs.cards(-offset.mid.0, -offset.mid.1);
                    let sci_shifted = shifted(&f.image.data, nx, ep.shift, f32::NAN);
                    let mut hdr = Vec::new();
                    fits::hdu_header(&mut hdr, None, &[nx, ny], &cards);
                    let data_off = hdr.len() as u64;
                    let save = |kind: &str, d: &[f32]| -> Result<Option<String>> {
                        let name = format!("frames/{e:05}_{kind}.fits");
                        let mut b = Vec::new();
                        fits::hdu(&mut b, None, &[nx, ny], d, &cards);
                        fits::write(&c.out.join(&name), &b)?;
                        Ok(Some(name))
                    };
                    ((save("sci", &sci_shifted)?, save("diff", &diff)?), Some(data_off))
                } else {
                    ((None, None), None)
                };

                Ok(BatchOut { offset, hits, phots: Some(phots), noise, scale, frame_paths, diff_data_off })
            })
            .collect::<Result<_>>()?;

        for (offset_i, r) in results.into_iter().enumerate() {
            let e = batch_start + offset_i;
            epochs[e].offset = r.offset;
            epochs[e].noise = r.noise;
            epochs[e].scale = r.scale;
            epochs[e].frame_paths = r.frame_paths;
            epochs[e].diff_data_off = r.diff_data_off;
            epoch_hits[e] = r.hits;
            flux_store.push_epoch(e, r.phots.as_deref())?;
        }
    }
    flux_store.finish_writes()?;
    eprintln!("subtract pass 1: {m} images x {} stars streamed in {:.1?}", stars.len(), start.elapsed());

    // Reject noisy or flooded frames with the same rule as `pipeline::find`.
    let typical = |mut v: Vec<f64>| {
        v.sort_unstable_by(f64::total_cmp);
        v.get(v.len() / 2).copied().unwrap_or(0.0)
    };
    let med_noise = typical(epochs.iter().filter(|e| e.usable).map(|e| e.noise).collect());
    let med_count = typical(epochs.iter().zip(&epoch_hits).filter(|(e, _)| e.usable).map(|(_, h)| h.len() as f64).collect());
    let mut hits = Vec::new();
    for (e, f) in epochs.iter_mut().zip(epoch_hits) {
        if e.usable && (e.noise > 3.0 * med_noise || f.len() as f64 > 20.0 * med_count + 200.0) {
            eprintln!("{}: left out, noise {:.1} and {} detections against {med_noise:.1} and {med_count}", e.name, e.noise, f.len());
            e.usable = false;
        } else if e.usable {
            hits.extend(f);
        }
    }
    let used: Vec<bool> = epochs.iter().map(|e| e.usable).collect();
    let live_epochs: Vec<usize> = (0..m).filter(|&e| used[e]).collect();
    ensure!(live_epochs.len() >= 5, "too few usable images ({})", live_epochs.len());
    eprintln!("{} usable images, {} single-image detections", live_epochs.len(), hits.len());

    // Build empirical scatter floor across all stars (one shard in memory at a time).
    let mut floor_samples: Vec<(f64, f64)> = Vec::new();
    for shard in 0..flux_store.num_shards() {
        let range = flux_store.shard_range(shard);
        let data = flux_store.read_shard(shard, &used)?;
        let part: Vec<(f64, f64)> = (0..range.len())
            .into_par_iter()
            .filter_map(|local| {
                let s = &stars[range.start + local];
                let row = &data[local * m..(local + 1) * m];
                let (fluxes, errs): (Vec<f64>, Vec<f64>) = row.iter().filter(|p| p.flag == 0).map(|p| (p.flux as f64, p.err as f64)).unzip();
                Floor::star_sample(s.flux, fluxes, errs)
            })
            .collect();
        floor_samples.extend(part);
    }
    let floor = Floor::from_samples(floor_samples);

    let pixel_scale = wcs.pixel_scale_arcsec(nx as f64 / 2.0, ny as f64 / 2.0);
    let pq_meta = [
        ("format_version", "1".to_string()),
        ("dataset", c.dataset.clone()),
        ("instrument", model.instrument.clone()),
        ("filter", model.filter.clone()),
        ("flux_unit", "uJy".to_string()),
        ("phot_mode", c.phot_mode.as_str().to_string()),
        ("pixel_scale_arcsec", format!("{pixel_scale:.6}")),
        ("stars_detected", model.stars_detected.to_string()),
        ("stars_measured", model.stars_measured.to_string()),
        ("stars_dropped", model.stars_dropped.to_string()),
    ];
    let at = |n: &str| c.out.join(n);
    let all_star_idx: Vec<usize> = (0..stars.len()).collect();
    write_sources_table(&at("sources.parquet"), &pq_meta, &stars, &star_ids, &all_star_idx, radii, model.ujy)?;

    // Stream `flux.parquet` grouped contiguously by `source_id` and simultaneously compute slow-drift scores.
    let mut drift_scores = vec![(f64::NAN, 0.0, 0usize); stars.len()];
    {
        let mut fw = TableWriter::create(&at("flux.parquet"), &pq_meta, flux_schema())?;
        let stars_per_batch = (ROW_GROUP_ROWS / m.max(1)).max(1);
        for shard in 0..flux_store.num_shards() {
            let range = flux_store.shard_range(shard);
            let mut data = flux_store.read_shard(shard, &used)?;
            let scores_part: Vec<(f64, f64, usize)> = data
                .par_chunks_mut(m)
                .enumerate()
                .map(|(local, row)| {
                    let st = &stars[range.start + local];
                    let f = floor.at(st.flux) * st.flux;
                    let mut good = Vec::new();
                    for (e, p) in row.iter_mut().enumerate() {
                        let err = (p.err as f64).hypot(f);
                        p.err = err as f32;
                        if p.flag == 0 {
                            good.push((e, p.flux as f64, err));
                        }
                    }
                    star_drift_score(&good)
                })
                .collect();
            drift_scores[range.clone()].copy_from_slice(&scores_part);

            for chunk_start in (0..range.len()).step_by(stars_per_batch) {
                let chunk_end = (chunk_start + stars_per_batch).min(range.len());
                let rows = || (chunk_start..chunk_end).flat_map(|local| (0..m).map(move |e| (local, e)));
                let good_val = |local: usize, e: usize, v: f64| if data[local * m + e].flag == 0 { v } else { f64::NAN };
                fw.write(vec![
                    i64s(rows().map(|(local, _)| star_ids[range.start + local])),
                    i32s(rows().map(|(_, e)| e as i32)),
                    f64s(rows().map(|(_, e)| times[e])),
                    f64s(rows().map(|(local, e)| {
                        let st = &stars[range.start + local];
                        good_val(local, e, 1.0 + data[local * m + e].flux as f64 / st.flux)
                    })),
                    f64s(rows().map(|(local, e)| {
                        let st = &stars[range.start + local];
                        good_val(local, e, data[local * m + e].err as f64 / st.flux)
                    })),
                    i32s(rows().map(|(local, e)| data[local * m + e].flag as i32)),
                ])?;
            }
        }
        fw.finish()?;
    }
    drop(flux_store);

    output::table(
        &at("images.parquet"),
        &pq_meta,
        vec![
            ("epoch", i32s(0..m as i32)),
            ("name", strings(epochs.iter().map(|e| Some(e.name.clone())))),
            ("time", f64s(times.iter().copied())),
            ("mjd_utc", f64s(epochs.iter().map(|e| e.mjd_utc))),
            ("exposure_s", f64s(epochs.iter().map(|e| e.exposure))),
            ("fwhm_px", f64s(std::iter::repeat_n(f64::NAN, m))),
            ("used", bools(epochs.iter().map(|e| e.usable))),
            ("science_path", strings(epochs.iter().map(|e| e.frame_paths.0.clone()))),
            ("diff_path", strings(epochs.iter().map(|e| e.frame_paths.1.clone()))),
            ("noise", f64s(epochs.iter().map(|e| e.noise))),
            ("throughput", f64s(epochs.iter().map(|e| e.scale))),
            ("obs_x", f64s(epochs.iter().map(|e| e.observer[0] / crate::time::AU_KM))),
            ("obs_y", f64s(epochs.iter().map(|e| e.observer[1] / crate::time::AU_KM))),
            ("obs_z", f64s(epochs.iter().map(|e| e.observer[2] / crate::time::AU_KM))),
            ("corners", output::f64_lists(epochs.iter().map(|e| &e.corners[..]))),
            ("input_version", strings(epochs.iter().map(|e| e.version.clone()))),
        ],
    )?;
    write_detections_stream(&at("detections.parquet"), &pq_meta, &hits, &wcs, |e| epochs[e].offset)?;

    let found = group_from_scores(&hits, &stars, &drift_scores, &times, c.rate, epochs[0].exposure, c.min_detections, 1.0);
    eprintln!("{} candidate events grouped", found.len());
    if found.is_empty() {
        std::fs::copy(c.ref_model.join("reference.fits"), at("reference.fits"))?;
        write_empty_event_tables(&c.out, &pq_meta)?;
        eprintln!("subtract finished in {:.1?}", start.elapsed());
        return Ok(());
    }

    // Refit pixels crossed by moving objects without the exposures that contain them, matching `pipeline::without_movers`.
    let tracks: Vec<Track> = found.iter().filter_map(|e| if let Place::Moving(t) = e.path { Some(t) } else { None }).collect();
    let coef_overrides = refit_without_movers(&tracks, &epochs, &live_epochs, &model, &c.inject, &wcs, batch_size, radii.ap + 1.0, &mut reference.data)?;
    if coef_overrides.is_empty() {
        std::fs::copy(c.ref_model.join("reference.fits"), at("reference.fits"))?;
    } else {
        let mut ref_fits = Vec::new();
        fits::hdu(&mut ref_fits, None, &[nx, ny], &reference.data, &tan_wcs.cards(0.0, 0.0));
        fits::write(&at("reference.fits"), &ref_fits)?;
    }

    // Pass 2a: lightweight stamp-only forced photometry + star-shape vetting.
    let offsets: Vec<Offset> = epochs.iter().map(|e| e.offset).collect();
    let spot = |e: &Event, k: usize| match &e.path {
        Place::Fixed(x, y) => offsets[k].place(*x, *y),
        Place::Moving(t) => {
            let (x, y) = t.at(times[k]);
            offsets[k].place(x, y)
        }
    };
    let n_cand = found.len();
    let mut ev_ref_bg = Vec::with_capacity(n_cand);
    let mut ev_ref = Vec::with_capacity(n_cand);
    {
        let mut work = aperture::Scratch::default();
        for e in &found {
            let r = match (&e.path, e.star) {
                (Place::Fixed(..), Some(i)) => (stars[i].flux, stars[i].err),
                (Place::Fixed(x, y), None) => {
                    let p = aperture::measure(nx, ny, |i| reference.data[i], |i| ref_sigma[i], *x, *y, radii, &mut work);
                    (p.flux.max(0.0), f64::NAN)
                }
                _ => (0.0, f64::NAN),
            };
            ev_ref_bg.push(r.0);
            ev_ref.push(if e.star.is_some() { r } else { (f64::NAN, f64::NAN) });
        }
    }

    let fixed_map: Vec<Option<usize>> = {
        let mut count = 0usize;
        found
            .iter()
            .map(|e| match e.path {
                Place::Fixed(..) => {
                    let id = count;
                    count += 1;
                    Some(id)
                }
                Place::Moving(_) => None,
            })
            .collect()
    };
    let n_fixed = fixed_map.iter().flatten().count();
    let n_live = live_epochs.len();
    let keep_stamps7_in_mem = n_fixed.saturating_mul(n_live).saturating_mul(49 * 4) <= STAMP7_MEM_LIMIT;
    let mut stamps7 = if keep_stamps7_in_mem { vec![f32::NAN; n_fixed * n_live * 49] } else { Vec::new() };
    let mut ev_curves = vec![Phot { flux: f64::NAN, err: f64::NAN, background: f64::NAN, flag: aperture::REJECTED }; n_cand * m];
    let box_half = (radii.outer.ceil() as usize + 2).max(4);

    type CandBatch = (Vec<Phot>, Vec<(usize, [f32; 49])>);
    for batch_start in (0..n_live).step_by(batch_size) {
        let batch_end = (batch_start + batch_size).min(n_live);
        let batch_res: Vec<CandBatch> = (batch_start..batch_end)
            .into_par_iter()
            .map(|pidx| -> Result<_> {
                let e = live_epochs[pidx];
                let ep = &epochs[e];
                let f = load_frame(ep, &model, &c.inject, &wcs)?;
                let mut bsci = Vec::new();
                let mut bdiff = Vec::new();
                let mut bsig = Vec::new();
                let mut scratch = aperture::Scratch::default();
                let mut phots = Vec::with_capacity(n_cand);
                let mut s7_local = Vec::new();
                for (ci, ev) in found.iter().enumerate() {
                    let (x, y) = spot(ev, e);
                    let mut q = if x < 0.0 || y < 0.0 || x >= nx as f64 || y >= ny as f64 {
                        Phot { flux: f64::NAN, err: f64::NAN, background: f64::NAN, flag: aperture::OFF_IMAGE }
                    } else {
                        let x0 = (x.floor() as isize - box_half as isize).max(0) as usize;
                        let y0 = (y.floor() as isize - box_half as isize).max(0) as usize;
                        let x1 = (x.ceil() as isize + box_half as isize + 1).min(nx as isize) as usize;
                        let y1 = (y.ceil() as isize + box_half as isize + 1).min(ny as isize) as usize;
                        let (bw, bh) = (x1 - x0, y1 - y0);
                        bsci.resize(bw * bh, 0.0);
                        bdiff.resize(bw * bh, 0.0);
                        bsig.resize(bw * bh, 0.0);
                        let basis = ep.offset.basis((x0 + bw / 2) as f64, (y0 + bh / 2) as f64, model.degree);
                        phase::eval_box(coefs, nx, ny, ep.shift, &basis, &f.image.data, &f.sigma, x0, y0, bw, bh, &mut bsci, &mut bdiff, &mut bsig);
                        coef_overrides.apply_box((x0, y0), (bw, bh), &basis, &bsci, &mut bdiff);
                        if keep_stamps7_in_mem && let (Place::Fixed(fx, fy), Some(fi)) = (&ev.path, fixed_map[ci]) {
                            let (cx, cy) = (fx.round() as i64, fy.round() as i64);
                            if cx >= 3 && cy >= 3 && cx + 3 < nx as i64 && cy + 3 < ny as i64 {
                                let mut s7 = [f32::NAN; 49];
                                for j in 0..7usize {
                                    for i in 0..7usize {
                                        let gx = (cx - 3 + i as i64) as usize;
                                        let gy = (cy - 3 + j as i64) as usize;
                                        if gx >= x0 && gx < x1 && gy >= y0 && gy < y1 {
                                            s7[j * 7 + i] = bdiff[(gy - y0) * bw + (gx - x0)];
                                        }
                                    }
                                }
                                s7_local.push((fi, s7));
                            }
                        }
                        let mut q = aperture::measure(bw, bh, |i| bdiff[i], |i| bsig[i], x - x0 as f64, y - y0 as f64, radii, &mut scratch);
                        q.err *= ep.noise.max(1.0);
                        q
                    };
                    let r0 = ev_ref_bg[ci];
                    q.flux = (q.flux + r0) / ep.scale - r0;
                    q.err /= ep.scale;
                    q.err = q.err.hypot(floor.at(r0) * r0);
                    phots.push(q);
                }
                Ok((phots, s7_local))
            })
            .collect::<Result<_>>()?;
        for (bi, (phots, s7_local)) in batch_res.into_iter().enumerate() {
            let pidx = batch_start + bi;
            let e = live_epochs[pidx];
            for (ci, q) in phots.into_iter().enumerate() {
                ev_curves[ci * m + e] = q;
            }
            if keep_stamps7_in_mem {
                for (fi, s7) in s7_local {
                    stamps7[(fi * n_live + pidx) * 49..][..49].copy_from_slice(&s7);
                }
            }
        }
    }

    // Star-shape vetting (matches `pipeline::keep_star_shaped`).
    let sigma2 = (model.fwhm / 2.3548).powi(2);
    let shape_ok: Vec<bool> = if keep_stamps7_in_mem {
        found
            .par_iter()
            .enumerate()
            .map(|(ci, ev)| {
                let Place::Fixed(x, y) = ev.path else { return true };
                let (cx, cy) = (x.round() as i64, y.round() as i64);
                if cx < 3 || cy < 3 || cx + 3 >= nx as i64 || cy + 3 >= ny as i64 {
                    return false;
                }
                let fi = fixed_map[ci].unwrap();
                let c = &ev_curves[ci * m..(ci + 1) * m];
                let good = |p: &&Phot| p.flag & !aperture::MASKED == 0 && p.err > 0.0 && p.flux.is_finite();
                let mut v: Vec<f64> = c.iter().filter(good).map(|p| p.flux).collect();
                if v.len() < 3 {
                    return false;
                }
                v.sort_unstable_by(f64::total_cmp);
                let mid = v[v.len() / 2];
                let (mut sum, mut plain) = ([0f64; 49], [0f64; 49]);
                let (mut total, mut count) = (0.0, 0.0);
                for (pidx, &e) in live_epochs.iter().enumerate() {
                    let k = &c[e];
                    if !good(&k) {
                        continue;
                    }
                    let z = (k.flux - mid) / k.err;
                    let w = if z.abs() > 2.0 { z / k.err } else { 0.0 };
                    total += w;
                    count += 1.0;
                    let st = &stamps7[(fi * n_live + pidx) * 49..][..49];
                    for (i, (a, b)) in sum.iter_mut().zip(&mut plain).enumerate() {
                        let d = st[i] as f64;
                        if d.is_finite() {
                            *a += w * d;
                            *b += d;
                        }
                    }
                }
                eval_star_shape(sum, plain, total, count, x, y, cx, cy, sigma2)
            })
            .collect()
    } else {
        // Streaming fallback when `n_fixed * n_live` exceeds 256 MiB: accumulate weighted 7x7 sums on the fly.
        let mids: Vec<Option<f64>> = (0..n_cand)
            .map(|ci| {
                let c = &ev_curves[ci * m..(ci + 1) * m];
                let mut v: Vec<f64> = c.iter().filter(|p| p.flag & !aperture::MASKED == 0 && p.err > 0.0 && p.flux.is_finite()).map(|p| p.flux).collect();
                if v.len() < 3 {
                    return None;
                }
                v.sort_unstable_by(f64::total_cmp);
                Some(v[v.len() / 2])
            })
            .collect();
        let mut sums = vec![[0f64; 49]; n_cand];
        let mut plains = vec![[0f64; 49]; n_cand];
        let mut totals = vec![0.0f64; n_cand];
        let mut counts = vec![0.0f64; n_cand];
        for batch_start in (0..n_live).step_by(batch_size) {
            let batch_end = (batch_start + batch_size).min(n_live);
            let partial: Vec<Vec<(usize, f64, [f32; 49])>> = (batch_start..batch_end)
                .into_par_iter()
                .map(|pidx| -> Result<_> {
                    let e = live_epochs[pidx];
                    let ep = &epochs[e];
                    let f = load_frame(ep, &model, &c.inject, &wcs)?;
                    let (mut bsci, mut bdiff, mut bsig) = ([0f32; 49], [0f32; 49], [0f32; 49]);
                    let mut out = Vec::new();
                    for (ci, ev) in found.iter().enumerate() {
                        let Place::Fixed(x, y) = ev.path else { continue };
                        let Some(mid) = mids[ci] else { continue };
                        let (cx, cy) = (x.round() as i64, y.round() as i64);
                        if cx < 3 || cy < 3 || cx + 3 >= nx as i64 || cy + 3 >= ny as i64 {
                            continue;
                        }
                        let k = &ev_curves[ci * m + e];
                        if !(k.flag & !aperture::MASKED == 0 && k.err > 0.0 && k.flux.is_finite()) {
                            continue;
                        }
                        let z = (k.flux - mid) / k.err;
                        let w = if z.abs() > 2.0 { z / k.err } else { 0.0 };
                        let (bx0, by0) = ((cx - 3) as usize, (cy - 3) as usize);
                        let basis = ep.offset.basis(cx as f64, cy as f64, model.degree);
                        phase::eval_box(coefs, nx, ny, ep.shift, &basis, &f.image.data, &f.sigma, bx0, by0, 7, 7, &mut bsci, &mut bdiff, &mut bsig);
                        coef_overrides.apply_box((bx0, by0), (7, 7), &basis, &bsci, &mut bdiff);
                        out.push((ci, w, bdiff));
                    }
                    Ok(out)
                })
                .collect::<Result<_>>()?;
            for frame_out in partial {
                for (ci, w, bdiff) in frame_out {
                    totals[ci] += w;
                    counts[ci] += 1.0;
                    for i in 0..49 {
                        let d = bdiff[i] as f64;
                        if d.is_finite() {
                            sums[ci][i] += w * d;
                            plains[ci][i] += d;
                        }
                    }
                }
            }
        }
        found
            .iter()
            .enumerate()
            .map(|(ci, ev)| {
                let Place::Fixed(x, y) = ev.path else { return true };
                let (cx, cy) = (x.round() as i64, y.round() as i64);
                if cx < 3 || cy < 3 || cx + 3 >= nx as i64 || cy + 3 >= ny as i64 || counts[ci] < 3.0 {
                    return false;
                }
                eval_star_shape(sums[ci], plains[ci], totals[ci], counts[ci], x, y, cx, cy, sigma2)
            })
            .collect()
    };
    drop(stamps7);

    let mut found: Vec<Event> = found;
    let detected_all: Vec<Vec<bool>> = ev_curves.chunks(m).map(|c_row| c_row.iter().map(|p| p.flag == 0 && (p.flux / p.err).abs() >= c.threshold).collect()).collect();
    for (e, c_row) in found.iter_mut().zip(ev_curves.chunks(m)) {
        let best = c_row.iter().enumerate().filter(|(_, p)| p.flag == 0 && p.err > 0.0).map(|(k, p)| (k, (p.flux / p.err).abs())).max_by(|a, b| a.1.total_cmp(&b.1));
        if let Some((k, snr)) = best {
            (e.peak, e.snr) = (k, snr);
        }
    }
    let is_moving = |e: &Event| matches!(e.path, Place::Moving(_));
    let mut order: Vec<usize> = (0..found.len())
        .filter(|&i| shape_ok[i] && (is_moving(&found[i]) || found[i].slow || detected_all[i].iter().filter(|v| **v).count() >= c.min_detections))
        .collect();
    order.sort_by(|&a, &b| found[b].snr.total_cmp(&found[a].snr));

    // Pre-vet fixed candidates when `--max-opposite-share` is set so rejected dipoles do not occupy `--max-events` slots or write cutouts.
    let mut pre_opp_shares = vec![f64::NAN; found.len()];
    if let Some(limit) = c.max_opposite_share {
        struct OppProbe {
            ci: usize,
            cx: f64,
            cy: f64,
            abs_snr: f64,
            flux: f64,
        }
        let mut by_epoch: std::collections::BTreeMap<usize, Vec<OppProbe>> = std::collections::BTreeMap::new();
        for &ci in &order {
            if is_moving(&found[ci]) {
                continue;
            }
            let c_row = &ev_curves[ci * m..(ci + 1) * m];
            let mut strongest: Vec<(usize, f64, f64)> = live_epochs
                .iter()
                .copied()
                .filter(|&e| detected_all[ci][e] && c_row[e].err > 0.0 && c_row[e].err.is_finite() && c_row[e].flux.is_finite())
                .map(|e| (e, (c_row[e].flux / c_row[e].err).abs(), c_row[e].flux))
                .collect();
            strongest.sort_by(|a, b| b.1.total_cmp(&a.1));
            strongest.truncate(vet::TOP_EPOCHS);
            for (e, abs_snr, flux) in strongest {
                let (cx, cy) = spot(&found[ci], e);
                by_epoch.entry(e).or_default().push(OppProbe { ci, cx, cy, abs_snr, flux });
            }
        }
        let needed_epochs: Vec<usize> = by_epoch.keys().copied().collect();
        let mut samples_by_cand: Vec<Vec<(f64, f64)>> = vec![Vec::new(); found.len()];
        let margin = c.cutout_half;
        for ep_chunk in needed_epochs.chunks(batch_size) {
            let chunk_samples: Vec<Vec<(usize, f64, f64)>> = ep_chunk
                .par_iter()
                .map(|&e| -> Result<_> {
                    let ep = &epochs[e];
                    let f = load_frame(ep, &model, &c.inject, &wcs)?;
                    let (mut bsci, mut bdiff, mut bsig) = (Vec::new(), Vec::new(), Vec::new());
                    let mut out = Vec::new();
                    for probe in &by_epoch[&e] {
                        let (ci, cx, cy, abs_snr, flux) = (probe.ci, probe.cx, probe.cy, probe.abs_snr, probe.flux);
                        let x0 = (cx.round() - margin as f64).max(0.0) as usize;
                        let y0 = (cy.round() - margin as f64).max(0.0) as usize;
                        let x1 = ((cx.round() + margin as f64).max(0.0) as usize + 1).min(nx);
                        let y1 = ((cy.round() + margin as f64).max(0.0) as usize + 1).min(ny);
                        if x0 >= x1 || y0 >= y1 {
                            continue;
                        }
                        let (w, h) = (x1 - x0, y1 - y0);
                        let np = w * h;
                        bsci.resize(np, 0.0);
                        bdiff.resize(np, 0.0);
                        bsig.resize(np, 0.0);
                        let basis = ep.offset.basis((x0 + w / 2) as f64, (y0 + h / 2) as f64, model.degree);
                        phase::eval_box(coefs, nx, ny, ep.shift, &basis, &f.image.data, &f.sigma, x0, y0, w, h, &mut bsci, &mut bdiff, &mut bsig);
                        coef_overrides.apply_box((x0, y0), (w, h), &basis, &bsci, &mut bdiff);
                        let share = vet::opposite_share(&bdiff, w, h, cx - x0 as f64, cy - y0 as f64, radii.ap, flux);
                        out.push((ci, abs_snr, share));
                    }
                    Ok(out)
                })
                .collect::<Result<_>>()?;
            for items in chunk_samples {
                for (ci, abs_snr, share) in items {
                    samples_by_cand[ci].push((abs_snr, share));
                }
            }
        }
        for &ci in &order {
            if !is_moving(&found[ci]) {
                pre_opp_shares[ci] = vet::median_opposite_share(&samples_by_cand[ci]);
            }
        }
        let before = order.len();
        order.retain(|&ci| is_moving(&found[ci]) || !(pre_opp_shares[ci].is_finite() && pre_opp_shares[ci] > limit));
        let rejected = before - order.len();
        eprintln!("rejected {rejected} fixed events with opposite_share > {limit}");
    }

    let total_kept = order.len();
    if let Some(cap) = c.max_events {
        let mut fixed = 0usize;
        order.retain(|&i| {
            fixed += usize::from(!is_moving(&found[i]));
            is_moving(&found[i]) || fixed <= cap
        });
        if order.len() < total_kept {
            eprintln!("saving the strongest {} of {total_kept} events; raise --max-events (or pass --max-events 0) for the rest", order.len());
        }
    }
    let kept_curves: Vec<Phot> = order.iter().flat_map(|&i| ev_curves[i * m..(i + 1) * m].iter().copied()).collect();
    let kept_refs: Vec<(f64, f64)> = order.iter().map(|&i| ev_ref[i]).collect();
    let kept_det: Vec<Vec<bool>> = order.iter().map(|&i| detected_all[i].clone()).collect();
    let mut opp_shares: Vec<f64> = order.iter().map(|&i| pre_opp_shares[i]).collect();
    let mut old: Vec<Option<Event>> = found.into_iter().map(Some).collect();
    let found: Vec<Event> = order.iter().map(|&i| old[i].take().unwrap()).collect();
    eprintln!("{} events saved", found.len());

    if found.is_empty() {
        write_empty_event_tables(&c.out, &pq_meta)?;
        eprintln!("subtract finished in {:.1?}", start.elapsed());
        return Ok(());
    }

    let u = model.ujy;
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
    let mut plane_idx = vec![None; m];
    for (k, &e) in live_epochs.iter().enumerate() {
        plane_idx[e] = Some(k as i32);
    }
    let rate = |e: &Event, f: fn(&Track) -> f64| match &e.path {
        Place::Moving(t) => f(t) / 24.0,
        _ => f64::NAN,
    };

    let mut ev_order: Vec<usize> = (0..found.len()).collect();
    ev_order.sort_by_key(|&i| id[i]);
    let p = |i: usize, e: usize| &kept_curves[i * m + e];
    let place = |i: usize, e: usize| {
        let (x, y) = spot(&found[i], e);
        let o = epochs[e].offset.at(x, y);
        wcs.to_world(x - o.0, y - o.1)
    };
    let rf = |i: usize| if kept_refs[i].0 > 0.0 { kept_refs[i].0 } else { f64::NAN };
    let mut ew = TableWriter::create(&at("event_epochs.parquet"), &pq_meta, crate::pipeline::event_epochs_schema())?;
    let events_per_batch = (ROW_GROUP_ROWS / m.max(1)).max(1);
    for ev_chunk in ev_order.chunks(events_per_batch) {
        let rows = || ev_chunk.iter().flat_map(|&i| (0..m).map(move |e| (i, e)));
        ew.write(vec![
            i64s(rows().map(|(i, _)| id[i])),
            i32s(rows().map(|(_, e)| e as i32)),
            f64s(rows().map(|(_, e)| times[e])),
            f64s(rows().map(|(_, e)| epochs[e].mjd_utc)),
            f64s(rows().map(|(i, e)| spot(&found[i], e).0)),
            f64s(rows().map(|(i, e)| spot(&found[i], e).1)),
            f64s(rows().map(|_| radii.ap)),
            f64s(rows().map(|_| radii.inner)),
            f64s(rows().map(|_| radii.outer)),
            f64s(rows().map(|(i, e)| p(i, e).flux * u)),
            f64s(rows().map(|(i, e)| p(i, e).err * u)),
            f64s(rows().map(|(i, e)| 1.0 + p(i, e).flux / rf(i))),
            f64s(rows().map(|(i, e)| p(i, e).err / rf(i))),
            bools(rows().map(|(i, e)| kept_det[i][e])),
            i32s(rows().map(|(i, e)| p(i, e).flag)),
            i32_opt(rows().map(|(_, e)| plane_idx[e])),
            f64s(rows().map(|(i, e)| place(i, e).0)),
            f64s(rows().map(|(i, e)| place(i, e).1)),
        ])?;
    }
    ew.finish()?;

    // Track top-7 strongest detected live planes per fixed event so Pass 2b computes opposite_share with zero extra I/O when not pre-vetted.
    let compute_opp_in_pass2b = c.max_opposite_share.is_none();
    let top_by_event: Vec<Vec<(usize, f64, f64)>> = if compute_opp_in_pass2b {
        (0..found.len())
            .map(|i| {
                if is_moving(&found[i]) {
                    return Vec::new();
                }
                let mut v: Vec<(usize, f64, f64)> = live_epochs
                    .iter()
                    .enumerate()
                    .filter(|&(_, &e)| kept_det[i][e] && p(i, e).err > 0.0 && p(i, e).err.is_finite() && p(i, e).flux.is_finite())
                    .map(|(pidx, &e)| (pidx, (p(i, e).flux / p(i, e).err).abs(), p(i, e).flux))
                    .collect();
                v.sort_by(|a, b| b.1.total_cmp(&a.1));
                v.truncate(vet::TOP_EPOCHS);
                v
            })
            .collect()
    } else {
        Vec::new()
    };
    let mut opp_samples: Vec<Vec<(f64, f64)>> = vec![Vec::new(); found.len()];

    // Pass 2b: stream compact cutouts directly into pre-allocated FITS cubes (bounded RAM for unlimited epochs).
    let specs: Vec<CutoutSpec> = found
        .par_iter()
        .zip(&id)
        .map(|(ev, eid)| {
            let peak_xy = spot(ev, ev.peak);
            prepare_cutout(at(&format!("cutouts/{eid}.fits")), ev, peak_xy, &live_epochs, &spot, &reference, &tan_wcs, c.cutout_half)
        })
        .collect::<Result<_>>()?;
    let total_cutout_bytes: u64 = specs.iter().map(|s| s.total_len).sum();
    eprintln!("writing {} cutouts ({:.1} MB)", specs.len(), total_cutout_bytes as f64 / 1e6);

    for batch_start in (0..n_live).step_by(batch_size) {
        let batch_end = (batch_start + batch_size).min(n_live);
        let bcount = batch_end - batch_start;
        // Load the batch's frames once, then extract and write cutout planes in bounded event chunks.
        let loaded: Vec<(usize, Frame)> = (batch_start..batch_end)
            .into_par_iter()
            .map(|pidx| -> Result<_> {
                let e = live_epochs[pidx];
                let ep = &epochs[e];
                let f = load_frame(ep, &model, &c.inject, &wcs)?;
                if c.save_frames && !coef_overrides.is_empty() && let (Some(diff_rel), Some(diff_off)) = (&ep.frame_paths.1, ep.diff_data_off) {
                    coef_overrides.patch_saved_diff(&c.out.join(diff_rel), diff_off, (nx, ny), ep.shift, &|x, y| ep.offset.basis(x, y, model.degree), &f.image.data)?;
                }
                Ok((pidx, f))
            })
            .collect::<Result<_>>()?;

        let mut offset = 0usize;
        for spec_chunk in specs.chunks(CUTOUT_EVENT_CHUNK) {
            let chunk_opp: Vec<(usize, Vec<(f64, f64)>)> = spec_chunk
                .par_iter()
                .enumerate()
                .map(|(local_i, spec)| -> Result<_> {
                    let ev_i = offset + local_i;
                    let np = spec.w * spec.h;
                    let mut sci_buf = vec![0f32; np * bcount];
                    let mut diff_buf = vec![0f32; np * bcount];
                    let mut sig_tmp = vec![0f32; np];
                    let mut local_samples = Vec::new();
                    for (bi, (pidx, f)) in loaded.iter().enumerate() {
                        let e = live_epochs[*pidx];
                        let (ox, oy) = spec.origin(*pidx);
                        let basis = epochs[e].offset.basis((ox + spec.w / 2) as f64, (oy + spec.h / 2) as f64, model.degree);
                        let diff_plane = &mut diff_buf[bi * np..(bi + 1) * np];
                        phase::eval_box(
                            coefs, nx, ny, epochs[e].shift, &basis, &f.image.data, &f.sigma,
                            ox, oy, spec.w, spec.h,
                            &mut sci_buf[bi * np..(bi + 1) * np],
                            diff_plane,
                            &mut sig_tmp,
                        );
                        coef_overrides.apply_box(
                            (ox, oy), (spec.w, spec.h), &basis,
                            &sci_buf[bi * np..(bi + 1) * np],
                            diff_plane,
                        );
                        if compute_opp_in_pass2b
                            && let Some(&(_, abs_snr, flux)) = top_by_event[ev_i].iter().find(|&&(tp, _, _)| tp == *pidx)
                        {
                            let (cx, cy) = spot(&found[ev_i], e);
                            let share = vet::opposite_share(diff_plane, spec.w, spec.h, cx - ox as f64, cy - oy as f64, radii.ap, flux);
                            local_samples.push((abs_snr, share));
                        }
                    }
                    let mut sci_be = Vec::with_capacity(sci_buf.len() * 4);
                    let mut diff_be = Vec::with_capacity(diff_buf.len() * 4);
                    fits::be_bytes(&sci_buf, &mut sci_be);
                    fits::be_bytes(&diff_buf, &mut diff_be);
                    let mut file = OpenOptions::new().write(true).open(&spec.path)?;
                    file.seek(SeekFrom::Start(spec.sci_data_off + batch_start as u64 * spec.plane_bytes))?;
                    file.write_all(&sci_be)?;
                    file.seek(SeekFrom::Start(spec.diff_data_off + batch_start as u64 * spec.plane_bytes))?;
                    file.write_all(&diff_be)?;
                    Ok((ev_i, local_samples))
                })
                .collect::<Result<_>>()?;
            for (ev_i, items) in chunk_opp {
                opp_samples[ev_i].extend(items);
            }
            offset += spec_chunk.len();
        }
    }

    if compute_opp_in_pass2b {
        for (i, samples) in opp_samples.iter().enumerate() {
            if !is_moving(&found[i]) {
                opp_shares[i] = vet::median_opposite_share(samples);
            }
        }
    }

    output::table(
        &at("events.parquet"),
        &pq_meta,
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
            ("n_detections", i32s(kept_det.iter().map(|d| d.iter().filter(|v| **v).count() as i32))),
            ("peak_epoch", i32s(found.iter().map(|e| e.peak as i32))),
            ("ref_flux", f64s(kept_refs.iter().map(|r| r.0 * u))),
            ("ref_flux_err", f64s(kept_refs.iter().map(|r| r.1 * u))),
            ("rate_x", f64s(found.iter().map(|e| rate(e, |t| t.vx)))),
            ("rate_y", f64s(found.iter().map(|e| rate(e, |t| t.vy)))),
            ("source_id", i64_opt(found.iter().map(|e| e.star.map(|i| star_ids[i])))),
            ("cutout_path", strings(id.iter().map(|i| Some(format!("cutouts/{i}.fits"))))),
            ("opposite_share", f64s(opp_shares.iter().copied())),
        ],
    )?;

    eprintln!("subtract finished in {:.1?}, saved to {}", start.elapsed(), c.out.display());
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn eval_star_shape(sum: [f64; 49], plain: [f64; 49], total: f64, count: f64, x: f64, y: f64, cx: i64, cy: i64, sigma2: f64) -> bool {
    const R: i64 = 3;
    const W: usize = 7;
    if !(count > 0.0) {
        return false;
    }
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
}

fn write_empty_event_tables(out: &Path, meta: &[(&str, String)]) -> Result<()> {
    output::table(
        &out.join("events.parquet"),
        meta,
        vec![
            ("event_id", i64s(std::iter::empty())),
            ("kind", strings(std::iter::empty())),
            ("ra", f64s(std::iter::empty())),
            ("dec", f64s(std::iter::empty())),
            ("x", f64s(std::iter::empty())),
            ("y", f64s(std::iter::empty())),
            ("snr", f64s(std::iter::empty())),
            ("n_detections", i32s(std::iter::empty())),
            ("peak_epoch", i32s(std::iter::empty())),
            ("ref_flux", f64s(std::iter::empty())),
            ("ref_flux_err", f64s(std::iter::empty())),
            ("rate_x", f64s(std::iter::empty())),
            ("rate_y", f64s(std::iter::empty())),
            ("source_id", i64_opt(std::iter::empty())),
            ("cutout_path", strings(std::iter::empty())),
            ("opposite_share", f64s(std::iter::empty())),
        ],
    )?;
    let ew = TableWriter::create(&out.join("event_epochs.parquet"), meta, crate::pipeline::event_epochs_schema())?;
    ew.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::{Config, run};
    use arrow::datatypes::Int32Type;

    fn write_asdf_block(out: &mut Vec<u8>, payload: &[u8]) {
        out.extend_from_slice(b"\xd3BLK");
        out.extend_from_slice(&48u16.to_be_bytes());
        out.extend_from_slice(&0u32.to_be_bytes()); // flags
        out.extend_from_slice(b"\0\0\0\0"); // uncompressed
        let len = payload.len() as u64;
        out.extend_from_slice(&len.to_be_bytes()); // allocated_size
        out.extend_from_slice(&len.to_be_bytes()); // used_size
        out.extend_from_slice(&len.to_be_bytes()); // data_size
        out.extend_from_slice(&[0u8; 16]); // checksum
        out.extend_from_slice(payload);
    }

    fn iso_from_mjd(mjd: f64) -> String {
        // Simple ISO formatter valid for MJD 60000..60030 (2023-02-25 + days).
        let base_mjd = 60000.0;
        let secs_total = ((mjd - base_mjd) * 86400.0).round() as i64;
        let days = secs_total.div_euclid(86400);
        let rem = secs_total.rem_euclid(86400);
        let (hh, mm, ss) = (rem / 3600, (rem % 3600) / 60, rem % 60);
        // 2023-03-01 is MJD 60004.
        let (month, day) = if days < 4 { (2, 25 + days) } else { (3, 1 + (days - 4)) };
        format!("2023-{month:02}-{day:02}T{hh:02}:{mm:02}:{ss:02}.000")
    }

    #[allow(clippy::too_many_arguments)]
    fn write_synthetic_roman_asdf(
        path: &Path, nx: usize, ny: usize, data: &[f32], dq: &[u32], err: &[f32], mjd_mid: f64, shift_x: f64, shift_y: f64,
    ) {
        let scale = 0.11 / 3600.0; // deg/px
        let ra0 = 80.0 - shift_x * scale;
        let dec0 = 0.0 - shift_y * scale;
        let start = iso_from_mjd(mjd_mid - 30.0 / 86400.0);
        let end = iso_from_mjd(mjd_mid + 30.0 / 86400.0);
        let yaml = format!(
            concat!(
                "#ASDF 1.0.0\n",
                "#ASDF_STANDARD 1.5.0\n",
                "%YAML 1.1\n",
                "%TAG ! tag:stsci.edu:asdf/\n",
                "---\n",
                "roman:\n",
                "  data:\n",
                "    source: 0\n",
                "    datatype: float32\n",
                "    byteorder: little\n",
                "    shape: [{ny}, {nx}]\n",
                "  dq:\n",
                "    source: 1\n",
                "    datatype: uint32\n",
                "    byteorder: little\n",
                "    shape: [{ny}, {nx}]\n",
                "  err:\n",
                "    source: 2\n",
                "    datatype: float16\n",
                "    byteorder: little\n",
                "    shape: [{ny}, {nx}]\n",
                "  meta:\n",
                "    calibration_software_version: test-1.0\n",
                "    instrument:\n",
                "      detector: WFI01\n",
                "      optical_element: F146\n",
                "    exposure:\n",
                "      start_time: '{start}'\n",
                "      end_time: '{end}'\n",
                "      exposure_time: 60.0\n",
                "    ephemeris:\n",
                "      ephemeris_reference_frame: ICRS/BCRS\n",
                "      spatial_x: 100000000.0\n",
                "      spatial_y: 100000000.0\n",
                "      spatial_z: 0.0\n",
                "    photometry:\n",
                "      conversion_megajanskys: 1.0\n",
                "      pixel_area: 1.0e-12\n",
                "    wcs:\n",
                "      steps:\n",
                "        - transform: !transform/affine-1.3.0\n",
                "            matrix: [[{scale:.12e}, 0.0], [0.0, {scale:.12e}]]\n",
                "            translation: [{ra0:.12}, {dec0:.12}]\n",
                "...\n",
            ),
            ny = ny,
            nx = nx,
            start = start,
            end = end,
            scale = scale,
            ra0 = ra0,
            dec0 = dec0,
        );
        let mut bytes = yaml.into_bytes();
        let data_bytes: Vec<u8> = data.iter().flat_map(|v| v.to_le_bytes()).collect();
        let dq_bytes: Vec<u8> = dq.iter().flat_map(|v| v.to_le_bytes()).collect();
        let err_bytes: Vec<u8> = err.iter().flat_map(|&v| f16::from_f32(v).to_le_bytes()).collect();
        write_asdf_block(&mut bytes, &data_bytes);
        write_asdf_block(&mut bytes, &dq_bytes);
        write_asdf_block(&mut bytes, &err_bytes);
        std::fs::write(path, bytes).unwrap();
    }

    fn make_synthetic_stack(dir: &Path, n: usize, nx: usize, ny: usize) -> (Vec<PathBuf>, (f64, f64)) {
        let fwhm = frame::roman_fwhm("F146");
        let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        let stars = [(28.3, 29.7, 250.0), (54.6, 26.2, 420.0), (92.1, 34.4, 310.0), (35.5, 88.2, 380.0), (84.8, 91.5, 290.0), (63.4, 62.7, 500.0)];
        // Deterministic LCG noise (small, realistic ~0.05 sigma).
        let mut seed = 0x1234_5678_9abc_def0u64;
        let mut next_gauss = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 / (1u64 << 53) as f64).max(1e-12)
            };
            (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
        };

        let mut paths = Vec::with_capacity(n);
        for e in 0..n {
            // 2-D quasi-random dithers spanning ~3 pixels.
            let sx = (((e as f64 * 0.6180339887).fract() - 0.5) * 3.0).clamp(-1.45, 1.45);
            let sy = (((e as f64 * 0.7548776662).fract() - 0.5) * 3.0).clamp(-1.45, 1.45);
            let mut data = vec![10.0f32; nx * ny];
            let dq = vec![0u32; nx * ny];
            let err = vec![0.08f32; nx * ny];
            for &(x, y, flux) in &stars {
                let (cx, cy) = (x + sx, y + sy);
                let x0 = (cx.floor() as isize - 6).max(0) as usize;
                let x1 = (cx.ceil() as isize + 7).min(nx as isize) as usize;
                let y0 = (cy.floor() as isize - 6).max(0) as usize;
                let y1 = (cy.ceil() as isize + 7).min(ny as isize) as usize;
                for j in y0..y1 {
                    let sy_w = share(j, cy);
                    for i in x0..x1 {
                        data[j * nx + i] += (flux * share(i, cx) * sy_w) as f32;
                    }
                }
            }
            for v in &mut data {
                *v += (0.04 * next_gauss()) as f32;
            }
            let path = dir.join(format!("roman_{e:04}.asdf"));
            write_synthetic_roman_asdf(&path, nx, ny, &data, &dq, &err, 60000.0 + e as f64 * 0.01, sx, sy);
            paths.push(path);
        }
        // Sky position of a blank-sky transient at reference pixel (48.2, 72.6).
        let first = frame::roman_meta(&paths[typical_pointing_meta(&paths.iter().map(|p| frame::roman_meta(p).unwrap()).collect::<Vec<_>>())]).unwrap();
        let transient_sky = first.wcs.to_world(48.2, 72.6);
        (paths, transient_sky)
    }

    #[test]
    fn stratified_selection_covers_phase_and_time() {
        let mut items = Vec::new();
        for i in 0..400 {
            let fx = (i as f64 * 0.6180339).fract() - 0.5;
            let fy = (i as f64 * 0.7548776).fract() - 0.5;
            items.push((i, 60000.0 + i as f64 * 0.1, (fx, fy)));
        }
        let picked = select_stratified(&items, 50);
        assert_eq!(picked.len(), 50);
        // Selected indices must be strictly unique and ordered in time.
        assert!(picked.windows(2).all(|w| w[0] < w[1]));
        // Every cell of the 5x5 dither phase grid should be represented.
        let mut cells = std::collections::HashSet::new();
        for &i in &picked {
            let (_, _, (fx, fy)) = items[i];
            cells.insert((((fx + 0.5) * 5.0).floor() as usize, ((fy + 0.5) * 5.0).floor() as usize));
        }
        assert_eq!(cells.len(), 25);
    }

    #[test]
    fn flux_store_sharded_matches_in_memory() {
        let dir = TempDir::create(&std::env::temp_dir(), "diffphot-fluxstore-test").unwrap();
        let (ns, m) = (37, 25);
        let mut mem = FluxStore::create(ns, m, dir.path(), 1 << 20).unwrap();
        let mut sharded = FluxStore::create(ns, m, dir.path(), 2000).unwrap();
        assert!(sharded.num_shards() >= 4, "expected multiple shards, got {}", sharded.num_shards());
        for e in 0..m {
            let phots: Vec<Phot> = (0..ns)
                .map(|s| Phot { flux: (s * 100 + e) as f64 * 0.25, err: 0.1 + s as f64 * 0.01, background: 0.0, flag: if e == 7 { 1 } else { 0 } })
                .collect();
            let opt = (e != 13).then_some(phots.as_slice());
            mem.push_epoch(e, opt).unwrap();
            sharded.push_epoch(e, opt).unwrap();
        }
        mem.finish_writes().unwrap();
        sharded.finish_writes().unwrap();

        let mut used = vec![true; m];
        used[3] = false;
        used[13] = false;
        let full = mem.read_shard(0, &used).unwrap();
        let mut reassembled = Vec::with_capacity(ns * m);
        for sh in 0..sharded.num_shards() {
            reassembled.extend(sharded.read_shard(sh, &used).unwrap());
        }
        assert_eq!(full.len(), reassembled.len());
        for (a, b) in full.iter().zip(&reassembled) {
            assert_eq!(a.flag, b.flag);
            if a.flux.is_nan() {
                assert!(b.flux.is_nan());
            } else {
                assert_eq!(a.flux.to_bits(), b.flux.to_bits());
                assert_eq!(a.err.to_bits(), b.err.to_bits());
            }
        }
    }

    #[test]
    fn build_ref_and_subtract_match_full_stack_and_recover_transient() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-streaming-e2e").unwrap();
        let (nx, ny, n) = (128, 128, 40);
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let (inputs, (tra, tdec)) = make_synthetic_stack(&asdf_dir, n, nx, ny);
        // 6 epochs (15% of the stack): well above min_detections=3, and cleanly clipped out of the reference.
        let fake = Fake { ra: tra, dec: tdec, flux: 60.0, start: 60000.15, end: 60000.20 };

        let ref_dir = tmp.path().join("ref_model");
        let meta = build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: Some(tmp.path().join("work_ref")),
            max_ref_images: 0,
            degree: Some(2),
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: vec![fake],
        })
        .unwrap();
        assert_eq!(meta.degree, 2);
        assert_eq!(meta.n_ref, n);
        assert_eq!(meta.stars_measured, 6, "all 6 synthetic stars should be detected");

        let stream_out = tmp.path().join("stream_out");
        subtract(&SubtractConfig {
            dataset: "Synthetic".into(),
            inputs: inputs.clone(),
            ref_model: ref_dir.clone(),
            out: stream_out.clone(),
            work: Some(tmp.path().join("work_sub")),
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: None,
            max_events: None,
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: vec![fake],
        })
        .unwrap();

        let run_out = tmp.path().join("run_out");
        let run_work = tmp.path().join("work_run");
        run(&Config {
            dataset: "Synthetic".into(),
            inputs,
            reference: None,
            region: None,
            out: run_out.clone(),
            work: run_work,
            degree: Some(2),
            radii: None,
            threshold: 5.5,
            star_threshold: 25.0,
            max_stars: 50_000,
            max_events: 500,
            min_detections: 3,
            rate: None,
            save_frames: false,
            max_opposite_share: None,
            inject: vec![fake],
        })
        .unwrap();

        // 1. Reference frames must match closely (< 1e-4 relative to star peak).
        let (_, r_stream) = fits::read(&stream_out.join("reference.fits")).unwrap();
        let (_, r_run) = fits::read(&run_out.join("reference.fits")).unwrap();
        let mut max_ref_diff = 0.0f32;
        for (a, b) in r_stream.data.iter().zip(&r_run.data) {
            if a.is_finite() && b.is_finite() {
                max_ref_diff = max_ref_diff.max((a - b).abs());
            }
        }
        assert!(max_ref_diff < 1e-4, "reference max diff {max_ref_diff}");

        // 2. Both runs must recover the injected transient with matching flux and a valid cutout FITS.
        let read_events = |dir: &Path| -> Vec<(String, f64, f64, i32, String)> {
            let r = ParquetRecordBatchReaderBuilder::try_new(File::open(dir.join("events.parquet")).unwrap()).unwrap().build().unwrap();
            let mut out = Vec::new();
            for b in r {
                let b = b.unwrap();
                let kind = b.column_by_name("kind").unwrap().as_string::<i32>();
                let ra = b.column_by_name("ra").unwrap().as_primitive::<Float64Type>();
                let dec = b.column_by_name("dec").unwrap().as_primitive::<Float64Type>();
                let ndet = b.column_by_name("n_detections").unwrap().as_primitive::<Int32Type>();
                let cut = b.column_by_name("cutout_path").unwrap().as_string::<i32>();
                for i in 0..b.num_rows() {
                    out.push((kind.value(i).to_string(), ra.value(i), dec.value(i), ndet.value(i), cut.value(i).to_string()));
                }
            }
            out
        };
        let ev_stream = read_events(&stream_out);
        let ev_run = read_events(&run_out);
        assert_eq!(ev_stream.len(), 1, "streaming should recover exactly the 1 injected transient: {ev_stream:?}");
        assert_eq!(ev_run.len(), 1, "full run should recover exactly the 1 injected transient: {ev_run:?}");
        assert_eq!(ev_stream[0].0, "transient");
        assert!((ev_stream[0].1 - tra).abs() < 1e-4 && (ev_stream[0].2 - tdec).abs() < 1e-4);
        assert!(ev_stream[0].3 >= 5, "transient should be detected across ~6 epochs, got {}", ev_stream[0].3);
        assert!(stream_out.join(&ev_stream[0].4).exists(), "cutout file missing");

        // 3. `flux.parquet` must be grouped contiguously by `source_id` (required by `gaiaphot lightcurves`).
        let fr = ParquetRecordBatchReaderBuilder::try_new(File::open(stream_out.join("flux.parquet")).unwrap()).unwrap().build().unwrap();
        let mut seen_ids = std::collections::HashSet::new();
        let mut prev: Option<i64> = None;
        let mut total_rows = 0usize;
        for b in fr {
            let b = b.unwrap();
            let sids = b.column_by_name("source_id").unwrap().as_primitive::<Int64Type>().values();
            for &sid in sids {
                if prev != Some(sid) {
                    assert!(seen_ids.insert(sid), "flux.parquet is not grouped contiguously by source_id");
                    prev = Some(sid);
                }
                total_rows += 1;
            }
        }
        assert_eq!(seen_ids.len(), 6);
        assert_eq!(total_rows, 6 * n);
    }

    #[test]
    fn moving_object_writes_epoch_centered_per_plane_cutout() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-mover-perplane").unwrap();
        let (nx, ny, n) = (220, 128, 30);
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let fwhm = frame::roman_fwhm("F146");
        let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        let stars = [(28.3, 29.7, 300.0), (170.5, 95.2, 350.0), (110.2, 24.4, 280.0)];
        let mut seed = 0xfeed_face_cafe_babe_u64;
        let mut next_gauss = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 / (1u64 << 53) as f64).max(1e-12)
            };
            (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
        };

        // Mover crosses 150 px (> MAX_STATIC_CUTOUT_SIDE = 128) at 25 px/hr (6 px per 0.01-day step).
        let mut inputs = Vec::with_capacity(n);
        for e in 0..n {
            let sx = (((e as f64 * 0.6180339887).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let sy = (((e as f64 * 0.7548776662).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let mut data = vec![10.0f32; nx * ny];
            let dq = vec![0u32; nx * ny];
            let err = vec![0.08f32; nx * ny];
            let mut add_psf = |cx: f64, cy: f64, flux: f64| {
                let x0 = (cx.floor() as isize - 6).max(0) as usize;
                let x1 = (cx.ceil() as isize + 7).min(nx as isize) as usize;
                let y0 = (cy.floor() as isize - 6).max(0) as usize;
                let y1 = (cy.ceil() as isize + 7).min(ny as isize) as usize;
                for j in y0..y1 {
                    let sy_w = share(j, cy);
                    for i in x0..x1 {
                        data[j * nx + i] += (flux * share(i, cx) * sy_w) as f32;
                    }
                }
            };
            for &(x, y, flux) in &stars {
                add_psf(x + sx, y + sy, flux);
            }
            // Plant mover across epochs 2..27 (25 detections, 150 px span).
            if (2..27).contains(&e) {
                let mx = 22.0 + (e - 2) as f64 * 6.0;
                let my = 64.0 + (e - 2) as f64 * 0.25;
                add_psf(mx + sx, my + sy, 80.0);
            }
            for v in &mut data {
                *v += (0.04 * next_gauss()) as f32;
            }
            let path = asdf_dir.join(format!("mover_{e:04}.asdf"));
            write_synthetic_roman_asdf(&path, nx, ny, &data, &dq, &err, 60000.0 + e as f64 * 0.01, sx, sy);
            inputs.push(path);
        }

        let ref_dir = tmp.path().join("ref");
        build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: None,
            max_ref_images: 0,
            degree: Some(2),
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();

        let out_dir = tmp.path().join("sub");
        subtract(&SubtractConfig {
            dataset: "Mover".into(),
            inputs,
            ref_model: ref_dir,
            out: out_dir.clone(),
            work: None,
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: Some((10.0, 40.0)),
            max_events: None,
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();

        let r = ParquetRecordBatchReaderBuilder::try_new(File::open(out_dir.join("events.parquet")).unwrap()).unwrap().build().unwrap();
        let mut movers = Vec::new();
        for b in r {
            let b = b.unwrap();
            let kind = b.column_by_name("kind").unwrap().as_string::<i32>();
            let cut = b.column_by_name("cutout_path").unwrap().as_string::<i32>();
            for i in 0..b.num_rows() {
                if kind.value(i) == "moving" {
                    movers.push(cut.value(i).to_string());
                }
            }
        }
        assert_eq!(movers.len(), 1, "expected 1 moving event");
        // Verify the cutout is compact 41x41 with PERPLANE=T and an OFFSETS HDU.
        let bytes = std::fs::read(out_dir.join(&movers[0])).unwrap();
        let mut pos = 0usize;
        let mut saw_perplane = false;
        let mut saw_offsets = false;
        while pos < bytes.len() {
            let (h, data_off) = fits::Header::parse(&bytes[pos..]).unwrap();
            let naxis = h.f64("NAXIS").unwrap() as usize;
            let mut count = if naxis == 0 { 0usize } else { 1usize };
            for a in 1..=naxis {
                count *= h.f64(&format!("NAXIS{a}")).unwrap() as usize;
            }
            if h.get("EXTNAME").is_some_and(|e| e.trim() == "DIFF") {
                assert_eq!(h.f64("NAXIS1"), Some(41.0));
                assert_eq!(h.f64("NAXIS2"), Some(41.0));
                assert_eq!(h.get("PERPLANE"), Some("T"));
                saw_perplane = true;
            }
            if h.get("EXTNAME").is_some_and(|e| e.trim() == "OFFSETS") {
                assert_eq!(h.f64("NAXIS1"), Some(2.0));
                assert_eq!(h.f64("NAXIS2"), Some(n as f64));
                saw_offsets = true;
            }
            pos += data_off + (count * 4).next_multiple_of(2880);
        }
        assert!(saw_perplane && saw_offsets, "expected compact epoch-centered PERPLANE + OFFSETS cutout");
    }

    #[test]
    fn slow_mover_refit_matches_full_run_flux_and_detections() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-slow-mover-parity").unwrap();
        let (nx, ny, n) = (128, 128, 24);
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let fwhm = frame::roman_fwhm("F146");
        let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        let stars = [(28.3, 29.7, 300.0), (96.4, 30.2, 360.0), (32.1, 95.4, 280.0), (95.8, 92.1, 340.0), (62.5, 25.0, 260.0)];
        let mut seed = 0x510a_70de_beef_1234u64;
        let mut next_gauss = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 / (1u64 << 53) as f64).max(1e-12)
            };
            (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
        };

        // 24 exposures over 2 hours with a slow mover at 7.5 px/hr (0.65 px/exposure, 15 px total).
        // Each crossed pixel holds the mover for ~11 of 24 frames (~46%), so without `refit_without_movers`
        // self-subtraction severely reduces both measured flux and detection count.
        let dt_days = 2.0 / 23.0 / 24.0;
        let mut inputs = Vec::with_capacity(n);
        for e in 0..n {
            let sx = (((e as f64 * 0.6180339887).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let sy = (((e as f64 * 0.7548776662).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let mut data = vec![10.0f32; nx * ny];
            let dq = vec![0u32; nx * ny];
            let err = vec![0.08f32; nx * ny];
            let mut add_psf = |cx: f64, cy: f64, flux: f64| {
                let x0 = (cx.floor() as isize - 6).max(0) as usize;
                let x1 = (cx.ceil() as isize + 7).min(nx as isize) as usize;
                let y0 = (cy.floor() as isize - 6).max(0) as usize;
                let y1 = (cy.ceil() as isize + 7).min(ny as isize) as usize;
                for j in y0..y1 {
                    let sy_w = share(j, cy);
                    for i in x0..x1 {
                        data[j * nx + i] += (flux * share(i, cx) * sy_w) as f32;
                    }
                }
            };
            for &(x, y, flux) in &stars {
                add_psf(x + sx, y + sy, flux);
            }
            // Faint-moderate slow mover (flux 6.0 vs noise 0.08 -> ~12-15 sigma cleanly, drops sharply if self-subtracted).
            let t_hr = e as f64 * dt_days * 24.0;
            let mx = 52.0 + 7.5 * t_hr;
            let my = 64.0 + 0.5 * t_hr;
            add_psf(mx + sx, my + sy, 6.0);
            for v in &mut data {
                *v += (0.04 * next_gauss()) as f32;
            }
            let path = asdf_dir.join(format!("slow_{e:04}.asdf"));
            write_synthetic_roman_asdf(&path, nx, ny, &data, &dq, &err, 60000.0 + e as f64 * dt_days, sx, sy);
            inputs.push(path);
        }

        let ref_dir = tmp.path().join("ref");
        build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: None,
            max_ref_images: 0,
            degree: None,
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();
        let ref_model_bytes_before = std::fs::read(ref_dir.join("reference.fits")).unwrap();

        let sub_out = tmp.path().join("sub_out");
        subtract(&SubtractConfig {
            dataset: "SlowMover".into(),
            inputs: inputs.clone(),
            ref_model: ref_dir.clone(),
            out: sub_out.clone(),
            work: None,
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: Some((3.0, 20.0)),
            max_events: Some(500),
            save_frames: true,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();

        let run_out = tmp.path().join("run_out");
        let run_work = TempDir::create(tmp.path(), "run_work").unwrap();
        run(&Config {
            dataset: "SlowMover".into(),
            inputs,
            reference: None,
            region: None,
            out: run_out.clone(),
            work: run_work.path().to_path_buf(),
            degree: None,
            radii: None,
            threshold: 5.5,
            star_threshold: 25.0,
            max_stars: 50_000,
            max_events: 500,
            min_detections: 3,
            rate: Some((3.0, 20.0)),
            save_frames: true,
            max_opposite_share: None,
            inject: Vec::new(),
        })
        .unwrap();

        // Read moving event metadata & epoch fluxes from both runs.
        let read_mover = |dir: &Path| -> (i32, f64, Vec<f64>) {
            let r = ParquetRecordBatchReaderBuilder::try_new(File::open(dir.join("events.parquet")).unwrap()).unwrap().build().unwrap();
            let mut mover_id = None;
            let mut ndet = 0i32;
            let mut snr = 0.0f64;
            for b in r {
                let b = b.unwrap();
                let kind = b.column_by_name("kind").unwrap().as_string::<i32>();
                let eid = b.column_by_name("event_id").unwrap().as_primitive::<Int64Type>();
                let nd = b.column_by_name("n_detections").unwrap().as_primitive::<Int32Type>();
                let s = b.column_by_name("snr").unwrap().as_primitive::<Float64Type>();
                for i in 0..b.num_rows() {
                    if kind.value(i) == "moving" {
                        assert!(mover_id.is_none(), "expected exactly 1 moving object in {}", dir.display());
                        mover_id = Some(eid.value(i));
                        ndet = nd.value(i);
                        snr = s.value(i);
                    }
                }
            }
            let target = mover_id.expect("missing moving object");
            let er = ParquetRecordBatchReaderBuilder::try_new(File::open(dir.join("event_epochs.parquet")).unwrap()).unwrap().build().unwrap();
            let mut fluxes = Vec::new();
            for b in er {
                let b = b.unwrap();
                let eid = b.column_by_name("event_id").unwrap().as_primitive::<Int64Type>();
                let fl = b.column_by_name("flux").unwrap().as_primitive::<Float64Type>();
                for i in 0..b.num_rows() {
                    if eid.value(i) == target && fl.value(i).is_finite() {
                        fluxes.push(fl.value(i));
                    }
                }
            }
            fluxes.sort_unstable_by(f64::total_cmp);
            (ndet, snr, fluxes)
        };

        let (sub_ndet, sub_snr, sub_fluxes) = read_mover(&sub_out);
        let (run_ndet, run_snr, run_fluxes) = read_mover(&run_out);
        let sub_med = sub_fluxes[sub_fluxes.len() / 2];
        let run_med = run_fluxes[run_fluxes.len() / 2];
        assert!(run_ndet >= 20, "expected >= 20 detections in run, got {run_ndet}");
        assert_eq!(sub_ndet, run_ndet, "subtract detections ({sub_ndet}) should match run ({run_ndet})");
        let rel_flux_diff = (sub_med - run_med).abs() / run_med.abs();
        assert!(
            rel_flux_diff < 0.02,
            "slow mover median flux mismatch: subtract={sub_med:.4}, run={run_med:.4} ({:.1}%)",
            100.0 * rel_flux_diff
        );
        let rel_snr_diff = (sub_snr - run_snr).abs() / run_snr.abs();
        assert!(rel_snr_diff < 0.05, "slow mover SNR mismatch: subtract={sub_snr:.2}, run={run_snr:.2}");

        // Output reference.fits must match `run` along the mover's track (mover cleaned out), while the shared
        // `--ref-model` directory remains completely unmodified on disk.
        assert_eq!(std::fs::read(ref_dir.join("reference.fits")).unwrap(), ref_model_bytes_before);
        let (_, r_sub) = fits::read(&sub_out.join("reference.fits")).unwrap();
        let (_, r_run) = fits::read(&run_out.join("reference.fits")).unwrap();
        let mut max_track_diff = 0.0f32;
        for y in 61..=68 {
            for x in 50..=70 {
                let (a, b) = (r_sub.data[y * nx + x], r_run.data[y * nx + x]);
                if a.is_finite() && b.is_finite() {
                    max_track_diff = max_track_diff.max((a - b).abs());
                }
            }
        }
        assert!(max_track_diff < 1e-2, "refitted reference.fits track diff {max_track_diff}");

        // Saved full-frame diff images must also match along the mover's track (patched in place).
        let (_, d_sub) = fits::read(&sub_out.join("frames/00012_diff.fits")).unwrap();
        let (_, d_run) = fits::read(&run_out.join("frames/00012_diff.fits")).unwrap();
        let mut max_frame_diff = 0.0f32;
        for y in 61..=68 {
            for x in 50..=70 {
                let (a, b) = (d_sub.data[y * nx + x], d_run.data[y * nx + x]);
                if a.is_finite() && b.is_finite() {
                    max_frame_diff = max_frame_diff.max((a - b).abs());
                }
            }
        }
        assert!(max_frame_diff < 1e-2, "patched saved diff frame track diff {max_frame_diff}");

        // Default scratch folders inside `--out` must be cleaned up automatically.
        for dir in [&ref_dir, &sub_out] {
            for entry in std::fs::read_dir(dir).unwrap() {
                let name = entry.unwrap().file_name().to_string_lossy().into_owned();
                assert!(!name.starts_with(".diffphot-"), "leaked scratch dir {name} in {}", dir.display());
            }
        }
    }

    #[test]
    fn subtract_refuses_out_equal_to_ref_model_without_clobbering() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-same-dir-guard").unwrap();
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let (inputs, _) = make_synthetic_stack(&asdf_dir, 12, 96, 96);

        let ref_dir = tmp.path().join("ref_model");
        build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: None,
            max_ref_images: 0,
            degree: Some(1),
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();

        let ref_bytes = std::fs::read(ref_dir.join("reference.fits")).unwrap();
        assert!(!ref_bytes.is_empty());

        for bad_out in [ref_dir.clone(), ref_dir.join(".")] {
            let err = subtract(&SubtractConfig {
                dataset: "Bad".into(),
                inputs: inputs.clone(),
                ref_model: ref_dir.clone(),
                out: bad_out,
                work: None,
                batch_size: Some(4),
                threshold: 5.5,
                min_detections: 3,
                rate: None,
                max_events: Some(500),
                save_frames: false,
                max_opposite_share: None,
                cutout_half: 20,
                phot_mode: PhotMode::Aperture,
                inject: Vec::new(),
            })
            .expect_err("subtract must refuse --out equal to --ref-model");
            assert!(err.to_string().contains("--out must be a different directory"), "unexpected error: {err}");
            assert_eq!(std::fs::read(ref_dir.join("reference.fits")).unwrap(), ref_bytes, "reference.fits was clobbered");
            assert!(!ref_dir.join("cutouts").exists(), "cutouts dir should not be created inside --ref-model");
        }
    }

    #[test]
    fn subtract_max_events_caps_stationary_while_keeping_movers() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-max-events").unwrap();
        let (nx, ny, n) = (128, 128, 30);
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let fwhm = frame::roman_fwhm("F146");
        let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        let stars = [(28.3, 29.7, 250.0), (96.4, 30.2, 360.0), (32.1, 95.4, 280.0), (95.8, 92.1, 340.0)];
        let mut seed = 0x1357_9bdf_2468_ace0u64;
        let mut next_gauss = || {
            let mut u = || {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((seed >> 11) as f64 / (1u64 << 53) as f64).max(1e-12)
            };
            (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
        };
        let mut inputs = Vec::with_capacity(n);
        for e in 0..n {
            let sx = (((e as f64 * 0.6180339887).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let sy = (((e as f64 * 0.7548776662).fract() - 0.5) * 2.4).clamp(-1.15, 1.15);
            let mut data = vec![10.0f32; nx * ny];
            let dq = vec![0u32; nx * ny];
            let err = vec![0.08f32; nx * ny];
            let mut add_psf = |cx: f64, cy: f64, flux: f64| {
                let x0 = (cx.floor() as isize - 6).max(0) as usize;
                let x1 = (cx.ceil() as isize + 7).min(nx as isize) as usize;
                let y0 = (cy.floor() as isize - 6).max(0) as usize;
                let y1 = (cy.ceil() as isize + 7).min(ny as isize) as usize;
                for j in y0..y1 {
                    let sy_w = share(j, cy);
                    for i in x0..x1 {
                        data[j * nx + i] += (flux * share(i, cx) * sy_w) as f32;
                    }
                }
            };
            for &(x, y, flux) in &stars {
                add_psf(x + sx, y + sy, flux);
            }
            if (4..24).contains(&e) {
                add_psf(20.0 + (e - 4) as f64 * 4.0 + sx, 64.0 + sy, 40.0);
            }
            for v in &mut data {
                *v += (0.04 * next_gauss()) as f32;
            }
            let path = asdf_dir.join(format!("cap_{e:04}.asdf"));
            write_synthetic_roman_asdf(&path, nx, ny, &data, &dq, &err, 60000.0 + e as f64 * 0.01, sx, sy);
            inputs.push(path);
        }

        let first = frame::roman_meta(&inputs[0]).unwrap();
        let (ra1, dec1) = first.wcs.to_world(48.2, 82.6);
        let (ra2, dec2) = first.wcs.to_world(76.4, 42.8);
        let fakes = vec![
            Fake { ra: ra1, dec: dec1, flux: 70.0, start: 60000.08, end: 60000.13 },
            Fake { ra: ra2, dec: dec2, flux: 45.0, start: 60000.16, end: 60000.21 },
        ];

        let ref_dir = tmp.path().join("ref");
        build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: None,
            max_ref_images: 0,
            degree: Some(2),
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Aperture,
            inject: fakes.clone(),
        })
        .unwrap();

        let out_capped = tmp.path().join("capped");
        subtract(&SubtractConfig {
            dataset: "Capped".into(),
            inputs,
            ref_model: ref_dir,
            out: out_capped.clone(),
            work: None,
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: Some((8.0, 30.0)),
            max_events: Some(1),
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: fakes,
        })
        .unwrap();

        let r = ParquetRecordBatchReaderBuilder::try_new(File::open(out_capped.join("events.parquet")).unwrap()).unwrap().build().unwrap();
        let (mut n_mov, mut n_stat) = (0usize, 0usize);
        for b in r {
            let b = b.unwrap();
            let kind = b.column_by_name("kind").unwrap().as_string::<i32>();
            for i in 0..b.num_rows() {
                if kind.value(i) == "moving" {
                    n_mov += 1;
                } else {
                    n_stat += 1;
                }
            }
        }
        assert_eq!(n_mov, 1, "moving object must not be dropped by max_events");
        assert_eq!(n_stat, 1, "expected max_events=1 to cap the 2 stationary transients to 1");
    }

    #[test]
    fn streaming_psf_mode_recovers_crowded_masked_bulge_transient() {
        let tmp = TempDir::create(&std::env::temp_dir(), "diffphot-psf-stream").unwrap();
        let (nx, ny, n) = (256, 256, 24);
        let asdf_dir = tmp.path().join("asdf");
        std::fs::create_dir_all(&asdf_dir).unwrap();
        let fwhm = frame::roman_fwhm("F146");
        let k = 2.3548200450309493 / (fwhm * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));

        // Isolated field stars, enough of them to measure where each image points, + 1 crowded pair separated by 2.4 px (overlapping inside r_ap = 2.5 px).
        let mut stars = vec![
            (60.2, 62.4, 240.0), // crowded member A (brightens by +50% in epochs 10..15)
            (62.6, 62.8, 220.0), // crowded member B (constant neighbor 2.43 px away)
        ];
        let mut seed = 0x55aa_1234_9876_fedcu64;
        let mut next_u = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).max(1e-12)
        };
        for (gx, gy) in (0..12).flat_map(|i| (0..12).map(move |j| (22.0 + 19.0 * i as f64, 22.0 + 19.0 * j as f64))) {
            if (gx - 61.4).hypot(gy - 62.6) > 15.0 {
                stars.push((gx + 4.0 * next_u(), gy + 4.0 * next_u(), 200.0 + 150.0 * next_u()));
            }
        }
        let mut inputs = Vec::with_capacity(n);
        for e in 0..n {
            let sx = (((e as f64 * 0.6180339887).fract() - 0.5) * 2.0).clamp(-0.95, 0.95);
            let sy = (((e as f64 * 0.7548776662).fract() - 0.5) * 2.0).clamp(-0.95, 0.95);
            let mut data = vec![10.0f32; nx * ny];
            let mut dq = vec![0u32; nx * ny];
            let err = vec![0.10f32; nx * ny];
            let mut add_psf = |cx: f64, cy: f64, flux: f64| {
                let x0 = (cx.floor() as isize - 6).max(0) as usize;
                let x1 = (cx.ceil() as isize + 7).min(nx as isize) as usize;
                let y0 = (cy.floor() as isize - 6).max(0) as usize;
                let y1 = (cy.ceil() as isize + 7).min(ny as isize) as usize;
                for j in y0..y1 {
                    let sy_w = share(j, cy);
                    for i in x0..x1 {
                        data[j * nx + i] += (flux * share(i, cx) * sy_w) as f32;
                    }
                }
            };
            for (idx, &(x, y, flux)) in stars.iter().enumerate() {
                let extra = if idx == 0 && (10..15).contains(&e) { 120.0 } else { 0.0 };
                add_psf(x + sx, y + sy, flux + extra);
            }
            for p in 0..(nx * ny) {
                let g = (-2.0 * next_u().ln()).sqrt() * (std::f64::consts::TAU * next_u()).cos();
                data[p] += (0.08 * g) as f32;
                // 1.5% random Roman DQ bad pixels per exposure.
                if next_u() < 0.015 {
                    dq[p] = 1;
                }
            }
            let path = asdf_dir.join(format!("bulge_{e:04}.asdf"));
            write_synthetic_roman_asdf(&path, nx, ny, &data, &dq, &err, 60000.0 + e as f64 * 0.02, sx, sy);
            inputs.push(path);
        }

        let ref_dir = tmp.path().join("ref_psf");
        let meta = build_ref(&BuildRefConfig {
            inputs: inputs.clone(),
            out: ref_dir.clone(),
            work: None,
            max_ref_images: 0,
            degree: Some(2),
            radii: None,
            star_threshold: 25.0,
            max_stars: None,
            phot_mode: PhotMode::Psf,
            inject: Vec::new(),
        })
        .unwrap();
        assert!(meta.has_epsf && meta.phot_mode == PhotMode::Psf);
        assert!(ref_dir.join("epsf.json").exists() && ref_dir.join("epsf.f32").exists());
        assert_eq!(meta.stars_measured, stars.len(), "all stars including the crowded pair must be measured");

        let psf_out = tmp.path().join("sub_psf");
        subtract(&SubtractConfig {
            dataset: "BulgePsf".into(),
            inputs: inputs.clone(),
            ref_model: ref_dir.clone(),
            out: psf_out.clone(),
            work: None,
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: None,
            max_events: Some(500),
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Psf,
            inject: Vec::new(),
        })
        .unwrap();

        let ap_out = tmp.path().join("sub_ap");
        subtract(&SubtractConfig {
            dataset: "BulgeAp".into(),
            inputs,
            ref_model: ref_dir,
            out: ap_out.clone(),
            work: None,
            batch_size: Some(4),
            threshold: 5.5,
            min_detections: 3,
            rate: None,
            max_events: Some(500),
            save_frames: false,
            max_opposite_share: None,
            cutout_half: 20,
            phot_mode: PhotMode::Aperture,
            inject: Vec::new(),
        })
        .unwrap();

        // Read `sources.parquet` and `flux.parquet` to compare dropout rate and crowded-pair deblending.
        type FluxMap = std::collections::HashMap<i64, Vec<(i32, f64, i32)>>;
        let read_flux = |dir: &Path| -> (usize, usize, FluxMap) {
            let fr = ParquetRecordBatchReaderBuilder::try_new(File::open(dir.join("flux.parquet")).unwrap()).unwrap().build().unwrap();
            let (mut total, mut dropped) = (0usize, 0usize);
            let mut by_star: FluxMap = std::collections::HashMap::new();
            for b in fr {
                let b = b.unwrap();
                let sids = b.column_by_name("source_id").unwrap().as_primitive::<Int64Type>().values();
                let ep = b.column_by_name("epoch").unwrap().as_primitive::<Int32Type>().values();
                let fl = b.column_by_name("g_flux").unwrap().as_primitive::<Float64Type>().values();
                let fg = b.column_by_name("flag").unwrap().as_primitive::<Int32Type>().values();
                for i in 0..b.num_rows() {
                    total += 1;
                    if fg[i] != 0 || !fl[i].is_finite() {
                        dropped += 1;
                    }
                    by_star.entry(sids[i]).or_default().push((ep[i], fl[i], fg[i]));
                }
            }
            (total, dropped, by_star)
        };

        let (psf_tot, psf_drop, psf_curves) = read_flux(&psf_out);
        let (ap_tot, ap_drop, _ap_curves) = read_flux(&ap_out);
        assert_eq!(psf_tot, stars.len() * n);
        assert_eq!(ap_tot, stars.len() * n);
        assert!(ap_drop * 100 >= ap_tot * 15, "aperture should suffer >=15% masked dropout, got {ap_drop}/{ap_tot}");
        assert!(psf_drop * 100 <= psf_tot * 2, "psf mode dropout must be <= 2%, got {psf_drop}/{psf_tot}");

        // The crowded pair in sources.parquet: the only two stars near the middle, A on the left. Positions are on the
        // grid of the reference image, up to a pixel from those above.
        let sr = ParquetRecordBatchReaderBuilder::try_new(File::open(psf_out.join("sources.parquet")).unwrap()).unwrap().build().unwrap();
        let mut pair: Vec<(f64, i64)> = Vec::new();
        for b in sr {
            let b = b.unwrap();
            let sids = b.column_by_name("source_id").unwrap().as_primitive::<Int64Type>().values();
            let xs = b.column_by_name("x").unwrap().as_primitive::<Float64Type>().values();
            let ys = b.column_by_name("y").unwrap().as_primitive::<Float64Type>().values();
            pair.extend((0..b.num_rows()).filter(|&i| (xs[i] - 61.4).hypot(ys[i] - 62.6) < 4.0).map(|i| (xs[i], sids[i])));
        }
        pair.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(pair.len(), 2, "the crowded pair must be two stars");
        let (id_a, id_b) = (pair[0].1, pair[1].1);
        let burst_a: Vec<f64> = psf_curves[&id_a].iter().filter(|&&(e, f, g)| (10..15).contains(&e) && g == 0 && f.is_finite()).map(|x| x.1).collect();
        let burst_b: Vec<f64> = psf_curves[&id_b].iter().filter(|&&(e, f, g)| (10..15).contains(&e) && g == 0 && f.is_finite()).map(|x| x.1).collect();
        assert!(burst_a.len() >= 4 && burst_b.len() >= 4, "crowded pair epochs lost: a={} b={}", burst_a.len(), burst_b.len());
        let mean_a = burst_a.iter().sum::<f64>() / burst_a.len() as f64;
        let mean_b = burst_b.iter().sum::<f64>() / burst_b.len() as f64;
        assert!((mean_a - 1.50).abs() < 0.08, "deblended crowded star A burst should be ~1.50, got {mean_a:.3}");
        assert!((mean_b - 1.00).abs() < 0.05, "deblended neighbor B must stay flat (~1.00), got {mean_b:.3}");
    }
}
