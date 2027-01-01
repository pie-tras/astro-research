//! Empirical undersampled PSF (Anderson & King 2000 ePSF) construction and crowded-field
//! simultaneous forced ePSF photometry with masked-pixel (`w = 0`) recovery and centroid shifts.
//!
//! An effective PSF (ePSF) already includes the square detector pixel response, so evaluating
//! `P(i - x_*, j - y_*)` directly predicts the fraction of flux landing in detector pixel `(i, j)`
//! without per-pixel numerical integration. Across an SCA, a `gx x gy` grid of oversampled ePSF
//! cells is bilinearly interpolated in detector position `(x, y)` and evaluated at arbitrary
//! sub-pixel offsets `(dx, dy)` via C1-continuous Keys/Catmull-Rom bicubic interpolation with
//! exact analytical partial derivatives.
//!
//! For crowded fields (e.g., Roman Galactic Bulge), [`measure_forced`] groups stars within
//! `group_radius` into connected components (splitting percolating components via overlapping
//! spatial bisection) and solves the exact inverse-variance weighted simultaneous linear system
//! for all neighbor fluxes (and optional local sky pedestal), skipping masked/bad pixels cleanly
//! (`w = 0`) instead of rejecting the star whenever a single aperture pixel is flagged.

use crate::aperture::{self, Phot};
use crate::clip;
use crate::linalg;
use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

const EPSF_FORMAT_VERSION: u32 = 1;
const FWHM_TO_SIGMA: f64 = 1.0 / 2.3548200450309493;

/// One frame supplied to [`PsfGrid::build_from_frames`].
#[derive(Clone, Copy)]
pub struct PsfFrame<'a> {
    pub nx: usize,
    pub ny: usize,
    pub data: &'a [f32],
    pub sigma: &'a [f32],
    /// Sub-pixel shift `(dx, dy)` to add to reference catalog `(x, y)` for this exposure.
    pub offset: (f64, f64),
}

/// Configuration for building a spatially varying Anderson–King empirical ePSF.
#[derive(Debug, Clone, Copy)]
pub struct BuildOptions {
    /// Spatial grid dimensions `(gx, gy)` across the detector (e.g., `(3, 3)` for a full SCA).
    pub grid: (usize, usize),
    /// Half-width in detector pixels of the ePSF kernel (`5` gives `11 x 11` detector pixels).
    pub half_size: usize,
    /// Sub-pixel oversampling factor (`4` gives `41 x 41` oversampled nodes for `half_size = 5`).
    pub oversample: usize,
    /// Initial Gaussian FWHM seed in pixels.
    pub fwhm: f64,
    /// Number of Anderson–King residual refinement iterations.
    pub max_iters: usize,
    /// Sigma-clipping threshold when combining star residuals per oversampled node.
    pub sigma_clip: f64,
    /// Minimum pixel distance from any other catalog star to treat a star as isolated.
    pub isolation_radius: f64,
    /// Minimum peak/flux SNR required to include an isolated star.
    pub min_snr: f64,
    /// Maximum number of highest-SNR isolated stars used per spatial grid cell.
    pub max_stars_per_cell: usize,
    /// Minimum isolated stars needed to fit an independent cell ePSF (otherwise keeps global ePSF).
    pub min_stars_per_cell: usize,
    /// Refine each PSF star's sub-pixel centroid during ePSF construction.
    pub recenter_stars: bool,
    /// Apply gentle separable smoothing to residual updates (`ΔP`) to damp sub-pixel sampling noise.
    pub smooth: bool,
}

impl BuildOptions {
    /// Sensible defaults for a detector of size `(nx, ny)` and nominal PSF `fwhm` in pixels.
    pub fn for_detector(nx: usize, ny: usize, fwhm: f64) -> Self {
        let grid = if nx >= 1024 && ny >= 1024 { (3, 3) } else { (1, 1) };
        let half_size = ((3.5 * fwhm).ceil() as usize).clamp(4, 9);
        Self {
            grid,
            half_size,
            oversample: 4,
            fwhm,
            max_iters: 6,
            sigma_clip: 3.0,
            isolation_radius: (4.0 * fwhm).max(6.0),
            min_snr: 25.0,
            max_stars_per_cell: 400,
            min_stars_per_cell: 8,
            recenter_stars: true,
            smooth: true,
        }
    }
}

/// How local sky background is handled in [`measure_forced`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BackgroundMode {
    /// Image is already sky-subtracted (`background = 0`).
    Zero,
    /// Fit one constant sky pedestal jointly with all stars in each connected cluster.
    JointConstant,
    /// Subtract a sigma-clipped annulus median around each cluster (or star) before solving fluxes,
    /// propagating the exact background uncertainty into each star's flux error.
    Annulus { inner: f64, outer: f64 },
}

/// Options for crowded-field forced ePSF photometry ([`measure_forced`]).
#[derive(Debug, Clone, Copy)]
pub struct ForcedOptions {
    /// Circular fitting footprint radius around each star in pixels.
    pub fit_radius: f64,
    /// Stars closer than `group_radius` pixels are grouped for simultaneous linear deblending.
    pub group_radius: f64,
    /// Maximum number of stars solved jointly in one dense Cholesky system (larger components are
    /// partitioned by overlapping spatial bisection).
    pub max_cluster_size: usize,
    /// Local sky treatment.
    pub background: BackgroundMode,
    /// Compute deblended PSF-fit centroid offsets `(dx, dy)` and Fisher uncertainties per star.
    pub fit_centroids: bool,
    /// Minimum fraction of a star's PSF flux landing on valid (unmasked, on-chip) pixels.
    pub min_flux_fraction: f64,
    /// Minimum number of valid pixels inside a star's fitting footprint.
    pub min_valid_pixels: usize,
    /// Optional square fitting box half-width around `(round(x), round(y))` (`2*h + 1` side).
    /// When `None`, uses the circular footprint of radius `fit_radius`.
    pub box_half: Option<usize>,
}

impl ForcedOptions {
    /// Default crowded-field forced photometry parameters scaled to `fwhm` (pixels).
    pub fn for_fwhm(fwhm: f64, background: BackgroundMode) -> Self {
        Self {
            fit_radius: (2.5 * fwhm).max(2.5),
            group_radius: (3.5 * fwhm).max(4.0),
            max_cluster_size: 48,
            background,
            fit_centroids: false,
            min_flux_fraction: 0.35,
            min_valid_pixels: 4,
            box_half: None,
        }
    }
}

/// Forced ePSF photometry result for one catalog star.
#[derive(Debug, Clone, Copy)]
pub struct PsfPhot {
    pub flux: f64,
    pub err: f64,
    pub background: f64,
    /// Reduced chi-squared over this star's valid footprint pixels (`NaN` if unconstrained).
    pub chi2_red: f64,
    /// Fraction of total PSF flux landing on valid unmasked pixels inside the fit footprint.
    pub flux_fraction: f64,
    /// Deblended centroid shift `x_fit - x_cat` in pixels (`NaN` if `fit_centroids == false`).
    pub dx: f64,
    /// Deblended centroid shift `y_fit - y_cat` in pixels (`NaN` if `fit_centroids == false`).
    pub dy: f64,
    pub dx_err: f64,
    pub dy_err: f64,
    /// Number of stars simultaneously solved in this star's deblending cluster.
    pub group_size: u16,
    /// Bitflags compatible with `aperture::{MASKED, FEW_ANNULUS, OFF_IMAGE, REJECTED}` (`0` = valid).
    pub flag: i32,
}

impl PsfPhot {
    fn invalid(flag: i32, flux_fraction: f64, group_size: u16) -> Self {
        Self {
            flux: f64::NAN,
            err: f64::NAN,
            background: f64::NAN,
            chi2_red: f64::NAN,
            flux_fraction,
            dx: f64::NAN,
            dy: f64::NAN,
            dx_err: f64::NAN,
            dy_err: f64::NAN,
            group_size,
            flag,
        }
    }

    /// Convert into `aperture::Phot` for streaming light-curve pipelines.
    pub fn into_phot(self) -> Phot {
        Phot { flux: self.flux, err: self.err, background: self.background, flag: self.flag }
    }
}

/// Spatially varying oversampled effective PSF (ePSF) across a detector (`gx x gy` bilinear grid).
#[derive(Debug, Clone)]
pub struct PsfGrid {
    pub nx: usize,
    pub ny: usize,
    pub gx: usize,
    pub gy: usize,
    pub half_size: usize,
    pub oversample: usize,
    /// `gx * gy` cells (row-major in `(cy, cx)`), each of length `side * side` (row-major in `(v, u)`).
    pub cells: Vec<Vec<f32>>,
    /// Number of isolated stars used to build each cell (`0` for analytic or fallback cells).
    pub cell_stars: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct PsfMetaFile {
    version: u32,
    nx: usize,
    ny: usize,
    gx: usize,
    gy: usize,
    half_size: usize,
    oversample: usize,
    cell_stars: Vec<usize>,
}

/// Precomputed spatial bilinear blend weights for one detector position `(x, y)`.
#[derive(Clone, Copy)]
struct SpatialWeights {
    idx: [usize; 4],
    w: [f64; 4],
    count: usize,
}

impl PsfGrid {
    /// Side length of each oversampled ePSF cell: `2 * half_size * oversample + 1`.
    pub fn side(&self) -> usize {
        2 * self.half_size * self.oversample + 1
    }

    /// Construct a `PsfGrid` from precomputed oversampled ePSF cells (e.g., WebbPSF or `photutils`).
    pub fn from_cells(
        (nx, ny): (usize, usize), (gx, gy): (usize, usize), half_size: usize, oversample: usize, cells: Vec<Vec<f32>>, normalize: bool,
    ) -> Result<Self> {
        ensure!(nx > 0 && ny > 0 && gx > 0 && gy > 0, "grid and detector dimensions must be positive");
        ensure!(half_size >= 1 && oversample >= 1, "half_size and oversample must be >= 1");
        let side = 2 * half_size * oversample + 1;
        ensure!(cells.len() == gx * gy, "expected {} cells, got {}", gx * gy, cells.len());
        let mut out_cells = cells;
        for (i, c) in out_cells.iter_mut().enumerate() {
            ensure!(c.len() == side * side, "cell {i} length {} != {}^2", c.len(), side);
            ensure!(c.iter().all(|v| v.is_finite()), "cell {i} contains non-finite values");
            if normalize {
                normalize_cell(c, side, oversample)?;
            }
        }
        Ok(Self { nx, ny, gx, gy, half_size, oversample, cells: out_cells, cell_stars: vec![0; gx * gy] })
    }

    /// Construct an exact pixel-integrated 2D circular Gaussian ePSF (`erf`-integrated square pixel response).
    pub fn gaussian(nx: usize, ny: usize, fwhm: f64, half_size: usize, oversample: usize) -> Result<Self> {
        ensure!(nx > 0 && ny > 0 && fwhm > 0.0 && fwhm.is_finite(), "invalid detector size or fwhm");
        ensure!(half_size >= 1 && oversample >= 1, "half_size and oversample must be >= 1");
        let cell = gaussian_cell(fwhm, half_size, oversample);
        Ok(Self { nx, ny, gx: 1, gy: 1, half_size, oversample, cells: vec![cell], cell_stars: vec![0] })
    }

    /// Persist `epsf.json` and `epsf.f32` into `dir`.
    pub fn save(&self, dir: &Path) -> Result<()> {
        let meta = PsfMetaFile {
            version: EPSF_FORMAT_VERSION,
            nx: self.nx,
            ny: self.ny,
            gx: self.gx,
            gy: self.gy,
            half_size: self.half_size,
            oversample: self.oversample,
            cell_stars: self.cell_stars.clone(),
        };
        std::fs::write(dir.join("epsf.json"), serde_json::to_string_pretty(&meta)?)?;
        let data_path = dir.join("epsf.f32");
        let mut f = BufWriter::new(File::create(&data_path).with_context(|| data_path.display().to_string())?);
        for cell in &self.cells {
            for &v in cell {
                f.write_all(&v.to_le_bytes())?;
            }
        }
        f.flush()?;
        Ok(())
    }

    /// Load a previously persisted `PsfGrid` from `dir` (`epsf.json` + `epsf.f32`).
    pub fn load(dir: &Path) -> Result<Self> {
        let meta_path = dir.join("epsf.json");
        let meta: PsfMetaFile = serde_json::from_str(&std::fs::read_to_string(&meta_path).with_context(|| meta_path.display().to_string())?)?;
        ensure!(meta.version == EPSF_FORMAT_VERSION, "unsupported epsf version {}", meta.version);
        ensure!(meta.half_size >= 1 && meta.oversample >= 1, "invalid ePSF half_size/oversample");
        let side = meta
            .half_size
            .checked_mul(meta.oversample)
            .and_then(|v| v.checked_mul(2))
            .and_then(|v| v.checked_add(1))
            .context("side overflow")?;
        let n_cells = meta.gx.checked_mul(meta.gy).context("grid overflow")?;
        let cell_len = side.checked_mul(side).context("cell overflow")?;
        let total_floats = n_cells.checked_mul(cell_len).context("total size overflow")?;
        let total_bytes = total_floats.checked_mul(4).context("byte size overflow")?;
        let data_path = dir.join("epsf.f32");
        let mut raw = Vec::new();
        File::open(&data_path).with_context(|| data_path.display().to_string())?.read_to_end(&mut raw)?;
        ensure!(raw.len() == total_bytes, "{}: expected {} bytes, got {}", data_path.display(), total_bytes, raw.len());
        let mut cells = Vec::with_capacity(n_cells);
        for c in 0..n_cells {
            let mut v = Vec::with_capacity(cell_len);
            let base = c * cell_len * 4;
            for k in 0..cell_len {
                let off = base + k * 4;
                v.push(f32::from_le_bytes([raw[off], raw[off + 1], raw[off + 2], raw[off + 3]]));
            }
            cells.push(v);
        }
        let mut grid = Self::from_cells((meta.nx, meta.ny), (meta.gx, meta.gy), meta.half_size, meta.oversample, cells, false)?;
        if meta.cell_stars.len() == n_cells {
            grid.cell_stars = meta.cell_stars;
        }
        Ok(grid)
    }

    /// Spatial bilinear interpolation weights for detector position `(x, y)`.
    #[inline]
    fn spatial_weights(&self, x: f64, y: f64) -> SpatialWeights {
        if self.gx == 1 && self.gy == 1 {
            return SpatialWeights { idx: [0, 0, 0, 0], w: [1.0, 0.0, 0.0, 0.0], count: 1 };
        }
        let (cx0, cx1, tx) = if self.gx == 1 {
            (0, 0, 0.0)
        } else {
            let u = (x / self.nx as f64 * self.gx as f64 - 0.5).clamp(0.0, (self.gx - 1) as f64);
            let c0 = (u.floor() as usize).min(self.gx - 2);
            (c0, c0 + 1, (u - c0 as f64).clamp(0.0, 1.0))
        };
        let (cy0, cy1, ty) = if self.gy == 1 {
            (0, 0, 0.0)
        } else {
            let v = (y / self.ny as f64 * self.gy as f64 - 0.5).clamp(0.0, (self.gy - 1) as f64);
            let c0 = (v.floor() as usize).min(self.gy - 2);
            (c0, c0 + 1, (v - c0 as f64).clamp(0.0, 1.0))
        };
        let gx = self.gx;
        SpatialWeights {
            idx: [cy0 * gx + cx0, cy0 * gx + cx1, cy1 * gx + cx0, cy1 * gx + cx1],
            w: [(1.0 - tx) * (1.0 - ty), tx * (1.0 - ty), (1.0 - tx) * ty, tx * ty],
            count: 4,
        }
    }

    /// Evaluate the effective PSF `P(dx, dy)` at detector coordinate `(x, y)` and pixel offset
    /// `dx = pixel_x - star_x`, `dy = pixel_y - star_y`.
    #[inline]
    pub fn eval(&self, x: f64, y: f64, dx: f64, dy: f64) -> f64 {
        if !(x.is_finite() && y.is_finite()) {
            return 0.0;
        }
        let sw = self.spatial_weights(x, y);
        self.eval_with_weights(&sw, dx, dy)
    }

    /// Evaluate `(P, dP/ddx, dP/ddy)` at detector coordinate `(x, y)` and offset `(dx, dy)`.
    /// Note: derivatives with respect to star center `(x_*, y_*)` are `(-dP/ddx, -dP/ddy)`.
    #[inline]
    pub fn eval_deriv(&self, x: f64, y: f64, dx: f64, dy: f64) -> (f64, f64, f64) {
        if !(x.is_finite() && y.is_finite()) {
            return (0.0, 0.0, 0.0);
        }
        let sw = self.spatial_weights(x, y);
        self.eval_deriv_with_weights(&sw, dx, dy)
    }

    #[inline]
    fn eval_with_weights(&self, sw: &SpatialWeights, dx: f64, dy: f64) -> f64 {
        let side = self.side();
        let o = self.oversample as f64;
        let uf = (dx + self.half_size as f64) * o;
        let vf = (dy + self.half_size as f64) * o;
        let limit = (side - 1) as f64;
        if !(uf >= 0.0 && uf <= limit && vf >= 0.0 && vf <= limit) {
            return 0.0;
        }
        let ix = (uf.floor() as isize).clamp(0, (side - 2) as isize);
        let iy = (vf.floor() as isize).clamp(0, (side - 2) as isize);
        let (wx, _) = catmull_rom(uf - ix as f64);
        let (wy, _) = catmull_rom(vf - iy as f64);
        let xs = [
            (ix - 1).clamp(0, (side - 1) as isize) as usize,
            ix as usize,
            (ix + 1) as usize,
            (ix + 2).clamp(0, (side - 1) as isize) as usize,
        ];
        let ys = [
            (iy - 1).clamp(0, (side - 1) as isize) as usize,
            iy as usize,
            (iy + 1) as usize,
            (iy + 2).clamp(0, (side - 1) as isize) as usize,
        ];
        let mut total = 0.0;
        for c in 0..sw.count {
            if sw.w[c] == 0.0 {
                continue;
            }
            let cell = &self.cells[sw.idx[c]];
            let mut acc = 0.0;
            for (ky, &yy) in ys.iter().enumerate() {
                let row = &cell[yy * side..];
                let r = wx[0] * row[xs[0]] as f64 + wx[1] * row[xs[1]] as f64 + wx[2] * row[xs[2]] as f64 + wx[3] * row[xs[3]] as f64;
                acc += wy[ky] * r;
            }
            total += sw.w[c] * acc;
        }
        total
    }

    #[inline]
    fn eval_deriv_with_weights(&self, sw: &SpatialWeights, dx: f64, dy: f64) -> (f64, f64, f64) {
        let side = self.side();
        let o = self.oversample as f64;
        let uf = (dx + self.half_size as f64) * o;
        let vf = (dy + self.half_size as f64) * o;
        let limit = (side - 1) as f64;
        if !(uf >= 0.0 && uf <= limit && vf >= 0.0 && vf <= limit) {
            return (0.0, 0.0, 0.0);
        }
        let ix = (uf.floor() as isize).clamp(0, (side - 2) as isize);
        let iy = (vf.floor() as isize).clamp(0, (side - 2) as isize);
        let (wx, dwx) = catmull_rom(uf - ix as f64);
        let (wy, dwy) = catmull_rom(vf - iy as f64);
        let xs = [
            (ix - 1).clamp(0, (side - 1) as isize) as usize,
            ix as usize,
            (ix + 1) as usize,
            (ix + 2).clamp(0, (side - 1) as isize) as usize,
        ];
        let ys = [
            (iy - 1).clamp(0, (side - 1) as isize) as usize,
            iy as usize,
            (iy + 1) as usize,
            (iy + 2).clamp(0, (side - 1) as isize) as usize,
        ];
        let (mut val, mut dpu, mut dpv) = (0.0, 0.0, 0.0);
        for c in 0..sw.count {
            if sw.w[c] == 0.0 {
                continue;
            }
            let cell = &self.cells[sw.idx[c]];
            let (mut av, mut au, mut ay) = (0.0, 0.0, 0.0);
            for (ky, &yy) in ys.iter().enumerate() {
                let row = &cell[yy * side..];
                let (p0, p1, p2, p3) = (row[xs[0]] as f64, row[xs[1]] as f64, row[xs[2]] as f64, row[xs[3]] as f64);
                let rv = wx[0] * p0 + wx[1] * p1 + wx[2] * p2 + wx[3] * p3;
                let ru = dwx[0] * p0 + dwx[1] * p1 + dwx[2] * p2 + dwx[3] * p3;
                av += wy[ky] * rv;
                au += wy[ky] * ru;
                ay += dwy[ky] * rv;
            }
            val += sw.w[c] * av;
            dpu += sw.w[c] * au;
            dpv += sw.w[c] * ay;
        }
        (val, dpu * o, dpv * o)
    }

    /// Build a spatially varying empirical ePSF from a single image (e.g., a reference frame).
    pub fn build_single(nx: usize, ny: usize, data: &[f32], sigma: &[f32], catalog: &[(f64, f64)], opt: BuildOptions) -> Result<Self> {
        let frame = PsfFrame { nx, ny, data, sigma, offset: (0.0, 0.0) };
        Self::build_from_frames(&[frame], catalog, opt)
    }

    /// Build a spatially varying empirical ePSF from one or more dithered frames using Anderson & King (2000)
    /// iterative residual refinement.
    ///
    /// First converges a global `1 x 1` empirical ePSF across all selected isolated stars (serving as an
    /// accurate fallback for sparse detector corners), then refines every cell of `opt.grid` holding at
    /// least `opt.min_stars_per_cell` isolated stars.
    pub fn build_from_frames(frames: &[PsfFrame<'_>], catalog: &[(f64, f64)], opt: BuildOptions) -> Result<Self> {
        ensure!(!frames.is_empty(), "need at least one frame to build an ePSF");
        let (nx, ny) = (frames[0].nx, frames[0].ny);
        ensure!(nx > 0 && ny > 0, "empty frame");
        for (i, f) in frames.iter().enumerate() {
            ensure!(f.nx == nx && f.ny == ny && f.data.len() == nx * ny && f.sigma.len() == nx * ny, "frame {i} dimension mismatch");
        }
        ensure!(opt.grid.0 >= 1 && opt.grid.1 >= 1 && opt.half_size >= 1 && opt.oversample >= 1, "invalid ePSF options");
        ensure!(opt.fwhm > 0.0 && opt.fwhm.is_finite(), "invalid initial fwhm");

        let (gx, gy) = opt.grid;
        let seed_cell = gaussian_cell(opt.fwhm, opt.half_size, opt.oversample);
        let isolated = select_isolated_stars(frames, catalog, &opt);

        let n_cells = gx * gy;
        if isolated.len() < 2 {
            // Too few isolated bright stars: return clean pixel-integrated Gaussian seed.
            return Ok(Self {
                nx,
                ny,
                gx,
                gy,
                half_size: opt.half_size,
                oversample: opt.oversample,
                cells: vec![seed_cell; n_cells],
                cell_stars: vec![0; n_cells],
            });
        }

        // Stage 1: fit a global empirical ePSF using up to `max_stars_per_cell * 2` highest-SNR stars.
        let mut global_stars = isolated.clone();
        global_stars.sort_by(|a, b| b.2.total_cmp(&a.2));
        global_stars.truncate((opt.max_stars_per_cell * 2).max(64));
        let global_pts: Vec<(f64, f64)> = global_stars.iter().map(|s| (s.0, s.1)).collect();
        let global_cell = refine_cell(frames, &global_pts, &seed_cell, &opt);

        if gx == 1 && gy == 1 {
            return Ok(Self {
                nx,
                ny,
                gx,
                gy,
                half_size: opt.half_size,
                oversample: opt.oversample,
                cells: vec![global_cell],
                cell_stars: vec![global_pts.len()],
            });
        }

        // Stage 2: refine each spatial cell initialized from the converged global ePSF.
        let mut per_cell: Vec<Vec<(f64, f64, f64)>> = vec![Vec::new(); n_cells];
        for &(x, y, snr) in &isolated {
            let cx = ((x / nx as f64) * gx as f64).floor().clamp(0.0, (gx - 1) as f64) as usize;
            let cy = ((y / ny as f64) * gy as f64).floor().clamp(0.0, (gy - 1) as f64) as usize;
            per_cell[cy * gx + cx].push((x, y, snr));
        }
        let refined: Vec<(Vec<f32>, usize)> = per_cell
            .into_par_iter()
            .map(|mut list| {
                if list.len() < opt.min_stars_per_cell {
                    return (global_cell.clone(), 0);
                }
                list.sort_by(|a, b| b.2.total_cmp(&a.2));
                list.truncate(opt.max_stars_per_cell);
                let pts: Vec<(f64, f64)> = list.iter().map(|s| (s.0, s.1)).collect();
                let cell = refine_cell(frames, &pts, &global_cell, &opt);
                (cell, pts.len())
            })
            .collect();
        let (cells, cell_stars): (Vec<_>, Vec<_>) = refined.into_iter().unzip();
        Ok(Self { nx, ny, gx, gy, half_size: opt.half_size, oversample: opt.oversample, cells, cell_stars })
    }
}

/// Keys / Catmull-Rom cubic interpolation weights and derivatives on `t in [0, 1]`.
#[inline]
fn catmull_rom(t: f64) -> ([f64; 4], [f64; 4]) {
    let t2 = t * t;
    let t3 = t2 * t;
    let w = [
        -0.5 * t + t2 - 0.5 * t3,
        1.0 - 2.5 * t2 + 1.5 * t3,
        0.5 * t + 2.0 * t2 - 1.5 * t3,
        -0.5 * t2 + 0.5 * t3,
    ];
    let dw = [
        -0.5 + 2.0 * t - 1.5 * t2,
        -5.0 * t + 4.5 * t2,
        0.5 + 4.0 * t - 4.5 * t2,
        -t + 1.5 * t2,
    ];
    (w, dw)
}

fn gaussian_cell(fwhm: f64, half_size: usize, oversample: usize) -> Vec<f32> {
    let side = 2 * half_size * oversample + 1;
    let center = (half_size * oversample) as f64;
    let k = 1.0 / (fwhm * FWHM_TO_SIGMA * std::f64::consts::SQRT_2);
    let share = |d: f64| 0.5 * (libm::erf((d + 0.5) * k) - libm::erf((d - 0.5) * k));
    let mut cell = vec![0f32; side * side];
    for v in 0..side {
        let dy = (v as f64 - center) / oversample as f64;
        let gy = share(dy);
        for u in 0..side {
            let dx = (u as f64 - center) / oversample as f64;
            cell[v * side + u] = (share(dx) * gy) as f32;
        }
    }
    let _ = normalize_cell(&mut cell, side, oversample);
    cell
}

/// Normalize an oversampled ePSF cell so its integral over pixel offsets equals 1 (`sum / O^2 = 1`,
/// with exact trapezoidal half-weights on outer boundary nodes).
fn normalize_cell(cell: &mut [f32], side: usize, oversample: usize) -> Result<()> {
    let mut sum = 0.0f64;
    for v in 0..side {
        let wy = if v == 0 || v + 1 == side { 0.5 } else { 1.0 };
        let row = &cell[v * side..][..side];
        for (u, &val) in row.iter().enumerate() {
            let wx = if u == 0 || u + 1 == side { 0.5 } else { 1.0 };
            sum += wx * wy * val as f64;
        }
    }
    let integral = sum / (oversample * oversample) as f64;
    ensure!(integral > 0.0 && integral.is_finite(), "ePSF cell has non-positive integral {integral}");
    let inv = (1.0 / integral) as f32;
    for v in cell.iter_mut() {
        *v *= inv;
    }
    Ok(())
}

#[inline]
fn hash_coord(v: f64, cell: f64) -> i64 {
    (v / cell).floor().clamp(-1e12, 1e12) as i64
}

/// Select isolated, high-SNR, unmasked stars suitable for empirical ePSF building.
/// Returns `(x, y, snr)` in reference coordinates.
fn select_isolated_stars(frames: &[PsfFrame<'_>], catalog: &[(f64, f64)], opt: &BuildOptions) -> Vec<(f64, f64, f64)> {
    let (nx, ny) = (frames[0].nx, frames[0].ny);
    let iso = opt.isolation_radius.max(1.0);
    let iso2 = iso * iso;
    let margin = (opt.half_size + 4) as f64;

    // Spatial hash to reject stars with any neighbor inside `isolation_radius` in O(M).
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::new();
    for (idx, &(x, y)) in catalog.iter().enumerate() {
        if !(x.is_finite() && y.is_finite()) {
            continue;
        }
        let key = (hash_coord(x, iso), hash_coord(y, iso));
        grid.entry(key).or_default().push(idx);
    }

    let r_in = opt.half_size as f64 + 1.0;
    let r_out = opt.half_size as f64 + 4.0;
    let core_r = (2.0 * opt.fwhm).max(2.0);
    let core_r2 = core_r * core_r;

    let seed = PsfGrid {
        nx,
        ny,
        gx: 1,
        gy: 1,
        half_size: opt.half_size,
        oversample: opt.oversample,
        cells: vec![gaussian_cell(opt.fwhm, opt.half_size, opt.oversample)],
        cell_stars: vec![0],
    };

    let mut ring = Vec::new();
    let mut sort = Vec::new();
    let (mut out, mut peaked) = (Vec::new(), Vec::new());

    for (idx, &(x, y)) in catalog.iter().enumerate() {
        if !(x.is_finite() && y.is_finite()) {
            continue;
        }
        let (gx, gy) = (hash_coord(x, iso), hash_coord(y, iso));
        let mut crowded = false;
        'nbr: for dy in -1..=1 {
            for dx in -1..=1 {
                if let Some(bucket) = grid.get(&(gx + dx, gy + dy)) {
                    for &j in bucket {
                        if j != idx {
                            let d2 = (catalog[j].0 - x).powi(2) + (catalog[j].1 - y).powi(2);
                            if d2 < iso2 {
                                crowded = true;
                                break 'nbr;
                            }
                        }
                    }
                }
            }
        }
        if crowded {
            continue;
        }
        // Check all dithered frames so a cosmic ray on frames[0] does not discard a clean PSF star.
        let mut best = (f64::NEG_INFINITY, 0.0);
        for f in frames {
            let (fx, fy) = (x + f.offset.0, y + f.offset.1);
            if !(fx >= margin && fy >= margin && fx <= nx as f64 - 1.0 - margin && fy <= ny as f64 - 1.0 - margin) {
                continue;
            }
            let bg = annulus_background((nx, ny), f.data, f.sigma, (fx, fy), (r_in, r_out), &mut ring, &mut sort);
            if !bg.0.is_finite() {
                continue;
            }
            // The brightest stars of a field are often saturated: bad pixels in the middle, or a flat top. So the
            // middle must be whole, and `peaked` tells how pointed the star is, for the comparison below.
            let x0 = ((fx - core_r).floor() as isize).max(0) as usize;
            let x1 = ((fx + core_r).ceil() as isize).min(nx as isize - 1) as usize;
            let y0 = ((fy - core_r).floor() as isize).max(0) as usize;
            let y1 = ((fy + core_r).ceil() as isize).min(ny as isize - 1) as usize;
            let (mut flux, mut var, mut n_good, mut n_tot) = (0.0, 0.0, 0usize, 0usize);
            let (mut whole, mut dg, mut gg, mut g_sum) = (true, 0.0, 0.0, 0.0);
            for py in y0..=y1 {
                for px in x0..=x1 {
                    let (dx, dy) = (px as f64 - fx, py as f64 - fy);
                    if dx * dx + dy * dy <= core_r2 {
                        n_tot += 1;
                        let g = seed.eval(fx, fy, dx, dy);
                        let p = py * nx + px;
                        let (d, s) = (f.data[p] as f64, f.sigma[p] as f64);
                        if d.is_finite() && s.is_finite() && s > 0.0 {
                            flux += d - bg.0;
                            var += s * s;
                            n_good += 1;
                            dg += (d - bg.0) * g;
                            gg += g * g;
                            g_sum += g;
                        } else if dx * dx + dy * dy <= opt.fwhm * opt.fwhm {
                            whole = false;
                        }
                    }
                }
            }
            if !whole || n_tot == 0 || n_good * 10 < n_tot * 8 || !(var > 0.0 && flux > 0.0 && gg > 0.0) {
                continue;
            }
            // Detections in the wings and spikes of a saturated star pass all of that, and no catalog star warns of it
            // since its own middle is missing. So the star must also be the brightest thing around.
            let reach = opt.half_size as isize;
            let (ix, iy) = (fx.round() as isize, fy.round() as isize);
            let (mut top, mut top_d2, mut bad) = (f64::NEG_INFINITY, 0.0, 0usize);
            for py in iy - reach..=iy + reach {
                for px in ix - reach..=ix + reach {
                    let p = py as usize * nx + px as usize;
                    let (d, s) = (f.data[p] as f64, f.sigma[p] as f64);
                    if !(d.is_finite() && s.is_finite() && s > 0.0) {
                        bad += 1;
                    } else if d > top {
                        (top, top_d2) = (d, (px as f64 - fx).powi(2) + (py as f64 - fy).powi(2));
                    }
                }
            }
            if top_d2 > 1.0 || bad * 20 > (2 * opt.half_size + 1).pow(2) {
                continue;
            }
            let snr = flux / var.sqrt();
            if snr > best.0 {
                best = (snr, dg / gg * g_sum / flux);
            }
        }
        if best.0 >= opt.min_snr {
            out.push((x, y, best.0));
            peaked.push(best.1);
        }
    }
    // Leave out stars much flatter or more pointed than most: saturated ones, blends, cosmic rays, galaxies.
    if out.len() >= 8 {
        let median = |mut v: Vec<f64>| {
            v.sort_unstable_by(f64::total_cmp);
            v[v.len() / 2]
        };
        let typical = median(peaked.clone());
        let spread = 1.4826 * median(peaked.iter().map(|p| (p - typical).abs()).collect());
        let limit = (3.0 * spread).max(0.05 * typical);
        let mut p = peaked.iter();
        out.retain(|_| p.next().is_some_and(|p| (p - typical).abs() <= limit));
    }
    out
}

/// Sigma-clipped annulus background returning `(median, std, count)`, skipping masked pixels (`sigma <= 0` or non-finite).
fn annulus_background(
    (nx, ny): (usize, usize), data: &[f32], sigma: &[f32], (cx, cy): (f64, f64), (r_in, r_out): (f64, f64), ring: &mut Vec<i32>,
    sort: &mut Vec<f32>,
) -> (f64, f64, usize) {
    ring.clear();
    let (ri2, ro2) = (r_in * r_in, r_out * r_out);
    let x0 = (cx - r_out).ceil().max(0.0) as usize;
    let x1 = ((cx + r_out).floor() as isize).clamp(0, nx as isize - 1) as usize;
    let y0 = (cy - r_out).ceil().max(0.0) as usize;
    let y1 = ((cy + r_out).floor() as isize).clamp(0, ny as isize - 1) as usize;
    if x0 > x1 || y0 > y1 {
        return (f64::NAN, f64::NAN, 0);
    }
    for py in y0..=y1 {
        let dy = py as f64 - cy;
        for px in x0..=x1 {
            let d2 = (px as f64 - cx).powi(2) + dy * dy;
            if d2 >= ri2 && d2 < ro2 {
                let p = py * nx + px;
                let s = sigma[p];
                if s.is_finite() && s > 0.0 {
                    clip::push(ring, data[p]);
                }
            }
        }
    }
    let c = clip::stats(ring, sort, 3.0, 5);
    (c.median, c.std, c.n)
}

/// Iteratively refine one oversampled ePSF cell from isolated stars across `frames`.
fn refine_cell(frames: &[PsfFrame<'_>], stars: &[(f64, f64)], init: &[f32], opt: &BuildOptions) -> Vec<f32> {
    let side = 2 * opt.half_size * opt.oversample + 1;
    let (nx, ny) = (frames[0].nx, frames[0].ny);
    let mut cell = init.to_vec();
    let mut centers: Vec<(f64, f64)> = stars.to_vec();
    let fit_r = (2.5 * opt.fwhm).max(2.5);
    let fit_r2 = fit_r * fit_r;
    let r_in = opt.half_size as f64 + 1.0;
    let r_out = opt.half_size as f64 + 4.0;
    let half_f = opt.half_size as f64;
    let o = opt.oversample as f64;

    let mut ring = Vec::new();
    let mut sort = Vec::new();
    let mut bins: Vec<Vec<(f64, f64)>> = vec![Vec::new(); side * side];
    let mut delta = vec![0.0f64; side * side];
    let mut has_data = vec![false; side * side];

    for iter in 0..opt.max_iters {
        let tmp_grid = PsfGrid {
            nx,
            ny,
            gx: 1,
            gy: 1,
            half_size: opt.half_size,
            oversample: opt.oversample,
            cells: vec![cell.clone()],
            cell_stars: vec![stars.len()],
        };
        let sw = SpatialWeights { idx: [0, 0, 0, 0], w: [1.0, 0.0, 0.0, 0.0], count: 1 };

        // Step A1: optional recentering pass using the current ePSF (averaged across frames per star).
        if opt.recenter_stars {
            for center in &mut centers {
                let (mut dxs, mut dys, mut dcnt) = (0.0, 0.0, 0usize);
                for fr in frames {
                    let (cx, cy) = (center.0 + fr.offset.0, center.1 + fr.offset.1);
                    let (bg, _, bn) = annulus_background((nx, ny), fr.data, fr.sigma, (cx, cy), (r_in, r_out), &mut ring, &mut sort);
                    if bn < 8 || !bg.is_finite() {
                        continue;
                    }
                    let x0 = ((cx - fit_r).floor() as isize).max(0) as usize;
                    let x1 = ((cx + fit_r).ceil() as isize).min(nx as isize - 1) as usize;
                    let y0 = ((cy - fit_r).floor() as isize).max(0) as usize;
                    let y1 = ((cy + fit_r).ceil() as isize).min(ny as isize - 1) as usize;
                    let (mut num, mut den, mut p_valid, mut p_all) = (0.0, 0.0, 0.0, 0.0);
                    for py in y0..=y1 {
                        let dy = py as f64 - cy;
                        for px in x0..=x1 {
                            let dx = px as f64 - cx;
                            if dx * dx + dy * dy > fit_r2 {
                                continue;
                            }
                            let pv = tmp_grid.eval_with_weights(&sw, dx, dy);
                            p_all += pv.max(0.0);
                            let p = py * nx + px;
                            let (d, s) = (fr.data[p] as f64, fr.sigma[p] as f64);
                            if d.is_finite() && s.is_finite() && s > 0.0 {
                                let w = 1.0 / (s * s);
                                num += w * pv * (d - bg);
                                den += w * pv * pv;
                                p_valid += pv.max(0.0);
                            }
                        }
                    }
                    if !(den > 0.0 && p_all > 0.0) || p_valid < 0.6 * p_all {
                        continue;
                    }
                    let flux = num / den;
                    if !(flux > 0.0 && flux.is_finite()) {
                        continue;
                    }
                    let mut a = [0.0f64; 9];
                    let mut b = [0.0f64; 3];
                    for py in y0..=y1 {
                        let dy = py as f64 - cy;
                        for px in x0..=x1 {
                            let dx = px as f64 - cx;
                            if dx * dx + dy * dy > fit_r2 {
                                continue;
                            }
                            let p = py * nx + px;
                            let (d, s) = (fr.data[p] as f64, fr.sigma[p] as f64);
                            if !(d.is_finite() && s.is_finite() && s > 0.0) {
                                continue;
                            }
                            let (pv, dpx, dpy) = tmp_grid.eval_deriv_with_weights(&sw, dx, dy);
                            let resid = (d - bg) - flux * pv;
                            let j = [pv, -flux * dpx, -flux * dpy];
                            let w = 1.0 / (s * s);
                            for r in 0..3 {
                                b[r] += w * j[r] * resid;
                                for c in 0..=r {
                                    a[r * 3 + c] += w * j[r] * j[c];
                                }
                            }
                        }
                    }
                    if linalg::solve_spd(&mut a, 3, &mut b) && b[1].is_finite() && b[2].is_finite() {
                        dxs += b[1].clamp(-0.4, 0.4);
                        dys += b[2].clamp(-0.4, 0.4);
                        dcnt += 1;
                    }
                }
                if dcnt > 0 {
                    center.0 += (dxs / dcnt as f64).clamp(-0.4, 0.4);
                    center.1 += (dys / dcnt as f64).clamp(-0.4, 0.4);
                }
            }
        }

        // Step A2: fit per-star `(flux, bg)` at the updated centers so Step B residuals are consistent.
        // On `iter == 0`, use a model-independent sky-subtracted pixel sum over `r <= half_size` so a
        // mismatched initial Gaussian FWHM does not bias the first residual update.
        let mut star_fits: Vec<Vec<(f64, f64)>> = vec![vec![(f64::NAN, f64::NAN); frames.len()]; centers.len()];
        let half_r2 = half_f * half_f;
        for (si, &(sx, sy)) in centers.iter().enumerate() {
            for (fi, fr) in frames.iter().enumerate() {
                let (cx, cy) = (sx + fr.offset.0, sy + fr.offset.1);
                let (bg, _, bn) = annulus_background((nx, ny), fr.data, fr.sigma, (cx, cy), (r_in, r_out), &mut ring, &mut sort);
                if bn < 8 || !bg.is_finite() {
                    continue;
                }
                let rad = if iter == 0 { half_f } else { fit_r };
                let rad2 = if iter == 0 { half_r2 } else { fit_r2 };
                let x0 = ((cx - rad).floor() as isize).max(0) as usize;
                let x1 = ((cx + rad).ceil() as isize).min(nx as isize - 1) as usize;
                let y0 = ((cy - rad).floor() as isize).max(0) as usize;
                let y1 = ((cy + rad).ceil() as isize).min(ny as isize - 1) as usize;
                let (mut num, mut den, mut sum_d, mut p_valid, mut p_all) = (0.0, 0.0, 0.0, 0.0, 0.0);
                for py in y0..=y1 {
                    let dy = py as f64 - cy;
                    for px in x0..=x1 {
                        let dx = px as f64 - cx;
                        if dx * dx + dy * dy > rad2 {
                            continue;
                        }
                        let pv = tmp_grid.eval_with_weights(&sw, dx, dy);
                        p_all += pv.max(0.0);
                        let p = py * nx + px;
                        let (d, s) = (fr.data[p] as f64, fr.sigma[p] as f64);
                        if d.is_finite() && s.is_finite() && s > 0.0 {
                            let w = 1.0 / (s * s);
                            sum_d += d - bg;
                            num += w * pv * (d - bg);
                            den += w * pv * pv;
                            p_valid += pv.max(0.0);
                        }
                    }
                }
                if !(den > 0.0 && p_all > 0.0) || p_valid < 0.6 * p_all {
                    continue;
                }
                let flux = if iter == 0 { sum_d / p_valid } else { num / den };
                if flux > 0.0 && flux.is_finite() {
                    star_fits[si][fi] = (flux, bg);
                }
            }
        }

        // Step B: gather normalized residuals into oversampled grid nodes via bilinear tent weights.
        for b in &mut bins {
            b.clear();
        }
        for (si, &(sx, sy)) in centers.iter().enumerate() {
            for (fi, fr) in frames.iter().enumerate() {
                let (flux, bg) = star_fits[si][fi];
                if !(flux > 0.0 && bg.is_finite()) {
                    continue;
                }
                let (cx, cy) = (sx + fr.offset.0, sy + fr.offset.1);
                let x0 = ((cx - half_f).floor() as isize).max(0) as usize;
                let x1 = ((cx + half_f).ceil() as isize).min(nx as isize - 1) as usize;
                let y0 = ((cy - half_f).floor() as isize).max(0) as usize;
                let y1 = ((cy + half_f).ceil() as isize).min(ny as isize - 1) as usize;
                for py in y0..=y1 {
                    let dy = py as f64 - cy;
                    let vf = (dy + half_f) * o;
                    if vf < 0.0 || vf > (side - 1) as f64 {
                        continue;
                    }
                    let v0 = (vf.floor() as usize).min(side - 2);
                    let fv = vf - v0 as f64;
                    for px in x0..=x1 {
                        let dx = px as f64 - cx;
                        let uf = (dx + half_f) * o;
                        if uf < 0.0 || uf > (side - 1) as f64 {
                            continue;
                        }
                        let p = py * nx + px;
                        let (d, s) = (fr.data[p] as f64, fr.sigma[p] as f64);
                        if !(d.is_finite() && s.is_finite() && s > 0.0) {
                            continue;
                        }
                        let pred = tmp_grid.eval_with_weights(&sw, dx, dy);
                        let r = (d - bg) / flux - pred;
                        // Weight inversely with fractional variance `(s / flux)^2`, capped to prevent a single
                        // ultra-bright star from dominating an entire oversampled node.
                        let snr_w = (flux / s).min(200.0);
                        let base_w = snr_w * snr_w;
                        let u0 = (uf.floor() as usize).min(side - 2);
                        let fu = uf - u0 as f64;
                        let ws = [
                            (u0, v0, (1.0 - fu) * (1.0 - fv)),
                            (u0 + 1, v0, fu * (1.0 - fv)),
                            (u0, v0 + 1, (1.0 - fu) * fv),
                            (u0 + 1, v0 + 1, fu * fv),
                        ];
                        for (uu, vv, tw) in ws {
                            if tw > 1e-4 {
                                bins[vv * side + uu].push((r, tw * base_w));
                            }
                        }
                    }
                }
            }
        }

        // Step C: sigma-clipped weighted mean/median per oversampled node.
        delta.fill(0.0);
        has_data.fill(false);
        for k in 0..(side * side) {
            if let Some(est) = robust_weighted_location(&mut bins[k], opt.sigma_clip) {
                delta[k] = est;
                has_data[k] = true;
            }
        }

        // Optional gentle separable smoothing applied ONLY to the residual update `delta` (Anderson & King 2000),
        // keeping the converged ePSF unbiased while damping oversampled sub-pixel noise.
        if opt.smooth {
            smooth_residual(&mut delta, &has_data, side);
        }

        // Step D: update, taper the outer boundary smoothly to zero (without rectifying signed wing noise,
        // which would bias the normalization integral high), recenter core to (0, 0), and renormalize.
        let center_idx = (opt.half_size * opt.oversample) as f64;
        // In a crowded field the sky around a star is measured a little too high or low, which would stay in the ePSF as
        // a constant and, over so many pixels, change its integral a lot. So its edge defines zero.
        let (mut edge_sum, mut edge_n) = (0.0, 0usize);
        for k in 0..side * side {
            let r = ((k % side) as f64 - center_idx).hypot((k / side) as f64 - center_idx) / o;
            if r > half_f - 1.25 && r <= half_f - 0.25 {
                edge_sum += cell[k] as f64 + delta[k];
                edge_n += 1;
            }
        }
        let pedestal = edge_sum / edge_n.max(1) as f64;
        for v in 0..side {
            let dy = (v as f64 - center_idx) / o;
            for u in 0..side {
                let dx = (u as f64 - center_idx) / o;
                let k = v * side + u;
                let mut val = cell[k] as f64 + delta[k] - pedestal;
                let r = dx.hypot(dy);
                if r > half_f - 0.25 {
                    let edge = ((half_f - r) / 0.25).clamp(0.0, 1.0);
                    val *= edge;
                }
                cell[k] = val as f32;
            }
        }
        recenter_cell(&mut cell, opt.half_size, opt.oversample);
        if !cell.iter().all(|v| v.is_finite()) || normalize_cell(&mut cell, side, opt.oversample).is_err() {
            cell = tmp_grid.cells.into_iter().next().unwrap();
            break;
        }
    }
    cell
}

/// Robust sigma-clipped weighted average of `(value, weight)` samples.
fn robust_weighted_location(samples: &mut [(f64, f64)], sigma_clip: f64) -> Option<f64> {
    if samples.is_empty() {
        return None;
    }
    samples.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    let n = samples.len();
    if n <= 2 {
        let (mut sw, mut sv) = (0.0, 0.0);
        for &(v, w) in samples.iter() {
            sw += w;
            sv += w * v;
        }
        return (sw > 0.0).then_some(sv / sw);
    }
    // Weighted median as initial center.
    let total_w: f64 = samples.iter().map(|s| s.1).sum();
    if !(total_w > 0.0) {
        return None;
    }
    let mut acc = 0.0;
    let mut med = samples[n / 2].0;
    for &(v, w) in samples.iter() {
        acc += w;
        if acc >= 0.5 * total_w {
            med = v;
            break;
        }
    }
    let mut devs: Vec<f64> = samples.iter().map(|s| (s.0 - med).abs()).collect();
    devs.sort_unstable_by(f64::total_cmp);
    let mad = 1.4826 * devs[devs.len() / 2];
    let limit = (sigma_clip * mad).max(1e-7);
    let (mut sw, mut sv) = (0.0, 0.0);
    for &(v, w) in samples.iter() {
        if (v - med).abs() <= limit {
            sw += w;
            sv += w * v;
        }
    }
    if sw > 0.0 { Some(sv / sw) } else { Some(med) }
}

/// Separable `[0.2, 0.6, 0.2]` smoothing over populated nodes of the residual update table.
fn smooth_residual(delta: &mut [f64], has_data: &[bool], side: usize) {
    let mut tmp = vec![0.0f64; side * side];
    let mut tmp_valid = vec![false; side * side];
    let k = [0.2, 0.6, 0.2];
    for y in 0..side {
        for x in 0..side {
            let (mut s, mut w) = (0.0, 0.0);
            for (di, &kw) in (-1isize..=1).zip(&k) {
                let xx = x as isize + di;
                if xx >= 0 && xx < side as isize {
                    let idx = y * side + xx as usize;
                    if has_data[idx] {
                        s += kw * delta[idx];
                        w += kw;
                    }
                }
            }
            if w > 0.0 {
                tmp[y * side + x] = s / w;
                tmp_valid[y * side + x] = true;
            }
        }
    }
    for y in 0..side {
        for x in 0..side {
            let (mut s, mut w) = (0.0, 0.0);
            for (dj, &kw) in (-1isize..=1).zip(&k) {
                let yy = y as isize + dj;
                if yy >= 0 && yy < side as isize {
                    let idx = yy as usize * side + x;
                    if tmp_valid[idx] {
                        s += kw * tmp[idx];
                        w += kw;
                    }
                }
            }
            delta[y * side + x] = if w > 0.0 { s / w } else { 0.0 };
        }
    }
}

/// Re-center an oversampled ePSF cell so its core flux-weighted centroid lies at `(0, 0)`.
fn recenter_cell(cell: &mut [f32], half_size: usize, oversample: usize) {
    let side = 2 * half_size * oversample + 1;
    let center = (half_size * oversample) as f64;
    let o = oversample as f64;
    let core = (half_size as f64).min(2.5);
    let (mut sw, mut sx, mut sy) = (0.0, 0.0, 0.0);
    for v in 0..side {
        let dy = (v as f64 - center) / o;
        if dy.abs() > core {
            continue;
        }
        for u in 0..side {
            let dx = (u as f64 - center) / o;
            if dx.abs() > core {
                continue;
            }
            let val = (cell[v * side + u] as f64).max(0.0);
            sw += val;
            sx += val * dx;
            sy += val * dy;
        }
    }
    if !(sw > 0.0) {
        return;
    }
    let (cx, cy) = (sx / sw, sy / sw);
    if cx.hypot(cy) < 1e-4 || cx.hypot(cy) > 1.0 {
        return;
    }
    let tmp = PsfGrid {
        nx: 1,
        ny: 1,
        gx: 1,
        gy: 1,
        half_size,
        oversample,
        cells: vec![cell.to_vec()],
        cell_stars: vec![0],
    };
    let sw_one = SpatialWeights { idx: [0, 0, 0, 0], w: [1.0, 0.0, 0.0, 0.0], count: 1 };
    for v in 0..side {
        let dy = (v as f64 - center) / o;
        for u in 0..side {
            let dx = (u as f64 - center) / o;
            cell[v * side + u] = tmp.eval_with_weights(&sw_one, dx + cx, dy + cy) as f32;
        }
    }
}

// ---- Spatial clustering and simultaneous crowded-field forced ePSF photometry ----

struct DisjointSet {
    parent: Vec<usize>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self { parent: (0..n).collect() }
    }

    fn find(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            let p = self.parent[x];
            self.parent[x] = self.parent[p];
            x = p;
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.find(a), self.find(b));
        if ra != rb {
            self.parent[rb] = ra;
        }
    }
}

/// One simultaneous linear solve task: solve `core ∪ halo` jointly, outputting results only for `core`.
struct SolveTask {
    core: Vec<usize>,
    halo: Vec<usize>,
}

/// Partition `positions` into connected components within `group_radius` and split any oversized
/// percolating components via overlapping recursive spatial bisection.
fn build_clusters(positions: &[(f64, f64)], group_radius: f64, max_cluster_size: usize) -> Vec<SolveTask> {
    let n = positions.len();
    if n == 0 {
        return Vec::new();
    }
    let r = group_radius.max(0.0);
    if !(r > 0.0) || max_cluster_size <= 1 {
        return (0..n).map(|i| SolveTask { core: vec![i], halo: Vec::new() }).collect();
    }

    let r2 = r * r;
    let mut grid: HashMap<(i64, i64), Vec<usize>> = HashMap::with_capacity(n);
    for (i, &(x, y)) in positions.iter().enumerate() {
        if x.is_finite() && y.is_finite() {
            let key = (hash_coord(x, r), hash_coord(y, r));
            grid.entry(key).or_default().push(i);
        }
    }

    let mut dsu = DisjointSet::new(n);
    for (i, &(x, y)) in positions.iter().enumerate() {
        if !(x.is_finite() && y.is_finite()) {
            continue;
        }
        let (gx, gy) = (hash_coord(x, r), hash_coord(y, r));
        for dy in -1..=1 {
            for dx in -1..=1 {
                if let Some(bucket) = grid.get(&(gx + dx, gy + dy)) {
                    for &j in bucket {
                        if j > i {
                            let d2 = (positions[j].0 - x).powi(2) + (positions[j].1 - y).powi(2);
                            if d2 <= r2 {
                                dsu.union(i, j);
                            }
                        }
                    }
                }
            }
        }
    }

    let mut comps: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..n {
        comps.entry(dsu.find(i)).or_default().push(i);
    }

    let max_k = max_cluster_size.max(2);
    let core_cap = (max_k / 2).max(1);
    let mut tasks = Vec::with_capacity(comps.len());
    for (_, mut comp) in comps {
        comp.sort_unstable();
        if comp.len() <= max_k {
            tasks.push(SolveTask { core: comp, halo: Vec::new() });
            continue;
        }
        // Recursively bisect oversized percolating components into disjoint core leaves, then attach
        // each leaf's nearest boundary halo neighbors within `group_radius` using O(|leaf|) hash lookups.
        let mut leaves: Vec<Vec<usize>> = Vec::new();
        split_spatial(&comp, positions, core_cap, &mut leaves);
        for leaf in leaves {
            let mut halo_dist: HashMap<usize, f64> = HashMap::new();
            for &i in &leaf {
                let (ix, iy) = positions[i];
                let (gx, gy) = (hash_coord(ix, r), hash_coord(iy, r));
                for dy in -1..=1 {
                    for dx in -1..=1 {
                        if let Some(bucket) = grid.get(&(gx + dx, gy + dy)) {
                            for &j in bucket {
                                if leaf.binary_search(&j).is_ok() {
                                    continue;
                                }
                                let d2 = (positions[j].0 - ix).powi(2) + (positions[j].1 - iy).powi(2);
                                if d2 <= r2 {
                                    halo_dist.entry(j).and_modify(|e| *e = e.min(d2)).or_insert(d2);
                                }
                            }
                        }
                    }
                }
            }
            let mut candidates: Vec<(f64, usize)> = halo_dist.into_iter().map(|(j, d2)| (d2, j)).collect();
            candidates.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            let halo_cap = max_k.saturating_sub(leaf.len());
            candidates.truncate(halo_cap);
            let halo = candidates.into_iter().map(|x| x.1).collect();
            tasks.push(SolveTask { core: leaf, halo });
        }
    }
    tasks
}

fn split_spatial(indices: &[usize], positions: &[(f64, f64)], cap: usize, out: &mut Vec<Vec<usize>>) {
    if indices.len() <= cap {
        let mut leaf = indices.to_vec();
        leaf.sort_unstable();
        out.push(leaf);
        return;
    }
    let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
    for &i in indices {
        x0 = x0.min(positions[i].0);
        x1 = x1.max(positions[i].0);
        y0 = y0.min(positions[i].1);
        y1 = y1.max(positions[i].1);
    }
    let split_x = (x1 - x0) >= (y1 - y0);
    let mut sorted = indices.to_vec();
    sorted.sort_unstable_by(|&a, &b| {
        let (va, vb) = if split_x { (positions[a].0, positions[b].0) } else { (positions[a].1, positions[b].1) };
        va.total_cmp(&vb).then_with(|| a.cmp(&b))
    });
    let mid = sorted.len() / 2;
    split_spatial(&sorted[..mid], positions, cap, out);
    split_spatial(&sorted[mid..], positions, cap, out);
}

/// Perform simultaneous crowded-field forced ePSF photometry at fixed catalog positions `positions`.
///
/// Masked/non-finite pixels (`!data.is_finite() || !sigma.is_finite() || sigma <= 0.0`) are given
/// weight `0` and skipped cleanly rather than discarding the star, returning exact covariance-inflated
/// flux errors for every star retaining at least `opt.min_flux_fraction` of its PSF flux.
pub fn measure_forced(
    nx: usize, ny: usize, data: &[f32], sigma: &[f32], psf: &PsfGrid, positions: &[(f64, f64)], opt: &ForcedOptions,
) -> Vec<PsfPhot> {
    assert_eq!(data.len(), nx * ny, "data length mismatch");
    assert_eq!(sigma.len(), nx * ny, "sigma length mismatch");
    if positions.is_empty() {
        return Vec::new();
    }
    let tasks = build_clusters(positions, opt.group_radius, opt.max_cluster_size);
    let solved: Vec<Vec<(usize, PsfPhot)>> = tasks
        .par_iter()
        .with_min_len(16)
        .map_init(
            || (Vec::<i32>::new(), Vec::<f32>::new()),
            |(ring, sort), task| solve_cluster(nx, ny, data, sigma, psf, positions, task, opt, ring, sort),
        )
        .collect();
    let mut out = vec![PsfPhot::invalid(aperture::OFF_IMAGE, 0.0, 1); positions.len()];
    for chunk in solved {
        for (idx, phot) in chunk {
            out[idx] = phot;
        }
    }
    out
}

/// Pixel coordinate bounds `(x0, x1, y0, y1)` inclusive inside `[0, nx-1] x [0, ny-1]` for one star's footprint.
fn star_footprint_bounds(nx: usize, ny: usize, x: f64, y: f64, opt: &ForcedOptions) -> Option<(usize, usize, usize, usize)> {
    if !(x.is_finite() && y.is_finite()) || x < -0.5 || y < -0.5 || x > nx as f64 - 0.5 || y > ny as f64 - 0.5 {
        return None;
    }
    let (lo_x, hi_x, lo_y, hi_y) = if let Some(h) = opt.box_half {
        let cx = x.round() as isize;
        let cy = y.round() as isize;
        let h = h as isize;
        (cx - h, cx + h, cy - h, cy + h)
    } else {
        let r = opt.fit_radius;
        if !(r > 0.0 && r.is_finite()) {
            return None;
        }
        ((x - r).floor() as isize, (x + r).ceil() as isize, (y - r).floor() as isize, (y + r).ceil() as isize)
    };
    let x0 = lo_x.max(0) as usize;
    let x1 = hi_x.min(nx as isize - 1);
    let y0 = lo_y.max(0) as usize;
    let y1 = hi_y.min(ny as isize - 1);
    if x1 < x0 as isize || y1 < y0 as isize {
        return None;
    }
    Some((x0, x1 as usize, y0, y1 as usize))
}

#[inline]
fn in_star_footprint(px: usize, py: usize, x: f64, y: f64, opt: &ForcedOptions) -> bool {
    if let Some(h) = opt.box_half {
        let cx = x.round() as isize;
        let cy = y.round() as isize;
        let h = h as isize;
        (px as isize - cx).abs() <= h && (py as isize - cy).abs() <= h
    } else {
        let dx = px as f64 - x;
        let dy = py as f64 - y;
        dx * dx + dy * dy <= opt.fit_radius * opt.fit_radius
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_cluster(
    nx: usize, ny: usize, data: &[f32], sigma: &[f32], psf: &PsfGrid, positions: &[(f64, f64)], task: &SolveTask, opt: &ForcedOptions,
    ring: &mut Vec<i32>, sort: &mut Vec<f32>,
) -> Vec<(usize, PsfPhot)> {
    let n_core = task.core.len();
    let all_indices: Vec<usize> = task.core.iter().chain(&task.halo).copied().collect();
    let n_all = all_indices.len();
    let n_all_u16 = n_all.min(u16::MAX as usize) as u16;

    // 1. Evaluate each star's valid pixel coverage independently so masked/off-chip stars never poison healthy neighbors.
    struct StarPrep {
        all_pos: usize,
        is_core: bool,
        x: f64,
        y: f64,
        sw: SpatialWeights,
        bounds: (usize, usize, usize, usize),
        flux_frac: f64,
    }

    let mut results: Vec<(usize, PsfPhot)> = Vec::with_capacity(n_core);
    let mut active: Vec<StarPrep> = Vec::with_capacity(n_all);

    for (pos_in_all, &star_idx) in all_indices.iter().enumerate() {
        let is_core = pos_in_all < n_core;
        let (x, y) = positions[star_idx];
        let Some(bounds) = star_footprint_bounds(nx, ny, x, y, opt) else {
            if is_core {
                results.push((star_idx, PsfPhot::invalid(aperture::OFF_IMAGE, 0.0, n_all_u16)));
            }
            continue;
        };
        let sw = psf.spatial_weights(x, y);
        // Compute PSF flux fraction landing on valid on-chip pixels (normalizing against the full
        // theoretical footprint including any off-chip overhang so edge-clipped stars are detected).
        let (mut p_valid, mut p_on_chip, mut n_valid, mut off_chip, mut any_masked) = (0.0, 0.0, 0usize, false, false);
        let (theo_x0, theo_x1, theo_y0, theo_y1) = if let Some(h) = opt.box_half {
            let (cx, cy, h) = (x.round() as isize, y.round() as isize, h as isize);
            (cx - h, cx + h, cy - h, cy + h)
        } else {
            let r = opt.fit_radius;
            ((x - r).floor() as isize, (x + r).ceil() as isize, (y - r).floor() as isize, (y + r).ceil() as isize)
        };
        let mut p_total = 0.0;
        for py in theo_y0..=theo_y1 {
            let dy = py as f64 - y;
            for px in theo_x0..=theo_x1 {
                let dx = px as f64 - x;
                let inside = if let Some(h) = opt.box_half {
                    (px - x.round() as isize).abs() <= h as isize && (py - y.round() as isize).abs() <= h as isize
                } else {
                    dx * dx + dy * dy <= opt.fit_radius * opt.fit_radius
                };
                if !inside {
                    continue;
                }
                let pv = psf.eval_with_weights(&sw, dx, dy).max(0.0);
                p_total += pv;
                if px < 0 || py < 0 || px >= nx as isize || py >= ny as isize {
                    if pv > 1e-6 {
                        off_chip = true;
                    }
                    continue;
                }
                p_on_chip += pv;
                let idx = py as usize * nx + px as usize;
                let (d, s) = (data[idx] as f64, sigma[idx] as f64);
                if d.is_finite() && s.is_finite() && s > 0.0 {
                    p_valid += pv;
                    n_valid += 1;
                } else if pv > 1e-6 {
                    any_masked = true;
                }
            }
        }
        let flux_frac = if p_total > 0.0 { (p_valid / p_total).clamp(0.0, 1.0) } else { 0.0 };
        if flux_frac < opt.min_flux_fraction || n_valid < opt.min_valid_pixels {
            if is_core {
                let mut flag = 0;
                if off_chip && (p_total == 0.0 || p_on_chip < opt.min_flux_fraction * p_total || (p_total - p_on_chip) > 0.05 * p_total) {
                    flag |= aperture::OFF_IMAGE;
                }
                if any_masked {
                    flag |= aperture::MASKED;
                }
                if flag == 0 {
                    flag = if off_chip { aperture::OFF_IMAGE } else { aperture::MASKED };
                }
                results.push((star_idx, PsfPhot::invalid(flag, flux_frac, n_all_u16)));
            }
            continue;
        }
        active.push(StarPrep { all_pos: pos_in_all, is_core, x, y, sw, bounds, flux_frac });
    }

    if active.is_empty() {
        return results;
    }

    // 2. Union of all valid pixels in the active stars' footprints.
    let (mut bx0, mut bx1, mut by0, mut by1) = (nx, 0usize, ny, 0usize);
    for st in &active {
        bx0 = bx0.min(st.bounds.0);
        bx1 = bx1.max(st.bounds.1);
        by0 = by0.min(st.bounds.2);
        by1 = by1.max(st.bounds.3);
    }
    let bw = bx1 - bx0 + 1;
    let bh = by1 - by0 + 1;
    let mut in_union = vec![false; bw * bh];
    for st in &active {
        for py in st.bounds.2..=st.bounds.3 {
            for px in st.bounds.0..=st.bounds.1 {
                if in_star_footprint(px, py, st.x, st.y, opt) {
                    in_union[(py - by0) * bw + (px - bx0)] = true;
                }
            }
        }
    }

    let mut pixels = Vec::with_capacity(bw * bh);
    for ly in 0..bh {
        let py = by0 + ly;
        for lx in 0..bw {
            if !in_union[ly * bw + lx] {
                continue;
            }
            let px = bx0 + lx;
            let p = py * nx + px;
            let (d, s) = (data[p] as f64, sigma[p] as f64);
            if d.is_finite() && s.is_finite() && s > 0.0 {
                pixels.push(ClusterPixel { px, py, d, w: 1.0 / (s * s) });
            }
        }
    }

    // 3. Determine fixed background (Zero or Annulus) before solving, or JointConstant inside the solve.
    let (fixed_bg, bg_var, bg_flag) = match opt.background {
        BackgroundMode::Zero => (0.0, 0.0, 0),
        BackgroundMode::JointConstant => (0.0, 0.0, 0),
        BackgroundMode::Annulus { inner, outer } => {
            ring.clear();
            let (ri2, ro2) = (inner * inner, outer * outer);
            let rx0 = ((bx0 as f64 - outer).floor().max(0.0)) as usize;
            let rx1 = ((bx1 as f64 + outer).ceil() as isize).clamp(0, nx as isize - 1) as usize;
            let ry0 = ((by0 as f64 - outer).floor().max(0.0)) as usize;
            let ry1 = ((by1 as f64 + outer).ceil() as isize).clamp(0, ny as isize - 1) as usize;
            for py in ry0..=ry1 {
                for px in rx0..=rx1 {
                    let mut near_any = false;
                    let mut in_any_ring = false;
                    for st in &active {
                        let d2 = (px as f64 - st.x).powi(2) + (py as f64 - st.y).powi(2);
                        if d2 < ri2 {
                            near_any = true;
                            break;
                        }
                        if d2 < ro2 {
                            in_any_ring = true;
                        }
                    }
                    if in_any_ring && !near_any {
                        let p = py * nx + px;
                        let s = sigma[p];
                        if s.is_finite() && s > 0.0 {
                            clip::push(ring, data[p]);
                        }
                    }
                }
            }
            let c = clip::stats(ring, sort, 3.0, 5);
            if c.n < 10 {
                (if c.n == 0 { 0.0 } else { c.median }, 0.0, aperture::FEW_ANNULUS)
            } else {
                (c.median, c.std * c.std / c.n as f64 * std::f64::consts::FRAC_PI_2, 0)
            }
        }
    };

    // 4. Solve the simultaneous linear system (with graceful pruning if nearly coincident stars make A singular).
    let fit_bg = matches!(opt.background, BackgroundMode::JointConstant);
    let mut keep_active: Vec<usize> = (0..active.len()).collect();
    let mut kept_flag_dropped: Vec<(usize, f64)> = Vec::new();

    let (sol_vals, sol_vars, bg_est, bg_sens, l_n, k_active) = loop {
        let k = keep_active.len();
        if k == 0 {
            break (Vec::new(), Vec::new(), fixed_bg, Vec::new(), 0, 0);
        }
        let m = if fit_bg { k + 1 } else { k };
        if pixels.len() < m {
            // Too few valid pixels for this system (e.g. JointConstant with tiny box): drop lowest-coverage star.
            let drop_pos = (0..k)
                .min_by(|&a, &b| active[keep_active[a]].flux_frac.total_cmp(&active[keep_active[b]].flux_frac))
                .unwrap();
            let dropped = keep_active.remove(drop_pos);
            kept_flag_dropped.push((dropped, active[dropped].flux_frac));
            continue;
        }
        let mut a = vec![0.0f64; m * m];
        let mut rhs = vec![0.0f64; m];
        let mut ones_rhs = vec![0.0f64; m];
        let mut row_p = vec![0.0f64; m];

        for pix in &pixels {
            let y = pix.d - fixed_bg;
            let mut any_nz = false;
            for (c, &ai) in keep_active.iter().enumerate() {
                let st = &active[ai];
                let pv = psf.eval_with_weights(&st.sw, pix.px as f64 - st.x, pix.py as f64 - st.y);
                row_p[c] = pv;
                if pv != 0.0 {
                    any_nz = true;
                }
            }
            if fit_bg {
                row_p[k] = 1.0;
                any_nz = true;
            }
            if !any_nz {
                continue;
            }
            let w = pix.w;
            for r in 0..m {
                let pr = row_p[r];
                if pr == 0.0 {
                    continue;
                }
                let wpr = w * pr;
                rhs[r] += wpr * y;
                ones_rhs[r] += wpr;
                for c in 0..=r {
                    a[r * m + c] += wpr * row_p[c];
                }
            }
        }

        let orig_diag: Vec<f64> = (0..m).map(|i| a[i * m + i]).collect();
        if linalg::cholesky(&mut a, m) {
            let mut sol = rhs;
            linalg::solve_factored(&a, m, &mut sol);
            // Exact marginalized variances: Var(x_r) = (A^-1)_{rr} = ||L^-1 e_r||^2.
            let mut vars = vec![0.0f64; m];
            let mut e = vec![0.0f64; m];
            for r in 0..m {
                e.fill(0.0);
                e[r] = 1.0;
                // Forward-solve L y = e_r (`e[..r]` are identically 0).
                for i in r..m {
                    let mut s = e[i];
                    for j in r..i {
                        s -= a[i * m + j] * e[j];
                    }
                    e[i] = s / a[i * m + i];
                }
                vars[r] = e[r..m].iter().map(|v| v * v).sum();
            }
            let mut sens = vec![0.0f64; k];
            if bg_var > 0.0 {
                linalg::solve_factored(&a, m, &mut ones_rhs);
                sens.copy_from_slice(&ones_rhs[..k]);
            }
            let bg_val = if fit_bg { sol[k] } else { fixed_bg };
            break (sol, vars, bg_val, sens, m, k);
        }

        // Cholesky failed: locate the exact failing column `j_fail` using `orig_diag` and the partial
        // factor rows `L[j, 0..j]` stored in `a`, so healthy earlier stars are never dropped due to
        // comparing overwritten `sqrt(diag)` entries against unfactored diagonals.
        let mut fail_col = None;
        for j in 0..m {
            let mut s = 0.0;
            for c in 0..j {
                let v = a[j * m + c];
                s += v * v;
            }
            let d = orig_diag[j] - s;
            if !(d > orig_diag[j].abs() * 1e-13) {
                fail_col = Some(j);
                break;
            }
        }
        let drop_pos = match fail_col {
            Some(j) if j < k => j,
            _ => (0..k)
                .min_by(|&i, &j| {
                    active[keep_active[i]]
                        .flux_frac
                        .total_cmp(&active[keep_active[j]].flux_frac)
                        .then_with(|| orig_diag[i].total_cmp(&orig_diag[j]))
                })
                .unwrap(),
        };
        let dropped = keep_active.remove(drop_pos);
        kept_flag_dropped.push((dropped, active[dropped].flux_frac));
    };

    for (dropped_idx, ff) in kept_flag_dropped {
        let st = &active[dropped_idx];
        if st.is_core {
            results.push((all_indices[st.all_pos], PsfPhot::invalid(aperture::MASKED | aperture::REJECTED, ff, n_all_u16)));
        }
    }
    if k_active == 0 {
        return results;
    }

    // 5. Compute cluster residuals for per-star chi2_red and optional deblended centroid shifts.
    let mut model_pix = vec![bg_est; pixels.len()];
    for (p_idx, pix) in pixels.iter().enumerate() {
        let mut s = bg_est;
        for (c, &ai) in keep_active.iter().enumerate() {
            let st = &active[ai];
            s += sol_vals[c] * psf.eval_with_weights(&st.sw, pix.px as f64 - st.x, pix.py as f64 - st.y);
        }
        model_pix[p_idx] = s;
    }

    let group_size = k_active.min(u16::MAX as usize) as u16;
    for (c, &ai) in keep_active.iter().enumerate() {
        let st = &active[ai];
        if !st.is_core {
            continue;
        }
        let star_idx = all_indices[st.all_pos];
        let flux = sol_vals[c];
        let var = sol_vars[c] + if bg_var > 0.0 { bg_sens[c] * bg_sens[c] * bg_var } else { 0.0 };
        let err = var.max(0.0).sqrt();

        // Reduced chi2 over this star's own valid footprint pixels.
        let (mut chi2, mut npix_star) = (0.0, 0usize);
        for (p_idx, pix) in pixels.iter().enumerate() {
            if in_star_footprint(pix.px, pix.py, st.x, st.y, opt) {
                let r = pix.d - model_pix[p_idx];
                chi2 += pix.w * r * r;
                npix_star += 1;
            }
        }
        let dof = (npix_star as f64) - (l_n as f64 / k_active as f64);
        let chi2_red = if dof > 0.5 { chi2 / dof } else { f64::NAN };

        let (dx, dy, dx_err, dy_err) = if opt.fit_centroids && flux.abs() > 0.0 && flux.is_finite() {
            fit_deblended_centroid(psf, st.x, st.y, &st.sw, flux, &pixels, &model_pix, opt)
        } else {
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN)
        };

        results.push((
            star_idx,
            PsfPhot { flux, err, background: bg_est, chi2_red, flux_fraction: st.flux_frac, dx, dy, dx_err, dy_err, group_size, flag: bg_flag },
        ));
    }

    results
}

struct ClusterPixel {
    px: usize,
    py: usize,
    d: f64,
    w: f64,
}

/// Damped Gauss-Newton centroid refinement (`<= 4` chi2-monotone iterations, clamped to `±1.0 px`) for one star
/// after subtracting all neighbor models from the cluster pixels.
#[allow(clippy::too_many_arguments)]
fn fit_deblended_centroid(
    psf: &PsfGrid, x0: f64, y0: f64, sw: &SpatialWeights, flux_init: f64, pixels: &[ClusterPixel], model_pix: &[f64], opt: &ForcedOptions,
) -> (f64, f64, f64, f64) {
    // Reconstruct neighbor-subtracted signal for this star: `y_clean = (data - full_model) + flux_init * P_0`.
    let mut local: Vec<(f64, f64, f64, f64)> = Vec::new();
    for (p_idx, pix) in pixels.iter().enumerate() {
        if !in_star_footprint(pix.px, pix.py, x0, y0, opt) {
            continue;
        }
        let p0 = psf.eval_with_weights(sw, pix.px as f64 - x0, pix.py as f64 - y0);
        let y_clean = (pix.d - model_pix[p_idx]) + flux_init * p0;
        local.push((pix.px as f64, pix.py as f64, y_clean, pix.w));
    }
    if local.len() < 4 {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }

    let eval_chi2 = |f: f64, dx: f64, dy: f64| -> f64 {
        let (cx, cy) = (x0 + dx, y0 + dy);
        let mut c2 = 0.0;
        for &(px, py, y_clean, w) in &local {
            let pv = psf.eval_with_weights(sw, px - cx, py - cy);
            let r = y_clean - f * pv;
            c2 += w * r * r;
        }
        c2
    };

    let (mut f, mut dx, mut dy) = (flux_init, 0.0f64, 0.0f64);
    let mut cur_chi2 = eval_chi2(f, dx, dy);
    let mut last_l = [0.0f64; 9];
    let mut solved_any = false;
    for _ in 0..4 {
        let mut a = [0.0f64; 9];
        let mut b = [0.0f64; 3];
        let (cx, cy) = (x0 + dx, y0 + dy);
        for &(px, py, y_clean, w) in &local {
            let (pv, dpx, dpy) = psf.eval_deriv_with_weights(sw, px - cx, py - cy);
            let resid = y_clean - f * pv;
            let j = [pv, -f * dpx, -f * dpy];
            for r in 0..3 {
                b[r] += w * j[r] * resid;
                for c in 0..=r {
                    a[r * 3 + c] += w * j[r] * j[c];
                }
            }
        }
        if !linalg::cholesky(&mut a, 3) {
            break;
        }
        last_l = a;
        linalg::solve_factored(&a, 3, &mut b);
        if !b.iter().all(|v| v.is_finite()) {
            break;
        }
        solved_any = true;
        let base_step_x = b[1].clamp(-0.5, 0.5);
        let base_step_y = b[2].clamp(-0.5, 0.5);
        if base_step_x.hypot(base_step_y) < 1e-5 {
            break;
        }
        let mut accepted = false;
        for alpha in [1.0, 0.5, 0.25] {
            let nf = f + alpha * b[0];
            if !(nf.is_finite() && nf * flux_init > 0.0 && nf.abs() >= 0.1 * flux_init.abs()) {
                continue;
            }
            let ndx = (dx + alpha * base_step_x).clamp(-1.0, 1.0);
            let ndy = (dy + alpha * base_step_y).clamp(-1.0, 1.0);
            let c2 = eval_chi2(nf, ndx, ndy);
            if c2.is_finite() && c2 <= cur_chi2 {
                f = nf;
                dx = ndx;
                dy = ndy;
                cur_chi2 = c2;
                accepted = true;
                break;
            }
        }
        if !accepted {
            break;
        }
    }
    if !solved_any {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }
    // Extract exact Fisher centroid uncertainties from `last_l` (`(A^-1)_{11}`, `(A^-1)_{22}`).
    let diag_inv = |k: usize| -> f64 {
        let mut e = [0.0f64; 3];
        e[k] = 1.0;
        for i in k..3 {
            let mut s = e[i];
            for j in k..i {
                s -= last_l[i * 3 + j] * e[j];
            }
            e[i] = s / last_l[i * 3 + i];
        }
        e[k..3].iter().map(|v| v * v).sum::<f64>().max(0.0).sqrt()
    };
    (dx, dy, diag_inv(1), diag_inv(2))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic SplitMix64 + Box-Muller PRNG for reproducible tests.
    struct Rng(u64);
    impl Rng {
        fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            z ^ (z >> 31)
        }
        fn uniform(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            let u1 = self.uniform().max(1e-15);
            let u2 = self.uniform();
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        }
    }

    fn render_pixel_integrated_gaussian(nx: usize, ny: usize, bg: f64, fwhm: f64, stars: &[(f64, f64, f64)]) -> Vec<f32> {
        let mut data = vec![bg as f32; nx * ny];
        let k = 1.0 / (fwhm * FWHM_TO_SIGMA * std::f64::consts::SQRT_2);
        let share = |p: usize, c: f64| 0.5 * (libm::erf((p as f64 + 0.5 - c) * k) - libm::erf((p as f64 - 0.5 - c) * k));
        for &(x, y, flux) in stars {
            let x0 = ((x - 8.0).floor() as isize).max(0) as usize;
            let x1 = ((x + 8.0).ceil() as isize).min(nx as isize - 1) as usize;
            let y0 = ((y - 8.0).floor() as isize).max(0) as usize;
            let y1 = ((y + 8.0).ceil() as isize).min(ny as isize - 1) as usize;
            for py in y0..=y1 {
                let sy = share(py, y);
                for px in x0..=x1 {
                    data[py * nx + px] += (flux * share(px, x) * sy) as f32;
                }
            }
        }
        data
    }

    /// Render a non-Gaussian pixel-integrated elliptical Moffat PSF (3x3 sub-pixel Gauss-Legendre integration).
    fn render_elliptical_moffat(
        (nx, ny): (usize, usize), bg: f64, (ax, ay, theta, beta): (f64, f64, f64, f64), stars: &[(f64, f64, f64)],
    ) -> Vec<f32> {
        let mut data = vec![bg as f32; nx * ny];
        let (st, ct) = theta.sin_cos();
        let norm = (beta - 1.0) / (std::f64::consts::PI * ax * ay);
        let sub = [-0.3872983346207417, 0.0, 0.3872983346207417];
        let wt = [5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0];
        for &(x, y, flux) in stars {
            let x0 = ((x - 8.0).floor() as isize).max(0) as usize;
            let x1 = ((x + 8.0).ceil() as isize).min(nx as isize - 1) as usize;
            let y0 = ((y - 8.0).floor() as isize).max(0) as usize;
            let y1 = ((y + 8.0).ceil() as isize).min(ny as isize - 1) as usize;
            for py in y0..=y1 {
                for px in x0..=x1 {
                    let mut val = 0.0;
                    for (&sy, &wy) in sub.iter().zip(&wt) {
                        let dy = py as f64 + sy - y;
                        for (&sx, &wx) in sub.iter().zip(&wt) {
                            let dx = px as f64 + sx - x;
                            let u = (dx * ct + dy * st) / ax;
                            let v = (-dx * st + dy * ct) / ay;
                            val += wx * wy * norm * (1.0 + u * u + v * v).powf(-beta);
                        }
                    }
                    data[py * nx + px] += (flux * val) as f32;
                }
            }
        }
        data
    }

    // ---- Level 1: Arithmetic, derivatives, flux conservation, exact linear recovery ----

    #[test]
    fn catmull_rom_derivatives_and_flux_conservation_match_exact() {
        let psf = PsfGrid::gaussian(100, 100, 1.35, 5, 4).unwrap();
        // Verify flux conservation across arbitrary sub-pixel phases.
        for &(sx, sy) in &[(20.0, 20.0), (20.23, 20.71), (20.5, 20.5), (20.89, 20.13)] {
            let mut sum = 0.0;
            for py in 15..=25 {
                for px in 15..=25 {
                    sum += psf.eval(sx, sy, px as f64 - sx, py as f64 - sy);
                }
            }
            assert!((sum - 1.0).abs() < 2e-4, "sub-pixel sum at ({sx}, {sy}) = {sum}");
        }
        // Verify analytical Catmull-Rom derivatives against central finite differences.
        let eps = 1e-6;
        for &(dx, dy) in &[(0.17, -0.33), (-1.42, 0.88), (0.0, 0.0), (2.11, -1.79)] {
            let (v, gx, gy) = psf.eval_deriv(50.0, 50.0, dx, dy);
            let v_eval = psf.eval(50.0, 50.0, dx, dy);
            assert!((v - v_eval).abs() < 1e-15);
            let fdx = (psf.eval(50.0, 50.0, dx + eps, dy) - psf.eval(50.0, 50.0, dx - eps, dy)) / (2.0 * eps);
            let fdy = (psf.eval(50.0, 50.0, dx, dy + eps) - psf.eval(50.0, 50.0, dx, dy - eps)) / (2.0 * eps);
            assert!((gx - fdx).abs() < 1e-7, "dP/ddx mismatch at ({dx},{dy}): {gx} vs {fdx}");
            assert!((gy - fdy).abs() < 1e-7, "dP/ddy mismatch at ({dx},{dy}): {gy} vs {fdy}");
        }
    }

    /// As in real Roman bulge images: the brightest detections lie in the wings of saturated stars, whose own middle is
    /// masked and so in no catalog, and faint stars that nobody lists raise the sky.
    #[test]
    fn epsf_ignores_saturated_stars_and_unlisted_faint_ones() {
        let (nx, ny, fwhm) = (400, 400, 1.4);
        let mut rng = Rng::new(7);
        let (mut all, mut catalog, mut saturated) = (Vec::new(), Vec::new(), Vec::new());
        for i in 0..18 {
            for j in 0..18 {
                let (x, y) = (20.0 + 21.0 * i as f64 + rng.uniform(), 20.0 + 21.0 * j as f64 + rng.uniform());
                if (i + j) % 2 == 0 {
                    all.push((x, y, 3e6));
                    saturated.push((x, y));
                    catalog.extend([(x + 4.5, y), (x - 4.5, y), (x, y + 4.5), (x, y - 4.5)]);
                } else {
                    all.push((x, y, 1500.0 + 3000.0 * rng.uniform()));
                    catalog.push((x, y));
                }
            }
        }
        all.extend((0..6000).map(|_| (400.0 * rng.uniform(), 400.0 * rng.uniform(), 100.0 * rng.uniform())));
        let mut data = render_elliptical_moffat((nx, ny), 0.0, (1.0, 1.0, 0.0, 3.0), &all);
        data.iter_mut().for_each(|v| *v += rng.normal() as f32);
        let mut sigma: Vec<f32> = data.iter().map(|v| (1.0 + v.max(0.0) / 50.0).sqrt()).collect();
        for &(x, y) in &saturated {
            for p in 0..nx * ny {
                if ((p % nx) as f64 - x).hypot((p / nx) as f64 - y) < 2.0 {
                    (data[p], sigma[p]) = (f32::NAN, 0.0);
                }
            }
        }
        let g = PsfGrid::build_single(nx, ny, &data, &sigma, &catalog, BuildOptions::for_detector(nx, ny, fwhm)).unwrap();
        let star = render_elliptical_moffat((21, 21), 0.0, (1.0, 1.0, 0.0, 3.0), &[(10.0, 10.0, 1.0)]);
        for d in 0..3 {
            let (got, want) = (g.eval(200.0, 200.0, d as f64, 0.0), star[10 * 21 + 10 + d] as f64);
            assert!((got - want).abs() < 0.03 * star[10 * 21 + 10] as f64, "{d} pixels from the middle: {got:.4} instead of {want:.4}");
        }
    }

    #[test]
    fn epsf_save_and_load_round_trip() {
        let dir = std::env::temp_dir().join(format!("diffphot-epsf-rt-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut g = PsfGrid::gaussian(512, 512, 1.4, 5, 4).unwrap();
        g.gx = 2;
        g.gy = 2;
        g.cells = vec![g.cells[0].clone(); 4];
        g.cell_stars = vec![12, 15, 9, 18];
        g.save(&dir).unwrap();
        let loaded = PsfGrid::load(&dir).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
        assert_eq!((loaded.nx, loaded.ny, loaded.gx, loaded.gy, loaded.half_size, loaded.oversample), (512, 512, 2, 2, 5, 4));
        assert_eq!(loaded.cell_stars, vec![12, 15, 9, 18]);
        assert_eq!(loaded.cells, g.cells);
    }

    #[test]
    fn forced_psf_recovers_exact_deblended_flux_and_centroid_shifts() {
        let (nx, ny) = (80, 80);
        let fwhm = 1.4;
        let psf = PsfGrid::gaussian(nx, ny, fwhm, 5, 4).unwrap();
        // Close pair separated by only 1.8 px (< 1.3 * FWHM!) + an isolated star shifted by (+0.18, -0.14) px.
        let truth = [(30.2, 35.4, 1000.0), (31.8, 36.2, 420.0), (55.38, 52.16, 800.0)];
        let data = render_pixel_integrated_gaussian(nx, ny, 25.0, fwhm, &truth);
        let sigma = vec![1.0f32; nx * ny];
        // Feed catalog with star 2 intentionally offset by (-0.18, +0.14) px to verify centroid shift recovery.
        let catalog = [(30.2, 35.4), (31.8, 36.2), (55.20, 52.30)];

        let mut opt = ForcedOptions::for_fwhm(fwhm, BackgroundMode::JointConstant);
        opt.fit_centroids = true;
        let out = measure_forced(nx, ny, &data, &sigma, &psf, &catalog, &opt);

        assert_eq!(out[0].flag, 0);
        assert_eq!(out[1].flag, 0);
        assert_eq!(out[0].group_size, 2);
        assert_eq!(out[1].group_size, 2);
        assert!((out[0].flux - 1000.0).abs() / 1000.0 < 3e-3, "star 0 flux={}", out[0].flux);
        assert!((out[1].flux - 420.0).abs() / 420.0 < 5e-3, "star 1 flux={}", out[1].flux);
        assert!((out[0].background - 25.0).abs() < 0.05, "bg={}", out[0].background);
        assert!((out[0].dx).abs() < 2e-3 && (out[0].dy).abs() < 2e-3, "centered star shift ({}, {})", out[0].dx, out[0].dy);
        assert!((out[2].dx - 0.18).abs() < 5e-3 && (out[2].dy + 0.14).abs() < 5e-3, "shifted star ({}, {})", out[2].dx, out[2].dy);
        assert!(out[2].dx_err > 0.0 && out[2].dy_err > 0.0);
    }

    // ---- Level 2: Anderson-King empirical ePSF, masked-pixel dropout < 2%, crowded bulge deblending ----

    #[test]
    fn empirical_epsf_recovers_elliptical_moffat_and_spatial_variation() {
        let (nx, ny) = (256, 256);
        let mut rng = Rng::new(2027);
        // Smooth optical variation across the detector: circular on left (ax=ay=1.30) transitioning
        // linearly across x to elongated on right (ax=1.85, ay=1.05, 35 deg), beta=3.5 (FWHM ~1.2-1.7 px).
        let mut all_stars = Vec::new();
        let mut data = vec![15.0f32; nx * ny];
        for gy in 0..5 {
            for gx in 0..8 {
                let x = 20.0 + gx as f64 * 30.0 + (rng.uniform() - 0.5) * 4.0;
                let y = 26.0 + gy as f64 * 50.0 + (rng.uniform() - 0.5) * 4.0;
                let flux = 1000.0 + 1500.0 * rng.uniform();
                let t = x / nx as f64;
                let ax = 1.30 + t * (1.85 - 1.30);
                let ay = 1.30 + t * (1.05 - 1.30);
                let star_img = render_elliptical_moffat((nx, ny), 0.0, (ax, ay, 0.61, 3.5), &[(x, y, flux)]);
                for (d, s) in data.iter_mut().zip(&star_img) {
                    *d += *s;
                }
                all_stars.push((x, y, flux));
            }
        }
        // Add realistic noise (peak pixel SNR ~150-300) and sprinkle 1% masked pixels across the frame.
        for v in &mut data {
            *v += 2.0 * rng.normal() as f32;
            if rng.uniform() < 0.01 {
                *v = f32::NAN;
            }
        }
        let sigma = vec![2.0f32; nx * ny];
        let catalog: Vec<(f64, f64)> = all_stars.iter().map(|s| (s.0, s.1)).collect();

        let mut bopt = BuildOptions::for_detector(nx, ny, 1.5);
        bopt.grid = (2, 1);
        bopt.min_stars_per_cell = 8;
        bopt.max_iters = 6;
        let epsf = PsfGrid::build_single(nx, ny, &data, &sigma, &catalog, bopt).unwrap();
        assert_eq!((epsf.gx, epsf.gy), (2, 1));
        assert!(epsf.cell_stars[0] >= 12 && epsf.cell_stars[1] >= 12, "cell_stars={:?}", epsf.cell_stars);

        // The two cells should clearly distinguish the rounder left PSF from the elongated right PSF.
        let p_left_peak = epsf.eval(64.0, 128.0, 0.0, 0.0);
        let p_right_peak = epsf.eval(192.0, 128.0, 0.0, 0.0);
        let p_right_major = epsf.eval(192.0, 128.0, 1.4 * 0.61f64.cos(), 1.4 * 0.61f64.sin());
        let p_right_minor = epsf.eval(192.0, 128.0, -1.4 * 0.61f64.sin(), 1.4 * 0.61f64.cos());
        assert!(p_right_major > 1.5 * p_right_minor, "right cell should capture ellipticity: major={p_right_major} minor={p_right_minor}");
        assert!(p_left_peak > 0.1 && p_right_peak > 0.1);

        // Compare spatially varying empirical ePSF against a fixed circular Gaussian seed.
        let gauss = PsfGrid::gaussian(nx, ny, 1.5, bopt.half_size, bopt.oversample).unwrap();
        let fopt = ForcedOptions::for_fwhm(1.6, BackgroundMode::JointConstant);
        let got = measure_forced(nx, ny, &data, &sigma, &epsf, &catalog, &fopt);
        let got_g = measure_forced(nx, ny, &data, &sigma, &gauss, &catalog, &fopt);

        let mut rel_errs: Vec<f64> = got
            .iter()
            .zip(&all_stars)
            .filter(|(p, _)| p.flag == 0)
            .map(|(p, s)| (p.flux - s.2).abs() / s.2)
            .collect();
        let mut signed: Vec<f64> = got
            .iter()
            .zip(&all_stars)
            .filter(|(p, _)| p.flag == 0)
            .map(|(p, s)| (p.flux - s.2) / s.2)
            .collect();
        rel_errs.sort_unstable_by(f64::total_cmp);
        signed.sort_unstable_by(f64::total_cmp);
        let med_rel = rel_errs[rel_errs.len() / 2];
        let med_signed = signed[signed.len() / 2];

        let med_chi2 = |v: &[PsfPhot]| {
            let mut c: Vec<f64> = v.iter().filter(|p| p.flag == 0 && p.chi2_red.is_finite()).map(|p| p.chi2_red).collect();
            c.sort_unstable_by(f64::total_cmp);
            c[c.len() / 2]
        };
        let (c_epsf, c_gauss) = (med_chi2(&got), med_chi2(&got_g));
        assert!(
            med_rel < 0.015,
            "median empirical ePSF flux error too large: abs={med_rel:.4} signed={med_signed:.4} c_epsf={c_epsf:.2} c_gauss={c_gauss:.2} peaks=({p_left_peak:.3},{p_right_peak:.3})"
        );
        assert!(c_epsf < 0.25 * c_gauss && c_epsf < 2.5, "empirical ePSF chi2 ({c_epsf:.2}) should vastly beat circular Gaussian ({c_gauss:.2})");
    }

    #[test]
    fn crowded_bulge_deblending_and_masked_pixel_recovery_beat_aperture() {
        // Synthetic crowded Galactic Bulge field (~0.5 star/arcsec^2 at Roman 0.11"/px => ~0.006 star/px^2;
        // use 2x higher crowding 0.012 star/px^2 = 300 stars on 160x160 to stress-test deblending!)
        // plus 1.5% random bad pixels (which kills ~25% of r=2.5 circular apertures!).
        let (nx, ny) = (160, 160);
        let fwhm = 1.3;
        let psf = PsfGrid::gaussian(nx, ny, fwhm, 5, 4).unwrap();
        let mut rng = Rng::new(3030);
        let mut stars: Vec<(f64, f64, f64)> = Vec::new();
        while stars.len() < 260 {
            let x = 10.0 + rng.uniform() * (nx as f64 - 20.0);
            let y = 10.0 + rng.uniform() * (ny as f64 - 20.0);
            // Keep stars at least 1.4 px apart (resolved bulge catalog).
            if stars.iter().any(|s| (s.0 - x).hypot(s.1 - y) < 1.4) {
                continue;
            }
            let flux = 10.0f64.powf(1.2 + 1.8 * rng.uniform()); // 16 to 1000 (SNR ~5 to ~300)
            stars.push((x, y, flux));
        }
        let mut data = render_pixel_integrated_gaussian(nx, ny, 0.0, fwhm, &stars);
        let sigma_val = 1.0f32;
        let mut sigma = vec![sigma_val; nx * ny];
        for i in 0..(nx * ny) {
            data[i] += sigma_val * rng.normal() as f32;
            if rng.uniform() < 0.015 {
                data[i] = f32::NAN;
                sigma[i] = 0.0;
            }
        }
        let catalog: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();

        // Compare circular aperture dropout vs forced ePSF dropout.
        let radii = aperture::Radii { ap: 2.5, inner: 4.5, outer: 8.0 };
        let mut scratch = aperture::Scratch::default();
        let mut ap_dropped = 0usize;
        let mut ap_pull = Vec::new();
        for &(x, y, true_flux) in &stars {
            let p = aperture::measure(nx, ny, |i| data[i], |i| sigma[i], x, y, radii, &mut scratch);
            if p.flag != 0 {
                ap_dropped += 1;
            } else {
                ap_pull.push((p.flux - true_flux).abs() / true_flux);
            }
        }

        let opt = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Zero);
        let psf_out = measure_forced(nx, ny, &data, &sigma, &psf, &catalog, &opt);
        let psf_dropped = psf_out.iter().filter(|p| p.flag != 0).count();
        let mut z_pulls: Vec<f64> = psf_out
            .iter()
            .zip(&stars)
            .filter(|(p, _)| p.flag == 0)
            .map(|(p, s)| (p.flux - s.2) / p.err)
            .collect();
        let mut psf_rel: Vec<f64> = psf_out
            .iter()
            .zip(&stars)
            .filter(|(p, _)| p.flag == 0)
            .map(|(p, s)| (p.flux - s.2).abs() / s.2)
            .collect();

        // Acceptance criteria from P2.2:
        // 1. Masked-epoch dropout < 2% (vs ~25% for circular aperture!).
        assert!(ap_dropped * 100 >= stars.len() * 15, "aperture test should hit >=15% dropout, got {ap_dropped}/{}", stars.len());
        assert!(psf_dropped * 100 <= stars.len() * 2, "ePSF dropout must be <= 2%, got {psf_dropped}/{}", stars.len());

        // 2. Unbiased flux recovery with calibrated uncertainties across SNR 5..300.
        z_pulls.sort_unstable_by(f64::total_cmp);
        let med_z = z_pulls[z_pulls.len() / 2];
        let p16 = z_pulls[z_pulls.len() * 16 / 100];
        let p84 = z_pulls[z_pulls.len() * 84 / 100];
        let spread_z = 0.5 * (p84 - p16);
        assert!(med_z.abs() < 0.25, "ePSF flux bias too large: median z = {med_z:.3}");
        assert!((0.8..=1.25).contains(&spread_z), "ePSF error calibration off: 1-sigma pull spread = {spread_z:.3}");

        // 3. Deblended ePSF beats circular aperture accuracy substantially in crowding.
        ap_pull.sort_unstable_by(f64::total_cmp);
        psf_rel.sort_unstable_by(f64::total_cmp);
        let ap_med = ap_pull[ap_pull.len() / 2];
        let psf_med = psf_rel[psf_rel.len() / 2];
        assert!(psf_med < 0.5 * ap_med, "ePSF median rel err ({psf_med:.4}) should beat aperture ({ap_med:.4})");
    }

    #[test]
    fn oversized_percolating_cluster_splits_cleanly_via_spatial_bisection() {
        // Dense chain of 70 overlapping stars (> max_cluster_size = 24) to verify overlapping domain decomposition.
        let (nx, ny) = (200, 80);
        let fwhm = 1.4;
        let psf = PsfGrid::gaussian(nx, ny, fwhm, 5, 4).unwrap();
        let stars: Vec<(f64, f64, f64)> = (0..70)
            .map(|i| (15.0 + i as f64 * 2.4, 40.0 + ((i % 3) as f64 - 1.0) * 1.1, 200.0 + (i % 5) as f64 * 80.0))
            .collect();
        let data = render_pixel_integrated_gaussian(nx, ny, 0.0, fwhm, &stars);
        let sigma = vec![1.0f32; nx * ny];
        let catalog: Vec<(f64, f64)> = stars.iter().map(|s| (s.0, s.1)).collect();

        let mut opt = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Zero);
        opt.max_cluster_size = 24;
        let out = measure_forced(nx, ny, &data, &sigma, &psf, &catalog, &opt);
        assert_eq!(out.len(), 70);
        for (i, (p, s)) in out.iter().zip(&stars).enumerate() {
            assert_eq!(p.flag, 0, "star {i} failed");
            assert!(p.group_size <= 24, "star {i} exceeded max_cluster_size: {}", p.group_size);
            assert!((p.flux - s.2).abs() / s.2 < 0.01, "star {i} flux={} vs {}", p.flux, s.2);
        }
    }

    // ---- Level 4: Null / empty-sky zero bias and calibrated chi2 ----

    #[test]
    fn empty_sky_has_zero_bias_and_unit_chi2() {
        let (nx, ny) = (128, 128);
        let fwhm = 1.4;
        let psf = PsfGrid::gaussian(nx, ny, fwhm, 5, 4).unwrap();
        let mut rng = Rng::new(4040);
        let data: Vec<f32> = (0..(nx * ny)).map(|_| 50.0 + 2.0 * rng.normal() as f32).collect();
        let sigma = vec![2.0f32; nx * ny];
        let mut catalog = Vec::new();
        for j in 0..10 {
            for i in 0..10 {
                catalog.push((14.0 + i as f64 * 10.0, 14.0 + j as f64 * 10.0));
            }
        }
        let opt = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Annulus { inner: 4.5, outer: 8.0 });
        let out = measure_forced(nx, ny, &data, &sigma, &psf, &catalog, &opt);
        assert!(out.iter().all(|p| p.flag == 0));
        let mean_z: f64 = out.iter().map(|p| p.flux / p.err).sum::<f64>() / out.len() as f64;
        let mean_chi2: f64 = out.iter().map(|p| p.chi2_red).sum::<f64>() / out.len() as f64;
        assert!(mean_z.abs() < 0.25, "null sky mean z-score = {mean_z:.3}");
        assert!((0.8..=1.2).contains(&mean_chi2), "null sky mean chi2_red = {mean_chi2:.3}");
    }

    #[test]
    fn edge_cases_duplicate_stars_sigma_masked_annulus_extreme_coords_and_dips() {
        let (nx, ny) = (80, 80);
        let fwhm = 1.4;
        let psf = PsfGrid::gaussian(nx, ny, fwhm, 5, 4).unwrap();

        // 1. Non-finite detector coords in eval/eval_deriv return 0.
        assert_eq!(psf.eval(f64::NAN, 10.0, 0.0, 0.0), 0.0);
        assert_eq!(psf.eval_deriv(f64::INFINITY, 10.0, 0.0, 0.0), (0.0, 0.0, 0.0));

        // 2. Duplicate catalog star in a 3-star cluster with sigma = 0.1 (diag > 1):
        // Cholesky failure must drop the collinear duplicate (star 2) and preserve healthy stars 0 and 1.
        let data_dup = render_pixel_integrated_gaussian(nx, ny, 0.0, fwhm, &[(20.0, 20.0, 500.0), (22.5, 20.0, 300.0)]);
        let sigma_small = vec![0.1f32; nx * ny];
        let opt_zero = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Zero);
        let out_dup = measure_forced(nx, ny, &data_dup, &sigma_small, &psf, &[(20.0, 20.0), (22.5, 20.0), (22.5, 20.0)], &opt_zero);
        assert_eq!(out_dup[0].flag, 0, "healthy star 0 was wrongly dropped: {:?}", out_dup[0]);
        assert_eq!(out_dup[1].flag, 0, "healthy star 1 was wrongly dropped: {:?}", out_dup[1]);
        assert_ne!(out_dup[2].flag, 0, "duplicate star 2 should be rejected: {:?}", out_dup[2]);
        assert!((out_dup[0].flux - 500.0).abs() / 500.0 < 0.01, "star 0 flux={}", out_dup[0].flux);
        assert!((out_dup[1].flux - 300.0).abs() / 300.0 < 0.01, "star 1 flux={}", out_dup[1].flux);

        // 3. BackgroundMode::Annulus skips bad pixels masked via sigma == 0.0 (even when data is finite).
        let mut data_ann = render_pixel_integrated_gaussian(nx, ny, 25.0, fwhm, &[(40.0, 40.0, 400.0)]);
        let mut sigma_ann = vec![1.0f32; nx * ny];
        for py in 32..=48 {
            for px in 32..=48 {
                let d = (px as f64 - 40.0).hypot(py as f64 - 40.0);
                if (4.5..8.0).contains(&d) && (px + py) % 2 == 0 {
                    data_ann[py * nx + px] = 50_000.0;
                    sigma_ann[py * nx + px] = 0.0;
                }
            }
        }
        let opt_ann = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Annulus { inner: 4.5, outer: 8.0 });
        let out_ann = measure_forced(nx, ny, &data_ann, &sigma_ann, &psf, &[(40.0, 40.0)], &opt_ann);
        assert_eq!(out_ann[0].flag, 0);
        assert!((out_ann[0].background - 25.0).abs() < 0.1, "sigma=0 poisoned annulus bg={}", out_ann[0].background);
        assert!((out_ann[0].flux - 400.0).abs() / 400.0 < 0.01, "flux={}", out_ann[0].flux);

        // 4. Extreme off-chip coordinates (1e15) and NaN must never panic on spatial-hash overflow,
        // and an edge-adjacent star killed by a masked core must carry aperture::MASKED.
        let mut data_edge = render_pixel_integrated_gaussian(nx, ny, 0.0, fwhm, &[(2.0, 30.0, 300.0), (50.0, 50.0, 250.0)]);
        for py in 29..=31 {
            for px in 1..=3 {
                data_edge[py * nx + px] = f32::NAN;
            }
        }
        let sigma_one = vec![1.0f32; nx * ny];
        let out_ext = measure_forced(
            nx,
            ny,
            &data_edge,
            &sigma_one,
            &psf,
            &[(1e15, 1e15), (-1e15, -1e15), (f64::NAN, 10.0), (2.0, 30.0), (50.0, 50.0)],
            &opt_zero,
        );
        assert_eq!(out_ext[0].flag, aperture::OFF_IMAGE);
        assert_eq!(out_ext[1].flag, aperture::OFF_IMAGE);
        assert_eq!(out_ext[2].flag, aperture::OFF_IMAGE);
        assert_ne!(out_ext[3].flag & aperture::MASKED, 0, "edge+masked core should set MASKED: {:?}", out_ext[3]);
        assert_eq!(out_ext[4].flag, 0);
        assert!((out_ext[4].flux - 250.0).abs() / 250.0 < 0.01);

        // 5. Multi-frame select_isolated_stars recovers stars even if frames[0] is masked at the star core.
        let clean_frame = render_pixel_integrated_gaussian(nx, ny, 10.0, fwhm, &[(30.0, 30.0, 800.0), (55.0, 55.0, 800.0)]);
        let mut masked_frame0 = clean_frame.clone();
        for py in 28..=32 {
            for px in 28..=32 {
                masked_frame0[py * nx + px] = f32::NAN;
            }
        }
        let frames = [
            PsfFrame { nx, ny, data: &masked_frame0, sigma: &sigma_one, offset: (0.0, 0.0) },
            PsfFrame { nx, ny, data: &clean_frame, sigma: &sigma_one, offset: (0.0, 0.0) },
        ];
        let iso = select_isolated_stars(&frames, &[(30.0, 30.0), (55.0, 55.0)], &BuildOptions::for_detector(nx, ny, fwhm));
        assert_eq!(iso.len(), 2, "multi-frame star selection should rescue star masked only in frame 0");

        // 6. Negative difference-image dip with centroid shift (+0.15, -0.12) recovers exact shift.
        let data_dip = render_pixel_integrated_gaussian(nx, ny, 0.0, fwhm, &[(40.15, 39.88, -400.0)]);
        let mut opt_cen = ForcedOptions::for_fwhm(fwhm, BackgroundMode::Zero);
        opt_cen.fit_centroids = true;
        let out_dip = measure_forced(nx, ny, &data_dip, &sigma_one, &psf, &[(40.0, 40.0)], &opt_cen);
        assert_eq!(out_dip[0].flag, 0);
        assert!((out_dip[0].dx - 0.15).abs() < 5e-3 && (out_dip[0].dy + 0.12).abs() < 5e-3, "dip centroid ({}, {})", out_dip[0].dx, out_dip[0].dy);
        assert!(out_dip[0].dx_err > 0.0 && out_dip[0].dy_err > 0.0);
    }
}
