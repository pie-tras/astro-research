//! One calibrated exposure, from a Roman level 2 file or a ZTF science image.

use crate::fits::{self, Image};
use crate::wcs::{Tan, Wcs};
use crate::{asdf, time};
use anyhow::{Context, Result, ensure};
use half::f16;
use half::slice::HalfFloatSliceExt;
use rayon::prelude::*;
use std::io::Read;
use std::path::Path;

pub struct Frame {
    pub name: String,
    pub instrument: String,
    pub filter: String,
    /// NaN where the pixel is masked.
    pub image: Image,
    pub sigma: Vec<f32>,
    pub wcs: Wcs,
    pub mjd_utc: f64,
    pub exposure: f64,
    /// Barycentric position of the observer, km.
    pub observer: [f64; 3],
    pub fwhm: Option<f64>,
    /// Microjansky per image unit, for the sum over a source.
    pub ujy: f64,
    /// Version of the calibration software, where the file says.
    pub version: Option<String>,
}

/// Roman data quality bits that make a pixel unusable: do not use, saturated, persistence, dead, hot, telegraph noise,
/// no linearity correction, other bad pixel.
pub const ROMAN_BAD: u32 = 0x1 | 0x2 | 0x20 | 0x400 | 0x800 | 0x8000 | 0x10_0000 | 0x4000_0000;

fn file_name(p: &Path) -> String {
    p.file_name().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default()
}

pub fn roman(path: &Path) -> Result<Frame> {
    let file = std::fs::File::open(path).with_context(|| path.display().to_string())?;
    // SAFETY: input images are not changed while this program reads them.
    let bytes = unsafe { memmap2::Mmap::map(&file)? };
    roman_from(&bytes, file_name(path)).with_context(|| path.display().to_string())
}

/// Metadata parsed from a Roman level 2 ASDF YAML header without reading pixel blocks.
#[derive(Debug, Clone)]
pub struct RomanMeta {
    pub name: String,
    pub instrument: String,
    pub filter: String,
    pub nx: usize,
    pub ny: usize,
    pub wcs: Wcs,
    pub mjd_utc: f64,
    pub exposure: f64,
    pub observer: [f64; 3],
    pub ujy: f64,
    pub version: Option<String>,
}

pub(crate) fn roman_meta_from_tree(tree: &asdf::Node, name: String) -> Result<RomanMeta> {
    let shape = tree.at("roman.data.shape")?.seq()?;
    ensure!(shape.len() == 2, "roman.data is not 2-D");
    let (ny, nx) = (shape[0].f64()? as usize, shape[1].f64()? as usize);
    let m = tree.at("roman.meta")?;
    let text = |p: &str| m.at(p).and_then(|n| n.str());
    let iso = |p: &str| text(p).and_then(|s| time::parse_iso(s).with_context(|| format!("bad time {s}")));
    let num = |p: &str| m.at(p).and_then(|n| n.f64());
    // The times of all images are moved to the centre of the solar system, which takes the position from there.
    let origin = text("ephemeris.ephemeris_reference_frame").unwrap_or("ICRS/BCRS");
    ensure!(origin.contains("BCRS"), "telescope position is given in {origin}, not from the solar system's barycentre");
    Ok(RomanMeta {
        name,
        instrument: text("instrument.detector").map(|d| format!("Roman {d}"))?,
        filter: text("instrument.optical_element")?.to_string(),
        nx,
        ny,
        wcs: Wcs::Gwcs(asdf::gwcs(m.at("wcs")?)?),
        mjd_utc: (iso("exposure.start_time")? + iso("exposure.end_time")?) / 2.0,
        exposure: num("exposure.exposure_time")?,
        observer: [num("ephemeris.spatial_x")?, num("ephemeris.spatial_y")?, num("ephemeris.spatial_z")?],
        // MJy/sr per (DN/s), times the pixel's solid angle.
        ujy: num("photometry.conversion_megajanskys")? * num("photometry.pixel_area")? * 1e12,
        version: text("calibration_software_version").ok().map(String::from),
    })
}

fn roman_from(bytes: &[u8], name: String) -> Result<Frame> {
    let f = asdf::File::parse(bytes)?;
    let meta = roman_meta_from_tree(&f.tree, name)?;
    let ((data, nx, ny), (dq, _, _)) = (f.array("roman.data", "float32")?, f.array("roman.dq", "uint32")?);
    let (err, _, _) = f.array("roman.err", "float16")?;
    ensure!(data.len() == dq.len() && err.len() * 2 == data.len(), "planes differ in size");
    let mut image = Image::new(nx, ny, f32::NAN);
    let mut sigma = vec![0f32; nx * ny];
    let rows = image.data.par_chunks_mut(nx).zip(sigma.par_chunks_mut(nx));
    rows.zip(data.par_chunks(nx * 4).zip(dq.par_chunks(nx * 4)).zip(err.par_chunks(nx * 2))).for_each_init(
        Vec::new,
        |half: &mut Vec<f16>, ((o, s), ((d, q), e))| {
            half.clear();
            half.extend(e.as_chunks::<2>().0.iter().map(|b| f16::from_le_bytes(*b)));
            half.convert_to_f32_slice(s);
            for ((o, s), (d, q)) in o.iter_mut().zip(s.iter()).zip(d.as_chunks::<4>().0.iter().zip(q.as_chunks::<4>().0)) {
                if u32::from_le_bytes(*q) & ROMAN_BAD == 0 && *s > 0.0 && s.is_finite() {
                    *o = f32::from_le_bytes(*d);
                }
            }
        },
    );
    Ok(Frame {
        name: meta.name,
        instrument: meta.instrument,
        filter: meta.filter,
        image,
        sigma,
        wcs: meta.wcs,
        mjd_utc: meta.mjd_utc,
        exposure: meta.exposure,
        observer: meta.observer,
        fwhm: None,
        ujy: meta.ujy,
        version: meta.version,
    })
}

fn read_asdf_tree(path: &Path) -> Result<std::sync::Arc<asdf::Node>> {
    let mut head = Vec::new();
    std::fs::File::open(path).and_then(|f| f.take(1 << 20).read_to_end(&mut head)).with_context(|| path.display().to_string())?;
    let end = match asdf::tree_end(&head) {
        Ok(end) => end,
        Err(_) => {
            // Fall back to reading a larger header if a file's YAML tree exceeds 1 MiB.
            head.clear();
            std::fs::File::open(path).and_then(|f| f.take(8 << 20).read_to_end(&mut head)).with_context(|| path.display().to_string())?;
            asdf::tree_end(&head).with_context(|| path.display().to_string())?
        }
    };
    asdf::parse_yaml(std::str::from_utf8(&head[..end])?).with_context(|| path.display().to_string())
}

/// Header metadata and WCS of a Roman image, without unpacking pixel arrays.
pub fn roman_meta(path: &Path) -> Result<RomanMeta> {
    let tree = read_asdf_tree(path)?;
    roman_meta_from_tree(&tree, file_name(path)).with_context(|| path.display().to_string())
}

/// Only the WCS of a Roman image, from the start of the file.
pub fn roman_wcs(path: &Path) -> Result<Wcs> {
    let tree = read_asdf_tree(path)?;
    Ok(Wcs::Gwcs(asdf::gwcs(tree.at("roman.meta.wcs")?)?))
}

/// Approximate width in pixels of a star in a Roman image: the diffraction limit of a 2.36 m aperture broadened by
/// the pixel. Used only to weight the source finder.
pub fn roman_fwhm(filter: &str) -> f64 {
    let um = filter.trim_start_matches(|c: char| !c.is_ascii_digit()).parse::<f64>().unwrap_or(146.0) / 100.0;
    let airy = 1.029 * um * 1e-6 / 2.36 * 206264.8 / 0.11;
    airy.hypot(0.9)
}

/// A ZTF science image: data numbers with the sky left in, and an AB zero point.
pub fn ztf(path: &Path) -> Result<Frame> {
    let (h, mut image) = fits::read(path)?;
    let f = |k: &str| h.f64(k).with_context(|| format!("no {k} in {}", path.display()));
    let (gain, noise, limit) = (f("GAIN")?, f("READNOI")?, f("SATURATE")? as f32 * 0.9);
    let floor = ((noise / gain).powi(2)) as f32;
    let mut sigma = vec![0f32; image.data.len()];
    image.data.par_iter_mut().zip(&mut sigma).for_each(|(d, s)| {
        if !(*d < limit && *d > 0.0) {
            *d = f32::NAN;
        }
        *s = (floor + d.max(0.0) / gain as f32).sqrt();
    });
    let (start, exposure) = (f("OBSMJD")?, f("EXPTIME")?);
    let mjd_utc = start + exposure / 2.0 / 86400.0;
    Ok(Frame {
        name: file_name(path),
        instrument: "ZTF".into(),
        filter: h.get("FILTER").unwrap_or("").to_string(),
        image,
        sigma,
        wcs: Wcs::Tan(Tan::from_header(&h)?),
        mjd_utc,
        exposure,
        observer: time::earth(time::tt(mjd_utc)),
        fwhm: h.f64("SEEING"),
        ujy: 10f64.powf(-0.4 * (f("MAGZP")? - 23.9)),
        version: h.get("PIPEVER").or(h.get("VERSION")).map(String::from),
    })
}

/// A ZTF reference image, with its WCS and microjansky per unit.
pub fn ztf_reference(path: &Path) -> Result<(Image, Tan, f64, f64)> {
    let (h, mut image) = fits::read(path)?;
    let f = |k: &str| h.f64(k).with_context(|| format!("no {k} in {}", path.display()));
    let limit = f("SATURATE")? as f32 * 0.9;
    image.data.par_iter_mut().for_each(|d| {
        if !(*d < limit) {
            *d = f32::NAN
        }
    });
    Ok((image, Tan::from_header(&h)?, 10f64.powf(-0.4 * (f("MAGZP")? - 23.9)), f("MEDFWHM")?))
}
