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

/// Stricter Roman WFI pixel DQ bitmask extending [`ROMAN_BAD`] with:
/// - `DROPOUT` (`1 << 3`, `0x8`): data lost in transmission
/// - `AD_FLOOR` (`1 << 6`, `0x40`): below A/D floor
/// - `OUTLIER` (`1 << 7`, `0x80`): detected as outlier in coadded image
/// - `UNRELIABLE_ERROR` (`1 << 8`, `0x100`): uncertainty exceeds quoted error
/// - `NONLINEAR` (`1 << 16`, `0x1_0000`): pixel highly nonlinear
/// - `NO_FLAT_FIELD` (`1 << 18`, `0x4_0000`): flat field cannot be measured
/// - `NO_GAIN_VALUE` (`1 << 19`, `0x8_0000`): gain cannot be measured
/// - `NO_SAT_CHECK` (`1 << 21`, `0x20_0000`): saturation check not available
/// - `UNRELIABLE_SLOPE` (`1 << 24`, `0x100_0000`): slope variance large (noisy pixel)
/// - `REFERENCE_PIXEL` (`1 << 31`, `0x8000_0000`): pixel is a reference pixel
pub const ROMAN_BAD_STRICT: u32 = ROMAN_BAD
    | (1 << 3)
    | (1 << 6)
    | (1 << 7)
    | (1 << 8)
    | (1 << 16)
    | (1 << 18)
    | (1 << 19)
    | (1 << 21)
    | (1 << 24)
    | (1 << 31);

/// Maximum bytes scanned for an ASDF YAML header before giving up on a non-ASDF/corrupt file.
const MAX_ASDF_HEADER: usize = 64 << 20;
const ASDF_HEADER_CHUNK: usize = 1 << 20;

/// Ratio of the actual pixel solid angle at `(x, y)` to the nominal solid angle `nominal_sr`.
/// Returns `1.0` when either `nominal_sr` or the computed pixel area is not positive and finite.
pub fn pixel_area_scale(wcs: &Wcs, x: f64, y: f64, nominal_sr: f64) -> f64 {
    if !(nominal_sr > 0.0 && nominal_sr.is_finite()) {
        return 1.0;
    }
    let area = wcs.pixel_area_sr(x, y);
    if area > 0.0 && area.is_finite() { area / nominal_sr } else { 1.0 }
}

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
    let mjd_utc = (iso("exposure.start_time")? + iso("exposure.end_time")?) / 2.0;
    let mut observer = [num("ephemeris.spatial_x")?, num("ephemeris.spatial_y")?, num("ephemeris.spatial_z")?];
    // The position is for `ephemeris.time`, up to minutes from the middle of the exposure. At 30 km/s that moves a body at 40 au by
    // up to 0.1 arcsec.
    if let (Ok(at), Ok(vx), Ok(vy), Ok(vz)) = (num("ephemeris.time"), num("ephemeris.velocity_x"), num("ephemeris.velocity_y"), num("ephemeris.velocity_z")) {
        let late = (mjd_utc - at) * 86400.0;
        ensure!(late.abs() < 86400.0, "telescope position is for MJD {at}, the image for {mjd_utc}");
        for (p, v) in observer.iter_mut().zip([vx, vy, vz]) {
            *p += late * v;
        }
    }
    Ok(RomanMeta {
        name,
        instrument: text("instrument.detector").map(|d| format!("Roman {d}"))?,
        filter: text("instrument.optical_element")?.to_string(),
        nx,
        ny,
        wcs: Wcs::Gwcs(asdf::gwcs(m.at("wcs")?)?),
        mjd_utc,
        exposure: num("exposure.exposure_time")?,
        observer,
        // MJy/sr per (DN/s), times the pixel's solid angle.
        ujy: num("photometry.conversion_megajanskys")? * num("photometry.pixel_area")? * 1e12,
        version: text("calibration_software_version").ok().map(String::from),
    })
}

fn roman_from(bytes: &[u8], name: String) -> Result<Frame> {
    let f = asdf::File::parse(bytes)?;
    let meta = roman_meta_from_tree(&f.tree, name)?;
    let (data, nx, ny) = f.array("roman.data", "float32")?;
    let (dq, qnx, qny) = f.array("roman.dq", "uint32")?;
    let err_dt = f.tree.at("roman.err.datatype")?.str()?;
    let (err, enx, eny, err_is_f32) = match err_dt {
        "float16" => {
            let (e, x, y) = f.array("roman.err", "float16")?;
            (e, x, y, false)
        }
        "float32" => {
            let (e, x, y) = f.array("roman.err", "float32")?;
            (e, x, y, true)
        }
        other => anyhow::bail!("roman.err has unsupported datatype {other}"),
    };
    ensure!(
        nx == meta.nx && ny == meta.ny && qnx == nx && qny == ny && enx == nx && eny == ny,
        "planes differ in shape: data=({nx},{ny}), dq=({qnx},{qny}), err=({enx},{eny}), meta=({},{})",
        meta.nx,
        meta.ny
    );
    let mut image = Image::new(nx, ny, f32::NAN);
    let mut sigma = vec![0f32; nx * ny];
    let err_row_bytes = nx * if err_is_f32 { 4 } else { 2 };
    let rows = image.data.par_chunks_mut(nx).zip(sigma.par_chunks_mut(nx));
    rows.zip(data.par_chunks(nx * 4).zip(dq.par_chunks(nx * 4)).zip(err.par_chunks(err_row_bytes))).for_each_init(
        Vec::new,
        |half: &mut Vec<f16>, ((o, s), ((d, q), e))| {
            if err_is_f32 {
                for (dst, eb) in s.iter_mut().zip(e.as_chunks::<4>().0) {
                    *dst = f32::from_le_bytes(*eb);
                }
            } else {
                half.clear();
                half.extend(e.as_chunks::<2>().0.iter().map(|b| f16::from_le_bytes(*b)));
                half.convert_to_f32_slice(s);
            }
            for ((o, s), (d, q)) in o.iter_mut().zip(s.iter_mut()).zip(d.as_chunks::<4>().0.iter().zip(q.as_chunks::<4>().0)) {
                let dv = f32::from_le_bytes(*d);
                let sv = *s;
                if u32::from_le_bytes(*q) & ROMAN_BAD == 0 && sv > 0.0 && sv.is_finite() && dv.is_finite() {
                    *o = dv;
                    *s = sv;
                } else {
                    *o = f32::NAN;
                    *s = 0.0;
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
    let mut file = std::fs::File::open(path).with_context(|| path.display().to_string())?;
    let mut head = Vec::new();
    let mut chunk = vec![0u8; ASDF_HEADER_CHUNK];
    let end = loop {
        let prev_len = head.len();
        let remaining = MAX_ASDF_HEADER.saturating_sub(prev_len);
        ensure!(remaining > 0, "ASDF YAML header in {} exceeds {} MiB", path.display(), MAX_ASDF_HEADER >> 20);
        let to_read = chunk.len().min(remaining);
        let n = file.read(&mut chunk[..to_read]).with_context(|| path.display().to_string())?;
        if n == 0 {
            anyhow::bail!("no binary blocks in ASDF file {}", path.display());
        }
        head.extend_from_slice(&chunk[..n]);
        if prev_len == 0 {
            ensure!(head.starts_with(b"#ASDF"), "not an ASDF file: {}", path.display());
        }
        let search_from = prev_len.saturating_sub(asdf::MAGIC.len() - 1);
        if let Some(rel) = head[search_from..].windows(asdf::MAGIC.len()).position(|w| w == asdf::MAGIC) {
            break search_from + rel;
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

#[cfg(test)]
mod tests {
    use super::*;

    fn push_block(out: &mut Vec<u8>, payload: &[u8]) {
        out.extend_from_slice(asdf::MAGIC);
        out.extend_from_slice(&48u16.to_be_bytes());
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(b"\0\0\0\0");
        let len = payload.len() as u64;
        out.extend_from_slice(&len.to_be_bytes());
        out.extend_from_slice(&len.to_be_bytes());
        out.extend_from_slice(&len.to_be_bytes());
        out.extend_from_slice(&[0u8; 16]);
        out.extend_from_slice(payload);
    }

    #[test]
    fn telescope_position_is_moved_to_mid_exposure() {
        // Header values of r0108301001001001001_0001_wfi01_f146 (program 1083). Against JPL Horizons the
        // position is 1,674 km off as given and 116 km off once moved.
        let yaml = |ephemeris: &str| {
            format!(
                "#ASDF 1.0.0\n%YAML 1.1\n---\nroman:\n  data:\n    shape: [2, 2]\n  meta:\n    instrument: {{detector: WFI01, optical_element: F146}}\n    \
                 exposure: {{start_time: '2026-09-30T16:20:28.491', end_time: '2026-09-30T16:25:25.763', exposure_time: 294.1}}\n    \
                 ephemeris: {{ephemeris_reference_frame: ICRS/BCRS, spatial_x: 149785854.98, spatial_y: 16112233.51, spatial_z: 6786006.56{ephemeris}}}\n    \
                 photometry: {{conversion_megajanskys: 1.0, pixel_area: 1.0e-12}}\n    wcs:\n      steps:\n        - transform: \
                 !<tag:stsci.edu:asdf/transform/affine-1.3.0>\n            matrix: [[1.0e-5, 0.0], [0.0, 1.0e-5]]\n            translation: [10.0, -20.0]\n...\n"
            )
        };
        let observer = |ephemeris: &str| {
            let mut file = yaml(ephemeris).into_bytes();
            push_block(&mut file, &[0; 4]);
            roman_meta_from_tree(&asdf::File::parse(&file).unwrap().tree, "test".into()).unwrap().observer
        };
        let old = observer("");
        assert_eq!(old, [149785854.98, 16112233.51, 6786006.56]);
        let new = observer(", time: 61313.68194444444, velocity_x: -4.013860983646355, velocity_y: 27.080957826620086, velocity_z: 11.765610993373077");
        // 57.127 s later.
        for (k, v) in [-4.013860983646355, 27.080957826620086, 11.765610993373077].into_iter().enumerate() {
            assert!((new[k] - old[k] - 57.127 * v).abs() < 0.1, "{k}: {} km", new[k] - old[k]);
        }
    }

    #[test]
    fn roman_supports_float32_err_and_zeros_masked_sigma() {
        let yaml = r#"#ASDF 1.0.0
%YAML 1.1
---
roman:
  meta:
    instrument:
      detector: WFI01
      optical_element: F146
    exposure:
      start_time: '2026-11-29T12:00:00Z'
      end_time: '2026-11-29T12:01:00Z'
      exposure_time: 60.0
    ephemeris:
      ephemeris_reference_frame: ICRS/BCRS
      spatial_x: 0.0
      spatial_y: 0.0
      spatial_z: 0.0
    photometry:
      conversion_megajanskys: 1.0
      pixel_area: 1.0e-12
    wcs:
      steps:
        - transform: !<tag:stsci.edu:asdf/transform/affine-1.3.0>
            matrix: [[1.0e-5, 0.0], [0.0, 1.0e-5]]
            translation: [10.0, -20.0]
  data:
    source: 0
    datatype: float32
    byteorder: little
    shape: [2, 2]
  dq:
    source: 1
    datatype: uint32
    byteorder: little
    shape: [2, 2]
  err:
    source: 2
    datatype: float32
    byteorder: little
    shape: [2, 2]
...
"#;
        let data: [f32; 4] = [10.0, f32::INFINITY, 30.0, 40.0];
        let dq: [u32; 4] = [0, 0, ROMAN_BAD & 1, 0];
        let err: [f32; 4] = [1.5, 2.0, 3.0, -1.0];

        let mut bytes = yaml.as_bytes().to_vec();
        push_block(&mut bytes, &data.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>());
        push_block(&mut bytes, &dq.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>());
        push_block(&mut bytes, &err.iter().flat_map(|v| v.to_le_bytes()).collect::<Vec<_>>());

        let frame = roman_from(&bytes, "test.asdf".into()).unwrap();
        assert_eq!(frame.image.data[0], 10.0);
        assert_eq!(frame.sigma[0], 1.5);
        // Inf data, bad DQ, and negative sigma are all masked with sigma == 0.0.
        for idx in [1, 2, 3] {
            assert!(frame.image.data[idx].is_nan(), "idx={idx} should be NaN");
            assert_eq!(frame.sigma[idx], 0.0, "idx={idx} sigma should be 0.0");
        }
    }

    #[test]
    fn roman_bad_strict_is_superset_of_roman_bad() {
        assert_eq!(ROMAN_BAD_STRICT & ROMAN_BAD, ROMAN_BAD);
        assert_ne!(ROMAN_BAD_STRICT, ROMAN_BAD);
    }
}
