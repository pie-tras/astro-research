//! Read simple FITS images and write uncompressed float32 ones.

use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use std::io::Write;
use std::path::Path;

#[derive(Debug, Clone, Default)]
pub struct Header(pub Vec<(String, String)>);

impl Header {
    pub fn get(&self, key: &str) -> Option<&str> {
        self.0.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }
    pub fn f64(&self, key: &str) -> Option<f64> {
        self.get(key)?.replace('D', "E").parse().ok()
    }
    /// Header and the offset of the data after it.
    pub fn parse(b: &[u8]) -> Result<(Header, usize)> {
        let mut cards = Vec::new();
        for (i, c) in b.as_chunks::<80>().0.iter().enumerate() {
            let c = std::str::from_utf8(c).context("not a FITS header")?;
            if i == 0 {
                ensure!(c.starts_with("SIMPLE") || c.starts_with("XTENSION"), "not a FITS file");
            }
            let key = c[..8].trim_end();
            if key == "END" {
                return Ok((Header(cards), ((i + 1) * 80).next_multiple_of(2880)));
            }
            if c.as_bytes()[8] != b'=' {
                continue;
            }
            let v = c[10..].trim_start();
            let v = match v.strip_prefix('\'') {
                Some(s) => s.split('\'').next().unwrap_or(""),
                None => v.split('/').next().unwrap_or(""),
            };
            cards.push((key.to_string(), v.trim().to_string()));
        }
        anyhow::bail!("FITS header has no END card")
    }
}

/// A 2-D image, row-major, with NaN where there is no good value.
#[derive(Debug, Clone)]
pub struct Image {
    pub nx: usize,
    pub ny: usize,
    pub data: Vec<f32>,
}

impl Image {
    pub fn new(nx: usize, ny: usize, value: f32) -> Image {
        Image { nx, ny, data: vec![value; nx * ny] }
    }
}

/// The image in the primary HDU.
pub fn read(path: &Path) -> Result<(Header, Image)> {
    let b = std::fs::read(path).with_context(|| path.display().to_string())?;
    let (h, at) = Header::parse(&b).with_context(|| path.display().to_string())?;
    let n = |k: &str| h.f64(k).with_context(|| format!("no {k} in {}", path.display()));
    ensure!(n("NAXIS")? == 2.0, "{}: the primary HDU is not a 2-D image", path.display());
    let (nx, ny, bits) = (n("NAXIS1")? as usize, n("NAXIS2")? as usize, n("BITPIX")? as i32);
    let (scale, zero) = (h.f64("BSCALE").unwrap_or(1.0), h.f64("BZERO").unwrap_or(0.0));
    let blank = h.f64("BLANK").filter(|_| bits > 0);
    let width = bits.unsigned_abs() as usize / 8;
    let size = nx.checked_mul(ny).and_then(|v| v.checked_mul(width)).context("bad image size")?;
    let raw = b.get(at..).and_then(|d| d.get(..size)).with_context(|| format!("{} is cut short", path.display()))?;
    let mut data = vec![0f32; nx * ny];
    let conv = |f: &(dyn Fn(&[u8]) -> f64 + Sync), out: &mut [f32]| {
        out.par_chunks_mut(nx).zip(raw.par_chunks(nx * width)).for_each(|(o, r)| {
            for (o, r) in o.iter_mut().zip(r.chunks_exact(width)) {
                let v = f(r);
                *o = if blank == Some(v) { f32::NAN } else { (v * scale + zero) as f32 };
            }
        })
    };
    match bits {
        -32 if scale == 1.0 && zero == 0.0 => data
            .par_chunks_mut(nx)
            .zip(raw.par_chunks(nx * 4))
            .for_each(|(o, r)| o.iter_mut().zip(r.as_chunks::<4>().0).for_each(|(o, r)| *o = f32::from_be_bytes(*r))),
        -32 => conv(&|r| f32::from_be_bytes(r.try_into().unwrap()) as f64, &mut data),
        -64 => conv(&|r| f64::from_be_bytes(r.try_into().unwrap()), &mut data),
        16 => conv(&|r| i16::from_be_bytes(r.try_into().unwrap()) as f64, &mut data),
        32 => conv(&|r| i32::from_be_bytes(r.try_into().unwrap()) as f64, &mut data),
        _ => anyhow::bail!("BITPIX {bits} is not supported"),
    }
    Ok((h, Image { nx, ny, data }))
}

fn card(out: &mut Vec<u8>, key: &str, value: &str) {
    // Strings start in column 11; everything else is right-aligned to column 30.
    let v = if value.starts_with('\'') { format!("{key:<8}= {value}") } else { format!("{key:<8}= {value:>20}") };
    out.extend(format!("{v:<80.80}").bytes());
}

fn pad(out: &mut Vec<u8>, start: usize, fill: u8) {
    out.resize(start + (out.len() - start).next_multiple_of(2880), fill);
}

/// Append one FITS header padded to a 2880-byte block. `shape` is in FITS order (NAXIS1 first) and may be empty.
pub fn hdu_header(out: &mut Vec<u8>, name: Option<&str>, shape: &[usize], cards: &[(String, String)]) {
    let start = out.len();
    if start == 0 {
        card(out, "SIMPLE", "T");
    } else {
        card(out, "XTENSION", "'IMAGE   '");
    }
    card(out, "BITPIX", "-32");
    card(out, "NAXIS", &shape.len().to_string());
    for (i, n) in shape.iter().enumerate() {
        card(out, &format!("NAXIS{}", i + 1), &n.to_string());
    }
    if start == 0 {
        card(out, "EXTEND", "T");
    } else {
        card(out, "PCOUNT", "0");
        card(out, "GCOUNT", "1");
    }
    if let Some(n) = name {
        card(out, "EXTNAME", &format!("'{n:<8}'"));
    }
    for (k, v) in cards {
        card(out, k, v);
    }
    out.extend(format!("{:<80}", "END").bytes());
    pad(out, start, b' ');
}

/// Convert float32 values to big-endian FITS bytes.
pub fn be_bytes(data: &[f32], out: &mut Vec<u8>) {
    let at = out.len();
    out.resize(at + data.len() * 4, 0);
    if data.len() >= 1 << 16 {
        out[at..].par_chunks_mut(1 << 18).zip(data.par_chunks(1 << 16)).for_each(|(o, d)| {
            o.as_chunks_mut::<4>().0.iter_mut().zip(d).for_each(|(o, v)| *o = v.to_be_bytes());
        });
    } else {
        out[at..].as_chunks_mut::<4>().0.iter_mut().zip(data).for_each(|(o, v)| *o = v.to_be_bytes());
    }
}

/// Append one HDU. `shape` is in FITS order (NAXIS1 first) and may be empty.
pub fn hdu(out: &mut Vec<u8>, name: Option<&str>, shape: &[usize], data: &[f32], cards: &[(String, String)]) {
    let start = out.len();
    hdu_header(out, name, shape, cards);
    be_bytes(data, out);
    pad(out, start, 0);
}

pub fn write(path: &Path, bytes: &[u8]) -> Result<()> {
    std::fs::File::create(path).and_then(|mut f| f.write_all(bytes)).with_context(|| path.display().to_string())
}
