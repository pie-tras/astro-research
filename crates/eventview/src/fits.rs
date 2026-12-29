//! The little of FITS that is needed to map uncompressed float images.

use crate::image::Image;
use anyhow::{Context, Result, bail, ensure};
use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

const BLOCK: usize = 2880;

pub struct Header {
    cards: HashMap<String, String>,
    data_start: u64,
}

impl Header {
    fn read(file: &mut File) -> Result<Option<Header>> {
        let mut cards = HashMap::new();
        let mut block = [0u8; BLOCK];
        for n in 0.. {
            if let Err(e) = file.read_exact(&mut block) {
                // The file ends after the last extension.
                if n == 0 && e.kind() == std::io::ErrorKind::UnexpectedEof {
                    return Ok(None);
                }
                return Err(e).context("the FITS header is cut short");
            }
            ensure!(n > 0 || block.starts_with(b"SIMPLE  ") || block.starts_with(b"XTENSION"), "not a FITS file");
            ensure!(n < 10_000, "the FITS header has no end");
            for card in block.as_chunks::<80>().0 {
                let name = String::from_utf8_lossy(&card[..8]).trim_end().to_string();
                if name == "END" {
                    return Ok(Some(Header { cards, data_start: file.stream_position()? }));
                }
                if &card[8..10] == b"= " {
                    cards.insert(name, value(&String::from_utf8_lossy(&card[10..])));
                }
            }
        }
        unreachable!()
    }

    pub fn number(&self, key: &str) -> Option<f64> {
        // Fortran writes exponents with a D.
        self.cards.get(key)?.replace(['D', 'd'], "E").parse().ok()
    }

    fn integer(&self, key: &str) -> Option<i64> {
        self.cards.get(key)?.parse().ok()
    }

    fn axes(&self) -> Result<Vec<usize>> {
        let n = self.integer("NAXIS").context("NAXIS is missing")?;
        ensure!((0..=999).contains(&n), "bad NAXIS");
        (1..=n)
            .map(|i| self.integer(&format!("NAXIS{i}")).and_then(|v| usize::try_from(v).ok()).with_context(|| format!("bad NAXIS{i}")))
            .collect()
    }

    fn data_bytes(&self) -> Result<u64> {
        let axes = self.axes()?;
        if axes.is_empty() {
            return Ok(0);
        }
        let size = |key, default| self.integer(key).map_or(Some(default), |v| u64::try_from(v).ok());
        let elements = axes.iter().try_fold(1u64, |a, &n| a.checked_mul(n as u64));
        let bytes = (|| {
            let per_element = self.integer("BITPIX")?.unsigned_abs() / 8;
            elements?.checked_add(size("PCOUNT", 0)?)?.checked_mul(size("GCOUNT", 1)?)?.checked_mul(per_element)
        })();
        bytes.context("bad data size in the FITS header")
    }

    /// Pixel scale and sky directions from the CD matrix, or from PC and CDELT.
    pub fn sky_frame(&self) -> Option<crate::model::SkyFrame> {
        let has_cd = self.cards.contains_key("CD1_1");
        let m = |i: usize, j: usize| {
            if has_cd {
                Some(self.number(&format!("CD{i}_{j}")).unwrap_or(0.0))
            } else {
                let pc = self.number(&format!("PC{i}_{j}")).unwrap_or(if i == j { 1.0 } else { 0.0 });
                Some(pc * self.number(&format!("CDELT{i}"))?)
            }
        };
        let (a, b, c, d) = (m(1, 1)?, m(1, 2)?, m(2, 1)?, m(2, 2)?);
        let det = a * d - b * c;
        let unit = |x: f64, y: f64| {
            let n = x.hypot(y);
            [x / n, y / n]
        };
        // Columns of the inverse matrix, which turns sky offsets into pixel offsets.
        let s = det.signum();
        (det != 0.0 && det.is_finite()).then(|| crate::model::SkyFrame {
            arcsec_per_pixel: det.abs().sqrt() * 3600.0,
            east: unit(d * s, -c * s),
            north: unit(-b * s, a * s),
        })
    }
}

fn value(field: &str) -> String {
    let field = field.trim_start();
    match field.strip_prefix('\'') {
        // Quotes inside a string are doubled.
        Some(rest) => {
            let mut out = String::new();
            let mut chars = rest.chars().peekable();
            while let Some(c) = chars.next() {
                if c == '\'' && chars.next_if_eq(&'\'').is_none() {
                    break;
                }
                out.push(c);
            }
            out.trim_end().to_string()
        }
        None => field.split('/').next().unwrap_or("").trim().to_string(),
    }
}

/// Finds the image extension called `name`, or the first image if `name` is empty.
pub fn find(path: &Path, name: &str) -> Result<(File, Header)> {
    let mut file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    while let Some(h) = Header::read(&mut file).with_context(|| format!("cannot read {}", path.display()))? {
        let bytes = h.data_bytes()?;
        let wanted = match name {
            "" => bytes > 0 && h.cards.get("XTENSION").is_none_or(|x| x == "IMAGE"),
            _ => h.cards.get("EXTNAME").is_some_and(|n| n == name),
        };
        if wanted {
            return Ok((file, h));
        }
        let next = bytes.checked_next_multiple_of(BLOCK as u64).and_then(|b| b.checked_add(h.data_start));
        file.seek(SeekFrom::Start(next.context("bad data size in the FITS header")?))?;
    }
    bail!("{} has no image {name}", path.display())
}

/// Maps one plane of an image, placed by its X0 and Y0 keywords (or the OFFSETS extension when PERPLANE=T).
pub fn open(path: &Path, name: &str, plane: usize) -> Result<Image> {
    let (file, h) = find(path, name)?;
    let (width, height, planes) = match h.axes()?[..] {
        [w, h] => (w, h, 1),
        [w, h, n] => (w, h, n),
        _ => bail!("the image does not have two or three axes"),
    };
    ensure!(h.integer("BITPIX") == Some(-32), "only 32-bit float images can be shown");
    let plain = h.number("BSCALE").unwrap_or(1.0) == 1.0 && h.number("BZERO").unwrap_or(0.0) == 0.0;
    ensure!(plain, "scaled images cannot be shown");
    ensure!(plane < planes, "plane {plane} is missing, the image has {planes}");
    let skip = width.checked_mul(height).and_then(|n| n.checked_mul(4 * plane)).and_then(|n| n.checked_add(h.data_start as usize));
    let mut image = Image::from_file(&file, skip.context("image size overflows")?, width, height, true)?;
    if h.cards.get("PERPLANE").is_some_and(|v| v == "T")
        && let Ok((x0, y0)) = plane_offset(path, plane)
    {
        image.x0 = x0;
        image.y0 = y0;
    } else {
        image.x0 = h.number("X0").unwrap_or(0.0) as i64;
        image.y0 = h.number("Y0").unwrap_or(0.0) as i64;
    }
    Ok(image)
}

fn plane_offset(path: &Path, plane: usize) -> Result<(i64, i64)> {
    let (mut file, h) = find(path, "OFFSETS")?;
    ensure!(h.integer("BITPIX") == Some(-32), "OFFSETS is not float32");
    let [cols, rows] = h.axes()?[..] else { bail!("OFFSETS is not 2-D") };
    ensure!(cols == 2 && plane < rows, "OFFSETS has no entry for plane {plane}");
    file.seek(SeekFrom::Start(h.data_start + (plane * 8) as u64))?;
    let mut buf = [0u8; 8];
    file.read_exact(&mut buf)?;
    let x0 = f32::from_be_bytes(buf[0..4].try_into().unwrap()).round() as i64;
    let y0 = f32::from_be_bytes(buf[4..8].try_into().unwrap()).round() as i64;
    Ok((x0, y0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn card(out: &mut Vec<u8>, key: &str, value: &str) {
        let v = if value.starts_with('\'') { format!("{key:<8}= {value}") } else { format!("{key:<8}= {value:>20}") };
        out.extend(format!("{v:<80.80}").bytes());
    }

    fn hdu(out: &mut Vec<u8>, name: Option<&str>, shape: &[usize], data: &[f32], cards: &[(&str, &str)]) {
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
        for &(k, v) in cards {
            card(out, k, v);
        }
        out.extend(format!("{:<80}", "END").bytes());
        out.resize(start + (out.len() - start).next_multiple_of(BLOCK), b' ');
        for v in data {
            out.extend_from_slice(&v.to_be_bytes());
        }
        out.resize(start + (out.len() - start).next_multiple_of(BLOCK), 0);
    }

    #[test]
    fn reads_per_plane_offsets_when_present() {
        let path = std::env::temp_dir().join(format!("eventview-perplane-{}.fits", std::process::id()));
        let mut bytes = Vec::new();
        hdu(&mut bytes, None, &[], &[], &[]);
        hdu(&mut bytes, Some("DIFF"), &[4, 4, 2], &[1.0; 32], &[("X0", "10"), ("Y0", "20"), ("PERPLANE", "T")]);
        hdu(&mut bytes, Some("OFFSETS"), &[2, 2], &[100.0, 200.0, 350.0, 425.0], &[]);
        File::create(&path).unwrap().write_all(&bytes).unwrap();
        let p0 = open(&path, "DIFF", 0).unwrap();
        let p1 = open(&path, "DIFF", 1).unwrap();
        std::fs::remove_file(&path).unwrap();
        assert_eq!((p0.x0, p0.y0), (100, 200));
        assert_eq!((p1.x0, p1.y0), (350, 425));
    }
}
