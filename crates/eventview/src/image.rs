//! Frames, read by region so that a full Roman detector opens as fast as a cutout.

use anyhow::{Context, Result, ensure};
use memmap2::Mmap;
use rayon::prelude::*;

pub struct Image {
    pub width: usize,
    pub height: usize,
    /// Position of the first pixel in the reference frame, for cutouts.
    pub x0: i64,
    pub y0: i64,
    pixels: Pixels,
}

enum Pixels {
    Memory(Vec<f32>),
    /// Uncompressed 32-bit floats somewhere in a file.
    Mapped { map: Mmap, offset: usize, big_endian: bool },
}

impl Image {
    pub fn from_vec(width: usize, height: usize, data: Vec<f32>) -> Result<Self> {
        ensure!(width > 0 && height > 0 && data.len() == width * height, "image size does not match its data");
        Ok(Self { width, height, x0: 0, y0: 0, pixels: Pixels::Memory(data) })
    }

    /// Maps `width * height` floats that start `offset` bytes into `file`.
    pub fn from_file(file: &std::fs::File, offset: usize, width: usize, height: usize, big_endian: bool) -> Result<Self> {
        // SAFETY: the map is read-only. As with any mapped file, another process that truncates
        // it while it is open would crash the viewer.
        let map = unsafe { Mmap::map(file)? };
        let bytes = width.checked_mul(height).and_then(|n| n.checked_mul(4)).and_then(|n| n.checked_add(offset));
        let end = bytes.context("image size overflows")?;
        ensure!(width > 0 && height > 0 && end <= map.len(), "file is shorter than its image");
        Ok(Self { width, height, x0: 0, y0: 0, pixels: Pixels::Mapped { map, offset, big_endian } })
    }

    /// Bytes held in memory, not counting mapped files.
    pub fn resident_bytes(&self) -> usize {
        match &self.pixels {
            Pixels::Memory(v) => v.len() * 4,
            Pixels::Mapped { .. } => 0,
        }
    }

    /// True if pixels are backed by a memory-mapped file.
    pub fn is_mapped(&self) -> bool {
        matches!(self.pixels, Pixels::Mapped { .. })
    }

    /// Size of the memory mapping in bytes, or 0 for heap-allocated images.
    pub fn mapped_bytes(&self) -> usize {
        match &self.pixels {
            Pixels::Memory(_) => 0,
            Pixels::Mapped { map, .. } => map.len(),
        }
    }

    /// Copies part of row `y`, starting at column `x`. The range must be inside the image.
    pub fn read_row(&self, x: usize, y: usize, out: &mut [f32]) {
        assert!(x + out.len() <= self.width && y < self.height);
        let start = y * self.width + x;
        match &self.pixels {
            Pixels::Memory(v) => out.copy_from_slice(&v[start..start + out.len()]),
            Pixels::Mapped { map, offset, big_endian } => {
                let bytes = &map[offset + start * 4..][..out.len() * 4];
                for (o, b) in out.iter_mut().zip(bytes.as_chunks::<4>().0) {
                    *o = if *big_endian { f32::from_be_bytes(*b) } else { f32::from_le_bytes(*b) };
                }
            }
        }
    }

    pub fn pixel(&self, x: i64, y: i64) -> Option<f32> {
        if x < 0 || y < 0 || x >= self.width as i64 || y >= self.height as i64 {
            return None;
        }
        let mut v = [0.0];
        self.read_row(x as usize, y as usize, &mut v);
        Some(v[0])
    }

    /// Reads a rectangle, clipped to the image. Returns its actual width, height and pixels.
    pub fn read_rect(&self, x: usize, y: usize, w: usize, h: usize) -> (usize, usize, Vec<f32>) {
        let w = w.min(self.width.saturating_sub(x));
        let h = h.min(self.height.saturating_sub(y));
        let mut out = vec![0.0; w * h];
        if w > 0 {
            for (i, row) in out.chunks_exact_mut(w).enumerate() {
                self.read_row(x, y + i, row);
            }
        }
        (w, h, out)
    }

    /// Halves the image by averaging 2 x 2 blocks, ignoring masked (NaN) pixels.
    pub fn half(&self) -> Image {
        let (w, h) = (self.width.div_ceil(2), self.height.div_ceil(2));
        let mut out = vec![0.0f32; w * h];
        out.par_chunks_exact_mut(w).enumerate().for_each_init(
            || (vec![0.0; self.width], vec![0.0; self.width]),
            |(a, b), (y, row)| {
                self.read_row(0, 2 * y, a);
                // An odd last row or column averages with itself.
                self.read_row(0, (2 * y + 1).min(self.height - 1), b);
                for (x, o) in row.iter_mut().enumerate() {
                    let (l, r) = (2 * x, (2 * x + 1).min(self.width - 1));
                    let four = [a[l], a[r], b[l], b[r]];
                    let sum: f32 = four.iter().sum();
                    *o = if sum.is_finite() {
                        sum * 0.25
                    } else {
                        let (s, n) = four.iter().filter(|v| v.is_finite()).fold((0.0, 0.0), |(s, n), v| (s + v, n + 1.0));
                        if n > 0.0 { s / n } else { f32::NAN }
                    };
                }
            },
        );
        Image { width: w, height: h, x0: 0, y0: 0, pixels: Pixels::Memory(out) }
    }

    /// Successively halved copies, until one fits in a single tile.
    pub fn pyramid(&self, tile: usize) -> Vec<Image> {
        let mut levels: Vec<Image> = Vec::new();
        loop {
            let last = levels.last().unwrap_or(self);
            if last.width.max(last.height) <= tile {
                return levels;
            }
            let next = last.half();
            levels.push(next);
        }
    }
}

/// Brightness range to display.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits {
    pub lo: f32,
    pub hi: f32,
}

/// Picks limits from the pixels around an event. `symmetric` centres the range on zero, for
/// difference images.
pub fn auto_limits(pixels: &[f32], symmetric: bool) -> Limits {
    let mut v: Vec<f32> = pixels.iter().copied().filter(|p| p.is_finite()).collect();
    if v.is_empty() {
        return Limits { lo: 0.0, hi: 1.0 };
    }
    v.sort_unstable_by(f32::total_cmp);
    let at = |q: f64| v[((v.len() - 1) as f64 * q).round() as usize];
    let median = at(0.5);
    // Half the central 68% is one standard deviation of the background.
    let sigma = 0.5 * (at(0.84) - at(0.16));
    let (lo, hi) = if symmetric {
        let m = (6.0 * sigma).max(at(0.998).abs()).max(at(0.002).abs());
        (-m, m)
    } else {
        (median - 3.0 * sigma, at(0.998).clamp(median + 8.0 * sigma, median + 60.0 * sigma))
    };
    if hi > lo { Limits { lo, hi } } else { Limits { lo: lo - 0.5, hi: lo + 0.5 } }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn mapped_file_reads_like_memory() {
        let data: Vec<f32> = (0..35).map(|i| i as f32 * 1.5 - 7.0).collect();
        for big_endian in [true, false] {
            let path = std::env::temp_dir().join(format!("eventview-{}-{big_endian}", std::process::id()));
            let mut f = std::fs::File::create(&path).unwrap();
            f.write_all(&[9; 13]).unwrap(); // an unaligned offset
            for v in &data {
                f.write_all(&if big_endian { v.to_be_bytes() } else { v.to_le_bytes() }).unwrap();
            }
            let f = std::fs::File::open(&path).unwrap();
            let mapped = Image::from_file(&f, 13, 7, 5, big_endian).unwrap();
            let memory = Image::from_vec(7, 5, data.clone()).unwrap();
            assert_eq!(mapped.read_rect(2, 1, 100, 3), memory.read_rect(2, 1, 100, 3));
            assert_eq!(mapped.pixel(6, 4), Some(data[34]));
            assert_eq!(mapped.pixel(7, 4), None);
            assert!(Image::from_file(&f, 14, 7, 5, big_endian).is_err());
            std::fs::remove_file(path).unwrap();
        }
    }

    #[test]
    fn half_ignores_masked_pixels_and_handles_odd_sizes() {
        let n = f32::NAN;
        let img = Image::from_vec(3, 3, vec![1.0, 3.0, n, 5.0, n, n, 7.0, 9.0, 4.0]).unwrap();
        let h = img.half();
        assert_eq!((h.width, h.height), (2, 2));
        assert_eq!(h.pixel(0, 0), Some(3.0));
        assert!(h.pixel(1, 0).unwrap().is_nan());
        assert_eq!(h.pixel(0, 1), Some(8.0));
        assert_eq!(h.pixel(1, 1), Some(4.0));
    }

    #[test]
    fn limits_survive_odd_input() {
        assert_eq!(auto_limits(&[f32::NAN], true), Limits { lo: 0.0, hi: 1.0 });
        let flat = auto_limits(&[2.0; 50], false);
        assert!(flat.lo < flat.hi);
        let d = auto_limits(&[-1.0, 0.0, 1.0, 40.0], true);
        assert_eq!(d.lo, -d.hi);
    }
}
