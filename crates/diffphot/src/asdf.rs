//! Just enough ASDF for Roman level 2 files: the YAML tree, lz4/zlib blocks, and the transforms in their WCS.

use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use saphyr_parser::{Event, Parser};
use std::collections::HashMap;
use std::io::Read;
use std::sync::Arc;

#[derive(Debug, Clone)]
pub enum Kind {
    Scalar(String),
    Seq(Vec<Arc<Node>>),
    Map(Vec<(String, Arc<Node>)>),
}

#[derive(Debug, Clone)]
pub struct Node {
    pub tag: String,
    pub kind: Kind,
}

impl Node {
    pub fn get(&self, key: &str) -> Option<&Arc<Node>> {
        match &self.kind {
            Kind::Map(m) => m.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }
    /// Follow a dotted path.
    pub fn at(&self, path: &str) -> Result<&Node> {
        path.split('.').try_fold(self, |n, k| n.get(k).map(|a| &**a)).with_context(|| format!("no {path} in the file"))
    }
    pub fn str(&self) -> Result<&str> {
        match &self.kind {
            Kind::Scalar(s) => Ok(s),
            _ => bail!("expected a scalar"),
        }
    }
    pub fn f64(&self) -> Result<f64> {
        let s = self.str()?;
        s.parse().with_context(|| format!("not a number: {s}"))
    }
    pub fn seq(&self) -> Result<&[Arc<Node>]> {
        match &self.kind {
            Kind::Seq(s) => Ok(s),
            _ => bail!("expected a list"),
        }
    }
    fn numbers(&self, out: &mut Vec<f64>) -> Result<()> {
        match &self.kind {
            Kind::Seq(s) => s.iter().try_for_each(|n| n.numbers(out)),
            _ => {
                out.push(self.f64()?);
                Ok(())
            }
        }
    }
    /// The numbers of an inline `core/ndarray` or a plain nested list.
    fn array(&self) -> Result<Vec<f64>> {
        let mut v = Vec::new();
        self.get("data").map_or(self, |d| d).numbers(&mut v)?;
        Ok(v)
    }
}

pub fn parse_yaml(text: &str) -> Result<Arc<Node>> {
    enum Open {
        Seq(usize, String, Vec<Arc<Node>>),
        Map(usize, String, Vec<(String, Arc<Node>)>, Option<String>),
    }
    let tag = |t: Option<std::borrow::Cow<'_, saphyr_parser::Tag>>| t.map(|t| t.suffix.clone()).unwrap_or_default();
    let mut stack: Vec<Open> = Vec::new();
    let mut anchors: HashMap<usize, Arc<Node>> = HashMap::new();
    for ev in Parser::new_from_str(text) {
        let (ev, _) = ev.map_err(|e| anyhow::anyhow!("bad YAML: {e}"))?;
        let (id, node) = match ev {
            Event::Scalar(s, _, id, t) => (id, Arc::new(Node { tag: tag(t), kind: Kind::Scalar(s.into_owned()) })),
            Event::Alias(id) => (0, anchors.get(&id).context("unknown YAML alias")?.clone()),
            Event::SequenceStart(id, t) => {
                stack.push(Open::Seq(id, tag(t), Vec::new()));
                continue;
            }
            Event::MappingStart(id, t) => {
                stack.push(Open::Map(id, tag(t), Vec::new(), None));
                continue;
            }
            Event::SequenceEnd | Event::MappingEnd => match stack.pop().context("unbalanced YAML")? {
                Open::Seq(id, tag, v) => (id, Arc::new(Node { tag, kind: Kind::Seq(v) })),
                Open::Map(id, tag, v, _) => (id, Arc::new(Node { tag, kind: Kind::Map(v) })),
            },
            _ => continue,
        };
        if id > 0 {
            anchors.insert(id, node.clone());
        }
        match stack.last_mut() {
            None => return Ok(node),
            Some(Open::Seq(_, _, v)) => v.push(node),
            Some(Open::Map(_, _, v, key)) => match key.take() {
                None => {
                    *key = Some(match &node.kind {
                        Kind::Scalar(s) => s.clone(),
                        _ => bail!("YAML key is not a scalar"),
                    })
                }
                Some(k) => v.push((k, node)),
            },
        }
    }
    bail!("empty YAML document")
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Compression {
    None,
    Lz4,
    Zlib,
}

#[derive(Debug, Clone, Copy)]
pub struct Block {
    pub start: usize,
    pub used: usize,
    pub size: usize,
    pub compression: Compression,
    /// Where the next block starts.
    pub end: usize,
}

pub(crate) const MAGIC: &[u8] = b"\xd3BLK";

pub fn tree_end(b: &[u8]) -> Result<usize> {
    ensure!(b.starts_with(b"#ASDF"), "not an ASDF file");
    b.windows(4).position(|w| w == MAGIC).context("no binary blocks in the ASDF file")
}

/// Read the block header at `at`.
pub fn block(b: &[u8], at: usize) -> Result<Block> {
    let h_end = at.checked_add(54).context("ASDF block offset overflow")?;
    let h = b.get(at..h_end).context("ASDF file ends before a needed block")?;
    ensure!(&h[..4] == MAGIC, "no ASDF block at byte {at}");
    let head = u16::from_be_bytes([h[4], h[5]]) as usize;
    ensure!(head >= 48, "ASDF block header too small: {head} < 48");
    let u = |i: usize| -> Result<usize> {
        usize::try_from(u64::from_be_bytes(h[i..i + 8].try_into().unwrap())).context("ASDF block field overflows usize")
    };
    let compression = match &h[10..14] {
        b"lz4\0" => Compression::Lz4,
        b"zlib" => Compression::Zlib,
        b"\0\0\0\0" => Compression::None,
        c => bail!("unsupported ASDF compression {:?}", String::from_utf8_lossy(c)),
    };
    let start = at.checked_add(6).and_then(|v| v.checked_add(head)).context("ASDF block start overflow")?;
    let allocated = u(14)?;
    let used = u(22)?;
    let size = u(30)?;
    ensure!(used <= allocated, "ASDF block used_size ({used}) exceeds allocated_size ({allocated})");
    let _ = start.checked_add(used).context("ASDF block used end overflow")?;
    let end = start.checked_add(allocated).context("bad ASDF block size")?;
    Ok(Block { start, used, size, compression, end })
}

/// The tree and the offsets of as many blocks as the bytes hold.
pub struct File<'a> {
    bytes: &'a [u8],
    pub tree: Arc<Node>,
    blocks: Vec<Block>,
}

fn datatype_width(path: &str, datatype: &str) -> Result<usize> {
    Ok(match datatype {
        "uint8" | "int8" => 1,
        "int16" | "uint16" | "float16" => 2,
        "int32" | "uint32" | "float32" => 4,
        "int64" | "uint64" | "float64" => 8,
        other => bail!("{path}: unsupported datatype {other}"),
    })
}

fn checked_dim(v: f64, label: &str) -> Result<usize> {
    ensure!(v.is_finite() && v >= 0.0 && v.fract() == 0.0 && v <= usize::MAX as f64, "{label}: invalid dimension {v}");
    Ok(v as usize)
}

impl<'a> File<'a> {
    pub fn parse(bytes: &'a [u8]) -> Result<File<'a>> {
        let end = tree_end(bytes)?;
        let tree = parse_yaml(std::str::from_utf8(&bytes[..end])?)?;
        let (mut blocks, mut p) = (Vec::new(), end);
        while p.checked_add(54).is_some_and(|e| e <= bytes.len()) && bytes[p..].starts_with(MAGIC) {
            let b = block(bytes, p)?;
            ensure!(b.end > p, "ASDF block does not advance");
            p = b.end;
            blocks.push(b);
        }
        Ok(File { bytes, tree, blocks })
    }

    /// Bytes and shape `(data, nx, ny)` of a 2-D little-endian array of the given type.
    pub fn array(&self, path: &str, datatype: &str) -> Result<(Vec<u8>, usize, usize)> {
        let n = self.tree.at(path)?;
        ensure!(n.at("datatype")?.str()? == datatype, "{path} is not {datatype}");
        ensure!(n.at("byteorder")?.str()? == "little", "{path} is not little-endian");
        ensure!(n.get("strides").is_none() && n.get("offset").is_none_or(|o| o.f64().is_ok_and(|v| v == 0.0)), "{path} is not contiguous");
        let s = n.at("shape")?.array()?;
        ensure!(s.len() == 2, "{path} is not 2-D");
        let rows = checked_dim(s[0], path)?;
        let cols = checked_dim(s[1], path)?;
        let width = datatype_width(path, datatype)?;
        let expected = rows.checked_mul(cols).and_then(|n| n.checked_mul(width)).with_context(|| format!("{path}: shape overflows"))?;
        let b = self.blocks.get(n.at("source")?.str()?.parse::<usize>()?).with_context(|| format!("{path}: block missing"))?;
        let raw_end = b.start.checked_add(b.used).with_context(|| format!("{path}: block bounds overflow"))?;
        let raw = self.bytes.get(b.start..raw_end).with_context(|| format!("{path}: file is cut short"))?;
        let out = match b.compression {
            Compression::None => raw.to_vec(),
            Compression::Lz4 => unpack_lz4(raw, b.size)?,
            Compression::Zlib => unpack_zlib(raw, b.size)?,
        };
        ensure!(out.len() == expected, "{path}: wrong size (got {}, expected {expected})", out.len());
        Ok((out, cols, rows))
    }
}

/// ASDF zlib block decompression with a hard output limit matching the declared block size.
fn unpack_zlib(raw: &[u8], size: usize) -> Result<Vec<u8>> {
    let mut decoder = flate2::read::ZlibDecoder::new(raw).take((size as u64).saturating_add(1));
    let mut out = Vec::with_capacity(size.min(64 << 20));
    decoder.read_to_end(&mut out).context("bad zlib data")?;
    ensure!(out.len() == size, "zlib data size mismatch: got {}, expected {size}", out.len());
    Ok(out)
}

/// ASDF lz4: chunks of a big-endian length, then a little-endian unpacked size and an lz4 block.
fn unpack_lz4(mut raw: &[u8], size: usize) -> Result<Vec<u8>> {
    let mut out = vec![0u8; size];
    let mut jobs = Vec::new();
    let mut rest = out.as_mut_slice();
    while !raw.is_empty() {
        ensure!(raw.len() >= 8, "bad lz4 chunk");
        let n = u32::from_be_bytes(raw[..4].try_into().unwrap()) as usize;
        let m = u32::from_le_bytes(raw[4..8].try_into().unwrap()) as usize;
        ensure!(n >= 4 && raw.len() >= 4 + n && rest.len() >= m, "bad lz4 chunk");
        let (dst, r) = rest.split_at_mut(m);
        jobs.push((&raw[8..4 + n], dst));
        rest = r;
        raw = &raw[4 + n..];
    }
    ensure!(rest.is_empty(), "lz4 data is too short");
    jobs.into_par_iter().try_for_each(|(src, dst)| {
        let n = lz4_flex::block::decompress_into(src, dst).context("bad lz4 data")?;
        ensure!(n == dst.len(), "bad lz4 data");
        Ok(())
    })?;
    Ok(out)
}

/// Maximum number of coordinate slots handled on the stack during transform evaluation.
pub const SMALL_COORDS_CAP: usize = 8;

/// Stack-allocated coordinate buffer used by [`Tf::try_eval`] to avoid per-node heap allocations.
#[derive(Debug, Clone, Copy)]
pub struct SmallCoords {
    pub data: [f64; SMALL_COORDS_CAP],
    pub len: usize,
}

impl SmallCoords {
    pub fn from_slice(s: &[f64]) -> Result<Self> {
        ensure!(s.len() <= SMALL_COORDS_CAP, "coordinate length {} exceeds SmallCoords capacity {SMALL_COORDS_CAP}", s.len());
        let mut data = [0.0; SMALL_COORDS_CAP];
        data[..s.len()].copy_from_slice(s);
        Ok(Self { data, len: s.len() })
    }

    pub fn as_slice(&self) -> &[f64] {
        &self.data[..self.len]
    }
}

fn parse_interval_pair(n: &Node, key: &str) -> Result<Option<[[f64; 2]; 2]>> {
    let Some(node) = n.get(key).filter(|d| matches!(d.kind, Kind::Seq(_))) else {
        return Ok(None);
    };
    let vals = node.array()?;
    ensure!(vals.len() == 4 && vals.iter().all(|v| v.is_finite()), "polynomial {key} must have 4 finite bounds");
    Ok(Some([[vals[0], vals[1]], [vals[2], vals[3]]]))
}

#[inline]
fn remap_coord(v: f64, domain: [f64; 2], window: [f64; 2]) -> f64 {
    if domain == window {
        v
    } else {
        window[0] + (v - domain[0]) * ((window[1] - window[0]) / (domain[1] - domain[0]))
    }
}

fn parse_poly2_coeffs(node: &Node) -> Result<(Vec<f64>, usize, usize)> {
    let coeffs = node.array()?;
    let (nx, ny) = if let Some(shape_node) = node.get("shape") {
        let s = shape_node.array()?;
        ensure!(s.len() == 2, "polynomial coefficients must be 2-D");
        (checked_dim(s[0], "polynomial")?, checked_dim(s[1], "polynomial")?)
    } else {
        let data = node.get("data").map_or(node, |d| d);
        let rows = data.seq()?;
        ensure!(!rows.is_empty(), "polynomial coefficients are empty");
        let ny = rows[0].seq()?.len();
        ensure!(ny > 0, "polynomial coefficient rows are empty");
        for row in rows {
            ensure!(row.seq()?.len() == ny, "polynomial coefficient rows differ in length");
        }
        (rows.len(), ny)
    };
    ensure!(nx > 0 && ny > 0 && nx.checked_mul(ny) == Some(coeffs.len()), "polynomial coefficients shape ({nx}x{ny}) mismatch");
    Ok((coeffs, nx, ny))
}

/// A transform from the ASDF transform schema, for the types Roman uses.
#[derive(Debug, Clone)]
pub enum Tf {
    Compose(Vec<Tf>),
    Concat(Vec<(Tf, usize)>),
    Shift(f64),
    Scale(f64),
    /// Coefficients of xⁱ yʲ with shape `(nx, ny)` and affine `domain` -> `window` remapping.
    Poly2 {
        coeffs: Vec<f64>,
        nx: usize,
        ny: usize,
        domain: [[f64; 2]; 2],
        window: [[f64; 2]; 2],
    },
    Remap(Vec<usize>),
    Divide(Box<Tf>, Box<Tf>),
    Constant(f64),
    Identity,
    Affine([f64; 4], [f64; 2]),
    Rotate([[f64; 3]; 3]),
    ToCartesian,
    ToSpherical,
}

impl Tf {
    pub fn parse(n: &Node) -> Result<Tf> {
        let name = n.tag.rsplit('/').next().unwrap_or("");
        let name = name.rsplit_once('-').map_or(name, |(a, _)| a);
        let forward = || n.at("forward").and_then(|f| f.seq());
        Ok(match name {
            "compose" => Tf::Compose(forward()?.iter().map(|m| Tf::parse(m)).collect::<Result<_>>()?),
            "concatenate" => Tf::Concat(
                forward()?.iter().map(|m| Ok((Tf::parse(m)?, m.at("inputs")?.seq()?.len()))).collect::<Result<_>>()?,
            ),
            "divide" => {
                let f = forward()?;
                ensure!(f.len() == 2, "divide needs two terms");
                Tf::Divide(Box::new(Tf::parse(&f[0])?), Box::new(Tf::parse(&f[1])?))
            }
            "shift" => Tf::Shift(n.at("offset")?.f64()?),
            "scale" => Tf::Scale(n.at("factor")?.f64()?),
            "constant" => Tf::Constant(n.at("value")?.f64()?),
            "identity" => Tf::Identity,
            "remap_axes" => Tf::Remap(n.at("mapping")?.array()?.iter().map(|&v| v as usize).collect()),
            "polynomial" => {
                let (coeffs, nx, ny) = parse_poly2_coeffs(n.at("coefficients")?)?;
                let default_bounds = [[-1.0, 1.0], [-1.0, 1.0]];
                let domain = parse_interval_pair(n, "domain")?.unwrap_or(default_bounds);
                let window = parse_interval_pair(n, "window")?.unwrap_or(default_bounds);
                for (axis, d) in domain.iter().enumerate() {
                    ensure!((d[1] - d[0]).abs() > 0.0, "degenerate polynomial domain on axis {axis}");
                }
                Tf::Poly2 { coeffs, nx, ny, domain, window }
            }
            "affine" => {
                let (m, t) = (n.at("matrix")?.array()?, n.at("translation")?.array()?);
                ensure!(m.len() == 4 && t.len() == 2, "affine is not 2-D");
                Tf::Affine([m[0], m[1], m[2], m[3]], [t[0], t[1]])
            }
            "rotate_sequence_3d" => {
                ensure!(n.at("rotation_type")?.str()? == "cartesian", "only cartesian rotations are supported");
                let mut r = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                for (a, axis) in n.at("angles")?.array()?.iter().zip(n.at("axes_order")?.str()?.chars()) {
                    let (s, c) = a.to_radians().sin_cos();
                    let m = match axis {
                        'x' => [[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]],
                        'y' => [[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]],
                        'z' => [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]],
                        _ => bail!("bad rotation axis {axis}"),
                    };
                    r = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| m[i][k] * r[k][j]).sum()));
                }
                Tf::Rotate(r)
            }
            "spherical_cartesian" => match n.at("transform_type")?.str()? {
                "spherical_to_cartesian" => Tf::ToCartesian,
                _ => Tf::ToSpherical,
            },
            _ => bail!("WCS transform {:?} is not supported", n.tag),
        })
    }

    /// Evaluate the transform in-place on a stack-allocated [`SmallCoords`] buffer with full bounds checking.
    pub fn try_eval(&self, coords: &mut SmallCoords) -> Result<()> {
        match self {
            Tf::Compose(f) => {
                for t in f {
                    t.try_eval(coords)?;
                }
            }
            Tf::Concat(f) => {
                let mut out = SmallCoords { data: [0.0; SMALL_COORDS_CAP], len: 0 };
                let mut at = 0usize;
                for (t, n) in f {
                    let end = at.checked_add(*n).context("concat input length overflow")?;
                    ensure!(end <= coords.len, "concat needs {end} inputs, got {}", coords.len);
                    let mut part = SmallCoords::from_slice(&coords.data[at..end])?;
                    at = end;
                    t.try_eval(&mut part)?;
                    let new_len = out.len.checked_add(part.len).context("concat output length overflow")?;
                    ensure!(new_len <= SMALL_COORDS_CAP, "concat output length {new_len} exceeds SmallCoords capacity");
                    out.data[out.len..new_len].copy_from_slice(&part.data[..part.len]);
                    out.len = new_len;
                }
                *coords = out;
            }
            Tf::Shift(o) => {
                ensure!(coords.len >= 1, "shift needs at least 1 coordinate");
                coords.data[0] += o;
            }
            Tf::Scale(s) => {
                ensure!(coords.len >= 1, "scale needs at least 1 coordinate");
                coords.data[0] *= s;
            }
            Tf::Constant(c) => {
                ensure!(coords.len >= 1, "constant needs at least 1 coordinate");
                coords.data[0] = *c;
            }
            Tf::Identity => {}
            Tf::Poly2 { coeffs, nx, ny, domain, window } => {
                ensure!(coords.len >= 2, "polynomial needs at least 2 coordinates");
                ensure!(*nx > 0 && *ny > 0 && coeffs.len() == nx * ny, "invalid Poly2 shape");
                let x = remap_coord(coords.data[0], domain[0], window[0]);
                let y = remap_coord(coords.data[1], domain[1], window[1]);
                let r = coeffs.chunks_exact(*ny).rev().fold(0.0, |s, row| s * x + row.iter().rev().fold(0.0, |s, c| s * y + c));
                coords.data[0] = r;
                coords.len = 1;
            }
            Tf::Remap(m) => {
                ensure!(m.len() <= SMALL_COORDS_CAP, "remap length {} exceeds SmallCoords capacity", m.len());
                let mut out = [0.0; SMALL_COORDS_CAP];
                for (k, &idx) in m.iter().enumerate() {
                    ensure!(idx < coords.len, "remap index {idx} out of bounds for length {}", coords.len);
                    out[k] = coords.data[idx];
                }
                coords.data = out;
                coords.len = m.len();
            }
            Tf::Divide(a, b) => {
                let mut d = *coords;
                a.try_eval(coords)?;
                b.try_eval(&mut d)?;
                ensure!(coords.len == d.len, "divide arity mismatch: {} vs {}", coords.len, d.len);
                for i in 0..coords.len {
                    coords.data[i] /= d.data[i];
                }
            }
            Tf::Affine(m, t) => {
                ensure!(coords.len >= 2, "affine needs at least 2 coordinates");
                let (x, y) = (coords.data[0], coords.data[1]);
                coords.data[0] = m[0] * x + m[1] * y + t[0];
                coords.data[1] = m[2] * x + m[3] * y + t[1];
                coords.len = 2;
            }
            Tf::Rotate(r) => {
                ensure!(coords.len >= 3, "rotate_sequence_3d needs at least 3 coordinates");
                let (x, y, z) = (coords.data[0], coords.data[1], coords.data[2]);
                coords.data[0] = r[0][0] * x + r[0][1] * y + r[0][2] * z;
                coords.data[1] = r[1][0] * x + r[1][1] * y + r[1][2] * z;
                coords.data[2] = r[2][0] * x + r[2][1] * y + r[2][2] * z;
                coords.len = 3;
            }
            Tf::ToCartesian => {
                ensure!(coords.len >= 2, "spherical_to_cartesian needs at least 2 coordinates");
                let ((sl, cl), (sb, cb)) = (coords.data[0].to_radians().sin_cos(), coords.data[1].to_radians().sin_cos());
                coords.data[0] = cb * cl;
                coords.data[1] = cb * sl;
                coords.data[2] = sb;
                coords.len = 3;
            }
            Tf::ToSpherical => {
                ensure!(coords.len >= 3, "cartesian_to_spherical needs at least 3 coordinates");
                let (x, y, z) = (coords.data[0], coords.data[1], coords.data[2]);
                coords.data[0] = y.atan2(x).to_degrees();
                coords.data[1] = z.atan2(x.hypot(y)).to_degrees();
                coords.len = 2;
            }
        }
        Ok(())
    }

    pub fn eval(&self, v: &mut Vec<f64>) {
        let mut coords = SmallCoords::from_slice(v).expect("coordinate vector exceeds SmallCoords capacity");
        self.try_eval(&mut coords).expect("transform evaluation failed");
        v.clear();
        v.extend_from_slice(coords.as_slice());
    }
}

/// The whole chain of a `gwcs` object, pixel to sky.
pub fn gwcs(n: &Node) -> Result<Tf> {
    let steps = n.at("steps")?.seq()?;
    let f = steps.iter().filter_map(|s| s.get("transform")).filter(|t| matches!(t.kind, Kind::Map(_)));
    Ok(Tf::Compose(f.map(|t| Tf::parse(t)).collect::<Result<_>>()?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression as ZlibLevel;
    use flate2::write::ZlibEncoder;
    use std::io::Write;

    fn make_block(comp: &[u8; 4], payload: &[u8], data_size: u64, head_len: u16) -> Vec<u8> {
        let mut out = Vec::new();
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&head_len.to_be_bytes());
        out.extend_from_slice(&0u32.to_be_bytes());
        out.extend_from_slice(comp);
        let len = payload.len() as u64;
        out.extend_from_slice(&len.to_be_bytes()); // allocated
        out.extend_from_slice(&len.to_be_bytes()); // used
        out.extend_from_slice(&data_size.to_be_bytes()); // unpacked
        out.extend_from_slice(&[0u8; 16]); // checksum
        if head_len > 48 {
            out.extend(std::iter::repeat_n(0u8, head_len as usize - 48));
        }
        out.extend_from_slice(payload);
        out
    }

    #[test]
    fn zlib_block_round_trip() {
        let raw: Vec<u8> = (0..12u32).flat_map(|i| (i as f32 * 1.25).to_le_bytes()).collect();
        let mut enc = ZlibEncoder::new(Vec::new(), ZlibLevel::default());
        enc.write_all(&raw).unwrap();
        let compressed = enc.finish().unwrap();

        let yaml = "#ASDF 1.0.0\n%YAML 1.1\n---\narr:\n  source: 0\n  datatype: float32\n  byteorder: little\n  shape: [3, 4]\n...\n";
        let mut bytes = yaml.as_bytes().to_vec();
        bytes.extend_from_slice(&make_block(b"zlib", &compressed, raw.len() as u64, 48));

        let f = File::parse(&bytes).unwrap();
        assert_eq!(f.blocks[0].compression, Compression::Zlib);
        let (out, nx, ny) = f.array("arr", "float32").unwrap();
        assert_eq!((nx, ny), (4, 3));
        assert_eq!(out, raw);
    }

    #[test]
    fn malformed_block_header_errors_cleanly() {
        let short_head = make_block(b"\0\0\0\0", &[0u8; 8], 8, 40);
        assert!(block(&short_head, 0).is_err());

        // Overflowing allocated_size.
        let mut overflow = make_block(b"\0\0\0\0", &[0u8; 8], 8, 48);
        overflow[14..22].copy_from_slice(&u64::MAX.to_be_bytes());
        assert!(block(&overflow, 0).is_err());

        // used_size > allocated_size.
        let mut bad_used = make_block(b"\0\0\0\0", &[0u8; 8], 8, 48);
        bad_used[22..30].copy_from_slice(&16u64.to_be_bytes());
        assert!(block(&bad_used, 0).is_err());
    }

    #[test]
    fn non_square_poly2_with_domain_and_window() {
        // P(u, v) = (1 + 2v + 3v^2) + (4 + 5v + 6v^2) * u, shape (nx=2, ny=3)
        // domain [[0, 10], [20, 30]], window [[-1, 1], [0, 2]]
        let yaml = r#"
!<tag:stsci.edu:asdf/transform/polynomial-1.0.0>
coefficients: [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]
domain: [[0.0, 10.0], [20.0, 30.0]]
window: [[-1.0, 1.0], [0.0, 2.0]]
"#;
        let node = parse_yaml(yaml).unwrap();
        let tf = Tf::parse(&node).unwrap();
        let (x, y) = (7.5, 25.0); // u = 0.5, v = 1.0
        let u = 0.5;
        let v = 1.0;
        let expected = (1.0 + 2.0 * v + 3.0 * v * v) + (4.0 + 5.0 * v + 6.0 * v * v) * u;
        let mut coords = SmallCoords::from_slice(&[x, y]).unwrap();
        tf.try_eval(&mut coords).unwrap();
        assert_eq!(coords.len, 1);
        assert!((coords.data[0] - expected).abs() < 1e-12, "got {} expected {expected}", coords.data[0]);
    }

    #[test]
    fn small_coords_eval_parity_and_bounds_check() {
        let tf = Tf::Compose(vec![
            Tf::Concat(vec![(Tf::Shift(1.0), 1), (Tf::Scale(2.0), 1)]),
            Tf::Affine([1.0, 2.0, -1.0, 0.5], [3.0, -4.0]),
            Tf::Remap(vec![1, 0]),
            Tf::ToCartesian,
            Tf::ToSpherical,
        ]);
        let mut vec_in = vec![2.5, 4.0];
        let mut sc = SmallCoords::from_slice(&vec_in).unwrap();
        tf.eval(&mut vec_in);
        tf.try_eval(&mut sc).unwrap();
        assert_eq!(sc.as_slice(), vec_in.as_slice());

        // Out-of-bounds remap returns Err instead of panicking.
        let bad = Tf::Remap(vec![0, 5]);
        let mut sc2 = SmallCoords::from_slice(&[1.0, 2.0]).unwrap();
        assert!(bad.try_eval(&mut sc2).is_err());

        // Over-capacity slice rejected cleanly.
        assert!(SmallCoords::from_slice(&[0.0; SMALL_COORDS_CAP + 1]).is_err());
    }
}
