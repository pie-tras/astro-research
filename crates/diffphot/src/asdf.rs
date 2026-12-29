//! Just enough ASDF for Roman level 2 files: the YAML tree, lz4 blocks, and the transforms in their WCS.

use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use saphyr_parser::{Event, Parser};
use std::collections::HashMap;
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

#[derive(Debug, Clone, Copy)]
pub struct Block {
    pub start: usize,
    pub used: usize,
    pub size: usize,
    pub lz4: bool,
    /// Where the next block starts.
    pub end: usize,
}

const MAGIC: &[u8] = b"\xd3BLK";

pub fn tree_end(b: &[u8]) -> Result<usize> {
    ensure!(b.starts_with(b"#ASDF"), "not an ASDF file");
    b.windows(4).position(|w| w == MAGIC).context("no binary blocks in the ASDF file")
}

/// Read the block header at `at`.
pub fn block(b: &[u8], at: usize) -> Result<Block> {
    let h = b.get(at..at + 54).context("ASDF file ends before a needed block")?;
    ensure!(&h[..4] == MAGIC, "no ASDF block at byte {at}");
    let head = u16::from_be_bytes([h[4], h[5]]) as usize;
    let u = |i: usize| u64::from_be_bytes(h[i..i + 8].try_into().unwrap()) as usize;
    let lz4 = match &h[10..14] {
        b"lz4\0" => true,
        b"\0\0\0\0" => false,
        c => bail!("unsupported ASDF compression {:?}", String::from_utf8_lossy(c)),
    };
    let start = at + 6 + head;
    let end = start.checked_add(u(14)).context("bad ASDF block size")?;
    Ok(Block { start, used: u(22), size: u(30), lz4, end })
}

/// The tree and the offsets of as many blocks as the bytes hold.
pub struct File<'a> {
    bytes: &'a [u8],
    pub tree: Arc<Node>,
    blocks: Vec<Block>,
}

impl<'a> File<'a> {
    pub fn parse(bytes: &'a [u8]) -> Result<File<'a>> {
        let end = tree_end(bytes)?;
        let tree = parse_yaml(std::str::from_utf8(&bytes[..end])?)?;
        let (mut blocks, mut p) = (Vec::new(), end);
        while p + 54 <= bytes.len() && bytes[p..].starts_with(MAGIC) {
            let b = block(bytes, p)?;
            p = b.end;
            blocks.push(b);
        }
        Ok(File { bytes, tree, blocks })
    }

    /// Bytes and shape of a 2-D little-endian array of the given type.
    pub fn array(&self, path: &str, datatype: &str) -> Result<(Vec<u8>, usize, usize)> {
        let n = self.tree.at(path)?;
        ensure!(n.at("datatype")?.str()? == datatype, "{path} is not {datatype}");
        ensure!(n.at("byteorder")?.str()? == "little", "{path} is not little-endian");
        ensure!(n.get("strides").is_none() && n.get("offset").is_none_or(|o| o.f64().is_ok_and(|v| v == 0.0)), "{path} is not contiguous");
        let s = n.at("shape")?.array()?;
        ensure!(s.len() == 2, "{path} is not 2-D");
        let b = self.blocks.get(n.at("source")?.str()?.parse::<usize>()?).with_context(|| format!("{path}: block missing"))?;
        let raw = self.bytes.get(b.start..b.start + b.used).with_context(|| format!("{path}: file is cut short"))?;
        let out = if b.lz4 { unpack_lz4(raw, b.size)? } else { raw.to_vec() };
        let width = match datatype {
            "float16" => 2,
            _ => 4,
        };
        ensure!(out.len() == s[0] as usize * s[1] as usize * width, "{path}: wrong size");
        Ok((out, s[1] as usize, s[0] as usize))
    }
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

/// A transform from the ASDF transform schema, for the types Roman uses.
#[derive(Debug, Clone)]
pub enum Tf {
    Compose(Vec<Tf>),
    Concat(Vec<(Tf, usize)>),
    Shift(f64),
    Scale(f64),
    /// Coefficients of xⁱ yʲ, (n x n).
    Poly2(Vec<f64>, usize),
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
                let c = n.at("coefficients")?.array()?;
                let k = c.len().isqrt();
                ensure!(k * k == c.len(), "polynomial is not in two variables");
                for key in ["domain", "window"] {
                    if let Some(d) = n.get(key).filter(|d| matches!(d.kind, Kind::Seq(_))) {
                        ensure!(d.array()?.chunks(2).all(|p| p == [-1.0, 1.0]), "polynomial {key} is not supported");
                    }
                }
                Tf::Poly2(c, k)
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

    pub fn eval(&self, v: &mut Vec<f64>) {
        match self {
            Tf::Compose(f) => f.iter().for_each(|t| t.eval(v)),
            Tf::Concat(f) => {
                let mut out = Vec::with_capacity(v.len());
                let mut at = 0;
                for (t, n) in f {
                    let mut part = v[at..at + n].to_vec();
                    at += n;
                    t.eval(&mut part);
                    out.extend(part);
                }
                *v = out;
            }
            Tf::Shift(o) => v[0] += o,
            Tf::Scale(s) => v[0] *= s,
            Tf::Constant(c) => v[0] = *c,
            Tf::Identity => {}
            Tf::Poly2(c, k) => {
                let (x, y) = (v[0], v[1]);
                let r = c.chunks_exact(*k).rev().fold(0.0, |s, row| s * x + row.iter().rev().fold(0.0, |s, c| s * y + c));
                *v = vec![r];
            }
            Tf::Remap(m) => *v = m.iter().map(|&i| v[i]).collect(),
            Tf::Divide(a, b) => {
                let mut d = v.clone();
                a.eval(v);
                b.eval(&mut d);
                v.iter_mut().zip(&d).for_each(|(a, b)| *a /= b);
            }
            Tf::Affine(m, t) => *v = vec![m[0] * v[0] + m[1] * v[1] + t[0], m[2] * v[0] + m[3] * v[1] + t[1]],
            Tf::Rotate(r) => *v = r.iter().map(|r| r[0] * v[0] + r[1] * v[1] + r[2] * v[2]).collect(),
            Tf::ToCartesian => {
                let ((sl, cl), (sb, cb)) = (v[0].to_radians().sin_cos(), v[1].to_radians().sin_cos());
                *v = vec![cb * cl, cb * sl, sb];
            }
            Tf::ToSpherical => {
                *v = vec![v[1].atan2(v[0]).to_degrees(), v[2].atan2(v[0].hypot(v[1])).to_degrees()];
            }
        }
    }
}

/// The whole chain of a `gwcs` object, pixel to sky.
pub fn gwcs(n: &Node) -> Result<Tf> {
    let steps = n.at("steps")?.seq()?;
    let f = steps.iter().filter_map(|s| s.get("transform")).filter(|t| matches!(t.kind, Kind::Map(_)));
    Ok(Tf::Compose(f.map(|t| Tf::parse(t)).collect::<Result<_>>()?))
}
