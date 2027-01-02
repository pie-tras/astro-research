//! Find the same star in two catalogues.
//!
//! The catalogue with proper motions, Gaia, is the anchor. Its stars are moved to the time of the other catalogue, the two
//! frames are lined up, and every pair closer than `radius` gets the probability that it is one star. That compares how
//! often pairs at such a separation are real with how often they happen by chance. Both are measured from the data:
//! chance by matching against stars shifted sideways and by counting neighbours too far away to be the same star, separately for bright and faint stars. So it needs no error bars, which image
//! catalogues often lack.

use crate::column::{self, f64s, i64s, strings};
use crate::schema::Table;
use crate::{id, sky};
use anyhow::{Result, ensure};
use arrow::array::RecordBatch;
use rayon::prelude::*;
use std::collections::HashMap;

/// One catalogue, in columns. NaN where unknown.
#[derive(Clone, Debug, Default)]
pub struct Catalog {
    pub dataset: String,
    pub band: String,
    pub id: Vec<i64>,
    pub ra: Vec<f64>,
    pub dec: Vec<f64>,
    /// Julian year of the position.
    pub epoch: Vec<f64>,
    /// mas per year.
    pub pm_ra: Vec<f64>,
    pub pm_dec: Vec<f64>,
    pub flux: Vec<f64>,
}

pub const COLUMNS: [&str; 9] = ["dataset", "band", "source_id", "ra", "dec", "epoch", "pm_ra", "pm_dec", "ref_flux"];

impl Catalog {
    pub fn from_batches(batches: &[RecordBatch]) -> Result<Catalog> {
        let mut c = Catalog::default();
        for b in batches {
            for (name, own) in [("dataset", &mut c.dataset), ("band", &mut c.band)] {
                for v in column::texts(b, name)?.into_iter().flatten() {
                    ensure!(own.is_empty() || *own == v, "sources of more than one {name}: {own} and {v}");
                    if own.is_empty() {
                        *own = v;
                    }
                }
            }
            c.id.extend(column::ids(b, "source_id")?);
            for (name, own) in [("ra", &mut c.ra), ("dec", &mut c.dec), ("epoch", &mut c.epoch), ("pm_ra", &mut c.pm_ra), ("pm_dec", &mut c.pm_dec), ("ref_flux", &mut c.flux)] {
                own.extend(column::numbers(b, name)?);
            }
        }
        Ok(c)
    }
    pub fn len(&self) -> usize {
        self.id.len()
    }
    pub fn is_empty(&self) -> bool {
        self.id.is_empty()
    }
    fn keep(&mut self, keep: &[bool]) {
        let cut = |v: &mut Vec<f64>| {
            let mut k = keep.iter();
            v.retain(|_| *k.next().unwrap());
        };
        [&mut self.ra, &mut self.dec, &mut self.epoch, &mut self.pm_ra, &mut self.pm_dec, &mut self.flux].into_iter().for_each(cut);
        let mut k = keep.iter();
        self.id.retain(|_| *k.next().unwrap());
    }
}

/// Position after `years` of constant motion on a straight line, with proper motion in mas per year. An unknown motion counts as none.
pub fn propagate(ra: f64, dec: f64, pm_ra: f64, pm_dec: f64, years: f64) -> (f64, f64) {
    if !(pm_ra.is_finite() && pm_dec.is_finite()) || years == 0.0 {
        return (ra, dec);
    }
    let ((sa, ca), (sd, cd)) = (ra.to_radians().sin_cos(), dec.to_radians().sin_cos());
    let k = years * (1.0f64 / 3.6e6).to_radians();
    let (e, n) = (pm_ra * k, pm_dec * k);
    let p = [cd * ca - e * sa - n * sd * ca, cd * sa + e * ca - n * sd * sa, sd + n * cd];
    (p[1].atan2(p[0]).to_degrees().rem_euclid(360.0), p[2].atan2(p[0].hypot(p[1])).to_degrees())
}

/// A pair of rows, one in each list, and their separation in degrees.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pair {
    pub a: u32,
    pub b: u32,
    pub sep: f64,
}

/// Points sorted into strips of declination, and by right ascension within each.
pub struct Index {
    dec_min: f64,
    height: f64,
    /// First point of each strip.
    start: Vec<usize>,
    ra: Vec<f64>,
    unit: Vec<[f64; 3]>,
    row: Vec<u32>,
}

impl Index {
    /// Quickest for searches with radii up to about `radius` degrees.
    pub fn new(ra: &[f64], dec: &[f64], radius: f64) -> Index {
        assert!(ra.len() == dec.len() && ra.len() < u32::MAX as usize);
        let height = radius.clamp(180.0 / (1 << 20) as f64, 180.0);
        let (mut dec_min, mut dec_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for (&r, &d) in ra.iter().zip(dec) {
            if r.is_finite() && d.is_finite() {
                dec_min = dec_min.min(d);
                dec_max = dec_max.max(d);
            }
        }
        if !dec_min.is_finite() {
            return Index { dec_min: 0.0, height, start: vec![0, 0], ra: Vec::new(), unit: Vec::new(), row: Vec::new() };
        }
        let strips = ((dec_max - dec_min) / height).floor() as usize + 1;
        let strip = |d: f64| (((d - dec_min) / height) as usize).min(strips - 1);
        let mut order: Vec<(u32, f64, u32)> = ra
            .par_iter()
            .zip(dec)
            .enumerate()
            .filter(|(_, (r, d))| r.is_finite() && d.is_finite())
            .map(|(i, (&r, &d))| (strip(d) as u32, r.rem_euclid(360.0), i as u32))
            .collect();
        order.par_sort_unstable_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)).then(a.2.cmp(&b.2)));
        let mut start = vec![0; strips + 1];
        order.iter().for_each(|o| start[o.0 as usize + 1] += 1);
        (0..strips).for_each(|i| start[i + 1] += start[i]);
        Index {
            dec_min,
            height,
            start,
            ra: order.iter().map(|o| o.1).collect(),
            unit: order.par_iter().map(|o| sky::unit(ra[o.2 as usize], dec[o.2 as usize])).collect(),
            row: order.iter().map(|o| o.2).collect(),
        }
    }

    /// Calls `found(row, separation)` for each point within `radius` degrees.
    pub fn near(&self, ra: f64, dec: f64, radius: f64, mut found: impl FnMut(u32, f64)) {
        if self.row.is_empty() || !(ra.is_finite() && dec.is_finite()) || radius < 0.0 {
            return;
        }
        let p = sky::unit(ra, dec);
        let chord = 2.0 * (radius / 2.0).to_radians().sin();
        // A hair wider, so that rounding cannot lose a point at the limit.
        let limit = chord * chord * (1.0 + 1e-9) + 1e-30;
        let wide = radius * (1.0 + 1e-9) + 1e-12;
        // Widest reach in right ascension of a circle this size; all the way round if it holds a pole.
        let reach = if dec.abs() + wide >= 90.0 { 360.0 } else { (wide.to_radians().sin() / dec.to_radians().cos()).asin().to_degrees() + 1e-12 };
        let ra = ra.rem_euclid(360.0);
        let last = self.start.len() - 2;
        if dec + wide < self.dec_min {
            return;
        }
        let s_lo = if dec - wide <= self.dec_min { 0 } else { ((dec - wide - self.dec_min) / self.height) as usize };
        if s_lo > last {
            return;
        }
        let s_hi = (((dec + wide - self.dec_min) / self.height) as usize).min(last);
        for s in s_lo..=s_hi {
            let (lo, hi) = (self.start[s], self.start[s + 1]);
            let mut run = |from: f64, to: f64| {
                let first = lo + self.ra[lo..hi].partition_point(|r| *r < from);
                for i in first..hi {
                    if self.ra[i] > to {
                        break;
                    }
                    let u = &self.unit[i];
                    let d2 = (u[0] - p[0]).powi(2) + (u[1] - p[1]).powi(2) + (u[2] - p[2]).powi(2);
                    if d2 <= limit {
                        let sep = 2.0 * (d2.sqrt() / 2.0).min(1.0).asin().to_degrees();
                        if sep <= radius {
                            found(self.row[i], sep);
                        }
                    }
                }
            };
            if reach >= 180.0 {
                run(0.0, 360.0);
                continue;
            }
            run(ra - reach, ra + reach);
            if ra - reach < 0.0 {
                run(ra - reach + 360.0, 360.0);
            }
            if ra + reach >= 360.0 {
                run(0.0, ra + reach - 360.0);
            }
        }
    }
}

/// Every pair of points within `radius` degrees, ordered by row of the first list and then of the second.
pub fn pairs(ra1: &[f64], dec1: &[f64], ra2: &[f64], dec2: &[f64], radius: f64) -> Vec<Pair> {
    let index = Index::new(ra2, dec2, radius);
    let chunk = 4096;
    let parts: Vec<Vec<Pair>> = ra1
        .par_chunks(chunk)
        .zip(dec1.par_chunks(chunk))
        .enumerate()
        .map(|(c, (r, d))| {
            let mut out = Vec::new();
            for (i, (&r, &d)) in r.iter().zip(d).enumerate() {
                let from = out.len();
                index.near(r, d, radius, |b, sep| out.push(Pair { a: (c * chunk + i) as u32, b, sep }));
                out[from..].sort_unstable_by_key(|p| p.b);
            }
            out
        })
        .collect();
    parts.concat()
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Largest separation considered, arcsec. Has to be larger than any offset between the two frames, and several times
    /// larger than the position errors, because its outer part measures the crowding.
    pub radius: f64,
    /// Smallest probability of a match.
    pub accept: f64,
    /// Other stars this close to a matched anchor, arcsec, share its light. Gaia's windows are about this size.
    pub blend: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options { radius: 1.5, accept: 0.5, blend: 0.6 }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Relation {
    Match,
    Blend,
}

#[derive(Clone, Copy, Debug)]
pub struct Link {
    /// Rows in the two catalogues given.
    pub anchor: usize,
    pub other: usize,
    /// arcsec, after lining up the frames.
    pub separation: f64,
    pub probability: f64,
    pub relation: Relation,
}

#[derive(Clone, Debug, Default)]
pub struct Outcome {
    pub links: Vec<Link>,
    /// Anchors inside the other catalogue's field.
    pub anchors: usize,
    pub matched: usize,
    /// Mean of `1 - probability` over the matches.
    pub expected_false: f64,
    /// The same share from a second method: how many anchors match when shifted sideways, where every match is false, times
    /// the anchors that have no partner.
    pub shifted_false: f64,
    /// Offset of the second frame from the first, arcsec east and north. Already taken out.
    pub offset: (f64, f64),
    /// Separation that holds half of the matches, arcsec.
    pub median: f64,
}

/// Density of real and chance pairs against separation, for one range of brightness.
#[derive(Clone, Debug)]
struct Model {
    /// Upper edges of the rings, arcsec.
    edge: Vec<f64>,
    /// Real pairs over chance pairs in each ring, per anchor and area.
    ratio: Vec<f64>,
    /// Share of the anchors that have a real partner.
    found: f64,
}

const RINGS: usize = 24;

impl Model {
    fn new(sep: &[f64], chance: &[f64], anchors: usize, copies: f64, radius: f64) -> Model {
        // Rings grow with distance: the core is far narrower than the search radius.
        let edge: Vec<f64> = (1..=RINGS).map(|k| radius * (k as f64 / RINGS as f64).powi(2)).collect();
        let ring = |s: f64| edge.partition_point(|e| *e < s).min(RINGS - 1);
        let mut n = [0.0; RINGS];
        sep.iter().for_each(|s| n[ring(*s)] += 1.0);
        let area = |k: usize| edge[k].powi(2) - if k == 0 { 0.0 } else { edge[k - 1].powi(2) };
        // Chance pairs are spread evenly, so all rings share one density. The floor is one pair in the whole circle.
        // Stars also cluster: a bright one has more neighbours than an empty place nearby does. The outer half of
        // the circle, too far out for real pairs, counts them.
        let outer = sep.iter().filter(|s| **s > radius * 0.5f64.sqrt()).count() as f64 * 2.0;
        let density = (chance.len() as f64 / copies).max(outer).max(1.0) / radius.powi(2);
        let real: Vec<f64> = (0..RINGS).map(|k| n[k] - density * area(k)).collect();
        // Real pairs get rarer per area going out. Merging rings until they do takes out most of the noise.
        let mut pool: Vec<(f64, f64, usize)> = Vec::new();
        for (k, r) in real.iter().enumerate() {
            pool.push((*r, area(k), 1));
            while let [.., a, b] = pool[..] {
                if a.0 / a.1 >= b.0 / b.1 {
                    break;
                }
                pool.pop();
                *pool.last_mut().unwrap() = (a.0 + b.0, a.1 + b.1, a.2 + b.2);
            }
        }
        let ratio = pool.iter().flat_map(|p| std::iter::repeat_n((p.0 / p.1 / density).max(0.0), p.2)).collect();
        let found = pool.iter().map(|p| p.0.max(0.0)).sum::<f64>() / anchors.max(1) as f64;
        Model { edge, ratio, found: found.min(0.999) }
    }
    fn ratio(&self, sep: f64) -> f64 {
        self.ratio[self.edge.partition_point(|e| *e < sep).min(RINGS - 1)]
    }
}

/// Most common offset between pairs, then the median around it.
fn frame_offset(d: &[(f64, f64)], radius: f64) -> (f64, f64) {
    const CELL: f64 = 0.05;
    let mut count: HashMap<(i32, i32), u32> = HashMap::new();
    for (x, y) in d {
        let (i, j) = ((x / CELL).round() as i32, (y / CELL).round() as i32);
        for a in -1..=1 {
            for b in -1..=1 {
                *count.entry((i + a, j + b)).or_default() += 1;
            }
        }
    }
    let Some((&(i, j), _)) = count.iter().max_by_key(|(k, n)| (**n, std::cmp::Reverse(k.0.abs() + k.1.abs()), **k)) else { return (0.0, 0.0) };
    let (mut x, mut y) = (i as f64 * CELL, j as f64 * CELL);
    let mut reach = (2.0 * CELL).min(radius);
    for _ in 0..8 {
        let near: Vec<&(f64, f64)> = d.iter().filter(|p| (p.0 - x).hypot(p.1 - y) < reach).collect();
        if near.len() < 5 {
            return (0.0, 0.0);
        }
        let median = |f: fn(&(f64, f64)) -> f64| {
            let mut v: Vec<f64> = near.iter().map(|p| f(p)).collect();
            v.sort_unstable_by(f64::total_cmp);
            v[v.len() / 2]
        };
        (x, y) = (median(|p| p.0), median(|p| p.1));
        let mut r: Vec<f64> = near.iter().map(|p| (p.0 - x).hypot(p.1 - y)).collect();
        r.sort_unstable_by(f64::total_cmp);
        reach = (3.0 * r[r.len() / 2]).clamp(0.005, reach);
    }
    (x, y)
}

fn middle(v: impl Iterator<Item = f64>) -> f64 {
    let mut v: Vec<f64> = v.filter(|x| x.is_finite()).collect();
    v.sort_unstable_by(f64::total_cmp);
    v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
}

/// Match a catalogue to the anchors. Anchors far outside its field are ignored.
pub fn matched(anchor: &Catalog, other: &Catalog, opt: Options) -> Result<Outcome> {
    ensure!(
        opt.radius.is_finite()
            && opt.radius > 0.0
            && opt.radius <= 60.0
            && opt.accept.is_finite()
            && opt.blend.is_finite()
            && opt.blend >= 0.0
            && opt.blend <= opt.radius,
        "radius must be in (0, 60] arcsec, accept finite, and blend in [0, radius]"
    );
    if anchor.is_empty() || other.is_empty() {
        return Ok(Outcome::default());
    }
    let mid = middle(other.epoch.iter().copied());
    ensure!(mid.is_finite(), "the catalogue has no epoch");
    let (mut other_epoch_min, mut other_epoch_max) = (f64::INFINITY, f64::NEG_INFINITY);
    for &ep in &other.epoch {
        if ep.is_finite() {
            other_epoch_min = other_epoch_min.min(ep);
            other_epoch_max = other_epoch_max.max(ep);
        }
    }
    let max_dt = (other_epoch_max - mid).abs().max((other_epoch_min - mid).abs());
    let radius = opt.radius / 3600.0;
    let place = |i: usize, year: f64| propagate(anchor.ra[i], anchor.dec[i], anchor.pm_ra[i], anchor.pm_dec[i], year - anchor.epoch[i]);
    // Which anchors lie in the field: those with some star of the other catalogue within a few times the typical spacing.
    let first: Vec<(f64, f64)> = (0..anchor.len()).into_par_iter().map(|i| place(i, mid)).collect();
    let field = Field::new(&other.ra, &other.dec);
    let inside: Vec<usize> = (0..anchor.len()).filter(|&i| field.holds(first[i].0, first[i].1)).collect();
    if inside.is_empty() {
        return Ok(Outcome::default());
    }
    let index = Index::new(&other.ra, &other.dec, 2.0 * radius);
    // Offsets, east and north in arcsec, of the stars near each anchor, with the anchor moved by `shift`.
    let look = |shift: (f64, f64), reach: f64| -> Vec<Vec<(u32, f64, f64)>> {
        inside
            .par_iter()
            .map(|&i| {
                let (r, d) = sky::moved(first[i].0, first[i].1, shift.0 / 3600.0, shift.1 / 3600.0);
                let pad_deg = if anchor.pm_ra[i].is_finite() && anchor.pm_dec[i].is_finite() {
                    let pm_deg_per_yr = anchor.pm_ra[i].hypot(anchor.pm_dec[i]) / 3.6e6;
                    (pm_deg_per_yr * max_dt).min(1.0)
                } else {
                    0.0
                };
                let mut v = Vec::new();
                index.near(r, d, reach / 3600.0 + pad_deg, |b, _| {
                    // The few stars seen at another time than the rest get the anchor's place at that time.
                    let years = other.epoch[b as usize] - mid;
                    let (r, d) = if years == 0.0 || !years.is_finite() { (r, d) } else { propagate(r, d, anchor.pm_ra[i], anchor.pm_dec[i], years) };
                    let (e, n) = sky::offset(r, d, other.ra[b as usize], other.dec[b as usize]);
                    let (ea, na) = (e * 3600.0, n * 3600.0);
                    if ea.is_finite() && na.is_finite() && ea.hypot(na) <= reach {
                        v.push((b, ea, na));
                    }
                });
                v.sort_unstable_by_key(|p| p.0);
                v
            })
            .collect()
    };
    let all: Vec<(f64, f64)> = look((0.0, 0.0), opt.radius).iter().flatten().map(|p| (p.1, p.2)).collect();
    let offset = frame_offset(&all, opt.radius);
    let real = look(offset, opt.radius);
    // The same field moved by several radii: every pair is chance, at the true crowding.
    let step = 4.0 * opt.radius;
    let shifts = [(step, 0.0), (-step, 0.0), (0.0, step), (0.0, -step)].map(|s| (s.0 + offset.0, s.1 + offset.1));
    let chance = shifts.map(|s| look(s, opt.radius));

    // Brightness classes of the anchors, so that each has enough pairs. Those without a flux count as faint.
    let bright = |i: usize| anchor.flux[i].max(0.0);
    let total: usize = real.iter().map(Vec::len).sum();
    let classes = (total / 1000).clamp(1, 6);
    let mut sorted: Vec<f64> = inside.iter().map(|&i| bright(i)).collect();
    sorted.sort_unstable_by(f64::total_cmp);
    let limits: Vec<f64> = (1..classes).map(|k| sorted[k * sorted.len() / classes]).collect();
    let class: Vec<usize> = inside.iter().map(|&i| limits.partition_point(|l| *l <= bright(i))).collect();
    let far = |p: &(u32, f64, f64)| p.1.hypot(p.2);
    let models: Vec<Model> = (0..classes)
        .map(|k| {
            let of = |v: &[Vec<(u32, f64, f64)>]| -> Vec<f64> { v.iter().zip(&class).filter(|(_, c)| **c == k).flat_map(|(v, _)| v.iter().map(far)).collect() };
            Model::new(&of(&real), &chance.iter().flat_map(|c| of(c)).collect::<Vec<_>>(), class.iter().filter(|c| **c == k).count(), 4.0, opt.radius)
        })
        .collect();
    let weigh = |v: &[Vec<(u32, f64, f64)>]| -> Vec<(usize, Link)> {
        let mut out: Vec<(usize, Link)> = Vec::new();
        for (k, v) in v.iter().enumerate() {
            let m = &models[class[k]];
            let sum: f64 = v.iter().map(|p| m.ratio(far(p))).sum::<f64>() + 1.0 - m.found;
            out.extend(v.iter().map(|p| {
                let probability = m.ratio(far(p)) / sum;
                (k, Link { anchor: inside[k], other: p.0 as usize, separation: far(p), probability, relation: Relation::Match })
            }));
        }
        out
    };
    // Best pairs first; each star is used once.
    let pick = |mut c: Vec<(usize, Link)>| -> (Vec<Link>, Vec<(usize, Link)>) {
        c.sort_by(|a, b| b.1.probability.total_cmp(&a.1.probability).then(a.1.separation.total_cmp(&b.1.separation)).then(a.0.cmp(&b.0)));
        let (mut used_a, mut used_b) = (vec![false; inside.len()], vec![false; other.len()]);
        let mut best = Vec::new();
        for (k, l) in &c {
            if l.probability >= opt.accept && !used_a[*k] && !used_b[l.other] {
                (used_a[*k], used_b[l.other]) = (true, true);
                best.push(*l);
            }
        }
        c.retain(|(k, l)| used_a[*k] && !used_b[l.other] && l.separation <= opt.blend);
        (best, c)
    };
    let (mut links, rest) = pick(weigh(&real));
    let matched = links.len();
    let expected_false = if matched == 0 { 0.0 } else { links.iter().map(|l| 1.0 - l.probability).sum::<f64>() / matched as f64 };
    let median = middle(links.iter().map(|l| l.separation));
    let lone: f64 = chance
        .iter()
        .map(|c| {
            let picked: std::collections::HashSet<usize> = pick(weigh(c)).0.iter().map(|l| l.anchor).collect();
            inside.iter().zip(&class).filter(|(i, _)| picked.contains(i)).map(|(_, c)| 1.0 - models[*c].found).sum::<f64>()
        })
        .sum();
    let shifted_false = if matched == 0 { 0.0 } else { lone / 4.0 / matched as f64 };
    links.extend(rest.into_iter().map(|(_, l)| Link { relation: Relation::Blend, ..l }));
    links.sort_by_key(|l| (l.anchor, l.relation != Relation::Match, l.other));
    Ok(Outcome { links, anchors: inside.len(), matched, expected_false, shifted_false, offset, median })
}

/// The part of the sky a catalogue fills, as cells that hold about ten of its stars.
struct Field {
    order: u8,
    cells: std::collections::HashSet<i64>,
}

impl Field {
    fn new(ra: &[f64], dec: &[f64]) -> Field {
        let h: Vec<i64> = ra.par_iter().zip(dec).map(|(&r, &d)| sky::healpix29(r, d)).collect();
        let at = |order: u8| h.iter().map(|p| p >> (2 * (29 - order))).collect::<std::collections::HashSet<i64>>();
        let mut order = 16;
        let mut cells = at(order);
        while order > 0 && cells.len() * 10 > h.len() {
            order -= 1;
            cells = at(order);
        }
        Field { order, cells }
    }
    fn holds(&self, ra: f64, dec: f64) -> bool {
        self.cells.contains(&(sky::healpix29(ra, dec) >> (2 * (29 - self.order))))
    }
}

/// Rows of the `objects` table. Anchors without a match have none.
pub fn objects(anchor: &Catalog, other: &Catalog, found: &Outcome) -> Result<RecordBatch> {
    let mut rows: Vec<(i64, &Catalog, usize, &str, f64, f64)> = Vec::new();
    for l in &found.links {
        let object = id::object(&anchor.dataset, anchor.id[l.anchor]);
        if l.relation == Relation::Match {
            rows.push((object, anchor, l.anchor, "anchor", f64::NAN, 1.0));
        }
        let relation = if l.relation == Relation::Match { "match" } else { "blend" };
        rows.push((object, other, l.other, relation, l.separation, l.probability));
    }
    Table::Objects.batch(vec![
        ("object_id", i64s(rows.iter().map(|r| r.0))),
        ("dataset", strings(rows.iter().map(|r| &r.1.dataset))),
        ("source_id", i64s(rows.iter().map(|r| r.1.id[r.2]))),
        ("band", strings(rows.iter().map(|r| &r.1.band))),
        ("relation", strings(rows.iter().map(|r| r.3))),
        ("separation", f64s(rows.iter().map(|r| r.4))),
        ("probability", f64s(rows.iter().map(|r| r.5))),
    ])
}

/// Take out rows without a usable position or epoch.
pub fn clean(c: &mut Catalog) {
    let keep: Vec<bool> = (0..c.len()).map(|i| c.ra[i].is_finite() && c.dec[i].is_finite() && c.epoch[i].is_finite()).collect();
    c.keep(&keep);
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn uniform(&mut self) -> f64 {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let z = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            let z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
            ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        }
        fn normal(&mut self) -> f64 {
            (-2.0 * (1.0 - self.uniform()).ln()).sqrt() * (self.uniform() * std::f64::consts::TAU).cos()
        }
    }

    #[test]
    fn pairs_equal_an_exhaustive_search() {
        let mut g = Rng(3);
        for (dec0, radius) in [(0.0f64, 0.5), (89.5, 0.7), (-89.9, 2.0), (60.0, 0.01), (0.0, 100.0)] {
            let mut list = |n| -> (Vec<f64>, Vec<f64>) {
                (0..n).map(|_| ((g.uniform() * 4.0 - 2.0).rem_euclid(360.0) * if dec0.abs() > 80.0 { 90.0 } else { 1.0 } % 360.0, (dec0 + g.uniform() * 2.0 - 1.0).clamp(-90.0, 90.0))).unzip()
            };
            let ((r1, d1), (r2, d2)) = (list(300), list(400));
            let got = pairs(&r1, &d1, &r2, &d2, radius);
            let mut want = Vec::new();
            for a in 0..r1.len() {
                for b in 0..r2.len() {
                    let sep = sky::separation(r1[a], d1[a], r2[b], d2[b]);
                    if sep <= radius {
                        want.push((a as u32, b as u32, sep));
                    }
                }
            }
            assert_eq!(got.iter().map(|p| (p.a, p.b)).collect::<Vec<_>>(), want.iter().map(|p| (p.0, p.1)).collect::<Vec<_>>());
            assert!(!got.is_empty() && got.iter().zip(&want).all(|(p, w)| (p.sep - w.2).abs() < 1e-11));
        }
    }

    /// Crowded stars that move, seen nine years later through a shifted frame, with blended neighbours.
    #[test]
    fn finds_moved_stars_and_not_strangers() {
        let mut g = Rng(11);
        let n = 20_000;
        let (mut a, mut b) = (Catalog { dataset: "gaia_dr4".into(), band: "G".into(), ..Default::default() }, Catalog { dataset: "roman_1".into(), band: "F146".into(), ..Default::default() });
        // 0.15 stars per square arcsec.
        let side = (n as f64 / 0.15).sqrt() / 3600.0;
        for i in 0..n {
            let (r, d) = sky::moved(359.99, -29.0, (g.uniform() - 0.5) * side, (g.uniform() - 0.5) * side);
            let (pr, pd) = (g.normal() * 8.0, g.normal() * 8.0);
            let flux = 10f64.powf(3.0 * g.uniform());
            // 60% are in both, the rest in one only.
            let kind = g.uniform();
            if kind < 0.8 {
                a.id.push(i);
                a.ra.push(r);
                a.dec.push(d);
                a.epoch.push(2017.5);
                a.pm_ra.push(if i % 10 == 0 { f64::NAN } else { pr });
                a.pm_dec.push(if i % 10 == 0 { f64::NAN } else { pd });
                a.flux.push(flux);
            }
            if !(0.6..0.8).contains(&kind) {
                let (r, d) = propagate(r, d, pr, pd, 9.4);
                let s = if flux < 30.0 { 0.04 } else { 0.01 };
                let (r, d) = sky::moved(r, d, (0.3 + s * g.normal()) / 3600.0, (-0.2 + s * g.normal()) / 3600.0);
                b.id.push(i);
                b.ra.push(r);
                b.dec.push(d);
                b.epoch.push(2026.9);
                b.pm_ra.push(f64::NAN);
                b.pm_dec.push(f64::NAN);
                b.flux.push(flux);
            }
        }
        let o = matched(&a, &b, Options::default()).unwrap();
        assert!((o.offset.0 - 0.3).abs() < 0.002 && (o.offset.1 + 0.2).abs() < 0.002, "{:?}", o.offset);
        let best: Vec<&Link> = o.links.iter().filter(|l| l.relation == Relation::Match).collect();
        let right = best.iter().filter(|l| a.id[l.anchor] == b.id[l.other]).count();
        let both = a.id.iter().filter(|i| b.id.binary_search(i).is_ok()).count();
        let wrong = 1.0 - right as f64 / best.len() as f64;
        eprintln!("{right} of {both} right, {wrong} wrong, expected {}, shifted {}", o.expected_false, o.shifted_false);
        assert!(right as f64 > 0.95 * both as f64 && wrong < 0.02);
        assert!((wrong - o.expected_false).abs() < 0.01);
        let t = objects(&a, &b, &o).unwrap();
        assert_eq!(t.num_rows(), o.links.len() + o.matched);
        assert_eq!(matched(&a, &Catalog::default(), Options::default()).unwrap().links.len(), 0);
    }

    #[test]
    fn validates_options_and_handles_high_pm_multi_epoch() {
        let mut g = Rng(19);
        let (mut a, mut b) = (
            Catalog { dataset: "gaia_dr4".into(), band: "G".into(), ..Default::default() },
            Catalog { dataset: "survey".into(), band: "r".into(), ..Default::default() },
        );
        // Reject bad options.
        for opt in [
            Options { radius: f64::NAN, ..Default::default() },
            Options { radius: 0.0, ..Default::default() },
            Options { radius: 61.0, ..Default::default() },
            Options { accept: f64::INFINITY, ..Default::default() },
            Options { blend: -0.1, ..Default::default() },
            Options { blend: 2.0, radius: 1.5, ..Default::default() },
            Options { blend: f64::NAN, ..Default::default() },
        ] {
            assert!(matched(&a, &b, opt).is_err(), "expected err for {opt:?}");
        }

        // Field of normal stars spanning epochs 2015..2025 (median 2020.0) plus one high-PM star (2000 mas/yr)
        // observed at 2025.0 (10 arcsec from its 2020.0 position, far outside radius=1.5 arcsec).
        let n = 400;
        let side = 120.0 / 3600.0;
        for i in 0..n {
            let (r, d) = sky::moved(180.0, -30.0, (g.uniform() - 0.5) * side, (g.uniform() - 0.5) * side);
            let ep = if i == 0 { 2025.0 } else if i % 2 == 0 { 2015.0 } else { 2020.0 };
            let (pr, pd) = if i == 0 { (2000.0, 0.0) } else { (0.0, 0.0) };
            a.id.push(i);
            a.ra.push(r);
            a.dec.push(d);
            a.epoch.push(2016.0);
            a.pm_ra.push(pr);
            a.pm_dec.push(pd);
            a.flux.push(100.0);

            let (r2, d2) = propagate(r, d, pr, pd, ep - 2016.0);
            b.id.push(i);
            b.ra.push(r2);
            b.dec.push(d2);
            b.epoch.push(ep);
            b.pm_ra.push(f64::NAN);
            b.pm_dec.push(f64::NAN);
            b.flux.push(100.0);
        }
        // Extra anchor slightly beyond radius from any star to test exact post-propagation filter.
        let o = matched(&a, &b, Options { radius: 1.5, accept: 0.5, blend: 0.6 }).unwrap();
        let hi_pm = o.links.iter().find(|l| l.relation == Relation::Match && a.id[l.anchor] == 0);
        assert!(hi_pm.is_some_and(|l| b.id[l.other] == 0 && l.separation < 0.01), "high-PM star was not matched: {hi_pm:?}");
        assert!(o.links.iter().all(|l| l.separation <= 1.5));

        // Empty Index handles queries cleanly without allocating 1M strips.
        let empty = Index::new(&[], &[], 1e-4);
        let mut hits = 0;
        empty.near(10.0, 20.0, 0.1, |_, _| hits += 1);
        assert_eq!(hits, 0);
        let narrow = Index::new(&[10.0], &[-69.0], 1e-4);
        assert!(narrow.start.len() <= 4);
    }
}
