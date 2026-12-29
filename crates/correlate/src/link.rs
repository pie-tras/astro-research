//! Finds unknown orbits through single dips or moving detections.
//!
//! Each sighting is a place and a time. A dip is placed at its star. An orbit has six unknowns and a
//! sighting fixes two, so three sightings always fit some orbit and only further ones are evidence.
//! How many further ones are needed is measured by running the same search on shuffled times.
//!
//! The model is that of Bernstein and Khushalani (2000): with g = 1 / distance along the field centre, the
//! position times g is linear in the angles a, b, their rates and the line-of-sight rate, minus g times the
//! observer's position. Gravity enters as the first terms of the f and g series, exact to well below a microarcsecond
//! over a season beyond 25 au.

use crate::MAS;
use crate::orbit::{GM, LIGHT, Orbit, Plane, V3, direction};
use crate::rng::Rng;
use rayon::prelude::*;
use std::collections::HashSet;

/// One dip or detection.
#[derive(Clone, Copy, Debug)]
pub struct Sighting {
    /// TDB at the observer, days.
    pub time: f64,
    /// ICRS degrees.
    pub ra: f64,
    pub dec: f64,
    /// Error of the position on one axis. For a dip, include the object's radius and its motion during the exposure.
    pub sigma_mas: f64,
    /// Barycentric position of the observer, au.
    pub observer: V3,
    /// The star that dimmed. One orbit does not cross a star twice, so repeated dips of one star are not linked.
    pub source: Option<i64>,
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Distances searched, au.
    pub near: f64,
    pub far: f64,
    /// Longest time between the first two, and the second and third, of the three that start a group. Days.
    pub first_gap: f64,
    pub second_gap: f64,
    /// Shortest time between any two of those, days.
    pub least_gap: f64,
    /// Allowed distance from the prediction, in errors.
    pub gate: f64,
    /// Fewest members of a reported group.
    pub min_members: usize,
    /// Largest chi-squared per degree of freedom of a group.
    pub max_chi2: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options { near: 28.0, far: 1000.0, first_gap: 6.0, second_gap: 12.0, least_gap: 0.02, gate: 4.0, min_members: 6, max_chi2: 3.0 }
    }
}

#[derive(Clone, Debug)]
pub struct Group {
    /// Indices of the sightings, in time order.
    pub members: Vec<usize>,
    /// Offset of each from the orbit, mas.
    pub residuals: Vec<[f64; 2]>,
    pub chi2: f64,
    pub orbit: Orbit,
    /// Error of the distance from the Sun, au, for the errors given and a bound orbit. A short arc hardly fixes the shape
    /// of an orbit, so this is often the only well-known element.
    pub distance_err: f64,
    /// Log of how much better the orbit explains the places than unrelated sightings do. Only comparable within one search.
    pub score: f64,
}

/// a, b, their rates, g, rate of g.
type Params = [f64; 6];

struct Point {
    t: f64,
    x: f64,
    y: f64,
    w: f64,
    e: V3,
}

struct Field {
    plane: Plane,
    t0: f64,
    points: Vec<Point>,
}

/// Predicted place, and the derivatives of x by (a, rate a, g, rate g) and of y by (b, rate b, g, rate g).
fn predict(p: &Params, t: f64, e: V3) -> ([f64; 2], [[f64; 4]; 2]) {
    let [a, b, va, vb, g, vg] = *p;
    let r2 = 1.0 + a * a + b * b;
    let u = GM * g * g * g / (r2 * r2.sqrt());
    let s = (a * va + b * vb + vg) / r2;
    let mut delay = LIGHT / g;
    let mut out = [0.0; 6];
    for _ in 0..2 {
        let d = t - delay;
        let (f, h) = (1.0 + u * d * d * (-0.5 + 0.5 * s * d), d - u * d * d * d * (1.0 / 6.0 - 0.25 * s * d));
        let z = f + vg * h - g * e[2];
        let (x, y) = ((a * f + va * h - g * e[0]) / z, (b * f + vb * h - g * e[1]) / z);
        delay = LIGHT * z * (1.0 + x * x + y * y).sqrt() / g;
        out = [x, y, z, f, h, d];
    }
    let [x, y, z, f, h, d] = out;
    let pull = -1.5 * u * d * d / g;
    let row = |k: usize, c: f64, v: f64| [f / z, h / z, (-e[k] + v * e[2] + pull * (c - v)) / z, -v * h / z];
    ([x, y], [row(0, a, x), row(1, b, y)])
}

/// Which parameters the four derivatives belong to.
const USES: [[usize; 4]; 2] = [[0, 2, 4, 5], [1, 3, 4, 5]];

type M6 = [[f64; 6]; 6];

/// Inverse of a symmetric positive definite matrix.
fn invert(m: &M6) -> Option<M6> {
    // Scale first: the parameters differ by many orders of magnitude.
    let s: [f64; 6] = std::array::from_fn(|i| 1.0 / m[i][i].sqrt());
    let mut l = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let v = m[i][j] * s[i] * s[j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if !(v > 1e-14) {
                    return None;
                }
                l[i][i] = v.sqrt();
            } else {
                l[i][j] = v / l[j][j];
            }
        }
    }
    let mut out = [[0.0; 6]; 6];
    for c in 0..6 {
        let mut b = [0.0; 6];
        b[c] = 1.0;
        for i in 0..6 {
            b[i] = (b[i] - (0..i).map(|k| l[i][k] * b[k]).sum::<f64>()) / l[i][i];
        }
        for i in (0..6).rev() {
            b[i] = (b[i] - (i + 1..6).map(|k| l[k][i] * b[k]).sum::<f64>()) / l[i][i];
        }
        for i in 0..6 {
            out[i][c] = b[i] * s[i] * s[c];
        }
    }
    Some(out)
}

/// What is assumed before any sighting: a range of distances, and speeds of bound orbits there.
#[derive(Clone, Copy)]
struct Shell {
    lo: f64,
    hi: f64,
    /// Escape speed at the near side, as an angle per day.
    escape: f64,
    centre: Params,
    weight: [f64; 6],
}

impl Shell {
    fn new(lo: f64, hi: f64) -> Shell {
        let g = 0.5 * (lo + hi);
        let speed = (GM * g * g * g).sqrt();
        let w = |s: f64| 1.0 / (s * s);
        Shell {
            lo,
            hi,
            escape: (2.0 * GM * hi * hi * hi).sqrt(),
            centre: [0.0, 0.0, 0.0, 0.0, g, 0.0],
            weight: [0.0, 0.0, w(speed), w(speed), w(0.4 * (hi - lo)), w(0.4 * speed)],
        }
    }
}

#[derive(Clone, Copy)]
struct Fit {
    p: Params,
    cov: M6,
    chi2: f64,
}

impl Field {
    fn new(s: &[Sighting]) -> Field {
        let mut mean = [0.0; 3];
        for v in s {
            let d = direction(v.ra, v.dec);
            (0..3).for_each(|i| mean[i] += d[i]);
        }
        let (ra, dec) = crate::orbit::ra_dec(mean);
        let plane = Plane::new(ra, dec);
        let t0 = s.iter().map(|v| v.time).sum::<f64>() / s.len().max(1) as f64;
        let points = s
            .iter()
            .map(|v| {
                let [x, y] = plane.project(direction(v.ra, v.dec));
                Point { t: v.time - t0, x, y, w: (v.sigma_mas * MAS).powi(-2), e: plane.components(v.observer) }
            })
            .collect();
        Field { plane, t0, points }
    }

    /// Least squares over the members and the assumptions of the shell.
    fn fit(&self, members: &[usize], shell: &Shell, start: Params, rounds: usize) -> Option<Fit> {
        let mut p = start;
        let mut last = f64::INFINITY;
        for round in 0..=rounds {
            let mut m = [[0.0; 6]; 6];
            let mut b = [0.0; 6];
            let (mut chi2, mut total) = (0.0, 0.0);
            for i in 0..6 {
                let d = shell.centre[i] - p[i];
                m[i][i] = shell.weight[i];
                b[i] = shell.weight[i] * d;
                total += shell.weight[i] * d * d;
            }
            for &i in members {
                let q = &self.points[i];
                let (at, rows) = predict(&p, q.t, q.e);
                for (k, r) in [q.x - at[0], q.y - at[1]].into_iter().enumerate() {
                    chi2 += q.w * r * r;
                    for c in 0..4 {
                        b[USES[k][c]] += q.w * rows[k][c] * r;
                        for d in 0..4 {
                            m[USES[k][c]][USES[k][d]] += q.w * rows[k][c] * rows[k][d];
                        }
                    }
                }
            }
            let cov = invert(&m)?;
            total += chi2;
            if round == rounds || (last - total).abs() < 1e-3 {
                return Some(Fit { p, cov, chi2 });
            }
            last = total;
            for i in 0..6 {
                p[i] += (0..6).map(|j| cov[i][j] * b[j]).sum::<f64>();
            }
            if !(p[4] > 1e-5 && p[4] < 0.2) {
                return None;
            }
        }
        None
    }

    /// Predicted place, and its covariance (xx, xy, yy).
    fn ahead(&self, f: &Fit, t: f64, e: V3) -> ([f64; 2], [f64; 3]) {
        let (at, r) = predict(&f.p, t, e);
        let form = |a: usize, b: usize| -> f64 {
            (0..4).map(|i| r[a][i] * (0..4).map(|j| f.cov[USES[a][i]][USES[b][j]] * r[b][j]).sum::<f64>()).sum()
        };
        (at, [form(0, 0), form(0, 1), form(1, 1)])
    }

    /// Squared distance of a point from the prediction, in errors.
    fn distance(&self, f: &Fit, i: usize) -> f64 {
        let q = &self.points[i];
        let (at, c) = self.ahead(f, q.t, q.e);
        let (dx, dy) = (q.x - at[0], q.y - at[1]);
        let (xx, xy, yy) = (c[0] + 1.0 / q.w, c[1], c[2] + 1.0 / q.w);
        (dx * dx * yy - 2.0 * dx * dy * xy + dy * dy * xx) / (xx * yy - xy * xy)
    }

    fn orbit(&self, p: &Params) -> Orbit {
        let [a, b, va, vb, g, vg] = *p;
        Orbit { time: self.t0, r: self.plane.to_sky([a, b, 1.0]).map(|x| x / g), v: self.plane.to_sky([va, vb, vg]).map(|x| x / g) }
    }
}

/// Sightings by time slice, and by cell of a square map within each slice.
struct Index {
    slice: f64,
    first: f64,
    /// Observer position in each slice that has sightings, and the largest move from it.
    observers: Vec<Option<(V3, f64)>>,
    /// Corner of the map, size of a cell, and cells along a side.
    corner: [f64; 2],
    cell: f64,
    side: usize,
    /// Place and number of each sighting, ordered by slice, row and column; and where each cell starts.
    order: Vec<(f64, f64, u32)>,
    starts: Vec<u32>,
    /// Largest error of a position.
    sigma: f64,
}

impl Index {
    fn new(f: &Field) -> Index {
        let range = |v: &dyn Fn(&Point) -> f64| f.points.iter().map(v).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
        let ((first, last), x, y) = (range(&|p| p.t), range(&|p| p.x), range(&|p| p.y));
        let slice = ((last - first) / 300.0).clamp(0.01, 0.25);
        let n = ((last - first) / slice) as usize + 1;
        // About one sighting per cell.
        let side = ((f.points.len() as f64 / n as f64).sqrt().ceil() as usize).clamp(1, 512);
        let cell = ((x.1 - x.0).max(y.1 - y.0) / side as f64).max(1e-12) * (1.0 + 1e-9);
        let place = |p: &Point| {
            let c = |v: f64, lo: f64| (((v - lo) / cell) as usize).min(side - 1);
            (((p.t - first) / slice) as usize * side + c(p.y, y.0)) * side + c(p.x, x.0)
        };
        let mut starts = vec![0u32; n * side * side + 1];
        f.points.iter().for_each(|p| starts[place(p) + 1] += 1);
        for i in 1..starts.len() {
            starts[i] += starts[i - 1];
        }
        let mut next = starts.clone();
        let mut order = vec![(0.0, 0.0, 0); f.points.len()];
        for (i, p) in f.points.iter().enumerate() {
            let c = &mut next[place(p)];
            order[*c as usize] = (p.x, p.y, i as u32);
            *c += 1;
        }
        let observers = (0..n)
            .map(|s| {
                let v = &order[starts[s * side * side] as usize..starts[(s + 1) * side * side] as usize];
                let e = f.points[v.first()?.2 as usize].e;
                let far = v.iter().map(|q| crate::orbit::norm(crate::orbit::sub(f.points[q.2 as usize].e, e))).fold(0.0, f64::max);
                Some((e, far))
            })
            .collect();
        let sigma = f.points.iter().map(|p| p.w.powf(-0.5)).fold(0.0, f64::max);
        Index { slice, first, observers, corner: [x.0, y.0], cell, side, order, starts, sigma }
    }

    fn time(&self, slice: usize) -> f64 {
        self.first + (slice as f64 + 0.5) * self.slice
    }

    fn range(&self, from: f64, to: f64) -> std::ops::Range<usize> {
        let s = |t: f64| (((t - self.first) / self.slice).floor().max(0.0) as usize).min(self.observers.len());
        s(from)..(s(to) + 1).min(self.observers.len())
    }

    /// Calls `f` for the sightings of a slice in the box around `at`.
    fn near(&self, slice: usize, at: [f64; 2], reach: [f64; 2], mut f: impl FnMut(usize)) {
        let cells = |k: usize| {
            let c = |v: f64| ((v - self.corner[k]) / self.cell).floor();
            let (a, b) = (c(at[k] - reach[k]), c(at[k] + reach[k]));
            (b >= 0.0 && a < self.side as f64).then(|| (a.max(0.0) as usize, (b as usize).min(self.side - 1)))
        };
        let (Some((x0, x1)), Some((y0, y1))) = (cells(0), cells(1)) else { return };
        for y in y0..=y1 {
            let row = (slice * self.side + y) * self.side;
            for q in &self.order[self.starts[row + x0] as usize..self.starts[row + x1 + 1] as usize] {
                if (q.0 - at[0]).abs() <= reach[0] && (q.1 - at[1]).abs() <= reach[1] {
                    f(q.2 as usize);
                }
            }
        }
    }
}

struct Search<'a> {
    field: Field,
    index: Index,
    source: Vec<Option<i64>>,
    opt: &'a Options,
}

impl Search<'_> {
    /// Members of `have` plus everything else that lies on the orbit, refitted along the way, nearest in time first.
    fn grow(&self, have: &[usize], fit: Fit, shell: &Shell) -> Option<(Vec<usize>, Fit)> {
        let (f, gate) = (&self.field, self.opt.gate * self.opt.gate);
        let mut members = have.to_vec();
        let mut fit = fit;
        let span = |m: &[usize]| m.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &i| (a.min(f.points[i].t), b.max(f.points[i].t)));
        let (lo, hi) = span(have);
        let slices = self.index.range(lo, hi);
        // Inside first, then outwards on both sides in turn.
        let mut order: Vec<usize> = slices.clone().collect();
        let (mut a, mut b) = (slices.start, slices.end);
        while a > 0 || b < self.index.observers.len() {
            if a > 0 {
                a -= 1;
                order.push(a);
            }
            if b < self.index.observers.len() {
                order.push(b);
                b += 1;
            }
        }
        let quiet = order.len();
        for (n, s) in order.into_iter().enumerate() {
            let Some((e, moved)) = self.index.observers[s] else { continue };
            let (at, c) = f.ahead(&fit, self.index.time(s), e);
            // Motion within the slice: the observer's and the object's own.
            let slack = 2.0 * moved * fit.p[4] + 0.5 * self.index.slice * shell.escape;
            let reach = [c[0], c[2]].map(|v| (self.opt.gate * 1.1) * (v.sqrt() + self.index.sigma) + slack);
            // The orbit is lost. Nothing further out can be recognised.
            if reach[0].max(reach[1]) > 200e3 * MAS && n < quiet {
                continue;
            }
            let mut found: Vec<(f64, usize)> = Vec::new();
            self.index.near(s, at, reach, |i| {
                if !members.contains(&i) {
                    let d = f.distance(&fit, i);
                    if d < gate {
                        found.push((d, i));
                    }
                }
            });
            found.sort_by(|a, b| a.0.total_cmp(&b.0));
            for (_, i) in found {
                let same = |j: &usize| {
                    (self.source[i].is_some() && self.source[*j] == self.source[i]) || f.points[*j].t == f.points[i].t
                };
                if members.iter().any(same) || f.distance(&fit, i) >= gate {
                    continue;
                }
                members.push(i);
                match f.fit(&members, shell, fit.p, 4) {
                    Some(new) if new.chi2 <= fit.chi2 + gate + 4.0 => fit = new,
                    _ => {
                        members.pop();
                    }
                }
            }
        }
        // Drop what no longer fits.
        while members.len() >= 3 {
            fit = f.fit(&members, shell, fit.p, 8)?;
            let off = |i: usize| {
                let q = &f.points[i];
                let (at, _) = predict(&fit.p, q.t, q.e);
                q.w * ((q.x - at[0]).powi(2) + (q.y - at[1]).powi(2))
            };
            let (k, worst) = members.iter().map(|&i| off(i)).enumerate().max_by(|a, b| a.1.total_cmp(&b.1))?;
            if worst < gate {
                break;
            }
            members.swap_remove(k);
        }
        Some((members, fit))
    }

    /// Groups that start with sighting `a`.
    fn from(&self, a: usize, shell: &Shell, out: &mut Vec<(Vec<usize>, Fit)>) {
        let (f, o) = (&self.field, self.opt);
        let p = &f.points[a];
        let g = shell.centre[4];
        let half = 0.5 * (shell.hi - shell.lo);
        let mut known: HashSet<Vec<usize>> = HashSet::new();
        let mut seconds = Vec::new();
        for s in self.index.range(p.t + o.least_gap, p.t + o.first_gap) {
            let Some((e, moved)) = self.index.observers[s] else { continue };
            let gap = (self.index.time(s) - p.t).max(0.0) + 0.5 * self.index.slice;
            let shift = [0, 1].map(|k| -(e[k] - p.e[k]) + [p.x, p.y][k] * (e[2] - p.e[2]));
            let at = [p.x + g * shift[0], p.y + g * shift[1]];
            let reach = shift.map(|d| shell.escape * gap + half * d.abs() + shell.hi * moved + 2.0 * self.index.sigma);
            self.index.near(s, at, reach, |b| {
                let gap = f.points[b].t - p.t;
                if gap >= o.least_gap && gap <= o.first_gap && !(self.source[a].is_some() && self.source[a] == self.source[b]) {
                    seconds.push(b);
                }
            });
        }
        for b in seconds {
            let gap = f.points[b].t - p.t;
            let v = [f.points[b].x - p.x, f.points[b].y - p.y];
            let rate = |k: usize| (v[k] + g * (f.points[b].e[k] - p.e[k])) / gap;
            // A bound orbit, with room for the distances inside the shell.
            let slack = half * (f.points[b].e[0] - p.e[0]).hypot(f.points[b].e[1] - p.e[1]) / gap;
            if rate(0).hypot(rate(1)) > shell.escape + slack {
                continue;
            }
            let start = [p.x + g * p.e[0] - rate(0) * p.t, p.y + g * p.e[1] - rate(1) * p.t, rate(0), rate(1), g, 0.0];
            let Some(pair) = f.fit(&[a, b], shell, start, 3) else { continue };
            let tb = f.points[b].t;
            let mut thirds = Vec::new();
            for s in self.index.range(tb + o.least_gap, tb + o.second_gap) {
                let Some((e, moved)) = self.index.observers[s] else { continue };
                let (at, c) = f.ahead(&pair, self.index.time(s), e);
                let slack = 2.0 * moved * shell.hi + 0.5 * self.index.slice * shell.escape;
                let reach = [c[0], c[2]].map(|v| o.gate * (v.sqrt() + self.index.sigma) + slack);
                self.index.near(s, at, reach, |i| {
                    let gap = f.points[i].t - tb;
                    let repeat = self.source[i].is_some() && (self.source[i] == self.source[a] || self.source[i] == self.source[b]);
                    if gap >= o.least_gap && gap <= o.second_gap && !repeat && f.distance(&pair, i) < o.gate * o.gate {
                        thirds.push(i);
                    }
                });
            }
            for c in thirds {
                if known.iter().any(|m| m.binary_search(&b).is_ok() && m.binary_search(&c).is_ok()) {
                    continue;
                }
                let Some(fit) = f.fit(&[a, b, c], shell, pair.p, 6) else { continue };
                if fit.chi2 > o.gate * o.gate {
                    continue;
                }
                let Some((mut m, fit)) = self.grow(&[a, b, c], fit, shell) else { continue };
                m.sort_unstable();
                if m.len() >= o.min_members && fit.chi2 <= o.max_chi2 * (2 * m.len() - 6).max(1) as f64 {
                    known.insert(m.clone());
                    out.push((m, fit));
                }
            }
        }
    }
}

/// Finds groups of sightings that lie on one bound orbit each. No sighting is in two groups.
///
/// The map is flat, so call this for fields of up to a few degrees and a few months.
pub fn link(sightings: &[Sighting], opt: &Options) -> Vec<Group> {
    if sightings.len() < opt.min_members.max(3) {
        return Vec::new();
    }
    let mut by_time: Vec<usize> = (0..sightings.len()).collect();
    by_time.sort_by(|&a, &b| sightings[a].time.total_cmp(&sightings[b].time));
    let sorted: Vec<Sighting> = by_time.iter().map(|&i| sightings[i]).collect();
    let field = Field::new(&sorted);
    let index = Index::new(&field);
    let search = Search { source: sorted.iter().map(|s| s.source).collect(), field, index, opt };
    // Distances in steps of a factor 1.6, since speeds and gravity depend on them.
    let steps = ((opt.far / opt.near).ln() / 1.6f64.ln()).ceil().max(1.0) as usize;
    let edge = |i: usize| 1.0 / (opt.near * (opt.far / opt.near).powf(i as f64 / steps as f64));
    let shells: Vec<Shell> = (0..steps).map(|i| Shell::new(edge(i + 1), edge(i))).collect();
    let mut found: Vec<(Vec<usize>, Fit)> = (0..sorted.len())
        .into_par_iter()
        .with_max_len(64)
        .fold(Vec::new, |mut out, a| {
            shells.iter().for_each(|s| search.from(a, s, &mut out));
            out
        })
        .reduce(Vec::new, |mut a, mut b| {
            a.append(&mut b);
            a
        });
    // Sightings per square radian and day around each one, for the score.
    let f = &search.field;
    let extent = |v: &dyn Fn(&Point) -> f64| {
        let (lo, hi) = f.points.iter().map(v).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| (a.min(x), b.max(x)));
        hi - lo
    };
    let area = (extent(&|p| p.x) * extent(&|p| p.y)).max(1e-20);
    let span = extent(&|p| p.t).max(1e-6);
    let density = sorted.len() as f64 / (area * span);
    // The last factor is a day: how long a stretch of time one member accounts for.
    let score = |m: &[usize], fit: &Fit| -> f64 {
        m.iter().skip(3).map(|&i| (f.points[i].w / std::f64::consts::TAU / density).ln()).sum::<f64>() - 0.5 * fit.chi2
    };
    found.sort_by(|a, b| score(&b.0, &b.1).total_cmp(&score(&a.0, &a.1)).then_with(|| a.0.cmp(&b.0)));
    let mut used = vec![false; sorted.len()];
    let mut out = Vec::new();
    for (m, fit) in found {
        if m.iter().any(|&i| used[i]) {
            continue;
        }
        m.iter().for_each(|&i| used[i] = true);
        let residuals = m
            .iter()
            .map(|&i| {
                let q = &f.points[i];
                let (at, _) = predict(&fit.p, q.t, q.e);
                [(q.x - at[0]) / MAS, (q.y - at[1]) / MAS]
            })
            .collect();
        let score = score(&m, &fit);
        out.push(Group { members: m.iter().map(|&i| by_time[i]).collect(), residuals, chi2: fit.chi2, orbit: f.orbit(&fit.p), distance_err: fit.cov[4][4].sqrt() / (fit.p[4] * fit.p[4]), score });
    }
    out
}

/// The same places with the times dealt out again, so that real tracks are gone and everything else is kept.
pub fn shuffled(sightings: &[Sighting], seed: u64) -> Vec<Sighting> {
    let mut rng = Rng::new(seed);
    let mut order: Vec<usize> = (0..sightings.len()).collect();
    rng.shuffle(&mut order);
    sightings.iter().zip(order).map(|(s, i)| Sighting { time: sightings[i].time, observer: sightings[i].observer, ..*s }).collect()
}

/// Scores of the groups found in `rounds` shuffled copies, highest first.
pub fn chance_scores(sightings: &[Sighting], opt: &Options, rounds: usize, seed: u64) -> Vec<(f64, usize)> {
    let mut out: Vec<(f64, usize)> =
        (0..rounds).flat_map(|r| link(&shuffled(sightings, seed + r as u64), opt).into_iter().map(|g| (g.score, g.members.len()))).collect();
    out.sort_by(|a, b| b.0.total_cmp(&a.0));
    out
}

/// Chance groups at least this good expected in one search. With none seen, this is the upper limit `1 / rounds`.
pub fn expected_false(score: f64, chance: &[(f64, usize)], rounds: usize) -> f64 {
    chance.iter().filter(|c| c.0 >= score).count().max(1) as f64 / rounds.max(1) as f64
}
