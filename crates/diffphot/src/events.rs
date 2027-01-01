//! Group detections of single frames into events: things that stay in place, and things that move.

use crate::align::Offset;
use crate::detect::Detection;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

/// One detection placed on the reference grid.
#[derive(Debug, Clone, Copy)]
pub struct Hit {
    pub epoch: usize,
    /// Reference pixel, with the frame's sub-pixel offset taken out.
    pub x: f64,
    pub y: f64,
    /// Whole-pixel position on the detector.
    pub detector: (i32, i32),
    pub snr: f64,
}

impl Hit {
    pub fn new(epoch: usize, d: &Detection, offset: &Offset, shift: (i32, i32)) -> Hit {
        let offset = offset.at(d.x, d.y);
        let detector = (d.x.round() as i32 + shift.0, d.y.round() as i32 + shift.1);
        Hit { epoch, x: d.x - offset.0, y: d.y - offset.1, detector, snr: d.snr }
    }
}

/// Position against time: `x + vx (t - t0)`.
#[derive(Debug, Clone, Copy)]
pub struct Track {
    pub t0: f64,
    pub x: f64,
    pub y: f64,
    pub vx: f64,
    pub vy: f64,
}

impl Track {
    pub fn at(&self, t: f64) -> (f64, f64) {
        (self.x + self.vx * (t - self.t0), self.y + self.vy * (t - self.t0))
    }
}

type Cells = HashMap<(i32, i32), Vec<usize>>;

fn cells(hits: &[Hit], size: f64) -> Cells {
    let mut c = Cells::new();
    for (i, h) in hits.iter().enumerate() {
        c.entry(((h.x / size).floor() as i32, (h.y / size).floor() as i32)).or_default().push(i);
    }
    c
}

fn near(c: &Cells, size: f64, x: f64, y: f64) -> impl Iterator<Item = usize> + '_ {
    let (a, b) = ((x / size).floor() as i32, (y / size).floor() as i32);
    (-1..=1).flat_map(move |i| (-1..=1).map(move |j| (a + i, b + j))).filter_map(|k| c.get(&k)).flatten().copied()
}

/// Hits within `radius` of each other in at least `min` frames, strongest first. Marks the hits it uses. Groups that
/// follow the detector instead of the sky through the dithers are bad pixels; they are marked used and dropped.
pub fn stationary(hits: &[Hit], used: &mut [bool], radius: f64, min: usize) -> Vec<Vec<usize>> {
    let grid = cells(hits, radius);
    let mut on_detector: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (i, h) in hits.iter().enumerate() {
        on_detector.entry(h.detector).or_default().push(i);
    }
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by(|&a, &b| hits[b].snr.abs().total_cmp(&hits[a].snr.abs()));
    let mut out = Vec::new();
    for s in order {
        if used[s] {
            continue;
        }
        let h = hits[s];
        let close = |i: &usize| (hits[*i].x - h.x).hypot(hits[*i].y - h.y) <= radius;
        let group: Vec<usize> = near(&grid, radius, h.x, h.y).filter(|i| !used[*i]).filter(close).collect();
        let frames: HashSet<usize> = group.iter().map(|&i| hits[i].epoch).collect();
        if frames.len() < min {
            continue;
        }
        let elsewhere: HashSet<usize> = on_detector[&h.detector].iter().filter(|i| !close(i)).map(|&i| hits[i].epoch).collect();
        group.iter().for_each(|&i| used[i] = true);
        if elsewhere.len() >= 2.max(frames.len() / 2) {
            on_detector[&h.detector].iter().for_each(|&i| used[i] = true);
            continue;
        }
        out.push(group);
    }
    out
}

/// Straight tracks through brightenings that nothing else explains. `rate` is the range of speeds in pixels per hour,
/// and `exposure` the length of one image in days, over which a fast object leaves a trail.
#[allow(clippy::too_many_arguments)]
pub fn moving(hits: &[Hit], used: &mut [bool], times: &[f64], rate: (f64, f64), tolerance: f64, exposure: f64, min: usize) -> Vec<(Track, Vec<usize>)> {
    let mut by_epoch: Vec<Vec<usize>> = vec![Vec::new(); times.len()];
    for (i, h) in hits.iter().enumerate() {
        if !used[i] && h.snr > 0.0 {
            by_epoch[h.epoch].push(i);
        }
    }
    let size = 8.0f64;
    let grids: Vec<Cells> = by_epoch
        .iter()
        .map(|v| {
            let mut c = Cells::new();
            v.iter().for_each(|&i| c.entry(((hits[i].x / size).floor() as i32, (hits[i].y / size).floor() as i32)).or_default().push(i));
            c
        })
        .collect();
    let follow = |t: &Track, used: &[bool]| -> Vec<usize> {
        (0..times.len())
            .filter_map(|e| {
                let (x, y) = t.at(times[e]);
                let d = |i: usize| (hits[i].x - x).hypot(hits[i].y - y);
                near(&grids[e], size, x, y).filter(|&i| !used[i] && d(i) <= tolerance).min_by(|&a, &b| d(a).total_cmp(&d(b)))
            })
            .collect()
    };
    // Pairs a few frames apart fix the speed well enough to look for the rest.
    let mut found: Vec<(Track, Vec<usize>)> = (0..times.len())
        .into_par_iter()
        .flat_map_iter(|e| {
            let mut local = Vec::new();
            for f in e + 2..(e + 6).min(times.len()) {
                let dt = times[f] - times[e];
                let (lo, hi) = (rate.0 * dt * 24.0, rate.1 * dt * 24.0);
                for &a in &by_epoch[e] {
                    let reach = (hi / size).ceil() as i32;
                    let (ca, cb) = ((hits[a].x / size).floor() as i32, (hits[a].y / size).floor() as i32);
                    for i in ca - reach..=ca + reach {
                        for j in cb - reach..=cb + reach {
                            for &b in grids[f].get(&(i, j)).into_iter().flatten() {
                                let (dx, dy) = (hits[b].x - hits[a].x, hits[b].y - hits[a].y);
                                if !(lo..=hi).contains(&dx.hypot(dy)) {
                                    continue;
                                }
                                let mut t = Track { t0: times[e], x: hits[a].x, y: hits[a].y, vx: dx / dt, vy: dy / dt };
                                // Widen from the nearby frames to all of them, refitting as it goes.
                                let mut m = follow(&t, used);
                                for _ in 0..4 {
                                    if m.len() < 3 {
                                        break;
                                    }
                                    t = line(hits, &m, times);
                                    m = follow(&t, used);
                                }
                                if m.len() >= min {
                                    local.push((t, m));
                                }
                            }
                        }
                    }
                }
            }
            local
        })
        .collect();
    found.sort_by(|(ta, ma), (tb, mb)| {
        mb.len()
            .cmp(&ma.len())
            .then_with(|| ma.cmp(mb))
            .then_with(|| ta.t0.total_cmp(&tb.t0))
            .then_with(|| ta.x.total_cmp(&tb.x))
            .then_with(|| ta.y.total_cmp(&tb.y))
    });
    let mut out: Vec<(Track, Vec<usize>)> = Vec::new();
    for (t, m) in found {
        let left: Vec<usize> = m.into_iter().filter(|&i| !used[i]).collect();
        let speed = t.vx.hypot(t.vy) / 24.0;
        if left.len() >= min && speed >= rate.0 && speed <= rate.1 {
            left.iter().for_each(|&i| used[i] = true);
            let t = line(hits, &left, times);
            // Pieces of one trail follow the same line a little apart.
            let same = |o: &(Track, Vec<usize>)| {
                let (x, y) = o.0.at(t.t0);
                (o.0.vx - t.vx).hypot(o.0.vy - t.vy) < 0.05 * t.vx.hypot(t.vy) && (x - t.x).hypot(y - t.y) < t.vx.hypot(t.vy) * exposure + 3.0
            };
            if !out.iter().any(same) {
                out.push((t, left));
            }
        }
    }
    out
}

fn line(hits: &[Hit], m: &[usize], times: &[f64]) -> Track {
    let n = m.len() as f64;
    let mean = |f: &dyn Fn(usize) -> f64| m.iter().map(|&i| f(i)).sum::<f64>() / n;
    let t0 = mean(&|i| times[hits[i].epoch]);
    let (x, y) = (mean(&|i| hits[i].x), mean(&|i| hits[i].y));
    let tt = mean(&|i| (times[hits[i].epoch] - t0).powi(2)).max(1e-30);
    let vx = mean(&|i| (times[hits[i].epoch] - t0) * hits[i].x) / tt;
    let vy = mean(&|i| (times[hits[i].epoch] - t0) * hits[i].y) / tt;
    Track { t0, x, y, vx, vy }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(epoch: usize, x: f64, y: f64) -> Hit {
        Hit { epoch, x, y, detector: (x as i32 + (epoch % 3) as i32 * 2, y as i32), snr: 10.0 }
    }

    #[test]
    fn separates_fixed_moving_and_bad_pixels() {
        let times: Vec<f64> = (0..20).map(|i| i as f64 / 288.0).collect();
        let mut h = Vec::new();
        for e in 0..20 {
            h.push(hit(e, 100.2, 50.0 + 0.1 * (e % 2) as f64));
            h.push(hit(e, 300.0 + 2.0 * e as f64, 200.0 - 1.5 * e as f64));
            // The same detector pixel at three places on the sky.
            h.push(Hit { detector: (500, 500), ..hit(e, 500.0 + 2.0 * (e % 3) as f64, 500.0) });
        }
        let mut used = vec![false; h.len()];
        let s = stationary(&h, &mut used, 1.0, 3);
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].len(), 20);
        let m = moving(&h, &mut used, &times, (3.0, 60.0), 1.0, 0.003, 6);
        assert_eq!(m.len(), 1);
        assert!((m[0].0.vx / 24.0 - 24.0).abs() < 1e-6 && m[0].1.len() == 20);
    }
}
