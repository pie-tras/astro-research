//! Stars that Gaia stops seeing, or starts to see, while their neighbours are seen all along.
//!
//! A star fainter than Gaia's limit has no measurements, so a search of light curves for dips does not
//! notice that it is gone. The neighbours tell when Gaia looked.

use crate::random;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Lost {
    pub source_id: i64,
    pub g_mag: f64,
    /// Whether it vanished. Otherwise it appeared.
    pub vanished: bool,
    /// Passes over this place in which the star was seen, and those without it after the last of them (or before the first).
    pub seen: usize,
    pub missed: usize,
    /// Last time it was seen, or first time if it appeared, and how many days of passes without it there are.
    pub time: f64,
    pub days: f64,
    /// Whether the brightness changed a lot while the star was seen: a nova, a supernova or another outburst, not a star that went out.
    pub outburst: bool,
    /// Median flux of the three measurements next to the gap, over the star's median.
    pub edge: f64,
    /// Another entry of similar brightness close by, seen when this one is not: probably the same star under another number.
    pub other_entry: Option<i64>,
    /// Times of the full passes in which it was seen, and of those missed after the last or before the first.
    #[serde(skip)]
    passes: [Vec<f64>; 2],
}

/// One star: its number, magnitude, and the times (sorted) and fluxes of its points.
#[derive(Clone, Copy)]
pub struct Star<'a> {
    pub source: i64,
    pub g_mag: f64,
    pub time: &'a [f64],
    pub flux: &'a [f64],
}

pub const FAINTEST: f64 = 19.0;
/// Stars compared with each other. Sorted by number, neighbours in the list are neighbours in the sky.
const GROUP: usize = 25;
const MIN_GROUP: usize = 10;
/// Points of one pass over a group are closer in time than this, days.
const PASS: f64 = 0.01;
/// Share of the group seen in a pass that counts.
const FULL: f64 = 0.7;
const MIN_PASSES: usize = 20;
const MIN_SEEN: usize = 10;
const MIN_VISITS: usize = 8;
const MIN_MISSED: usize = 10;
const MIN_DAYS: f64 = 200.0;
/// Share of the passes in which the star was seen, up to where it vanished.
const STEADY: f64 = 0.8;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Tested {
    pub stars: u64,
    pub fakes: u64,
    pub fakes_found: u64,
}

/// `stars` must be sorted by number. One star in `fake_one_in` is also tested with its later points removed.
pub fn search(stars: &[Star], fake_one_in: f64) -> (Vec<Lost>, Tested) {
    let mut bright: Vec<Star> = stars.iter().copied().filter(|s| s.g_mag < FAINTEST && !s.time.is_empty()).collect();
    bright.sort_by_key(|s| s.source);
    let (mut out, mut tested) = (Vec::new(), Tested::default());
    // Cells of 7 arcminutes, so that a group does not reach across a gap in the list.
    for cell in bright.chunk_by(|a, b| a.source >> 41 == b.source >> 41) {
        let parts = (cell.len() / GROUP).max(1);
        for i in 0..parts {
            group(&cell[i * cell.len() / parts..(i + 1) * cell.len() / parts], fake_one_in, &mut out, &mut tested);
        }
    }
    for l in &mut out {
        l.other_entry = other_entry(l, stars);
    }
    (out, tested)
}

fn group(stars: &[Star], fake_one_in: f64, out: &mut Vec<Lost>, tested: &mut Tested) {
    if stars.len() < MIN_GROUP {
        return;
    }
    let mut all: Vec<(f64, usize)> = stars.iter().enumerate().flat_map(|(i, s)| s.time.iter().map(move |&t| (t, i))).collect();
    all.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
    // Time of each full pass, and who was seen in it.
    let mut passes: Vec<f64> = Vec::new();
    let mut seen: Vec<Vec<bool>> = Vec::new();
    for p in all.chunk_by(|a, b| b.0 - a.0 <= PASS) {
        let mut s = vec![false; stars.len()];
        p.iter().for_each(|x| s[x.1] = true);
        if s.iter().filter(|x| **x).count() as f64 > FULL * stars.len() as f64 {
            passes.push(p[p.len() / 2].0);
            seen.push(s);
        }
    }
    if passes.len() < MIN_PASSES {
        return;
    }
    for (i, s) in stars.iter().enumerate() {
        tested.stars += 1;
        let at: Vec<usize> = (0..passes.len()).filter(|&k| seen[k][i]).collect();
        if let Some(l) = lost(s, &at, &passes) {
            out.push(l);
        }
        if random(s.source, 0) * fake_one_in < 1.0 {
            let last = passes.len() as f64 * (0.3 + 0.5 * random(s.source, 1));
            let at: Vec<usize> = at.into_iter().filter(|&k| (k as f64) < last).collect();
            tested.fakes += 1;
            tested.fakes_found += lost(s, &at, &passes).is_some_and(|l| l.vanished) as u64;
        }
    }
}

/// `at` are the passes in which the star was seen.
fn lost(s: &Star, at: &[usize], passes: &[f64]) -> Option<Lost> {
    let (&first, &last) = (at.first()?, at.last()?);
    if at.len() < MIN_SEEN || (at.len() as f64) < STEADY * (last - first + 1) as f64 {
        return None;
    }
    let (before, after) = (first, passes.len() - 1 - last);
    let vanished = after >= before;
    let (missed, time, days) =
        if vanished { (after, passes[last], passes[passes.len() - 1] - passes[last]) } else { (before, passes[first], passes[first] - passes[0]) };
    if missed < MIN_MISSED || days < MIN_DAYS {
        return None;
    }
    let good: Vec<f64> = s.time.iter().zip(s.flux).filter(|x| x.1.is_finite() && (!vanished || *x.0 < time + 0.5)).map(|x| *x.1).collect();
    // A few visits in a row could be a passing problem in a crowded field.
    let mut visits = vec![passes[first]];
    at.iter().for_each(|&k| if passes[k] - visits[visits.len() - 1] > 10.0 { visits.push(passes[k]) });
    let level = crate::median(&mut good.clone());
    let outburst = good.iter().filter(|&&f| f < 0.6 * level || f > 1.6 * level).count() * 5 > good.len();
    if visits.len() < if outburst { 2 } else { MIN_VISITS } {
        return None;
    }
    let gone = if vanished { &passes[last + 1..] } else { &passes[..first] }.to_vec();
    let near = if vanished { &good[good.len().saturating_sub(3)..] } else { &good[..good.len().min(3)] };
    let edge = crate::median(&mut near.to_vec()) / level;
    Some(Lost { source_id: s.source, g_mag: s.g_mag, vanished, seen: at.len(), missed, time, days, outburst, edge, other_entry: None, passes: [at.iter().map(|&k| passes[k]).collect(), gone] })
}

/// The number of a star tells its cell of 51 arcsec, or of 3.4 arcmin in case the other entry is across an edge.
fn other_entry(l: &Lost, stars: &[Star]) -> Option<i64> {
    fills_gap(l, stars, 35, 1.0).or_else(|| fills_gap(l, stars, 39, 0.1))
}

fn fills_gap(l: &Lost, stars: &[Star], bits: u32, alike: f64) -> Option<i64> {
    let cell = l.source_id >> bits;
    let from = stars.partition_point(|s| s.source >> bits < cell);
    // Share of the passes in which `s` has a point.
    let share = |s: &Star, passes: &[f64]| {
        let hit = |p: f64| s.time.get(s.time.partition_point(|&t| t < p - PASS)).is_some_and(|&t| t <= p + PASS);
        passes.iter().filter(|&&p| hit(p)).count() as f64 / passes.len() as f64
    };
    let fills = |s: &&Star| {
        s.source != l.source_id && (s.g_mag - l.g_mag).abs() < alike && share(s, &l.passes[1]) > 0.6 && share(s, &l.passes[0]) < 0.4
    };
    stars[from..].iter().take_while(|s| s.source >> bits == cell).find(fills).map(|s| s.source)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_the_star_that_is_gone() {
        let passes: Vec<f64> = (0..60).map(|i| 1700.0 + 30.0 * i as f64).collect();
        let flux = vec![1000.0; 60];
        let mut stars: Vec<Star> = (0..30).map(|i| Star { source: i * 1000, g_mag: 17.0, time: &passes, flux: &flux }).collect();
        assert!(search(&stars, f64::INFINITY).0.is_empty());
        stars[7] = Star { time: &passes[..40], flux: &flux[..40], ..stars[7] };
        stars[9] = Star { time: &passes[20..], flux: &flux[20..], ..stars[9] };
        // Seen now and then: too faint or too crowded, not gone.
        let rare: Vec<f64> = passes.iter().copied().step_by(3).take(12).collect();
        stars[11] = Star { time: &rare, flux: &flux[..12], ..stars[11] };
        let (l, t) = search(&stars, 1.0);
        assert_eq!(l.iter().map(|l| (l.source_id, l.vanished, l.seen, l.missed)).collect::<Vec<_>>(), [(7000, true, 40, 20), (9000, false, 40, 20)]);
        assert_eq!((l[0].time, l[0].days, l[0].edge, l[0].other_entry), (passes[39], 600.0, 1.0, None));
        assert_eq!(t.stars, 30);
        assert!(t.fakes == 30 && t.fakes_found >= 28);
    }

    #[test]
    fn a_star_with_two_numbers_is_marked() {
        let passes: Vec<f64> = (0..60).map(|i| 1700.0 + 30.0 * i as f64).collect();
        let flux = vec![1000.0; 60];
        let mut stars: Vec<Star> = (0..30).map(|i| Star { source: i * 1000, g_mag: 17.0, time: &passes, flux: &flux }).collect();
        stars[7] = Star { time: &passes[..30], flux: &flux[..30], ..stars[7] };
        stars[8] = Star { time: &passes[30..], flux: &flux[30..], ..stars[8] };
        let l = search(&stars, f64::INFINITY).0;
        assert_eq!(l.iter().map(|l| l.other_entry).collect::<Vec<_>>(), [Some(8000), Some(7000)]);
    }
}
