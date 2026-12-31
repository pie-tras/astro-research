//! The same searches in the common tables, for a survey that takes images, such as ZTF.
//!
//! Gaia's searches rely on its few, well separated visits. Here there are hundreds of points, so the search for lasting
//! changes gets the median of each month, and a star has vanished if images that go deep enough no longer show it.

use crate::eclipses::{self, Change, Outcome, Shape};
use crate::levels::{self, Step};
use crate::{G_ZERO, magnitude, median, random};
use anyhow::{Context, Result};
use photdata::schema::Table;
use photdata::store::{self, Store};
use photdata::{AB_UJY, column, sky};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::ops::Range;
use std::path::Path;

/// Days in a bin, and fewest nights in one.
const BIN: f64 = 30.0;
const NIGHTS: usize = 3;
/// A star this many times brighter than the faintest visible one cannot be missed by chance.
const CLEAR: f64 = 4.0;
/// Share of the clear images that must show a star while it is there.
const SEEN: f64 = 0.95;
/// Images that must all miss it at the end or at the start, and the days they cover.
const MISSED: usize = 20;
const MISSED_DAYS: f64 = 60.0;
/// An image and a point belong together if their times agree to this, days. Images are at least 30 s apart.
const SAME: f64 = 15.0 / 86400.0;
/// Stars closer to the edge of the field than this, arcsec, are not tested for vanishing: a small change of pointing loses them.
const EDGE: f64 = 90.0;
const FAKE_ONE_IN: f64 = 10.0;

/// A star that images stopped, or started, to show.
#[derive(Clone, Debug)]
pub struct Lost {
    pub source_id: i64,
    /// Seen first and then not.
    pub vanished: bool,
    pub mag: f64,
    /// Clear images that showed it while it was there, and all of them then.
    pub seen: usize,
    pub of: usize,
    pub missed: usize,
    pub time: f64,
    /// Between the first and last image that missed it.
    pub days: f64,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Counts {
    pub stars: usize,
    pub steady: usize,
    pub fake_steps: usize,
    pub fake_steps_found: usize,
    pub watched: usize,
    pub fake_lost: usize,
    pub fake_lost_found: usize,
    pub pairs: usize,
    pub pairs_tested: usize,
    pub pairs_erased_found: usize,
    pub pairs_halved_found: usize,
}

#[derive(Clone, Debug, Default)]
pub struct Found {
    pub section: String,
    pub counts: Counts,
    pub steps: Vec<Step>,
    pub lost: Vec<Lost>,
    /// With the source_id of this dataset. The magnitude is that of the star here too.
    pub eclipses: Vec<Change>,
}

/// The median of each month with enough nights. Times must be sorted.
pub fn monthly(t: &[f64], flux: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut out = (Vec::new(), Vec::new());
    let mut a = 0;
    while a < t.len() {
        let b = a + t[a..].partition_point(|x| *x < t[a] + BIN);
        let nights = 1 + t[a..b].windows(2).filter(|w| w[1] - w[0] > 0.5).count();
        if nights >= NIGHTS {
            out.0.push(median(&mut t[a..b].to_vec()));
            out.1.push(median(&mut flux[a..b].to_vec()));
        }
        a = b;
    }
    out
}

/// `images` are the times and depths of every image of the place, in order, and `t` the times at which the star was seen.
pub fn vanished(source: i64, mag: f64, flux: f64, t: &[f64], images: &[(f64, f64)]) -> Option<Lost> {
    let clear: Vec<(f64, bool)> = images
        .iter()
        .filter(|i| flux > CLEAR * i.1)
        .map(|&(at, _)| {
            let k = t.partition_point(|x| *x < at - SAME);
            (at, t.get(k).is_some_and(|x| *x <= at + SAME))
        })
        .collect();
    let first = clear.iter().position(|c| c.1)?;
    let last = clear.iter().rposition(|c| c.1)?;
    let (before, after) = (&clear[..first], &clear[last + 1..]);
    let days = |m: &[(f64, bool)]| if m.is_empty() { 0.0 } else { m[m.len() - 1].0 - m[0].0 };
    let long = |m: &[(f64, bool)]| m.len() >= MISSED && days(m) >= MISSED_DAYS;
    let there = &clear[first..=last];
    let seen = there.iter().filter(|c| c.1).count();
    if seen < MISSED || (seen as f64) < SEEN * there.len() as f64 || !(long(before) || long(after)) {
        return None;
    }
    let vanished = long(after);
    let missed = if vanished { after } else { before };
    let time = if vanished { clear[last].0 } else { clear[first].0 };
    Some(Lost { source_id: source, vanished, mag, seen, of: there.len(), missed: missed.len(), time, days: days(missed) })
}

/// Gaia's shape with the frequency that fits these points best. Over the longer time of another survey, Gaia's own drifts out
/// of phase, which looks like an eclipse that got shallower.
pub fn refined(s: &Shape, t: &[f64], flux: &[f64]) -> Shape {
    let y: Vec<f64> = flux.iter().map(|&f| magnitude(f)).collect();
    let mid = 0.5 * (t[0] + t[t.len() - 1]);
    let span = (t[t.len() - 1] - t[0]).max(1.0);
    let at = |df: f64| {
        // The phase may be off as well.
        (0..24).map(move |k| {
            let frequency = s.frequency + df;
            // Keeps the phase at the middle of the points, moved by k / 24.
            let phase = s.phase(mid) + f64::from(k) / 24.0;
            Shape { frequency, reference_time: mid - phase / frequency, ..*s }
        })
    };
    // Steps of a tenth of a turn over the whole time, up to three turns either way.
    let step = 0.1 / span;
    let misfit = |c: &Shape| {
        let mut n = [0.0; 5];
        for (&t, &y) in t.iter().zip(&y).filter(|x| x.1.is_finite()) {
            let m = c.model(c.phase(t));
            for (a, b) in n.iter_mut().zip([1.0, m, y, m * m, m * y]) {
                *a += b;
            }
        }
        // Share of the scatter that a scaled model explains.
        let (cov, var) = (n[4] - n[1] * n[2] / n[0], n[3] - n[1] * n[1] / n[0]);
        if var > 0.0 { -cov.max(0.0).powi(2) / var } else { 0.0 }
    };
    let best = (-30..=30).flat_map(|k| at(f64::from(k) * step)).map(|c| (misfit(&c), c)).min_by(|a, b| a.0.total_cmp(&b.0));
    best.map_or(*s, |b| b.1)
}

/// Distance in arcsec from a place to the outline of the field.
fn edge(corners: &[f64], ra: f64, dec: f64) -> f64 {
    let p: Vec<(f64, f64)> = corners.as_chunks::<2>().0.iter().map(|c| sky::offset(ra, dec, c[0], c[1])).collect();
    let line = |i: usize| {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        (a.0 * b.1 - a.1 * b.0).abs() / (b.0 - a.0).hypot(b.1 - a.1)
    };
    3600.0 * (0..p.len()).map(line).fold(f64::INFINITY, f64::min)
}

struct Curves {
    id: Vec<i64>,
    at: Vec<Range<usize>>,
    t: Vec<f64>,
    /// In the unit in which [`magnitude`] gives AB magnitudes.
    f: Vec<f64>,
    e: Vec<f64>,
}

fn curves(path: &Path) -> Result<Curves> {
    let scale = 10f64.powf(0.4 * (G_ZERO - AB_UJY));
    let mut c = Curves { id: vec![], at: vec![], t: vec![], f: vec![], e: vec![] };
    for b in store::read(path, Table::Measurements, &["source_id", "time", "flux", "flux_err", "flag"], None)? {
        let (id, flag) = (column::ids(&b, "source_id")?, column::flags(&b, "flag")?);
        let [t, f, e] = ["time", "flux", "flux_err"].map(|n| column::numbers(&b, n));
        let (t, f, e) = (t?, f?, e?);
        for i in (0..id.len()).filter(|&i| flag[i] == 0 && f[i].is_finite() && e[i] > 0.0) {
            if c.id.last() != Some(&id[i]) {
                c.id.push(id[i]);
                c.at.push(c.t.len()..c.t.len());
            }
            c.t.push(t[i]);
            c.f.push(f[i] * scale);
            c.e.push(e[i] * scale);
            c.at.last_mut().unwrap().end += 1;
        }
    }
    Ok(c)
}

/// Sources far enough from the edge of every image, by number.
fn inner(sources: &Path, exposures: &Path) -> Result<HashSet<i64>> {
    let first = store::read(exposures, Table::Exposures, &["corners"], None)?;
    let corners = first.first().map(|b| column::f64_rows(b, "corners")).transpose()?.and_then(|c| c.into_iter().next()).unwrap_or_default();
    let mut out = HashSet::new();
    for b in store::read(sources, Table::Sources, &["source_id", "ra", "dec"], None)? {
        let (id, ra, dec) = (column::ids(&b, "source_id")?, column::numbers(&b, "ra")?, column::numbers(&b, "dec")?);
        out.extend((0..id.len()).filter(|&i| edge(&corners, ra[i], dec[i]) > EDGE).map(|i| id[i]));
    }
    Ok(out)
}

fn images(path: &Path) -> Result<Vec<(f64, f64)>> {
    let scale = 10f64.powf(0.4 * (G_ZERO - AB_UJY));
    let mut out = Vec::new();
    for b in store::read(path, Table::Exposures, &["time", "depth", "used"], None)? {
        let (t, d, used) = (column::numbers(&b, "time")?, column::numbers(&b, "depth")?, column::truths(&b, "used")?);
        out.extend((0..t.len()).filter(|&i| used[i] && d[i] > 0.0).map(|i| (t[i], d[i] * scale)));
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(out)
}

/// Gaia's number of each matched source of a dataset.
pub fn gaia_numbers(store: &Store, dataset: &str) -> Result<HashMap<i64, i64>> {
    let mut anchors = HashMap::new();
    let mut matches = Vec::new();
    for b in store.read(Table::Objects, None, &["object_id", "dataset", "source_id", "relation"], None)? {
        let (object, id) = (column::ids(&b, "object_id")?, column::ids(&b, "source_id")?);
        let (set, relation) = (column::texts(&b, "dataset")?, column::texts(&b, "relation")?);
        for i in 0..id.len() {
            match (relation[i].as_deref(), set[i].as_deref()) {
                (Some("anchor"), Some(photdata::gaia::DR4)) => _ = anchors.insert(object[i], id[i]),
                (Some("match"), Some(d)) if d == dataset => matches.push((id[i], object[i])),
                _ => {}
            }
        }
    }
    Ok(matches.into_iter().filter_map(|(id, object)| Some((id, *anchors.get(&object)?))).collect())
}

/// Search every section of a dataset. `shapes` are Gaia's eclipsing pairs, sorted, and `gaia` tells which of them a source is.
pub fn search(store: &Store, dataset: &str, shapes: &[Shape], gaia: &HashMap<i64, i64>) -> Result<Vec<Found>> {
    store
        .files(Table::Measurements, Some(dataset))?
        .iter()
        .map(|path| {
            let section = path.file_stem().context("no file name")?.to_string_lossy().into_owned();
            let c = curves(path)?;
            let exposures = store.path(Table::Exposures, dataset, &section)?;
            let inner = inner(&store.path(Table::Sources, dataset, &section)?, &exposures)?;
            Ok(one(section, &c, &images(&exposures)?, &inner, shapes, gaia))
        })
        .collect()
}

fn one(section: String, c: &Curves, images: &[(f64, f64)], inner: &HashSet<i64>, shapes: &[Shape], gaia: &HashMap<i64, i64>) -> Found {
    let parts: Vec<Found> = (0..c.id.len())
        .into_par_iter()
        .map(|i| {
            let (id, r) = (c.id[i], c.at[i].clone());
            let (t, f, e) = (&c.t[r.clone()], &c.f[r.clone()], &c.e[r]);
            let mut out = Found { counts: Counts { stars: 1, ..Default::default() }, ..Default::default() };
            let n = &mut out.counts;

            let (bt, bf) = monthly(t, f);
            if bt.len() >= 12 {
                n.steady = 1;
                out.steps.extend(levels::find(id, &bt, &bf));
                if random(id, 1) < 1.0 / FAKE_ONE_IN {
                    // Fades by half a magnitude at some time in the middle half.
                    let cut = (bt.len() as f64 * (0.25 + 0.5 * random(id, 2))) as usize;
                    let fake: Vec<f64> = bf.iter().enumerate().map(|(k, f)| if k < cut { *f } else { 0.631 * f }).collect();
                    n.fake_steps = 1;
                    n.fake_steps_found = levels::find(id, &bt, &fake).is_some() as usize;
                }
            }

            let flux = median(&mut f.to_vec());
            let mag = magnitude(flux);
            if inner.contains(&id) && images.iter().filter(|i| flux > CLEAR * i.1).count() >= 3 * MISSED {
                n.watched = 1;
                out.lost.extend(vanished(id, mag, flux, t, images));
                if random(id, 3) < 1.0 / FAKE_ONE_IN {
                    let cut = (t.len() as f64 * (0.25 + 0.5 * random(id, 4))) as usize;
                    n.fake_lost = 1;
                    n.fake_lost_found = vanished(id, mag, flux, &t[..cut], images).is_some_and(|l| l.vanished) as usize;
                }
            }

            if let Some(s) = gaia.get(&id).and_then(|g| Some(&shapes[shapes.binary_search_by_key(g, |s| s.source).ok()?])) {
                n.pairs = 1;
                let s = &refined(s, t, f);
                let strong = |keep| matches!(eclipses::test(s, t, f, e, keep), Outcome::Changed(c) if c.grade == eclipses::Grade::Strong);
                match eclipses::test(s, t, f, e, 1.0) {
                    Outcome::Untested => {}
                    o => {
                        n.pairs_tested = 1;
                        n.pairs_erased_found = strong(0.0) as usize;
                        n.pairs_halved_found = strong(0.5) as usize;
                        if let Outcome::Changed(c) = o {
                            out.eclipses.push(Change { source_id: id, ..c });
                        }
                    }
                }
            }
            out
        })
        .collect();
    let mut all = Found { section, ..Default::default() };
    for p in parts {
        let (a, b) = (&mut all.counts, p.counts);
        for (x, y) in [
            (&mut a.stars, b.stars), (&mut a.steady, b.steady), (&mut a.fake_steps, b.fake_steps), (&mut a.fake_steps_found, b.fake_steps_found),
            (&mut a.watched, b.watched), (&mut a.fake_lost, b.fake_lost), (&mut a.fake_lost_found, b.fake_lost_found), (&mut a.pairs, b.pairs),
            (&mut a.pairs_tested, b.pairs_tested), (&mut a.pairs_erased_found, b.pairs_erased_found), (&mut a.pairs_halved_found, b.pairs_halved_found),
        ] {
            *x += y;
        }
        all.steps.extend(p.steps);
        all.lost.extend(p.lost);
        all.eclipses.extend(p.eclipses);
    }
    levels::count_shared(&mut all.steps);
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_star_is_lost_only_where_images_could_show_it() {
        let images: Vec<(f64, f64)> = (0..200).map(|i| (3000.0 + 3.0 * i as f64, if i % 5 == 0 { 50.0 } else { 1.0 })).collect();
        let all: Vec<f64> = images.iter().filter(|i| i.1 < 10.0).map(|i| i.0 + 5e-5).collect();
        assert!(vanished(1, 18.0, 20.0, &all, &images).is_none());
        let l = vanished(1, 18.0, 20.0, &all[..100], &images).unwrap();
        assert!(l.vanished && l.missed == 60 && l.seen == 100 && l.of == 100, "{l:?}");
        assert!(!vanished(1, 18.0, 20.0, &all[100..], &images).unwrap().vanished);
        // Too faint for the images: nothing follows from not seeing it.
        assert!(vanished(1, 21.0, 2.0, &all[..100], &images).is_none());
        // Seen on and off, as at the edge of a detector.
        let some: Vec<f64> = all[..100].iter().copied().step_by(2).collect();
        assert!(vanished(1, 18.0, 20.0, &some, &images).is_none());
    }

    #[test]
    fn finds_the_period_again() {
        let s = Shape { source: 1, reference_time: 3000.0, frequency: 3.4, eclipse: [[0.1, 0.05, 0.3], [0.6, 0.05, 0.2]], cosine: [0.0, 0.0] };
        let t: Vec<f64> = (0..400).map(|i| 3000.0 + 6.9137 * i as f64).collect();
        // Over the whole time the true frequency gets ahead by almost a turn.
        let truth = Shape { frequency: 3.4 + 0.9 / 2760.0, ..s };
        let f: Vec<f64> = t.iter().map(|&t| 1e4 * 10f64.powf(-0.4 * truth.model(truth.phase(t)))).collect();
        let e = vec![50.0; t.len()];
        let r = refined(&s, &t, &f);
        assert!((r.frequency - truth.frequency).abs() < 0.06 / 2760.0, "{}", (r.frequency - truth.frequency) * 2760.0);
        assert!(matches!(eclipses::test(&r, &t, &f, &e, 1.0), Outcome::Steady));
        assert!(matches!(eclipses::test(&r, &t, &f, &e, 0.0), Outcome::Changed(_)));
    }

    #[test]
    fn distance_to_the_edge() {
        let square = [10.0, 0.0, 11.0, 0.0, 11.0, 1.0, 10.0, 1.0];
        assert!((edge(&square, 10.1, 0.5) - 360.0).abs() < 0.1);
    }

    #[test]
    fn months_hide_single_bad_points() {
        let t: Vec<f64> = (0..600).map(|i| 3000.0 + 3.0 * i as f64).collect();
        let mut f: Vec<f64> = (0..600).map(|i| if i < 300 { 1e4 } else { 5e3 }).collect();
        for i in (0..600).step_by(37) {
            // A point at the other level looks like two stars under one number.
            f[i] = if i < 300 { 5e3 } else { 1e4 };
        }
        assert!(levels::find(1, &t, &f).is_none());
        let (bt, bf) = monthly(&t, &f);
        assert_eq!(bt.len(), 60);
        assert!((levels::find(1, &bt, &bf).unwrap().from - 3900.0).abs() < 31.0);
    }
}
