//! Stars that are steady, change once, and stay at the new brightness.

use crate::{magnitude, median, spread};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Step {
    pub source_id: i64,
    /// Median G before and after.
    pub before: f64,
    pub after: f64,
    /// Scatter before and after, magnitudes.
    pub scatter: [f64; 2],
    pub points: [usize; 2],
    /// Last time at the old level and first at the new one.
    pub from: f64,
    pub to: f64,
    /// Other stars of the same file that changed at the same time.
    pub shared: usize,
}

const FAINTEST: f64 = 18.5;
/// Gaia's first months hold false steps.
const FIRST_DAY: f64 = 1735.0;
const MIN_POINTS: usize = 6;
const MIN_VISITS: usize = 4;
const MIN_STEP: f64 = 0.3;
const MAX_SCATTER: f64 = 0.05;

/// `flux` belongs to the sorted times `t`.
pub fn find(source: i64, t: &[f64], flux: &[f64]) -> Option<Step> {
    let points: Vec<(f64, f64)> = t.iter().zip(flux).filter(|x| *x.0 >= FIRST_DAY && *x.1 > 0.0).map(|(&t, &f)| (t, magnitude(f))).collect();
    let n = points.len();
    if n < 2 * MIN_POINTS {
        return None;
    }
    // A step that lasts must show between the two ends, which rules out nearly every star at once.
    let level = |p: &[(f64, f64)]| median(&mut p.iter().map(|x| x.1).collect::<Vec<_>>());
    let ends = [level(&points[..MIN_POINTS]), level(&points[n - MIN_POINTS..])];
    if (ends[0] - ends[1]).abs() < 0.8 * MIN_STEP || ends[0].min(ends[1]) > FAINTEST {
        return None;
    }
    // The split with the smallest squared scatter on both sides.
    let zero = points[0].1;
    let mut sums = vec![[0.0; 2]];
    for p in &points {
        let (x, l) = (p.1 - zero, sums[sums.len() - 1]);
        sums.push([l[0] + x, l[1] + x * x]);
    }
    let cost = |a: usize, b: usize| (sums[b][1] - sums[a][1]) - (sums[b][0] - sums[a][0]).powi(2) / (b - a) as f64;
    let cut = (MIN_POINTS..=n - MIN_POINTS).min_by(|&a, &b| (cost(0, a) + cost(a, n)).total_cmp(&(cost(0, b) + cost(b, n))))?;
    let sides = [&points[..cut], &points[cut..]];
    let visits = |p: &[(f64, f64)]| 1 + p.windows(2).filter(|w| w[1].0 - w[0].0 > 0.5).count();
    let scatter = sides.map(|p| spread(&p.iter().map(|x| x.1).collect::<Vec<_>>()));
    let [before, after] = sides.map(level);
    let step = (after - before).abs();
    if sides.iter().any(|p| visits(p) < MIN_VISITS) || step < MIN_STEP || scatter.iter().any(|&s| s > MAX_SCATTER || s > step / 6.0) || before.min(after) > FAINTEST {
        return None;
    }
    // Two neighbours under one number: the light curve goes back and forth between their two levels.
    let back = sides.iter().zip([after, before]).map(|(p, other)| p.iter().filter(|x| (x.1 - other).abs() < step / 2.0).count()).sum::<usize>();
    if back > 0 {
        return None;
    }
    Some(Step { source_id: source, before, after, scatter, points: [cut, n - cut], from: points[cut - 1].0, to: points[cut].0, shared: 0 })
}

/// Count for each step the other stars that changed in the same pair of visits.
pub fn count_shared(steps: &mut [Step]) {
    let when: Vec<(f64, f64)> = steps.iter().map(|s| (s.from, s.to)).collect();
    for s in steps.iter_mut() {
        s.shared = when.iter().filter(|w| (w.0 - s.from).abs() < 1.0 && (w.1 - s.to).abs() < 1.0).count() - 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_a_lasting_change_only() {
        let t: Vec<f64> = (0..60).map(|i| 1750.0 + 30.0 * i as f64).collect();
        let curve = |f: &dyn Fn(usize) -> f64| (0..60).map(|i| 1e4 * f(i) * (1.0 + 0.01 * (i as f64 * 2.3).sin())).collect::<Vec<_>>();
        let s = find(1, &t, &curve(&|i| if i < 25 { 1.0 } else { 0.5 })).unwrap();
        assert_eq!((s.points, s.from, s.to), ([25, 35], t[24], t[25]));
        assert!((s.after - s.before - 0.753).abs() < 0.01, "{s:?}");
        assert!(find(1, &t, &curve(&|_| 1.0)).is_none());
        assert!(find(1, &t, &curve(&|i| if (20..30).contains(&i) { 0.5 } else { 1.0 })).is_none());
        // One point back at the old level: two stars under one number.
        assert!(find(1, &t, &curve(&|i| if i < 25 || i == 40 { 1.0 } else { 0.5 })).is_none());
        // A slow fade is not a step.
        assert!(find(1, &t, &curve(&|i| 1.0 - i as f64 / 80.0)).is_none());
    }
}
