//! One-time dips and brightenings: a box that appears once, at no assumed period.
//!
//! Points come in groups, such as one passage across a focal plane or one observing season. Every
//! run of 1 to `max_width` consecutive points of a group is compared with the other points around
//! it. The statistic is the least-squares height of a box over a constant level divided by its
//! error, which is what `astropy.timeseries.BoxLeastSquares` calls the depth signal-to-noise, but
//! here with one box in the whole light curve. Prefix sums make each trial a few operations.

use rayon::prelude::*;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Longest run of points tried.
    pub max_width: usize,
    /// Points used on each side of the box for the level around it. Zero takes the whole group.
    pub side: usize,
    /// Fewest points outside the box.
    pub min_outside: usize,
    /// Report boxes at least this many errors from the level, in either direction.
    pub threshold: f64,
    /// Multiply the errors by the scatter the source really shows, when that is larger.
    pub scale_errors: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { max_width: 3, side: 0, min_outside: 4, threshold: 7.0, scale_errors: true }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Event {
    /// Index of the first point, counted over the whole input, and number of points up to the last.
    pub start: usize,
    pub width: usize,
    /// Level around the box, and the box height relative to it: negative for a dip.
    pub level: f64,
    pub height: f64,
    /// Height over its error, with the sign of the height.
    pub snr: f64,
    /// Reduced chi-squared of the points outside the box. Far above 1, the group is not quiet.
    pub outside_chi2: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Found {
    /// Usable points.
    pub n: usize,
    /// Factor applied to the errors.
    pub error_scale: f64,
}

#[derive(Default)]
struct Scratch {
    index: Vec<usize>,
    /// Running sums of w, w f and w f^2, with f relative to the group's first point.
    sums: Vec<[f64; 3]>,
    sort: Vec<f64>,
    residual: Vec<f64>,
    boxes: Vec<Event>,
}

pub(crate) fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let (low, &mut hi, _) = v.select_nth_unstable_by(n / 2, f64::total_cmp);
    if n % 2 == 1 { hi } else { 0.5 * (hi + low.iter().copied().fold(f64::NEG_INFINITY, f64::max)) }
}

fn usable(f: f64, e: f64) -> bool {
    f.is_finite() && e.is_finite() && e > 0.0
}

/// Robust scatter of the points about their group medians, in units of the errors.
fn error_scale(flux: &[f64], err: &[f64], groups: &[usize], s: &mut Scratch) -> f64 {
    s.residual.clear();
    for g in groups.windows(2) {
        let r = g[0]..g[1];
        s.sort.clear();
        s.sort.extend(flux[r.clone()].iter().zip(&err[r.clone()]).filter(|&(&f, &e)| usable(f, e)).map(|x| x.0));
        let n = s.sort.len();
        if n < 3 {
            continue;
        }
        let m = median(&mut s.sort);
        // A median takes up part of the scatter of the points it was made from.
        let k = (n as f64 / (n - 1) as f64).sqrt();
        s.residual.extend(
            flux[r.clone()].iter().zip(&err[r]).filter(|&(&f, &e)| usable(f, e)).map(|(f, e)| k * (f - m).abs() / e),
        );
    }
    1.4826 * median(&mut s.residual)
}

/// Search one source. `groups` holds the bounds of its groups; points without a usable flux and
/// error are skipped. Events of one group do not overlap, and are appended strongest first.
fn search(flux: &[f64], err: &[f64], groups: &[usize], opt: Options, s: &mut Scratch, out: &mut Vec<Event>) -> Found {
    let mut scale = 1.0;
    if opt.scale_errors {
        // NaN, from too few points, leaves the errors as they are.
        scale = error_scale(flux, err, groups, s).max(1.0);
    }
    let mut total = 0;
    for g in groups.windows(2) {
        s.index.clear();
        s.index.extend((g[0]..g[1]).filter(|&i| usable(flux[i], err[i])));
        let n = s.index.len();
        total += n;
        if n < opt.min_outside + 1 {
            continue;
        }
        let zero = flux[s.index[0]];
        s.sums.clear();
        s.sums.push([0.0; 3]);
        let mut sum = [0.0; 3];
        for &i in &s.index {
            let (w, f) = ((err[i] * scale).powi(-2), flux[i] - zero);
            sum = [sum[0] + w, sum[1] + w * f, sum[2] + w * f * f];
            s.sums.push(sum);
        }
        let diff = |a: usize, b: usize| std::array::from_fn::<f64, 3, _>(|k| s.sums[b][k] - s.sums[a][k]);
        s.boxes.clear();
        for width in 1..=opt.max_width.min(n - opt.min_outside) {
            for a in 0..=n - width {
                let b = a + width;
                let (lo, hi) = if opt.side == 0 { (0, n) } else { (a.saturating_sub(opt.side), (b + opt.side).min(n)) };
                let outside = hi - lo - width;
                if outside < opt.min_outside {
                    continue;
                }
                let (inside, left, right) = (diff(a, b), diff(lo, a), diff(b, hi));
                let o: [f64; 3] = std::array::from_fn(|k| left[k] + right[k]);
                let level = o[1] / o[0];
                let height = inside[1] / inside[0] - level;
                let snr = height / (1.0 / inside[0] + 1.0 / o[0]).sqrt();
                if snr.abs() >= opt.threshold {
                    let start = s.index[a];
                    let chi2 = (o[2] - o[1] * level).max(0.0) / (outside.max(2) - 1) as f64;
                    s.boxes.push(Event {
                        start,
                        width: s.index[b - 1] + 1 - start,
                        level: level + zero,
                        height: height / (level + zero),
                        snr,
                        outside_chi2: chi2,
                    });
                }
            }
        }
        s.boxes.sort_by(|x, y| y.snr.abs().total_cmp(&x.snr.abs()).then(x.start.cmp(&y.start)));
        let first = out.len();
        for e in &s.boxes {
            if out[first..].iter().all(|k| e.start + e.width <= k.start || k.start + k.width <= e.start) {
                out.push(*e);
            }
        }
    }
    Found { n: total, error_scale: scale }
}

/// Search many sources. `groups` holds the bounds of all groups in the point arrays, and source `i`
/// owns the groups `sources[i]..sources[i + 1]`. Returns the events of each source.
pub fn find(flux: &[f64], err: &[f64], groups: &[usize], sources: &[usize], opt: Options) -> Vec<(Found, Vec<Event>)> {
    assert!(flux.len() == err.len() && opt.max_width > 0 && opt.min_outside > 0);
    (0..sources.len().saturating_sub(1))
        .into_par_iter()
        .map_init(Scratch::default, |s, i| {
            let mut out = Vec::new();
            let found = search(flux, err, &groups[sources[i]..=sources[i + 1]], opt, s, &mut out);
            (found, out)
        })
        .collect()
}

/// Bounds of the groups of one time-ordered light curve: a new group starts after a gap longer than
/// `gap`, in the unit of `time`.
pub fn split_at_gaps(time: &[f64], gap: f64) -> Vec<usize> {
    let mut out = vec![0];
    out.extend((1..time.len()).filter(|&i| time[i] - time[i - 1] > gap));
    if !time.is_empty() {
        out.push(time.len());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(flux: &[f64], opt: Options) -> Vec<Event> {
        let err = vec![1.0; flux.len()];
        find(flux, &err, &[0, flux.len()], &[0, 1], opt).remove(0).1
    }

    const OPT: Options = Options { max_width: 3, side: 0, min_outside: 4, threshold: 7.0, scale_errors: false };

    #[test]
    fn finds_one_dip_and_one_bump() {
        let mut f = vec![100.0; 40];
        f[10] = 80.0;
        f[30] = 110.0;
        f[31] = 110.0;
        let e = run(&f, Options { side: 5, ..OPT });
        assert_eq!(e.len(), 2);
        assert_eq!((e[0].start, e[0].width, e[1].start, e[1].width), (10, 1, 30, 2));
        assert!((e[0].height + 0.2).abs() < 1e-12 && (e[1].height - 0.1).abs() < 1e-12);
        assert!((e[0].snr + 20.0 / 1.1f64.sqrt()).abs() < 1e-9 && e[0].outside_chi2 < 1e-9);
    }

    #[test]
    fn skips_missing_points_and_short_groups() {
        let mut f = vec![100.0; 9];
        f[3] = f64::NAN;
        f[4] = 50.0;
        assert_eq!(run(&f, OPT)[0].start, 4);
        assert!(run(&[100.0, 50.0, 100.0], OPT).is_empty());
        assert!(run(&[], OPT).is_empty());
    }

    #[test]
    fn gaps() {
        assert_eq!(split_at_gaps(&[0.0, 1.0, 5.0, 6.0], 2.0), [0, 2, 4]);
        assert!(split_at_gaps(&[], 2.0) == [0]);
    }
}
