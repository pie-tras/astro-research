//! Decide which one-time events of a light curve search to believe.
//!
//! [`measure`] turns each event into a few numbers, using the star's other points, its BP and RP
//! fluxes and the stars observed at the same moment. [`judge`] compares those with [`Limits`].
//! Nothing here reads files or the network, and no event is removed: each gets a [`Verdict`].

use crate::events::{Event, Found, median};
use rayon::prelude::*;

/// Raised whenever the verdict on an unchanged event can change.
pub const VERSION: u32 = 3;

/// Light curves of many stars, sorted by time within each star. Missing values are NaN.
///
/// `bp`, `rp` (flux and error), `n_ccd`, `window` and `transit` may be empty, which skips the tests that need them.
#[derive(Clone, Copy, Default)]
pub struct Curves<'a> {
    /// Star `i` owns the points `offsets[i]..offsets[i + 1]`.
    pub offsets: &'a [usize],
    pub time: &'a [f64],
    pub flux: &'a [f64],
    pub err: &'a [f64],
    pub bp: [&'a [f64]; 2],
    pub rp: [&'a [f64]; 2],
    /// CCDs that went into each flux (`g_n_obs`).
    pub n_ccd: &'a [i32],
    /// Gaia's `transit_acq_flags`, which tell how the pixels around the star were read out.
    pub window: &'a [i32],
    /// Gaia's `transit_id`, which tells where on the detectors and when on board the star was seen.
    pub transit: &'a [i64],
}

/// Change of one band during an event, relative to the star's usual flux in it.
#[derive(Clone, Copy, Debug)]
pub struct Change {
    pub height: f64,
    pub err: f64,
}

const NONE: Change = Change { height: f64::NAN, err: f64::NAN };

#[derive(Clone, Copy, Debug)]
pub struct Measures {
    /// Length of the whole excursion in points, which can be longer than the event that was found.
    pub points: usize,
    /// Change during the event, against the median of all points outside the excursion.
    pub g: Change,
    pub bp: Change,
    pub rp: Change,
    /// Points outside the excursion, and those of them more than 5 errors from the median.
    pub outside: usize,
    pub outliers: usize,
    /// Points outside the excursion at which BP and RP, by themselves, confirm the event as well as
    /// they do during it. Counted only if they do.
    pub chance_colour: usize,
    /// Fewest CCDs in any flux of the event.
    pub n_ccd: i32,
    /// The pixels were read out in another way than for most of the star's points.
    pub other_window: bool,
    /// Events of the same sign in other stars within 2 s and within 10 s of any point of this one: their
    /// excess over the number expected from the average rate, in units of its Poisson scatter.
    pub shared: [f64; 2],
    /// The same excess within half an hour and within a day, counting only events that nothing else rejects, and
    /// their number over the expected one. For rejected events both are zero.
    pub episode: [(f64, f64); 2],
    /// Points of the event read out together with a bright star, and the change of G in its other points.
    pub beside_bright: usize,
    pub elsewhere: Change,
    /// Detector row, 1 to 7, of the event's first point, or 0 if not given.
    pub row: u8,
    /// The star's usual flux in G, and whether its windows are read out as one line of pixels.
    pub level: f64,
    pub one_line: bool,
}

/// Where and when a `transit_id` was seen: detector row, and the time on board in units of 0.2048 ms. Both fields of
/// view fall on the same detectors, so it does not matter which one saw the star.
fn readout(transit: i64) -> (i64, i64) {
    ((transit >> 12) & 7, transit >> 17)
}

/// Detector row of a transit, 1 to 7.
pub fn row(transit: i64) -> u8 {
    (transit >> 12 & 7) as u8
}

/// The transits of all stars brighter than [`Limits::bright`], sorted as [`beside`] needs them.
pub fn bright_transits(c: &Curves, l: &Limits) -> Vec<i64> {
    if c.transit.is_empty() {
        return Vec::new();
    }
    let mut out: Vec<i64> = c
        .offsets
        .par_windows(2)
        .map_init(Vec::new, |s, w| {
            let f = &c.flux[w[0]..w[1]];
            // Most stars are faint, which saves their medians.
            if !f.iter().any(|x| *x > l.bright) {
                return &[][..];
            }
            s.clear();
            s.extend(f.iter().copied().filter(|x| x.is_finite()));
            if median(s) > l.bright { &c.transit[w[0]..w[1]] } else { &[] }
        })
        .flatten_iter()
        .copied()
        .collect();
    out.par_sort_unstable_by_key(|&t| readout(t));
    out
}

/// Whether one of the `bright` transits, other than this one, was read out in the same detector row within `ms`.
pub fn beside(bright: &[i64], transit: i64, ms: f64) -> bool {
    let (place, time) = readout(transit);
    let reach = (ms / 0.2048) as i64;
    let from = bright.partition_point(|&b| readout(b) < (place, time - reach));
    bright[from..].iter().take_while(|&&b| readout(b) <= (place, time + reach)).any(|&b| b != transit)
}

/// Gaia sweeps a degree per minute, so stars seen this close in time (days) crossed the same detectors
/// under the same conditions.
const MOMENTS: [f64; 2] = [2.0 / 86400.0, 10.0 / 86400.0];

/// Its two fields of view return to the same sky every 6 hours for about a day. While one crosses a dense
/// or bright region, that light falls into the windows of stars seen by the other.
const EPISODES: [f64; 2] = [0.02, 1.0];

/// Errors from the usual flux at which a point belongs to an excursion.
const EDGE: f64 = 3.0;
const OUTLIER: f64 = 5.0;

/// Usual flux of a star in one band, and its scatter as a multiple of the errors, from the points not in `skip`.
fn usual(f: &[f64], e: &[f64], skip: std::ops::Range<usize>, s: &mut Vec<f64>) -> Option<(f64, f64, usize)> {
    let points = || (0..f.len()).filter(|i| !skip.contains(i) && f[*i].is_finite() && e[*i] > 0.0);
    s.clear();
    s.extend(points().map(|i| f[i]));
    let n = s.len();
    if n < 4 {
        return None;
    }
    let level = median(s);
    s.clear();
    s.extend(points().map(|i| (f[i] - level).abs() / e[i]));
    Some((level, (1.4826 * median(s)).max(1.0), n))
}

/// One band of one star, with its usual flux and errors taken from the points outside an excursion.
struct Band<'a> {
    f: &'a [f64],
    e: &'a [f64],
    level: f64,
    scale: f64,
    /// Errors of single points vary by chance, so none counts as better than the star's typical one.
    typical: f64,
    level_err: f64,
}

impl<'a> Band<'a> {
    fn new(f: &'a [f64], e: &'a [f64], skip: std::ops::Range<usize>, s: &mut Vec<f64>) -> Option<Band<'a>> {
        let (level, scale, n) = usual(f, e, skip.clone(), s)?;
        s.clear();
        s.extend((0..f.len()).filter(|i| !skip.contains(i) && f[*i].is_finite() && e[*i] > 0.0).map(|i| e[i]));
        let typical = median(s);
        // 1.25 is the error of a median relative to that of a mean.
        let level_err = 1.25 * typical * scale / (n as f64).sqrt();
        (level > 0.0).then_some(Band { f, e, level, scale, typical, level_err })
    }

    /// Weighted mean of the points in `inside`, relative to the usual flux.
    fn change(&self, inside: impl Iterator<Item = usize>) -> Change {
        let (mut w, mut wf) = (0.0, 0.0);
        for i in inside.filter(|&i| self.f[i].is_finite() && self.e[i] > 0.0) {
            let x = (self.e[i].max(self.typical) * self.scale).powi(-2);
            w += x;
            wf += x * self.f[i];
        }
        if w == 0.0 {
            return NONE;
        }
        Change { height: (wf / w - self.level) / self.level, err: (1.0 / w).sqrt().hypot(self.level_err) / self.level }
    }
}

/// Points around `event` that all lie on its side of the usual flux. One point in between may not.
fn excursion(f: &[f64], e: &[f64], (a, b): (usize, usize), up: bool, s: &mut Vec<f64>) -> std::ops::Range<usize> {
    let Some((level, scale, _)) = usual(f, e, a..b, s) else { return a..b };
    let away = |i: usize| (f[i] - level) / (e[i] * scale) * if up { 1.0 } else { -1.0 } > EDGE;
    let (mut lo, mut hi) = (a, b);
    while let Some(i) = [1, 2].into_iter().filter_map(|k| lo.checked_sub(k)).find(|&i| away(i)) {
        lo = i;
    }
    while let Some(i) = [hi, hi + 1].into_iter().find(|&i| i < f.len() && away(i)) {
        hi = i + 1;
    }
    // A star that is away from its median half of the time has no usual flux to return to.
    if hi - lo > f.len() / 2 { a..b } else { lo..hi }
}

/// How the pixels were read out: two-dimensional, or one-dimensional at full or reduced width.
fn window_kind(flags: i32) -> i32 {
    flags & 0x70
}

/// Bits of `transit_acq_flags` for a window in which each line across the scan is summed to one number.
const ONE_LINE: i32 = 0x30;

/// Numbers to judge each event by, in the order of `found`, the output of [`crate::events::find`] on `c`.
pub fn measure<'a>(c: &Curves<'a>, found: &[(Found, Vec<Event>)], l: &Limits) -> Vec<Vec<Measures>> {
    let n = c.time.len();
    assert!(found.len() + 1 == c.offsets.len() && [c.flux.len(), c.err.len()] == [n; 2]);
    let optional = [c.bp[0].len(), c.bp[1].len(), c.rp[0].len(), c.rp[1].len(), c.n_ccd.len(), c.window.len(), c.transit.len()];
    assert!(optional.iter().all(|&l| l == n || l == 0));

    let mut all: Vec<f64> = c.time.iter().zip(c.flux).filter(|x| x.0.is_finite() && x.1.is_finite()).map(|x| *x.0).collect();
    all.par_sort_unstable_by(f64::total_cmp);
    let mut then: [Vec<f64>; 2] = Default::default();
    for e in found.iter().flat_map(|x| &x.1) {
        then[usize::from(e.snr > 0.0)].extend_from_slice(times(c, e));
    }
    then.iter_mut().for_each(|v| v.sort_unstable_by(f64::total_cmp));

    let bright = bright_transits(c, l);
    let mut out: Vec<Vec<Measures>> = found
        .par_iter()
        .enumerate()
        .map_init(Vec::new, |s, (star, (_, events))| {
            let r = c.offsets[star]..c.offsets[star + 1];
            let (f, e) = (&c.flux[r.clone()], &c.err[r.clone()]);
            events
                .iter()
                .map(|ev| {
                    let up = ev.snr > 0.0;
                    let inside = ev.start - r.start..ev.start - r.start + ev.width;
                    let skip = excursion(f, e, (inside.start, inside.end), up, s);
                    let mut band = |b: &[&'a [f64]; 2]| match b[0].is_empty() {
                        true => None,
                        false => Band::new(&b[0][r.clone()], &b[1][r.clone()], skip.clone(), s),
                    };
                    let (g, bp, rp) = (band(&[c.flux, c.err]), band(&c.bp), band(&c.rp));
                    let change = |b: &Option<Band>, i: std::ops::Range<usize>| b.as_ref().map_or(NONE, |b| b.change(i));
                    let level = g.as_ref().map_or(f64::NAN, |g| g.level);
                    let near = |i: usize| c.transit.get(r.start + i).is_some_and(|&t| beside(&bright, t, l.bright_ms));
                    let beside_bright = inside.clone().filter(|&i| near(i)).count();
                    let elsewhere = g.as_ref().filter(|_| beside_bright > 0).map_or(NONE, |g| g.change(inside.clone().filter(|&i| !near(i))));
                    let g = change(&g, inside.clone());
                    let seen = |i: std::ops::Range<usize>| colour(g, change(&bp, i.clone()), change(&rp, i), l);
                    // Glitches of one band are common, so only those that look as good as the event count.
                    let own = seen(inside.clone());
                    let chance_colour = match own {
                        Colour::Seen | Colour::SeenTwice => (0..f.len())
                            .filter(|&i| !skip.contains(&i))
                            .filter(|&i| matches!((own, seen(i..i + 1)), (_, Colour::SeenTwice) | (Colour::Seen, Colour::Seen)))
                            .count(),
                        _ => 0,
                    };
                    let (bp, rp) = (change(&bp, inside.clone()), change(&rp, inside.clone()));
                    let (mut outside, mut outliers) = (0, 0);
                    if let Some((level, scale, k)) = usual(f, e, skip.clone(), s) {
                        outside = k;
                        outliers = (0..f.len())
                            .filter(|i| !skip.contains(i) && ((f[*i] - level) / (e[*i] * scale)).abs() > OUTLIER)
                            .count();
                    }
                    let n_ccd = c.n_ccd.get(ev.start..ev.start + ev.width).and_then(|x| x.iter().copied().min()).unwrap_or(0);
                    let other_window = !c.window.is_empty() && {
                        let w = &c.window[r.clone()];
                        let share = |k: i32| w.iter().filter(|&&x| window_kind(x) == k).count() * 2 >= w.len();
                        !inside.clone().any(|i| share(window_kind(w[i])))
                    };
                    let shared = MOMENTS.map(|dt| excess(&then[usize::from(up)], &all, times(c, ev), dt).0);
                    Measures {
                        points: skip.len(),
                        g,
                        bp,
                        rp,
                        outside,
                        outliers,
                        chance_colour,
                        n_ccd,
                        other_window,
                        shared,
                        episode: [(0.0, 0.0); 2],
                        beside_bright,
                        elsewhere,
                        row: c.transit.get(ev.start).map_or(0, |&t| row(t)),
                        level,
                        one_line: c.window.get(ev.start).is_some_and(|&w| w & ONE_LINE == ONE_LINE),
                    }
                })
                .collect()
        })
        .collect();

    // Events that are false for other reasons would hide the excess, so they are left out.
    let keep: Vec<Vec<bool>> = out.iter().map(|v| v.iter().map(|m| judge(m, l).status != Status::Reject).collect()).collect();
    let mut then: [Vec<f64>; 2] = Default::default();
    for (e, _) in found.iter().zip(&keep).flat_map(|(x, k)| x.1.iter().zip(k)).filter(|x| *x.1) {
        then[usize::from(e.snr > 0.0)].extend_from_slice(times(c, e));
    }
    then.iter_mut().for_each(|v| v.sort_unstable_by(f64::total_cmp));
    out.par_iter_mut().zip(found).zip(&keep).for_each(|((m, (_, e)), k)| {
        for ((m, e), _) in m.iter_mut().zip(e).zip(k).filter(|x| *x.1) {
            m.episode = EPISODES.map(|dt| excess(&then[usize::from(e.snr > 0.0)], &all, times(c, e), dt));
        }
    });
    out
}

fn times<'a>(c: &Curves<'a>, e: &Event) -> &'a [f64] {
    &c.time[e.start..e.start + e.width]
}

/// Number of sorted `events` within `dt` of a point of an event, apart from its own, against the number expected if events
/// were spread evenly over `all` measurements: the excess in units of the Poisson scatter, and the ratio. Taken
/// at the point `own` where the excess is largest.
fn excess(events: &[f64], all: &[f64], own: &[f64], dt: f64) -> (f64, f64) {
    let count = |v: &[f64], t: f64| (v.partition_point(|x| *x <= t + dt) - v.partition_point(|x| *x < t - dt)) as f64;
    let at = |&t: &f64| {
        let expected = events.len() as f64 / all.len().max(1) as f64 * count(all, t);
        let others = count(events, t) - own.iter().filter(|x| (**x - t).abs() <= dt).count() as f64;
        ((others - expected) / (expected + 1.0).sqrt(), (others + 1.0) / (expected + 1.0))
    };
    own.iter().map(at).fold((f64::NEG_INFINITY, 0.0), |a, b| if b.0 > a.0 { b } else { a })
}

/// Reasons, as bits of [`Verdict::reasons`], with their names. The first group rejects an event.
pub const BUSY_STAR: u32 = 1;
pub const SHARED_MOMENT: u32 = 1 << 1;
pub const OTHER_WINDOW: u32 = 1 << 2;
pub const FEW_CCDS: u32 = 1 << 3;
pub const FEW_POINTS: u32 = 1 << 4;
pub const USUAL_RANGE: u32 = 1 << 5;
pub const NOT_IN_COLOUR: u32 = 1 << 6;
pub const COLOUR_EXCESS: u32 = 1 << 7;
/// The rest do not reject. BP and RP are missing, or too noisy to tell.
pub const NO_COLOUR: u32 = 1 << 8;
pub const COLOUR_UNCLEAR: u32 = 1 << 9;
/// Seen in one visit only. Light of another star passing through the window lasts one visit too, and can
/// brighten G, BP and RP alike.
pub const ONE_VISIT: u32 = 1 << 10;

/// Read out within milliseconds of a bright star in the same detector row, which dims every star read out at that
/// moment by about 3%, and brightens faint ones that its spikes reach. Rejects.
pub const BRIGHT_STAR: u32 = 1 << 12;
/// Looks like such a dimming, but no bright star is known there. It may be missing from the input, which holds one
/// piece of sky and not the other piece that Gaia sees at the same time. Does not reject.
pub const MAYBE_BRIGHT_STAR: u32 = 1 << 13;

/// Seen while unusually many stars had such events, over minutes or a day. BP and RP confirm nothing then, since
/// stray light reaches all bands.
pub const EPISODE: u32 = 1 << 11;

pub const NAMES: [(u32, &str); 14] = [
    (BUSY_STAR, "busy_star"),
    (SHARED_MOMENT, "shared_moment"),
    (OTHER_WINDOW, "other_window"),
    (FEW_CCDS, "few_ccds"),
    (FEW_POINTS, "few_points"),
    (USUAL_RANGE, "usual_range"),
    (NOT_IN_COLOUR, "not_in_colour"),
    (COLOUR_EXCESS, "colour_excess"),
    (NO_COLOUR, "no_colour"),
    (COLOUR_UNCLEAR, "colour_unclear"),
    (ONE_VISIT, "one_visit"),
    (EPISODE, "episode"),
    (BRIGHT_STAR, "bright_star"),
    (MAYBE_BRIGHT_STAR, "maybe_bright_star"),
];

/// Names of the reasons, comma-separated.
pub fn reason_names(reasons: u32) -> String {
    NAMES.iter().filter(|n| reasons & n.0 != 0).map(|n| n.1).collect::<Vec<_>>().join(",")
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub enum Status {
    /// BP or RP, measured by other detectors, changed as well.
    Pass = 0,
    /// Nothing speaks against the event, but BP and RP cannot confirm it either.
    Unconfirmed = 1,
    Reject = 2,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Verdict {
    pub status: Status,
    pub reasons: u32,
}

#[derive(Clone, Copy, Debug)]
pub struct Limits {
    /// Most outlying points elsewhere in the light curve, as a number and as a share. Exceeding both rejects.
    pub outliers: usize,
    pub outlier_share: f64,
    /// Largest excess of events in other stars within 2 s and 10 s.
    pub shared: [f64; 2],
    /// Smallest excess, and ratio to the expected number, that make an episode.
    pub episode: (f64, f64),
    pub min_ccd: i32,
    pub min_outside: usize,
    /// Smallest change against the whole light curve, in errors.
    pub min_change: f64,
    /// BP and RP must change by at least this share of the change in G, and are said to have missed the event
    /// if they fall short of it by `colour_sure` errors.
    pub colour_share: f64,
    /// The same for RP alone if BP confirms the event, lower because flares are blue.
    pub rp_share: f64,
    pub colour_sure: f64,
    /// RP changing by more than this share of G, by `colour_sure` errors, is not the star's doing. BP may
    /// change more, up to `bp_most`, since flares are blue.
    pub colour_most: f64,
    pub bp_most: f64,
    /// Errors at which a change in BP and RP counts as seen.
    pub colour_seen: f64,
    /// Flux of G = 12.4, above which a star disturbs others.
    pub bright: f64,
    /// Largest time between the two readouts, in milliseconds.
    pub bright_ms: f64,
    /// Deepest dip that a bright star causes.
    pub bright_dip: f64,
    /// Depths, and faintest usual flux (G = 16.2), of dips that may come from a bright star outside the input.
    pub maybe_bright: (f64, f64),
    pub maybe_flux: f64,
}

impl Status {
    pub fn name(self) -> &'static str {
        match self {
            Status::Pass => "pass",
            Status::Unconfirmed => "unconfirmed",
            Status::Reject => "reject",
        }
    }
}

impl Default for Limits {
    fn default() -> Self {
        Limits {
            outliers: 1,
            outlier_share: 0.02,
            shared: [4.0, 5.0],
            episode: (3.0, 2.0),
            min_ccd: 5,
            min_outside: 8,
            min_change: 5.0,
            colour_share: 0.4,
            rp_share: 0.2,
            colour_sure: 3.0,
            colour_most: 1.5,
            bp_most: 6.0,
            colour_seen: 4.0,
            bright: 1.95e5,
            bright_ms: 9.0,
            bright_dip: 0.1,
            maybe_bright: (0.02, 0.055),
            maybe_flux: 5.9e3,
        }
    }
}

/// Weighted mean of two bands; a missing one is left out.
fn combine(a: Change, b: Change) -> Change {
    match (a.err.is_finite(), b.err.is_finite()) {
        (true, true) => {
            let (u, v) = (a.err.powi(-2), b.err.powi(-2));
            Change { height: (a.height * u + b.height * v) / (u + v), err: (u + v).sqrt().recip() }
        }
        (true, false) => a,
        _ => b,
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Colour {
    Missing,
    Unclear,
    /// In the two bands taken together, or in BP alone.
    Seen,
    /// In each of the two bands.
    SeenTwice,
    Absent,
    Excess,
}

/// Whether BP and RP changed along with G.
fn colour(g: Change, bp: Change, rp: Change, l: &Limits) -> Colour {
    let share = |c: Change| Change { height: c.height / g.height, err: c.err / g.height.abs() };
    let (mut bp, mut rp) = (share(bp), share(rp));
    let over = |c: Change, most: f64| c.height - l.colour_sure * c.err > most;
    if !bp.err.is_finite() && !rp.err.is_finite() {
        return Colour::Missing;
    }
    // Light of a neighbour spills into the wide BP and RP windows.
    if over(rp, l.colour_most) {
        if !bp.err.is_finite() || over(bp, l.colour_most) {
            return Colour::Excess;
        }
        // A glitch of RP alone says nothing about the event. The same holds for BP below.
        rp = NONE;
    }
    if over(bp, l.bp_most) {
        bp = NONE;
    }
    let both = combine(bp, rp);
    // A flare is weak in RP, and RP outweighs BP in a red star, so BP may also speak for an event alone.
    let either = [both, bp].into_iter().filter(|c| c.err.is_finite());
    let each = |c: Change, share: f64| c.height >= l.colour_sure * c.err && c.height >= share;
    if each(bp, l.colour_share) && each(rp, l.rp_share) {
        Colour::SeenTwice
    } else if either.clone().any(|c| c.height >= l.colour_seen * c.err && c.height >= l.colour_share) {
        Colour::Seen
    } else if both.err.is_finite() && either.clone().all(|c| c.height + l.colour_sure * c.err < l.colour_share) {
        Colour::Absent
    } else {
        Colour::Unclear
    }
}

/// More than one of `n` points, and more than the given share.
fn too_many(count: usize, n: usize, l: &Limits) -> bool {
    count > l.outliers && count as f64 > l.outlier_share * n as f64
}

/// The other points of the event do not show it by themselves, and it is not too deep.
fn from_bright_star(m: &Measures, l: &Limits) -> bool {
    let alone = m.elsewhere.height * m.g.height.signum() >= l.min_change * m.elsewhere.err;
    m.beside_bright > 0 && !alone && m.g.height > -l.bright_dip
}

/// A bright star dims G in all rows, but BP and RP only in the last three, where their windows are read out at the same
/// moment. In row 5 they dim half as much as G.
fn like_bright_star(m: &Measures, l: &Limits) -> bool {
    let colour = combine(m.bp, m.rp).height / m.g.height;
    let depth = -m.g.height;
    (m.row > 5 || m.row == 5 && !(colour > 0.8))
        && m.one_line
        && m.points == 1
        && m.level > l.maybe_flux
        && (l.maybe_bright.0..l.maybe_bright.1).contains(&depth)
}

pub fn judge(m: &Measures, l: &Limits) -> Verdict {
    let mut r = 0;
    let mut flag = |bit: u32, on: bool| r |= if on { bit } else { 0 };
    flag(BUSY_STAR, too_many(m.outliers, m.outside, l));
    flag(SHARED_MOMENT, m.shared[0] >= l.shared[0] || m.shared[1] >= l.shared[1]);
    flag(OTHER_WINDOW, m.other_window);
    // Zero means that the counts were not given.
    flag(FEW_CCDS, m.n_ccd > 0 && m.n_ccd < l.min_ccd);
    flag(FEW_POINTS, m.outside < l.min_outside);
    flag(USUAL_RANGE, !(m.g.height.abs() >= l.min_change * m.g.err));
    flag(BRIGHT_STAR, from_bright_star(m, l));
    let colour = colour(m.g, m.bp, m.rp, l);
    flag(NOT_IN_COLOUR, colour == Colour::Absent);
    flag(COLOUR_EXCESS, colour == Colour::Excess);
    let seen = matches!(colour, Colour::Seen | Colour::SeenTwice) && !too_many(m.chance_colour, m.outside, l);
    let episode = m.episode.iter().any(|e| e.0 >= l.episode.0 && e.1 >= l.episode.1);
    let maybe = like_bright_star(m, l);
    let status = if r != 0 {
        Status::Reject
    } else if seen && !episode && !maybe {
        Status::Pass
    } else {
        r |= if episode { EPISODE } else { 0 };
        r |= if maybe { MAYBE_BRIGHT_STAR } else { 0 };
        r |= match colour {
            _ if seen => 0,
            Colour::Missing => NO_COLOUR,
            _ => COLOUR_UNCLEAR,
        };
        Status::Unconfirmed
    };
    if status != Status::Reject && m.points == 1 {
        r |= ONE_VISIT;
    }
    Verdict { status, reasons: r }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::events::{self, Options};

    const POINTS: usize = 40;

    /// Quiet stars, seen once a day, 0.01 days after one another. BP and RP have 2% errors, G has 0.5%.
    struct Sky {
        offsets: Vec<usize>,
        time: Vec<f64>,
        bands: [[Vec<f64>; 2]; 3],
        n_ccd: Vec<i32>,
        window: Vec<i32>,
        transit: Vec<i64>,
    }

    /// Seen in a detector row, at a time in ms.
    fn transit(row: i64, ms: f64) -> i64 {
        (((ms / 0.2048) as i64) << 17) | (row << 12) | 1000
    }

    impl Sky {
        fn new(stars: usize) -> Sky {
            let n = stars * POINTS;
            let noise = |k: usize| ((k * 7919 % 1009) as f64 / 1009.0 - 0.5) * 3.0;
            let band = |err: f64, seed: usize| [(0..n).map(|i| 1000.0 * (1.0 + err * noise(i + seed))).collect(), vec![1000.0 * err; n]];
            Sky {
                offsets: (0..=stars).map(|s| s * POINTS).collect(),
                time: (0..n).map(|i| (i % POINTS) as f64 + 0.01 * (i / POINTS) as f64).collect(),
                bands: [band(0.005, 0), band(0.02, 333), band(0.02, 666)],
                n_ccd: vec![9; n],
                window: vec![0x2030; n],
                transit: (0..n).map(|i| transit(1 + i as i64 % 7, i as f64 * 1e6)).collect(),
            }
        }

        /// Change G, BP and RP of one point.
        fn change(&mut self, star: usize, point: usize, by: [f64; 3]) {
            for (b, x) in self.bands.iter_mut().zip(by) {
                b[0][star * POINTS + point] *= 1.0 + x;
            }
        }

        fn verdicts(&self, star: usize) -> Vec<Verdict> {
            let [g, bp, rp] = &self.bands;
            let sources: Vec<usize> = (0..self.offsets.len()).collect();
            let found = events::find(&g[0], &g[1], &self.offsets, &sources, Options { side: 6, ..Default::default() });
            let c = Curves {
                offsets: &self.offsets,
                time: &self.time,
                flux: &g[0],
                err: &g[1],
                bp: [&bp[0], &bp[1]],
                rp: [&rp[0], &rp[1]],
                n_ccd: &self.n_ccd,
                window: &self.window,
                transit: &self.transit,
            };
            let l = Limits::default();
            measure(&c, &found, &l)[star].iter().map(|m| judge(m, &l)).collect()
        }

        /// The strongest event. The search also reports its neighbours, whose level it shifts: those must go.
        fn only(&self, star: usize) -> (Status, u32) {
            let v = self.verdicts(star);
            assert!(v[1..].iter().all(|v| v.reasons & USUAL_RANGE != 0), "{v:?}");
            (v[0].status, v[0].reasons)
        }
    }

    #[test]
    fn colour_decides() {
        let mut s = Sky::new(8);
        s.change(0, 20, [-0.3, -0.3, -0.3]);
        s.change(1, 21, [-0.3, 0.0, 0.0]);
        s.change(2, 22, [-0.3, 0.3, 0.3]);
        s.change(3, 23, [0.3, 1.0, 0.1]); // a flare
        s.change(4, 24, [0.3, 1.5, 1.5]); // light of a neighbour
        s.change(5, 25, [-0.06, -0.06, -0.06]);
        s.change(6, 26, [0.3, f64::NAN, f64::NAN]);
        s.change(7, 27, [0.3, 0.3, 9.0]); // a glitch in RP
        let want = [
            (Status::Pass, ONE_VISIT),
            (Status::Reject, NOT_IN_COLOUR),
            (Status::Reject, NOT_IN_COLOUR),
            (Status::Pass, ONE_VISIT),
            (Status::Reject, COLOUR_EXCESS),
            (Status::Unconfirmed, COLOUR_UNCLEAR | ONE_VISIT),
            (Status::Unconfirmed, NO_COLOUR | ONE_VISIT),
            (Status::Pass, ONE_VISIT),
        ];
        for (star, w) in want.into_iter().enumerate() {
            assert_eq!(s.only(star), w, "star {star}");
        }
    }

    #[test]
    fn other_reasons() {
        let dip = [-0.3; 3];
        let mut s = Sky::new(3);
        s.change(0, 10, dip);
        s.n_ccd[10] = 2;
        s.change(1, 10, dip);
        s.window[POINTS + 10] = 0x2020;
        // Two visits in a row.
        s.change(2, 10, dip);
        s.change(2, 11, dip);
        assert_eq!(s.only(0), (Status::Reject, FEW_CCDS));
        assert_eq!(s.only(1), (Status::Reject, OTHER_WINDOW));
        assert_eq!(s.only(2), (Status::Pass, 0));

        let mut s = Sky::new(1);
        for i in [5, 15, 25, 35] {
            s.change(0, i, dip);
        }
        assert!(s.verdicts(0).iter().all(|v| v.reasons & BUSY_STAR != 0));
    }

    #[test]
    fn many_stars_at_once() {
        let mut s = Sky::new(60);
        for star in 0..60 {
            s.time[star * POINTS + 10] = 10.0 + 1e-6 * star as f64;
            s.change(star, 10, [-0.3; 3]);
        }
        assert_eq!(s.only(7), (Status::Reject, SHARED_MOMENT));
    }

    #[test]
    fn many_stars_in_a_day() {
        let mut s = Sky::new(400);
        for star in 0..30 {
            s.change(star, 10, [0.3; 3]);
        }
        s.change(300, 30, [0.3; 3]);
        // The stars of one day are minutes apart, so no moment is shared.
        assert_eq!(s.only(7), (Status::Unconfirmed, ONE_VISIT | EPISODE));
        assert_eq!(s.only(300), (Status::Pass, ONE_VISIT));
    }

    #[test]
    fn bright_star_beside() {
        let mut s = Sky::new(13);
        // Star 0 is bright and seen at 0.5 s in row 6; the others are of G = 15.
        for (star, x) in (0..13).flat_map(|s| [(s, 0), (s, 1), (s, 2)]) {
            let by = if star == 0 { 1000.0 } else { 20.0 };
            // with a fifth of the usual noise
            s.bands[x][0][star * POINTS..][..POINTS].iter_mut().for_each(|f| *f = by * (800.0 + 0.2 * *f));
            s.bands[x][1][star * POINTS..][..POINTS].iter_mut().for_each(|f| *f *= by * 0.2);
        }
        s.transit[10] = transit(6, 500.0);
        let grey = [-0.04; 3];
        let put = |s: &mut Sky, star: usize, row, ms, by: [f64; 3]| {
            s.transit[star * POINTS + 10 + star] = transit(row, ms);
            s.change(star, 10 + star, by);
        };
        put(&mut s, 1, 6, 505.0, grey);
        put(&mut s, 2, 6, 495.0, [-0.3; 3]); // too deep
        put(&mut s, 3, 5, 505.0, grey);
        put(&mut s, 4, 5, 505.0, [-0.04, -0.02, -0.02]);
        put(&mut s, 5, 1, 500.0, grey);
        put(&mut s, 6, 6, 520.0, grey);
        put(&mut s, 7, 6, 499.0, [0.3; 3]);
        s.transit[7 * POINTS + 17] |= 1 << 15; // the other field of view
        put(&mut s, 8, 7, 900.0, [-0.08; 3]);
        put(&mut s, 9, 6, 501.0, grey);
        s.change(9, 30, grey); // seen again, without the bright star
        put(&mut s, 10, 6, 501.0, grey);
        s.change(10, 21, grey); // the next visit as well, so one event of two points
        put(&mut s, 11, 6, 1500.0, grey);
        s.window[11 * POINTS..12 * POINTS].fill(0x2040);
        let maybe = (Status::Unconfirmed, ONE_VISIT | MAYBE_BRIGHT_STAR);
        assert_eq!(s.only(1), (Status::Reject, BRIGHT_STAR));
        assert_eq!(s.only(2), (Status::Pass, ONE_VISIT));
        assert_eq!(s.only(3), (Status::Pass, ONE_VISIT));
        assert_eq!(s.only(4), maybe);
        assert_eq!(s.only(5), (Status::Pass, ONE_VISIT));
        assert_eq!(s.only(6), maybe);
        assert_eq!(s.only(7), (Status::Reject, BRIGHT_STAR));
        assert_eq!(s.only(8), (Status::Pass, ONE_VISIT));
        assert_eq!(s.verdicts(9).iter().filter(|v| v.reasons & BRIGHT_STAR != 0).count(), 1);
        assert!(s.verdicts(10).iter().all(|v| v.reasons & BRIGHT_STAR == 0));
        assert_eq!(s.only(11), (Status::Pass, ONE_VISIT));
    }

    #[test]
    fn works_without_the_optional_columns() {
        let mut s = Sky::new(1);
        s.change(0, 10, [-0.3; 3]);
        s.bands[1] = Default::default();
        s.bands[2] = Default::default();
        (s.n_ccd, s.window, s.transit) = Default::default();
        assert_eq!(s.only(0), (Status::Unconfirmed, NO_COLOUR | ONE_VISIT));
        assert_eq!(reason_names(NO_COLOUR | ONE_VISIT), "no_colour,one_visit");
    }
}
