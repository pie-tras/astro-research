//! Microlensing by a single lens, and the stellar flare that can pass for it.
//!
//! The star's disc has a finite size, `rho` in units of the Einstein radius. For planets it is often
//! comparable to that radius, which flattens the peak and is what makes the angular size of the lens
//! measurable. Every model is a shape times a flux plus a constant flux, with its own pair of fluxes
//! in each band; those are solved exactly, so the search runs over the shape parameters only.
//!
//! Times keep the scale and unit of the input. With days in, `te` is in days.

use rayon::prelude::*;
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::OnceLock;

/// Beyond these a lens brightens the star by only a few percent. Any small bump then fits, with a source
/// brighter than the light there is.
const MAX_U0: f64 = 2.0;
const MAX_RHO: f64 = 10.0;

/// Points of the Gauss-Legendre rule.
const GL: usize = 16;

/// Nodes and weights on [0, 1].
fn gauss() -> &'static [(f64, f64); GL] {
    static R: OnceLock<[(f64, f64); GL]> = OnceLock::new();
    R.get_or_init(|| {
        std::array::from_fn(|i| {
            let n = GL as f64;
            let mut x = (PI * (i as f64 + 0.75) / (n + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..100 {
                let (mut p, mut before) = (x, 1.0);
                for k in 2..=GL {
                    let k = k as f64;
                    (p, before) = (((2.0 * k - 1.0) * x * p - (k - 1.0) * before) / k, p);
                }
                slope = n * (x * p - before) / (x * x - 1.0);
                let step = p / slope;
                x -= step;
                if step.abs() < 1e-15 {
                    break;
                }
            }
            (0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * slope * slope))
        })
    })
}

fn integrate(a: f64, b: f64, mut f: impl FnMut(f64) -> f64) -> f64 {
    (b - a) * gauss().iter().map(|&(x, w)| w * f(a + (b - a) * x)).sum::<f64>()
}

/// Magnification of a point source.
pub fn point(u: f64) -> f64 {
    let s = u * u;
    (s + 2.0) / (u * (s + 4.0).sqrt())
}

/// Magnification of a uniform disc of radius `rho` whose centre is `u` from the lens.
///
/// By Green's theorem the area of the images is an integral once around the edge of the disc:
/// `1 / (pi rho) * integral over [0, pi] of sqrt(1 + 4 / r^2) (rho + u cos a) da`, where `r` is the
/// distance from the lens to the edge at angle `a`.
pub fn uniform(u: f64, rho: f64) -> f64 {
    let u = u.abs();
    if small(u, rho) {
        return expanded(u, rho, 0.0)[0];
    }
    if u == 0.0 {
        return (1.0 + 4.0 / (rho * rho)).sqrt();
    }
    let k = if u < rho { u / rho } else { rho / u };
    if k < 0.83 {
        // The integrand is periodic, so equal steps converge geometrically, as k^(2n).
        let n = (13.0 / -k.ln()).ceil().max(4.0) as usize;
        let mut sum = 0.0;
        for i in 0..=n {
            let c = (PI * i as f64 / n as f64).cos();
            let r2 = u * u + rho * rho + 2.0 * u * rho * c;
            let w = if i == 0 || i == n { 0.5 } else { 1.0 };
            sum += w * (1.0 + 4.0 / r2).sqrt() * (rho + u * c);
        }
        return sum / (n as f64 * rho);
    }
    // The edge passes close to the lens. Stretch the part near it: with p = pi - a,
    // s = 2 sqrt(u rho) sin(p / 2) = d sinh(w) and r = d cosh(w), where d = |u - rho|.
    let d = (u - rho).abs().max(1e-12 * rho);
    let root = (u * rho).sqrt();
    let end = (std::f64::consts::SQRT_2 * root / d).asinh();
    let panels = (end / 2.0).ceil().max(1.0) as usize;
    let mut near = 0.0;
    for i in 0..panels {
        let (a, b) = (end * i as f64 / panels as f64, end * (i + 1) as f64 / panels as f64);
        near += integrate(a, b, |w| {
            let s = d * w.sinh();
            let half = s / (2.0 * root);
            (d * d + s * s + 4.0).sqrt() * (rho - u + s * s / (2.0 * rho)) / (root * (1.0 - half * half).sqrt())
        });
    }
    let far = integrate(0.0, FRAC_PI_2, |a| {
        let c = a.cos();
        (1.0 + 4.0 / (u * u + rho * rho + 2.0 * u * rho * c)).sqrt() * (rho + u * c)
    });
    (near + far) / (PI * rho)
}

/// Whether the disc is small enough, or far enough from the lens, for `expanded` to be good to 1e-9.
fn small(u: f64, rho: f64) -> bool {
    let (x, s) = ((rho / u).powi(2), u * u);
    rho <= 0.0 || x * x * x * 16.0 < 1e-9 * (330.0 + s * s)
}

/// Magnification averaged over a small disc, and its derivative by ln(rho). From the mean of r^2 and
/// r^4 over the light: A + <r^2> L(A) / 4 + <r^4> L(L(A)) / 64, where L is the Laplacian in the plane.
fn expanded(u: f64, rho: f64, gamma: f64) -> [f64; 2] {
    let (r2, r4) = (0.5 - 0.1 * gamma, 1.0 / 3.0 - gamma * (1.0 / 3.0 - 8.0 / 35.0));
    let s = u * u;
    let q = 1.0 / (s * (s + 4.0));
    let root = q.sqrt();
    let one = 32.0 * s * (s + 1.0) * q * q * root;
    let two = 384.0 * s * s * (12.0 + s * (14.0 + s * (6.0 + 3.0 * s))) * (q * q) * (q * q) * root;
    let p = rho * rho;
    let (one, two) = (p * r2 / 4.0 * one, p * p * r4 / 64.0 * two);
    [(s + 2.0) * root + one + two, 2.0 * one + 4.0 * two]
}

/// Magnification of a disc with linear limb darkening: brightness 1 - gamma (1 - 1.5 mu), which
/// leaves the total light unchanged. `gamma` = 0 is a uniform disc.
pub fn magnification(u: f64, rho: f64, gamma: f64) -> f64 {
    let u = u.abs();
    if small(u, rho) {
        return expanded(u, rho, gamma)[0];
    }
    if gamma == 0.0 {
        return uniform(u, rho);
    }
    // The darkened disc is a stack of uniform discs of radius rho sin(a).
    let f = |a: f64| {
        let s = a.sin();
        s * s * s * uniform(u, rho * s)
    };
    let stack = if u < rho {
        // The slope jumps where the rim of a disc crosses the lens, so crowd the points there.
        let k = (u / rho).asin();
        integrate(0.0, 1.0, |v| 2.0 * v * k * f(k - k * v * v))
            + integrate(0.0, 1.0, |v| 2.0 * v * (FRAC_PI_2 - k) * f(k + (FRAC_PI_2 - k) * v * v))
    } else {
        integrate(0.0, FRAC_PI_2, f)
    };
    (1.0 - gamma) * uniform(u, rho) + 1.5 * gamma * stack
}

/// Brightness of a flare over its peak, `x` half-widths after the peak: the template of Davenport et
/// al. (2014), measured on GJ 1243.
pub fn flare(x: f64) -> f64 {
    if x <= -1.0 {
        0.0
    } else if x <= 0.0 {
        1.0 + x * (1.941 + x * (-0.175 + x * (-2.246 - 1.125 * x)))
    } else {
        0.6890 * (-1.600 * x).exp() + 0.3030 * (-0.2783 * x).exp()
    }
}

/// One light curve in one band. Points without a finite flux and a positive error are ignored, and so
/// are single points hundreds of errors away from their neighbours.
#[derive(Clone, Copy, Debug)]
pub struct Band<'a> {
    pub time: &'a [f64],
    pub flux: &'a [f64],
    pub err: &'a [f64],
}

#[derive(Clone, Debug)]
pub struct Fit {
    /// Time of closest approach.
    pub t0: f64,
    /// Time to cross the Einstein radius.
    pub te: f64,
    /// Closest approach in Einstein radii. One light curve cannot tell its sign, so it is positive.
    pub u0: f64,
    /// Radius of the star's disc in Einstein radii; None for a point source.
    pub rho: Option<f64>,
    /// Covariance of t0, te, u0, rho, with the fluxes free. The last row and column are NaN without
    /// `rho`. From the curvature at the best fit and the errors as given, so it is rough when the
    /// parameters trade off, and too small when `Report::noise` is above 1.
    pub covariance: [[f64; 4]; 4],
    /// Unlensed flux of the lensed star, and flux of everything else, in each band.
    pub source_flux: Vec<f64>,
    pub blend_flux: Vec<f64>,
    pub chi2: f64,
    /// Points used.
    pub n: usize,
}

#[derive(Clone, Debug)]
pub struct FlareFit {
    pub peak: f64,
    /// Width at half height of the decay template. The rise has its own scale, `rise` times this.
    pub width: f64,
    pub rise: f64,
    pub height: Vec<f64>,
    pub chi2: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// No brightening strong enough, or too few points on it.
    Nothing,
    Lens,
    Flare,
    /// Both shapes do about equally well, or the best lens is at the limits of its parameters.
    Unclear,
    /// Neither shape describes the light curve, or it varies at other times too.
    Neither,
}

impl Verdict {
    pub fn name(self) -> &'static str {
        match self {
            Verdict::Nothing => "nothing",
            Verdict::Lens => "lens",
            Verdict::Flare => "flare",
            Verdict::Unclear => "unclear",
            Verdict::Neither => "neither",
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Limb darkening of the star.
    pub gamma: f64,
    /// Smallest drop in chi-squared, from a constant to the best shape, worth a verdict.
    pub min_improvement: f64,
    /// Difference in the Bayesian information criterion that decides between lens and flare.
    pub margin: f64,
    /// Fewest points during the event.
    pub min_points: usize,
    /// Largest excursion elsewhere, relative to the event. Those below 7 errors never count.
    pub max_elsewhere: f64,
    /// Largest chi-squared per point during the event, relative to the rest of the light curve.
    pub max_misfit: f64,
    /// Largest flux of the lensed star over all the light there is outside the event. Above 1 the rest
    /// would be negative light. Infinity when the zero of the flux means nothing, as in difference images.
    /// Bands that show no light outside the event are never limited.
    pub max_source: f64,
    /// Skip stars that never brighten enough for a verdict, and those that change as much again and again, without
    /// fitting them. That takes about a hundredth of
    /// the time of a fit.
    pub only_events: bool,
}

impl Default for Options {
    fn default() -> Self {
        Options { gamma: 0.0, min_improvement: 100.0, margin: 10.0, min_points: 5, max_elsewhere: 0.3, max_misfit: 3.0, max_source: 1.0, only_events: false }
    }
}

#[derive(Clone, Debug)]
pub struct Report {
    pub verdict: Verdict,
    pub point: Fit,
    /// None when the search did not converge.
    pub disc: Option<Fit>,
    pub flare: FlareFit,
    pub chi2_constant: f64,
    /// Strongest other run of high or low points once the event is taken out, in units of its error
    /// times the noise. A variable star has many.
    pub elsewhere: f64,
    /// Whether both sides of the event were seen, down to half its height.
    pub whole: bool,
    /// Whether the better lens model ran into the limits of its parameters.
    pub at_limit: bool,
    /// Chi-squared per point away from the event; the comparisons divide by it when it exceeds 1.
    pub noise: f64,
    /// Criterion of the flare minus that of the better lens model, over `noise`. Positive: lens.
    pub preference: f64,
    /// Points during the event, and chi-squared per point there for the best shape, over `noise`.
    pub points: usize,
    pub misfit: f64,
}

impl Report {
    /// The lens model to quote: the one with a disc only if it earns its extra parameter.
    pub fn best(&self) -> &Fit {
        let cost = (self.point.n as f64).ln() * self.noise.max(1.0);
        self.disc.as_ref().filter(|d| d.chi2 + cost < self.point.chi2).unwrap_or(&self.point)
    }
}

// ---- Fitting ----

struct Data {
    /// Chi-squared already lost by merging points.
    lost: f64,
    /// Time, flux, inverse error, time-ordered within each band.
    t: Vec<f64>,
    f: Vec<f64>,
    w: Vec<f64>,
    bands: Vec<usize>,
    /// Smallest blended flux of a lens, in each band, in units of its source flux.
    least_blend: Vec<f64>,
}

impl Data {
    fn new(bands: &[Band], max_source: f64) -> Data {
        let mut d = Data { lost: 0.0, t: vec![], f: vec![], w: vec![], bands: vec![0], least_blend: vec![] };
        for b in bands {
            assert!(b.time.len() == b.flux.len() && b.time.len() == b.err.len());
            let mut keep: Vec<usize> = (0..b.time.len())
                .filter(|&i| b.time[i].is_finite() && b.flux[i].is_finite() && b.err[i].is_finite() && b.err[i] > 0.0)
                .collect();
            keep.sort_by(|&i, &j| b.time[i].total_cmp(&b.time[j]));
            let keep = without_glitches(&keep, b);
            d.t.extend(keep.iter().map(|&i| b.time[i]));
            d.f.extend(keep.iter().map(|&i| b.flux[i]));
            d.w.extend(keep.iter().map(|&i| 1.0 / b.err[i]));
            d.bands.push(d.t.len());
            let middle = |x: &[f64]| {
                let mut v: Vec<f64> = keep.iter().map(|&i| x[i]).collect();
                v.sort_by(f64::total_cmp);
                v.get(v.len() / 2).copied().unwrap_or(0.0)
            };
            // Without light outside the event there is nothing to compare the source with.
            let seen = max_source.is_finite() && middle(b.flux) > 3.0 * middle(b.err);
            d.least_blend.push(if seen { 1.0 / max_source - 1.0 } else { f64::NEG_INFINITY });
        }
        d
    }

    /// Merge neighbours that are close together compared with their distance from an event at `t0`.
    /// Away from the event the shapes hardly change, so the search needs only a few points there.
    fn thin(&self, t0: f64, width: f64) -> Data {
        let mut d = Data { lost: 0.0, t: vec![], f: vec![], w: vec![], bands: vec![0], least_blend: self.least_blend.clone() };
        for b in self.bands.windows(2) {
            let mut i = b[0];
            while i < b[1] {
                let (start, room) = (self.t[i], 0.02 * (self.t[i] - t0).abs().max(0.5 * width));
                let (mut s, mut st, mut sf, mut sff) = (0.0, 0.0, 0.0, 0.0);
                let first = self.f[i];
                while i < b[1] && self.t[i] - start <= room {
                    let (w, f) = (self.w[i] * self.w[i], self.f[i] - first);
                    s += w;
                    st += w * (self.t[i] - start);
                    sf += w * f;
                    sff += w * f * f;
                    i += 1;
                }
                d.t.push(start + st / s);
                d.f.push(first + sf / s);
                d.w.push(s.sqrt());
                d.lost += (sff - sf * sf / s).max(0.0);
            }
            d.bands.push(d.t.len());
        }
        d
    }
}

/// Leave out single points far from both neighbours on either side, when those agree with each other:
/// more than 20 times their spread and 20 errors away. Gaia's BP and RP have such points, hundreds of
/// errors high. A real event seen in one point only could not be told from them.
fn without_glitches(order: &[usize], b: &Band) -> Vec<usize> {
    let fine = |k: usize| {
        let near = || (k.saturating_sub(2)..(k + 3).min(order.len())).filter(|&j| j != k).map(|j| order[j]);
        let lo = near().map(|j| b.flux[j]).fold(f64::INFINITY, f64::min);
        let hi = near().map(|j| b.flux[j]).fold(f64::NEG_INFINITY, f64::max);
        let err = near().map(|j| b.err[j]).fold(b.err[order[k]], f64::max);
        let f = b.flux[order[k]];
        (f - hi).max(lo - f) <= 20.0 * err.max(hi - lo)
    };
    (0..order.len()).filter(|&k| fine(k)).map(|k| order[k]).collect()
}

#[derive(Clone, Copy, PartialEq)]
enum Shape {
    Point,
    Disc(f64),
    Flare,
}

/// Shape parameters. Lenses: t0, ln(te), u0^2, ln(rho). The square, because no shape changes with u0 to
/// first order at u0 = 0, and a search would stall there. Flares: peak, ln(width), ln(rise).
type Theta = [f64; 4];

impl Shape {
    fn count(self) -> usize {
        if matches!(self, Shape::Disc(_)) { 4 } else { 3 }
    }

    /// Value of the shape at `t` and its derivatives by the parameters.
    fn eval(self, p: &Theta, t: f64, d: Option<&mut [f64; 4]>) -> f64 {
        let te = p[1].exp();
        let x = (t - p[0]) / te;
        if self == Shape::Flare {
            let rise = if x < 0.0 { p[2].exp() } else { 1.0 };
            let y = x / rise;
            let v = flare(y);
            if let Some(d) = d {
                let slope = if y <= -1.0 {
                    0.0
                } else if y <= 0.0 {
                    1.941 + y * (-0.35 + y * (-6.738 - 4.5 * y))
                } else {
                    -1.1024 * (-1.600 * y).exp() - 0.0843249 * (-0.2783 * y).exp()
                };
                *d = [-slope / (te * rise), -slope * y, if x < 0.0 { -slope * y } else { 0.0 }, 0.0];
            }
            return v;
        }
        let u = (x * x + p[2]).sqrt().max(1e-12);
        let (a, by_u, by_rho) = match self {
            Shape::Disc(gamma) => {
                let rho = p[3].exp();
                let a = magnification(u, rho, gamma);
                if d.is_none() {
                    return a;
                }
                let h = 1e-5 * u.max(0.1 * rho);
                let by_u = (magnification(u + h, rho, gamma) - a) / h;
                // A difference would lose all its digits when the disc hardly matters.
                let by_rho = if small(u, rho) {
                    expanded(u, rho, gamma)[1]
                } else {
                    (magnification(u, rho * (1.0 + 1e-5), gamma) - a) / 1e-5
                };
                (a, by_u, by_rho)
            }
            _ => (point(u), -8.0 / (u * u * (u * u + 4.0).powf(1.5)), 0.0),
        };
        if let Some(d) = d {
            *d = [-by_u * x / (u * te), -by_u * x * x / u, 0.5 * by_u / u, by_rho];
        }
        a
    }

    fn bounded(self, mut p: Theta, span: f64) -> Theta {
        p[1] = p[1].clamp((1e-7 * span).ln(), (10.0 * span).ln());
        match self {
            Shape::Flare => p[2] = p[2].clamp(-5.0, 3.0),
            Shape::Point => p[2] = p[2].clamp(0.0, MAX_U0 * MAX_U0),
            Shape::Disc(_) => {
                p[3] = p[3].clamp(-9.0, MAX_RHO.ln());
                p[2] = p[2].clamp(0.0, MAX_U0.max(1.5 * p[3].exp()).powi(2));
            }
        }
        p
    }

    /// Whether the fit ran into a limit, so that the shape alone does not say lens.
    fn at_limit(self, p: &Theta, span: f64) -> bool {
        p[1].exp() > span || match self {
            Shape::Flare => false,
            Shape::Point => p[2].sqrt() > 0.99 * MAX_U0,
            Shape::Disc(_) => p[2].sqrt() > 0.99 * MAX_U0.max(1.5 * p[3].exp()) || p[3].exp() > 0.99 * MAX_RHO,
        }
    }
}

#[derive(Default)]
struct Work {
    shape: Vec<f64>,
    slopes: Vec<[f64; 4]>,
    fluxes: Vec<[f64; 2]>,
}

/// Best fluxes of each band for given shape values. A brightening must have a positive source flux, and
/// a `lens` at least the least blended flux.
fn solve(d: &Data, shape: &[f64], lens: bool, fluxes: &mut Vec<[f64; 2]>) -> f64 {
    fluxes.clear();
    let mut chi2 = d.lost;
    for (b, &least) in d.bands.windows(2).zip(&d.least_blend) {
        let r = b[0]..b[1];
        let (mut s, mut sa, mut sf) = (0.0, 0.0, 0.0);
        for i in r.clone() {
            let w = d.w[i] * d.w[i];
            s += w;
            sa += w * shape[i];
            sf += w * d.f[i];
        }
        let (ma, mf) = if s > 0.0 { (sa / s, sf / s) } else { (0.0, 0.0) };
        let (mut saa, mut saf) = (0.0, 0.0);
        for i in r.clone() {
            let (w, a) = (d.w[i] * d.w[i], shape[i] - ma);
            saa += w * a * a;
            saf += w * a * (d.f[i] - mf);
        }
        let mut fs = if saa > 1e-14 * s { (saf / saa).max(0.0) } else { 0.0 };
        let mut fb = mf - fs * ma;
        // The fitted line passes through this point. Measured from it, large magnifications lose no digits.
        let mut on = (ma, mf);
        if lens && fs > 0.0 && fb < least * fs {
            // The best allowed fluxes lie on the limit, where one number sets both.
            let (mut saa, mut saf) = (0.0, 0.0);
            for i in r.clone() {
                let (w, a) = (d.w[i] * d.w[i], shape[i] + least);
                saa += w * a * a;
                saf += w * a * d.f[i];
            }
            fs = (saf / saa).max(0.0);
            fb = least * fs;
            on = (-least, 0.0);
        }
        fluxes.push([fs, fb]);
        for i in r {
            chi2 += (d.w[i] * (d.f[i] - on.1 - fs * (shape[i] - on.0))).powi(2);
        }
    }
    chi2
}

fn chi2(d: &Data, shape: Shape, p: &Theta, w: &mut Work) -> f64 {
    w.shape.clear();
    w.shape.extend(d.t.iter().map(|&t| shape.eval(p, t, None)));
    solve(d, &w.shape, shape != Shape::Flare, &mut w.fluxes)
}

/// Normal matrix and gradient of the shape parameters, with the fluxes projected out.
fn normal(d: &Data, shape: Shape, p: &Theta, w: &mut Work) -> (f64, [[f64; 4]; 4], [f64; 4]) {
    let k = shape.count();
    w.shape.clear();
    w.slopes.clear();
    for &t in &d.t {
        let mut s = [0.0; 4];
        w.shape.push(shape.eval(p, t, Some(&mut s)));
        w.slopes.push(s);
    }
    let lens = shape != Shape::Flare;
    let chi2 = solve(d, &w.shape, lens, &mut w.fluxes);
    let (mut a, mut g) = ([[0.0; 4]; 4], [0.0; 4]);
    for ((b, &[fs, fb]), &least) in d.bands.windows(2).zip(&w.fluxes).zip(&d.least_blend) {
        let (mut s, mut m, mut mj) = (0.0, 0.0, [0.0; 4]);
        for i in b[0]..b[1] {
            let q = d.w[i] * d.w[i];
            s += q;
            m += q * w.shape[i];
            (0..k).for_each(|j| mj[j] += q * w.slopes[i][j]);
        }
        if s == 0.0 {
            continue;
        }
        m /= s;
        mj.iter_mut().for_each(|x| *x /= s);
        if lens && fs > 0.0 && fb == least * fs {
            // On the limit only the sum of shape and blend can be scaled.
            (m, mj) = (-least, [0.0; 4]);
        }
        let (mut saa, mut saj) = (0.0, [0.0; 4]);
        for i in b[0]..b[1] {
            let (q, c) = (d.w[i] * d.w[i], w.shape[i] - m);
            saa += q * c * c;
            (0..k).for_each(|j| saj[j] += q * c * (w.slopes[i][j] - mj[j]));
        }
        let along: [f64; 4] = std::array::from_fn(|j| if saa > 1e-14 * s { saj[j] / saa } else { 0.0 });
        for i in b[0]..b[1] {
            let (q, c) = (d.w[i] * d.w[i], w.shape[i] - m);
            let j: [f64; 4] = std::array::from_fn(|j| fs * (w.slopes[i][j] - mj[j] - along[j] * c));
            let r = d.f[i] - fb - fs * w.shape[i];
            for x in 0..k {
                g[x] += q * j[x] * r;
                (0..k).for_each(|y| a[x][y] += q * j[x] * j[y]);
            }
        }
    }
    (chi2, a, g)
}

/// Solve a x = b for the leading k by k block by elimination with pivoting.
fn linear<const M: usize>(mut a: [[f64; 4]; 4], mut b: [[f64; M]; 4], k: usize) -> Option<[[f64; M]; 4]> {
    for i in 0..k {
        let p = (i..k).max_by(|&x, &y| a[x][i].abs().total_cmp(&a[y][i].abs()))?;
        if a[p][i].is_nan() || a[p][i].abs() < 1e-300 {
            return None;
        }
        a.swap(i, p);
        b.swap(i, p);
        for r in 0..k {
            if r != i {
                let m = a[r][i] / a[i][i];
                for c in i..k {
                    a[r][c] -= m * a[i][c];
                }
                for c in 0..M {
                    b[r][c] -= m * b[i][c];
                }
            }
        }
    }
    Some(std::array::from_fn(|r| std::array::from_fn(|c| if r < k { b[r][c] / a[r][r] } else { 0.0 })))
}

/// Levenberg-Marquardt from `p`, until a step gains less than `enough`. Returns the best parameters and their chi-squared.
fn descend(d: &Data, shape: Shape, p: Theta, span: f64, steps: usize, enough: f64, w: &mut Work) -> (f64, Theta) {
    let k = shape.count();
    let mut p = shape.bounded(p, span);
    let mut damp = 1e-2;
    let (mut best, mut a, mut g) = normal(d, shape, &p, w);
    for _ in 0..steps {
        let mut m = a;
        for (i, row) in m.iter_mut().enumerate().take(k) {
            row[i] += damp * a[i][i].max(1e-12 * a[0][0].max(1e-300));
        }
        let mut next = p;
        let mut pull = g;
        if shape != Shape::Flare && p[2] == 0.0 && g[2] < 0.0 {
            // Already at a central passage: hold it and move the others.
            (0..k).for_each(|i| (m[i][2], m[2][i]) = (0.0, 0.0));
            (m[2][2], pull[2]) = (1.0, 0.0);
        }
        let Some(step) = linear(m, pull.map(|x| [x]), k) else { break };
        (0..k).for_each(|i| next[i] += step[i][0].clamp(-2.0 * if i == 0 { p[1].exp() } else { 1.0 }, 2.0 * if i == 0 { p[1].exp() } else { 1.0 }));
        next = shape.bounded(next, span);
        let c = chi2(d, shape, &next, w);
        if c < best {
            let gain = best - c;
            p = next;
            damp = (damp * 0.2).max(1e-12);
            (best, a, g) = normal(d, shape, &p, w);
            if gain < enough + 1e-12 * best {
                break;
            }
        } else {
            damp *= 5.0;
            if damp > 1e10 {
                break;
            }
        }
    }
    (best, p)
}

/// Share of `min_improvement` that the best box must reach for a star to be fitted. A box misses part of an event, and
/// noise alone reaches about a fifth of the default in a season of Roman images.
const WORTH_FITTING: f64 = 0.3;
/// A star that changes like its best box this many more times varies all the time.
const REPEATS: usize = 3;

/// The box that takes most chi-squared off a constant star in one band.
#[derive(Clone, Copy, Default)]
struct Best {
    gain: f64,
    from: f64,
    to: f64,
}

impl Best {
    /// How many of its widths `t` is before (negative) or after the box.
    fn place(&self, t: f64) -> f64 {
        (if t < self.from { t - self.from } else { (t - self.to).max(0.0) }) / (self.to - self.from)
    }
}

/// Widths from the best box where hardly any light of most lenses is left.
const AWAY: f64 = 3.0;

/// Whether the best boxes of [`seeds`], one per band, can belong to an event worth a verdict, on a star that does not do the
/// same all the time.
///
/// The noise is that between neighbouring points, which a slow change does not raise.
fn brightens(d: &Data, best: &[Best], opt: &Options) -> bool {
    let Some((band, top)) = d.bands.windows(2).zip(best).max_by(|a, b| a.1.gain.total_cmp(&b.1.gain)) else { return true };
    if top.gain <= 0.0 {
        return opt.min_improvement <= 0.0;
    }
    let away = |i: usize| top.place(d.t[i]).abs() > AWAY;
    let steps = d.bands.windows(2).flat_map(|b| b[0] + 1..b[1]);
    let mut steps: Vec<(bool, f64)> = steps
        .map(|i| (away(i - 1) && away(i), (d.f[i] - d.f[i - 1]).powi(2) / (d.w[i].powi(-2) + d.w[i - 1].powi(-2))))
        .collect();
    if steps.is_empty() {
        return true;
    }
    let (n, sum) = steps.iter().filter(|s| s.0).fold((0, 0.0), |a, s| (a.0 + 1, a.1 + s.1));
    let noise = if n >= 200 {
        sum / n as f64
    } else {
        // Most points of a short light curve may belong to the event, so take the lower quartile. It is 0.1015 for a
        // squared normal variable.
        let quarter = steps.len() / 4;
        steps.select_nth_unstable_by(quarter, |a, b| a.1.total_cmp(&b.1)).1.1 / 0.1015
    };
    let noise = noise.max(1.0);
    best.iter().map(|b| b.gain).sum::<f64>() >= WORTH_FITTING * opt.min_improvement * noise
        && repeats(d, band[0]..band[1], top, noise, opt.max_elsewhere) < REPEATS
}

/// How often one band leaves its mean for as long as its best box, by `max_elsewhere` of that box and by 5 errors, as the
/// verdict judges the rest of a light curve. Counted well away from that box.
fn repeats(d: &Data, band: std::ops::Range<usize>, best: &Best, noise: f64, max_elsewhere: f64) -> usize {
    let away: Vec<(i64, f64, f64)> = band
        .map(|i| (best.place(d.t[i]), d.f[i], d.w[i] * d.w[i]))
        .filter(|x| x.0.abs() > AWAY)
        .map(|(p, f, w)| (p.floor() as i64, f, w))
        .collect();
    let sum = |v: &[(i64, f64, f64)], zero: f64| v.iter().fold((0.0, 0.0), |a, x| (a.0 + x.2, a.1 + x.2 * (x.1 - zero)));
    let (w, wf) = sum(&away, 0.0);
    let least = (max_elsewhere.powi(2) * best.gain).max(25.0 * noise);
    // Before or after the box, and up, down or neither.
    let states: Vec<(bool, i8)> = away
        .chunk_by(|a, b| a.0 == b.0)
        .map(|v| (v[0].0 > 0, sum(v, wf / w)))
        .map(|(after, (w, wf))| (after, if wf * wf / w < least { 0 } else if wf > 0.0 { 1 } else { -1 }))
        .collect();
    // Neighbouring stretches are one change, and one that reaches the box is the event itself: a lens that passes close
    // has a narrow peak and wide wings.
    let runs: Vec<(bool, i8)> = states.chunk_by(|a, b| a == b).map(|v| v[0]).collect();
    let near = |after: bool| {
        let next = if after { runs.iter().find(|r| r.0) } else { runs.iter().rfind(|r| !r.0) };
        usize::from(next.is_some_and(|r| r.1 == 1))
    };
    runs.iter().filter(|r| r.1 != 0).count() - near(false) - near(true)
}

/// Where the light curve stands out most: centre and duration of the best few boxes, over all bands. Also the best
/// box of each band.
fn seeds(d: &Data, span: f64) -> (Vec<(f64, f64)>, Vec<Best>) {
    let mut all: Vec<(f64, f64, f64)> = Vec::new();
    let mut best = Vec::new();
    for b in d.bands.windows(2) {
        let (t, f, w) = (&d.t[b[0]..b[1]], &d.f[b[0]..b[1]], &d.w[b[0]..b[1]]);
        // One box per band, also for a band without points.
        best.push(Best::default());
        if t.len() < 5 {
            continue;
        }
        let mut sorted = f.to_vec();
        sorted.sort_by(f64::total_cmp);
        let base = sorted[sorted.len() / 2];
        let (mut s, mut sums) = ([0.0; 2], vec![[0.0; 2]]);
        for i in 0..t.len() {
            s = [s[0] + w[i] * w[i], s[1] + w[i] * w[i] * (f[i] - base)];
            sums.push(s);
        }
        let mut gaps: Vec<f64> = t.windows(2).map(|x| x[1] - x[0]).filter(|&g| g > 0.0).collect();
        gaps.sort_by(f64::total_cmp);
        let Some(&step) = gaps.get(gaps.len() / 4) else { continue };
        let [total, over] = s;
        let (mut width, mut most) = (2.0 * step, Best::default());
        while width < span {
            let (mut lo, mut top) = (0, (0.0, 0.0));
            for hi in 0..t.len() {
                while t[hi] - t[lo] > width {
                    lo += 1;
                }
                // One bright point is a glitch as far as this search can tell.
                if hi > lo {
                    let (inside, light) = (sums[hi + 1][0] - sums[lo][0], sums[hi + 1][1] - sums[lo][1]);
                    // Against the mean of the other points, since a long event moves the median.
                    let above = light - over * inside / total;
                    let gain = above * above * total / (inside * (total - inside));
                    // Points at the same time do not show how long it lasts.
                    if above > 0.0 && t[hi] > t[lo] && gain.is_finite() && gain > most.gain {
                        most = Best { gain, from: t[lo], to: t[hi] };
                    }
                    let q = light / inside.sqrt();
                    if q > top.0 {
                        let light: f64 = (lo..=hi).map(|i| (w[i] * (f[i] - base)).max(0.0)).sum();
                        let centre = (lo..=hi).map(|i| t[i] * (w[i] * (f[i] - base)).max(0.0)).sum::<f64>() / light;
                        top = (q, if centre.is_finite() { centre } else { t[hi] });
                    }
                }
            }
            if top.0 > 0.0 {
                all.push((top.0, top.1, width));
            }
            width *= 1.6;
        }
        *best.last_mut().unwrap() = most;
    }
    all.sort_by(|a, b| b.0.total_cmp(&a.0));
    all.truncate(4);
    (all.into_iter().map(|x| (x.1, x.2)).collect(), best)
}

/// Starting points around one event: its time, its duration and the parameters to try.
type Starts = (f64, f64, Vec<Theta>);

/// Descend from the best few starting points on thinned data, then settle on all of it.
fn best_of(d: &Data, shape: Shape, starts: &[Starts], span: f64, keep: usize, w: &mut Work) -> Option<(f64, Theta)> {
    // Limb darkening is slow and changes the fit little, so it comes in at the end.
    let rough = if let Shape::Disc(_) = shape { Shape::Disc(0.0) } else { shape };
    let thin: Vec<Data> = starts.iter().map(|s| d.thin(s.0, s.1)).collect();
    let mut ranked: Vec<(f64, usize, Theta)> = starts
        .iter()
        .zip(&thin)
        .enumerate()
        .flat_map(|(i, (s, d))| s.2.iter().map(move |p| (i, d, p)))
        .map(|(i, d, p)| (chi2(d, rough, p, w), i, *p))
        .filter(|x| x.0.is_finite())
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Large and small discs are separate valleys, so follow the best start of each size.
    let mut tried: Vec<f64> = Vec::new();
    ranked.retain(|x| {
        let new = tried.iter().filter(|&&r| r == x.2[3]).count() < keep;
        tried.push(x.2[3]);
        new
    });
    let mut found: Vec<(f64, usize, Theta)> = ranked
        .into_iter()
        .map(|(_, i, p)| {
            let (c, p) = descend(&thin[i], rough, p, span, 60, 1e-2, w);
            (c, i, p)
        })
        .collect();
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    if rough != shape {
        found.truncate(2);
        for x in &mut found {
            (x.0, x.2) = descend(&thin[x.1], shape, x.2, span, 40, 1e-2, w);
        }
    }
    let best = found.into_iter().min_by(|a, b| a.0.total_cmp(&b.0))?;
    Some(descend(d, shape, best.2, span, 40, 1e-5, w))
}

fn finish(d: &Data, shape: Shape, p: Theta, w: &mut Work) -> Fit {
    let (chi2, a, _) = normal(d, shape, &p, w);
    let k = shape.count();
    let te = p[1].exp();
    let unit: [[f64; 4]; 4] = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)));
    let inverse = linear(a, unit, k);
    // From u0^2 to u0. Near zero the error is that of the square root, not the slope there.
    let spread = inverse.map_or(0.0, |c| c[2][2].max(0.0).sqrt());
    let scale = [1.0, te, 1.0 / (4.0 * p[2] + spread).sqrt(), p[3].exp()];
    Fit {
        t0: p[0],
        te,
        u0: p[2].sqrt(),
        rho: (k == 4).then(|| p[3].exp()),
        covariance: std::array::from_fn(|i| {
            std::array::from_fn(|j| match &inverse {
                Some(c) if i < k && j < k => c[i][j] * scale[i] * scale[j],
                _ => f64::NAN,
            })
        }),
        source_flux: w.fluxes.iter().map(|f| f[0]).collect(),
        blend_flux: w.fluxes.iter().map(|f| f[1]).collect(),
        chi2,
        n: d.t.len(),
    }
}

/// Fit both lens models and a flare to one star, and compare them. None with fewer than 8 points, and for stars that
/// [`Options::only_events`] skips.
pub fn classify(bands: &[Band], opt: Options) -> Option<Report> {
    let d = Data::new(bands, opt.max_source);
    let n = d.t.len();
    if n < 8 {
        return None;
    }
    let (first, last) = d.t.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, &t| (a.0.min(t), a.1.max(t)));
    let span = last - first;
    if span <= 0.0 {
        return None;
    }
    let (seeds, best) = seeds(&d, span);
    if opt.only_events && !brightens(&d, &best, &opt) {
        return None;
    }
    let w = &mut Work::default();
    let constant = solve(&d, &vec![0.0; n], false, &mut w.fluxes);

    let around = |list: &dyn Fn(f64, f64) -> Vec<Theta>| -> Vec<Starts> {
        seeds.iter().map(|&(t0, width)| (t0, width, list(t0, width))).collect()
    };
    let starts = around(&|t0, width| {
        let mut g = Vec::new();
        for s in [0.3, 0.7, 1.5, 4.0] {
            g.extend([0.02, 0.1, 0.3, 0.8, 1.5].map(|u| [t0, (width * s).ln(), u * u, 0.0]));
        }
        g
    });
    let (point_chi2, p) = best_of(&d, Shape::Point, &starts, span, 4, w)?;

    // A disc larger than the Einstein ring: the event lasts as long as the disc takes to pass.
    let mut starts = around(&|t0, width| {
        let mut g = Vec::new();
        for r in [0.1f64, 0.3, 1.0, 3.0] {
            g.extend([(0.2, 0.5), (0.85, 0.8), (0.4, 0.25), (0.3, 1.0)].map(|(u, s)| [t0, (width * s / r).ln(), (u * r) * (u * r), r.ln()]));
        }
        g
    });
    let close = [0.03, 0.1, 0.3, 1.0].map(|r: f64| [p[0], p[1], p[2], r.ln()]);
    starts.push((p[0], p[1].exp() * p[2].sqrt().clamp(0.01, 1.0), close.to_vec()));
    let disc = best_of(&d, Shape::Disc(opt.gamma), &starts, span, 2, w);

    let starts = around(&|t0, width| {
        let mut g = Vec::new();
        for shift in [-0.4, -0.15, 0.0] {
            for s in [0.15, 0.4, 1.0] {
                g.extend([-1.0, 0.3].map(|rise| [t0 + shift * width, (width * s).ln(), rise, 0.0]));
            }
        }
        g
    });
    let (flare_chi2, q) = best_of(&d, Shape::Flare, &starts, span, 4, w)?;

    let bic = |chi2: f64, k: usize, noise: f64| chi2 / noise + k as f64 * (n as f64).ln();
    let lens_chi2 = disc.map_or(point_chi2, |x| x.0.min(point_chi2));
    let winner = if flare_chi2 < lens_chi2 { (Shape::Flare, q) } else if point_chi2 <= lens_chi2 { (Shape::Point, p) } else { (Shape::Disc(opt.gamma), disc?.1) };
    chi2(&d, winner.0, &winner.1, w);
    // During the event: where the best shape exceeds a tenth of its peak.
    let rest = if winner.0 == Shape::Flare { 0.0 } else { 1.0 };
    let top = w.shape.iter().fold(0.0f64, |a, &s| a.max(s - rest));
    let (mut from, mut to) = (f64::INFINITY, f64::NEG_INFINITY);
    for (&t, &s) in d.t.iter().zip(&w.shape) {
        if s - rest > 0.1 * top {
            (from, to) = (from.min(t), to.max(t));
        }
    }
    let event_width = to - from;
    // A half-seen event fits almost any shape, so both the rise and the fall must be in the data.
    let low = |after: bool| d.t.iter().zip(&w.shape).any(|(&t, &s)| (t > winner.1[0]) == after && s - rest < 0.5 * top);
    let whole = low(false) && low(true);
    let (mut inside, mut outside) = ((0usize, 0.0), (0usize, 0.0));
    for (b, &[fs, fb]) in d.bands.windows(2).zip(&w.fluxes) {
        for i in b[0]..b[1] {
            let r = (d.w[i] * (d.f[i] - fb - fs * w.shape[i])).powi(2);
            let side = if w.shape[i] - rest > 0.1 * top { &mut inside } else { &mut outside };
            *side = (side.0 + 1, side.1 + r);
        }
    }
    let noise = if outside.0 >= 5 { outside.1 / outside.0 as f64 } else { 1.0 };
    let unit = noise.max(1.0);
    // Strongest run of residuals outside the event, over widths up to that of the event.
    let mut elsewhere = 0.0f64;
    for (b, &[fs, fb]) in d.bands.windows(2).zip(&w.fluxes) {
        let mut sums = vec![[0.0; 2]];
        let mut times = Vec::new();
        for i in b[0]..b[1] {
            if w.shape[i] - rest <= 0.1 * top {
                let (q, last) = (d.w[i] * d.w[i], sums[times.len()]);
                sums.push([last[0] + q, last[1] + q * (d.f[i] - fb - fs * w.shape[i])]);
                times.push(d.t[i]);
            }
        }
        let mut width = event_width;
        for _ in 0..4 {
            let mut lo = 0;
            for hi in 0..times.len() {
                while times[hi] - times[lo] > width {
                    lo += 1;
                }
                if hi >= lo + 2 {
                    let q = (sums[hi + 1][1] - sums[lo][1]) / (sums[hi + 1][0] - sums[lo][0]).sqrt();
                    elsewhere = elsewhere.max(q.abs());
                }
            }
            width *= 0.5;
        }
    }
    elsewhere /= unit.sqrt();
    let lens_bic = disc.map_or(f64::INFINITY, |x| bic(x.0, 4, unit)).min(bic(point_chi2, 3, unit));
    let preference = bic(flare_chi2, 3, unit) - lens_bic;
    let misfit = inside.1 / inside.0.max(1) as f64 / unit;
    let improvement = (constant - lens_chi2.min(flare_chi2)) / unit;
    let at_limit = if disc.is_some_and(|x| bic(x.0, 4, unit) < bic(point_chi2, 3, unit)) {
        Shape::Disc(opt.gamma).at_limit(&disc?.1, span)
    } else {
        Shape::Point.at_limit(&p, span)
    };
    let verdict = if improvement < opt.min_improvement || inside.0 < opt.min_points {
        Verdict::Nothing
    } else if misfit > opt.max_misfit || elsewhere > (opt.max_elsewhere * improvement.sqrt()).max(7.0) {
        Verdict::Neither
    } else if preference > opt.margin {
        if at_limit || !whole { Verdict::Unclear } else { Verdict::Lens }
    } else if preference < -opt.margin {
        Verdict::Flare
    } else {
        Verdict::Unclear
    };
    chi2(&d, Shape::Flare, &q, w);
    let flare = FlareFit {
        peak: q[0],
        width: q[1].exp(),
        rise: q[2].exp(),
        height: w.fluxes.iter().map(|f| f[0]).collect(),
        chi2: flare_chi2,
    };
    Some(Report {
        verdict,
        point: finish(&d, Shape::Point, p, w),
        disc: disc.map(|x| finish(&d, Shape::Disc(opt.gamma), x.1, w)),
        flare,
        chi2_constant: constant,
        elsewhere,
        whole,
        at_limit,
        noise,
        preference,
        points: inside.0,
        misfit,
    })
}

/// Classify many stars on all cores.
pub fn classify_all(stars: &[Vec<Band>], opt: Options) -> Vec<Option<Report>> {
    stars.par_iter().map(|b| classify(b, opt)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn magnification_known_values() {
        // Centred disc, and a point source one Einstein radius away.
        assert!((uniform(0.0, 0.5) - 17.0f64.sqrt()).abs() < 1e-14);
        assert!((point(1.0) - 3.0 / 5.0f64.sqrt()).abs() < 1e-15);
        assert!((uniform(1e-9, 0.5) - 17.0f64.sqrt()).abs() < 1e-12);
    }

    #[test]
    fn branches_of_the_disc_join() {
        for rho in [1e-3, 0.1, 1.0, 7.0] {
            for k in [0.83, 1.0 / 0.83, 1.0, 1000.0] {
                let u = rho * k;
                let (a, b) = (uniform(u * (1.0 - 1e-9), rho), uniform(u * (1.0 + 1e-9), rho));
                assert!((a / b - 1.0).abs() < 1e-7, "{rho} {k}: {a} {b}");
            }
        }
    }

    #[test]
    fn darkening_keeps_the_total_light() {
        // Far away the disc is close to a point whatever its profile.
        assert!((magnification(3.0, 0.01, 0.5) - point(3.0)).abs() < 1e-6);
        assert!((magnification(0.4, 1.0, 1e-12) - uniform(0.4, 1.0)).abs() < 1e-9);
    }

    fn curve(shape: impl Fn(f64) -> f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let t: Vec<f64> = (0..2000).map(|i| i as f64 * 0.01).collect();
        // Fixed, repeatable scatter of about one error.
        let f = t.iter().enumerate().map(|(i, &t)| 100.0 * shape(t) + 50.0 + ((i * 7919) % 101) as f64 / 29.0 - 1.72).collect();
        (t.clone(), f, vec![1.0; t.len()])
    }

    #[test]
    fn recovers_a_planet_and_a_flare() {
        let (t, f, e) = curve(|t| uniform(((t - 8.3) / 0.2).hypot(0.4), 1.2));
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        let d = r.disc.as_ref().unwrap();
        assert_eq!(r.verdict, Verdict::Lens);
        assert!((d.t0 - 8.3).abs() < 0.01 && (d.rho.unwrap() * d.te - 0.24).abs() < 0.02, "{d:?}");
        let (t, f, e) = curve(|t| 1.0 + flare((t - 8.3) / 0.1));
        let r = classify(&[Band { time: &t, flux: &f, err: &e }], Options::default()).unwrap();
        assert_eq!(r.verdict, Verdict::Flare);
        assert!((r.flare.peak - 8.3).abs() < 0.01 && (r.flare.width / 0.1 - 1.0).abs() < 0.1, "{:?}", r.flare);
    }

    #[test]
    fn bands_share_a_shape_and_glitches_are_dropped() {
        let (t, mut f, e) = curve(|t| uniform(((t - 8.3) / 0.2).hypot(0.4), 1.2));
        let g: Vec<f64> = f.iter().map(|f| 3.0 * f + 20.0).collect();
        f[100] += 9000.0;
        let r = classify(&[Band { time: &t, flux: &f, err: &e }, Band { time: &t, flux: &g, err: &e }], Options::default());
        let r = r.unwrap();
        let d = r.best();
        assert_eq!((r.verdict, d.n), (Verdict::Lens, 2 * t.len() - 1));
        assert!((d.source_flux[1] / d.source_flux[0] - 3.0).abs() < 0.05, "{d:?}");
    }

    #[test]
    fn the_rest_of_the_light_is_not_negative() {
        // A bump whose best free lens needs a source brighter than all the light there is.
        let (t, f, e) = curve(|t| 0.5 + (-0.5 * ((t - 8.3f64) / 0.6).powi(2)).exp());
        let run = |f: &[f64], max_source| {
            let r = classify(&[Band { time: &t, flux: f, err: &e }], Options { max_source, ..Options::default() }).unwrap();
            (r.point.clone(), r.disc.clone().unwrap())
        };
        let (free, held) = (run(&f, f64::INFINITY), run(&f, 1.0));
        assert!(free.0.blend_flux[0] < -10.0, "{free:?}");
        for (a, b) in [(&free.0, &held.0), (&free.1, &held.1)] {
            assert!(b.blend_flux[0] >= 0.0 && b.chi2 > a.chi2 - 1e-3 * a.chi2, "{a:?} {b:?}");
        }
        // Moving the zero, as difference images do, changes nothing when told so, or when no light is left.
        let shifted: Vec<f64> = f.iter().map(|f| f - 1e3).collect();
        for max_source in [f64::INFINITY, 1.0] {
            assert!((run(&shifted, max_source).0.chi2 / free.0.chi2 - 1.0).abs() < 1e-6);
        }
    }

    #[test]
    fn slopes_on_the_limit_are_right() {
        let (t, f, e) = curve(|t| 0.5 + (-0.5 * ((t - 8.3f64) / 0.6).powi(2)).exp());
        let (d, w) = (Data::new(&[Band { time: &t, flux: &f, err: &e }], 1.0), &mut Work::default());
        let p = [8.35, 0.8f64.ln(), 0.4, 0.5f64.ln()];
        for shape in [Shape::Point, Shape::Disc(0.0)] {
            let (_, _, g) = normal(&d, shape, &p, w);
            assert_eq!(w.fluxes[0][1], 0.0);
            for (i, g) in g.into_iter().enumerate().take(shape.count()) {
                let at = |h: f64, w: &mut Work| chi2(&d, shape, &std::array::from_fn(|j| p[j] + if i == j { h } else { 0.0 }), w);
                let slope = (at(1e-5, w) - at(-1e-5, w)) / 2e-5;
                assert!((slope / (-2.0 * g) - 1.0).abs() < 1e-3, "{i}: {slope} {}", -2.0 * g);
            }
        }
    }

    #[test]
    fn half_an_event_is_not_enough() {
        let (t, f, e) = curve(|t| uniform(((t - 8.3) / 0.2).hypot(0.4), 1.2));
        for part in [830..2000, 0..830] {
            let r = classify(&[Band { time: &t[part.clone()], flux: &f[part.clone()], err: &e[part] }], Options::default()).unwrap();
            assert!(!r.whole && r.verdict != Verdict::Lens, "{r:?}");
        }
    }

    #[test]
    fn skips_only_stars_without_an_event() {
        let n = 2000;
        let t: Vec<f64> = (0..n).map(|i| i as f64 * 0.01).collect();
        // Repeatable normal noise, three times larger than the errors say.
        let mut seed = 1u64;
        let mut uniform01 = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as f64 + 0.5) / 2f64.powi(31)
        };
        let noise: Vec<f64> = (0..n).map(|_| 3.0 * (-2.0 * uniform01().ln()).sqrt() * (std::f64::consts::TAU * uniform01()).cos()).collect();
        let opt = Options { only_events: true, ..Options::default() };
        let run = |shape: &dyn Fn(f64) -> f64, opt| {
            let f: Vec<f64> = t.iter().zip(&noise).map(|(&t, n)| 500.0 + shape(t) + n).collect();
            classify(&[Band { time: &t, flux: &f, err: &vec![1.0; n] }], opt)
        };
        assert!(run(&|_| 0.0, opt).is_none());
        assert!(run(&|_| 0.0, Options::default()).is_some());
        // A star that keeps changing is no lens either.
        assert!(run(&|t| 20.0 * (t * 3.0).sin(), Options::default()).unwrap().verdict != Verdict::Lens);
        assert!(run(&|t| 20.0 * (t * 3.0).sin(), opt).is_none());
        // Barely worth a verdict, short or lasting most of the light curve.
        for (te, height) in [(0.1, 14.0), (0.5, 6.0), (6.0, 2.2)] {
            let event = |t: f64| height * (point(((t - 9.3) / te).hypot(0.5)) - 1.0);
            let (fitted, skipping) = (run(&event, Options::default()).unwrap(), run(&event, opt));
            let improvement = (fitted.chi2_constant - fitted.best().chi2) / fitted.noise;
            assert!((100.0..300.0).contains(&improvement), "{te}: {improvement}");
            assert_eq!(skipping.map(|r| r.verdict), Some(fitted.verdict), "{te}");
        }
    }

    #[test]
    fn a_close_passage_is_one_event() {
        // Seen from the ground: five points a night, and wings that stay bright for nights around a one-night peak.
        let t: Vec<f64> = (0..2000).map(|i| (i / 5) as f64 + (i % 5) as f64 * 0.02).collect();
        let f: Vec<f64> = t.iter().map(|t| 20.0 * point(((t - 200.04) / 90.0).hypot(0.01))).collect();
        let d = Data::new(&[Band { time: &t, flux: &f, err: &vec![1.0; t.len()] }], 1.0);
        let gain = (20.0f64 * 100.0).powi(2) * 5.0;
        assert!(repeats(&d, 0..t.len(), &Best { gain, from: 200.0, to: 200.08 }, 1.0, 0.3) < REPEATS);
    }

    /// Noise of one error around `level`, with `height` more between `from` and `to`.
    fn bump(t: &[f64], level: f64, height: f64, from: f64, to: f64) -> Vec<f64> {
        let mut seed = 7u64;
        let mut uniform01 = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as f64 + 0.5) / 2f64.powi(31)
        };
        t.iter()
            .map(|&t| {
                let noise = (-2.0 * uniform01().ln()).sqrt() * (std::f64::consts::TAU * uniform01()).cos();
                level + noise + if t >= from && t <= to { height } else { 0.0 }
            })
            .collect()
    }

    #[test]
    fn best_boxes_stay_with_their_bands() {
        let t: Vec<f64> = (0..1000).map(|i| i as f64 * 0.01).collect();
        let (f, e) = (bump(&t, 100.0, 20.0, 4.0, 4.5), vec![1.0; 1000]);
        let full = Band { time: &t, flux: &f, err: &e };
        let few = Band { time: &t[..3], flux: &f[..3], err: &e[..3] };
        let none = Band { time: &[], flux: &[], err: &[] };
        let same = [3.0; 6];
        let together = Band { time: &same, flux: &f[..6], err: &e[..6] };
        let d = Data::new(&[none, few, together, full], 1.0);
        let best = seeds(&d, 10.0).1;
        assert_eq!(best.len(), 4);
        assert!(best[..3].iter().all(|b| b.gain == 0.0));
        assert!((best[3].from - 4.0).abs() < 0.1 && (best[3].to - 4.5).abs() < 0.1, "{} {}", best[3].from, best[3].to);
        // A star that changes all the time is skipped also when another band has no points.
        let wave: Vec<f64> = t.iter().zip(&f).map(|(t, _)| 100.0 + 20.0 * (t * 6.0).sin()).collect();
        let (none, wave) = (Band { time: &[], flux: &[], err: &[] }, Band { time: &t, flux: &wave, err: &e });
        assert!(classify(&[none, wave], Options { only_events: true, ..Options::default() }).is_none());
    }

    #[test]
    fn boxes_have_a_width_and_a_finite_gain() {
        // The two brightest points were taken at the same time, days after the one before.
        let mut t: Vec<f64> = (0..100).map(|i| f64::from(i) + if i >= 50 { 9.0 } else { 0.0 }).collect();
        let mut f = vec![10.0; 100];
        t[51] = t[50];
        (f[50], f[51]) = (90.0, 90.0);
        let e = vec![1.0; 100];
        let best = seeds(&Data::new(&[Band { time: &t, flux: &f, err: &e }], 1.0), 99.0).1;
        assert!(best[0].to > best[0].from && best[0].gain > 0.0);
        // All but one point of almost no weight is in the box.
        let t: Vec<f64> = (0..50).map(f64::from).collect();
        let (mut f, mut e) = (vec![10.0; 50], vec![1.0; 50]);
        (f[49], e[49]) = (-10.0, 1e12);
        let best = seeds(&Data::new(&[Band { time: &t, flux: &f, err: &e }], 1.0), 1000.0).1;
        assert!(best[0].gain.is_finite());
        // A flat star has no box.
        let flat = vec![10.0; 50];
        let d = Data::new(&[Band { time: &t, flux: &flat, err: &[1.0; 50] }], 1.0);
        let best = seeds(&d, 49.0).1;
        assert!(!brightens(&d, &best, &Options::default()));
        assert!(brightens(&d, &best, &Options { min_improvement: 0.0, ..Options::default() }));
    }

    #[test]
    fn a_gap_after_the_peak_is_no_noise() {
        // The last bright point is followed by days without any, so that one step holds the whole height of the event.
        let t: Vec<f64> = (0..400).map(|i| i as f64 * 0.01 + if i >= 210 { 5.0 } else { 0.0 }).collect();
        let f = bump(&t, 100.0, 30.0, 2.0, 2.095);
        let d = Data::new(&[Band { time: &t, flux: &f, err: &[1.0; 400] }], 1.0);
        let best = seeds(&d, 9.0).1;
        // Worth twice what is asked for, with the noise that the errors say.
        let min_improvement = best[0].gain / WORTH_FITTING / 2.0;
        assert!(brightens(&d, &best, &Options { min_improvement, ..Options::default() }));
    }

    #[test]
    fn odd_input() {
        let z = [0.0; 10];
        let b = |t, f, e| [Band { time: t, flux: f, err: e }];
        assert!(classify(&b(&z, &z, &[1.0; 10]), Options::default()).is_none());
        assert!(classify(&b(&[], &[], &[]), Options::default()).is_none());
        let t: Vec<f64> = (0..10).map(f64::from).collect();
        let r = classify(&b(&t, &z, &[1.0; 10]), Options::default());
        assert!(r.is_none_or(|r| r.verdict == Verdict::Nothing));
    }
}
