//! Distance and mass of a lens from one event seen at two places.
//!
//! Two observers a known distance apart see the star magnified at slightly different times and by different amounts. The
//! shift, in units of the Einstein ring, gives the parallax `pi_e`. With the size of the ring on the sky, from a star whose disc shows
//! in the light curve, that gives mass and distance (Refsdal 1966, Gould 1994).

use crate::orbit::{Plane, V3};
use crate::rng::Rng;

/// 4 G / (c^2 au), in mas per solar mass.
const KAPPA: f64 = 8.144;
const JUPITERS: f64 = 1047.57;
const AU_DAY_KM_S: f64 = 1_731.456_84;

/// What a single-site fit of the light curve gives.
#[derive(Clone, Copy, Debug)]
pub struct SiteFit {
    /// Time of the closest approach, days. Both sites need the same time scale.
    pub t0: f64,
    /// Time to cross the radius of the Einstein ring, days.
    pub te: f64,
    /// Closest approach, in Einstein radii. One site cannot tell the side, so this is positive.
    pub u0: f64,
    /// Radius of the star in Einstein radii, if its disc shows.
    pub rho: Option<f64>,
    /// Of t0, te, u0, rho in that order. The last row and column are not read without `rho`.
    pub cov: [[f64; 4]; 4],
}

#[derive(Clone, Copy, Debug)]
pub struct Source {
    pub ra: f64,
    pub dec: f64,
    /// Radius on the sky and its error, micro-arcseconds, from the star's colour and brightness.
    pub radius_uas: Option<(f64, f64)>,
    pub distance_kpc: f64,
}

/// Median, and the 16th and 84th percentile.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Value {
    pub mid: f64,
    pub low: f64,
    pub high: f64,
}

/// One of the two geometries that fit: the sites passed the lens on the same side or on opposite sides.
#[derive(Clone, Copy, Debug)]
pub struct Solution {
    pub same_side: bool,
    pub pi_e: Value,
    /// Speed of the lens's shadow across the solar system, km/s.
    pub speed: Value,
    /// Needs the star's radius.
    pub mass_jupiter: Option<Value>,
    pub distance_kpc: Option<Value>,
}

#[derive(Clone, Copy, Debug)]
pub struct Pair {
    /// Chi-squared of the values that both sites must share (te and rho), and how many there are.
    pub chi2: f64,
    pub shared: usize,
    /// Separation of the sites as seen from the star, au.
    pub baseline: f64,
    /// Time shift, days.
    pub shift: Value,
    /// Same side first.
    pub solutions: [Solution; 2],
}

fn cholesky(c: &[[f64; 4]; 4], n: usize) -> Option<[[f64; 4]; 4]> {
    let mut l = [[0.0; 4]; 4];
    for i in 0..n {
        for j in 0..=i {
            let v = c[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if !(v > 0.0) {
                    return None;
                }
                l[i][i] = v.sqrt();
            } else {
                l[i][j] = v / l[j][j];
            }
        }
    }
    Some(l)
}

fn value(mut v: Vec<f64>) -> Value {
    v.retain(|x| x.is_finite());
    v.sort_by(f64::total_cmp);
    let at = |q: f64| if v.is_empty() { f64::NAN } else { v[((v.len() - 1) as f64 * q).round() as usize] };
    Value { mid: at(0.5), low: at(0.1587), high: at(0.8413) }
}

/// Compares two fits. `separation` is the second site minus the first at the time of the event, au.
///
/// Errors are carried through by drawing from both fits. Returns `None` if a covariance is not usable.
pub fn compare(a: &SiteFit, b: &SiteFit, separation: V3, source: &Source) -> Option<Pair> {
    let plane = Plane::new(source.ra, source.dec).components(separation);
    let baseline = plane[0].hypot(plane[1]);
    let size = |f: &SiteFit| if f.rho.is_some() { 4 } else { 3 };
    let (la, lb) = (cholesky(&a.cov, size(a))?, cholesky(&b.cov, size(b))?);
    let mut chi2 = (a.te - b.te).powi(2) / (a.cov[1][1] + b.cov[1][1]);
    let mut shared = 1;
    if let (Some(x), Some(y)) = (a.rho, b.rho) {
        chi2 += (x - y).powi(2) / (a.cov[3][3] + b.cov[3][3]);
        shared += 1;
    }
    let mut rng = Rng::new(1);
    let mut draw = |f: &SiteFit, l: &[[f64; 4]; 4]| -> [f64; 4] {
        let z: [f64; 4] = std::array::from_fn(|_| rng.normal());
        let m = [f.t0, f.te, f.u0, f.rho.unwrap_or(f64::NAN)];
        std::array::from_fn(|i| m[i] + (0..=i).map(|j| l[i][j] * z[j]).sum::<f64>())
    };
    let n = 20_000;
    let draws: Vec<_> = (0..n).map(|_| (draw(a, &la), draw(b, &lb))).collect();
    let mut rng = Rng::new(2);
    let radii: Vec<f64> = (0..n).map(|_| source.radius_uas.map_or(f64::NAN, |(r, e)| r + e * rng.normal())).collect();
    let mean = |x: f64, vx: f64, y: f64, vy: f64| (x / vx + y / vy) / (1.0 / vx + 1.0 / vy);
    let solutions = [true, false].map(|same_side| {
        let (mut pi, mut speed, mut mass, mut distance) = (vec![], vec![], vec![], vec![]);
        for ((x, y), r) in draws.iter().zip(&radii) {
            let te = mean(x[1], a.cov[1][1], y[1], b.cov[1][1]);
            let across = if same_side { y[2] - x[2] } else { y[2] + x[2] };
            let p = ((y[0] - x[0]) / te).hypot(across) / baseline;
            pi.push(p);
            speed.push(AU_DAY_KM_S / (p * te));
            let rho = match (a.rho, b.rho) {
                (Some(_), Some(_)) => mean(x[3], a.cov[3][3], y[3], b.cov[3][3]),
                (Some(_), None) => x[3],
                _ => y[3],
            };
            let ring = r / rho / 1e3; // mas
            mass.push(ring / (KAPPA * p) * JUPITERS);
            distance.push(1.0 / (p * ring + 1.0 / source.distance_kpc));
        }
        let sized = source.radius_uas.is_some() && (a.rho.is_some() || b.rho.is_some());
        Solution {
            same_side,
            pi_e: value(pi),
            speed: value(speed),
            mass_jupiter: sized.then(|| value(mass)),
            distance_kpc: sized.then(|| value(distance)),
        }
    });
    Some(Pair { chi2, shared, baseline, shift: value(draws.iter().map(|(x, y)| y[0] - x[0]).collect()), solutions })
}

/// Largest time shift worth accepting as the same event, days: a lens whose shadow crosses the solar system at `slowest` km/s.
pub fn longest_shift(baseline: f64, slowest: f64) -> f64 {
    baseline * AU_DAY_KM_S / slowest
}

/// Unrelated events of one star expected within `shift` days, for a star that shows `rate` events per day.
pub fn chance_pairs(shift: f64, rate: f64) -> f64 {
    2.0 * shift * rate
}

/// A lens with known answers, and what each observer sees of it.
#[derive(Clone, Copy, Debug)]
pub struct Truth {
    pub mass_jupiter: f64,
    pub distance_kpc: f64,
    /// Relative motion of lens and star, mas per year, and its direction from north through east, radians.
    pub motion: f64,
    pub angle: f64,
    /// Closest approach for an observer at the origin of the offsets.
    pub u0: f64,
    pub t0: f64,
}

impl Truth {
    /// Radius of the ring (mas), parallax, and time to cross the ring (days).
    pub fn ring(&self, source: &Source) -> (f64, f64, f64) {
        let shift = 1.0 / self.distance_kpc - 1.0 / source.distance_kpc;
        let ring = (KAPPA * self.mass_jupiter / JUPITERS * shift).sqrt();
        (ring, shift / ring, ring / self.motion * 365.25)
    }

    /// t0, te and signed u0 for an observer displaced by `offset` au.
    pub fn seen(&self, source: &Source, offset: V3) -> (f64, f64, f64) {
        let (_, pi, te) = self.ring(source);
        let c = Plane::new(source.ra, source.dec).components(offset);
        let (s, k) = self.angle.sin_cos();
        // The lens appears to move opposite to the observer, by pi per au.
        let (along, across) = (-pi * (c[0] * s + c[1] * k), -pi * (c[0] * k - c[1] * s));
        (self.t0 - along * te, te, self.u0 + across)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SOURCE: Source = Source { ra: 268.5, dec: -28.7, radius_uas: Some((0.6, 0.03)), distance_kpc: 8.0 };

    fn fit(t: (f64, f64, f64), rho: f64, e: f64) -> SiteFit {
        let mut cov = [[0.0; 4]; 4];
        for (i, s) in [e, e, e, e * rho].into_iter().enumerate() {
            cov[i][i] = s * s;
        }
        SiteFit { t0: t.0, te: t.1, u0: t.2.abs(), rho: Some(rho), cov }
    }

    #[test]
    fn recovers_mass_and_distance() {
        let mut rng = Rng::new(5);
        for _ in 0..50 {
            let truth = Truth {
                mass_jupiter: 10f64.powf(rng.between(-2.5, 1.0)),
                distance_kpc: rng.between(1.0, 7.0),
                motion: rng.between(3.0, 10.0),
                angle: rng.between(0.0, std::f64::consts::TAU),
                u0: rng.between(-0.8, 0.8),
                t0: 6000.0,
            };
            let d = [0.006, 0.0085, 0.002];
            let (ring, pi, _) = truth.ring(&SOURCE);
            let rho = 0.6e-3 / ring;
            let (x, y) = (truth.seen(&SOURCE, [0.0; 3]), truth.seen(&SOURCE, d));
            let pair = compare(&fit(x, rho, 1e-6), &fit(y, rho, 1e-6), d, &SOURCE).unwrap();
            let s = pair.solutions[if x.2 * y.2 > 0.0 { 0 } else { 1 }];
            assert!((s.pi_e.mid / pi - 1.0).abs() < 0.02, "{truth:?} {s:?} {pi}");
            assert!((s.mass_jupiter.unwrap().mid / truth.mass_jupiter - 1.0).abs() < 0.02);
            assert!((s.distance_kpc.unwrap().mid / truth.distance_kpc - 1.0).abs() < 0.02);
        }
    }

    #[test]
    fn no_mass_without_the_star_radius() {
        let mut a = fit((0.0, 1.0, 0.3), 0.01, 1e-3);
        a.rho = None;
        let s = compare(&a, &a, [0.01, 0.0, 0.0], &SOURCE).unwrap();
        assert!(s.solutions[0].mass_jupiter.is_none() && s.solutions[0].pi_e.mid.is_finite());
    }
}
