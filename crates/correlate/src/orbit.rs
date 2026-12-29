//! Two-body motion about the solar system's barycentre, and where it is seen on the sky.
//!
//! The mass is that of the Sun and all planets, which suits objects beyond Neptune. Planets pull such an object off
//! this path by about a milliarcsecond in a season, and much more over years, so fit one season at a time.

pub type V3 = [f64; 3];

/// Sun and planets, au^3 / day^2.
pub const GM: f64 = 2.959_122_082_855_911e-4 * 1.001_341_8;
/// Light travel time over 1 au, days.
pub const LIGHT: f64 = 0.005_775_518_331;

pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
/// `a + k b`
pub fn add(a: V3, k: f64, b: V3) -> V3 {
    [a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2]]
}
pub fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
pub fn unit(a: V3) -> V3 {
    let n = norm(a);
    a.map(|x| x / n)
}

pub fn direction(ra_deg: f64, dec_deg: f64) -> V3 {
    let ((sa, ca), (sd, cd)) = (ra_deg.to_radians().sin_cos(), dec_deg.to_radians().sin_cos());
    [cd * ca, cd * sa, sd]
}

pub fn ra_dec(v: V3) -> (f64, f64) {
    (v[1].atan2(v[0]).to_degrees().rem_euclid(360.0), v[2].atan2(v[0].hypot(v[1])).to_degrees())
}

/// Time at the observer of light that would reach the barycentre at `barycentric`, days. The tables hold barycentric times.
pub fn observer_time(barycentric: f64, observer: V3, towards: V3) -> f64 {
    barycentric - LIGHT * dot(observer, towards)
}

/// Flat (gnomonic) map of the sky around a centre: x to the east, y to the north, in radians.
#[derive(Clone, Copy, Debug)]
pub struct Plane {
    pub east: V3,
    pub north: V3,
    pub centre: V3,
}

impl Plane {
    pub fn new(ra_deg: f64, dec_deg: f64) -> Plane {
        let ((sa, ca), (sd, cd)) = (ra_deg.to_radians().sin_cos(), dec_deg.to_radians().sin_cos());
        Plane { east: [-sa, ca, 0.0], north: [-sd * ca, -sd * sa, cd], centre: [cd * ca, cd * sa, sd] }
    }
    /// Components along east, north and the centre.
    pub fn components(&self, v: V3) -> V3 {
        [dot(v, self.east), dot(v, self.north), dot(v, self.centre)]
    }
    pub fn to_sky(&self, c: V3) -> V3 {
        std::array::from_fn(|i| c[0] * self.east[i] + c[1] * self.north[i] + c[2] * self.centre[i])
    }
    pub fn project(&self, v: V3) -> [f64; 2] {
        let c = self.components(v);
        [c[0] / c[2], c[1] / c[2]]
    }
    /// Right ascension and declination of a place on the map, degrees.
    pub fn ra_dec(&self, xy: [f64; 2]) -> (f64, f64) {
        ra_dec(self.to_sky([xy[0], xy[1], 1.0]))
    }
}

/// Barycentric position (au) and velocity (au/day) at a time, ICRS axes.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Orbit {
    pub time: f64,
    pub r: V3,
    pub v: V3,
}

/// Stumpff functions c2 and c3.
fn stumpff(z: f64) -> (f64, f64) {
    if z.abs() < 1e-3 {
        (0.5 - z / 24.0 + z * z / 720.0, 1.0 / 6.0 - z / 120.0 + z * z / 5040.0)
    } else if z > 0.0 {
        let s = z.sqrt();
        ((1.0 - s.cos()) / z, (s - s.sin()) / (s * z))
    } else {
        let s = (-z).sqrt();
        ((1.0 - s.cosh()) / z, (s.sinh() - s) / (s * -z))
    }
}

impl Orbit {
    /// Kepler's problem in universal variables, for bound and unbound orbits.
    pub fn at(&self, time: f64) -> Orbit {
        let dt = time - self.time;
        if dt == 0.0 {
            return *self;
        }
        let (r0, mu) = (norm(self.r), GM.sqrt());
        let vr = dot(self.r, self.v) / r0;
        let alpha = 2.0 / r0 - dot(self.v, self.v) / GM;
        let mut chi = mu * dt / r0;
        for _ in 0..50 {
            let z = alpha * chi * chi;
            let (c2, c3) = stumpff(z);
            let f = r0 * vr / mu * chi * chi * c2 + (1.0 - alpha * r0) * chi.powi(3) * c3 + r0 * chi - mu * dt;
            let slope = r0 * vr / mu * chi * (1.0 - z * c3) + (1.0 - alpha * r0) * chi * chi * c2 + r0;
            let step = f / slope;
            chi -= step;
            if step.abs() < 1e-13 * chi.abs().max(1e-6) {
                break;
            }
        }
        let (c2, c3) = stumpff(alpha * chi * chi);
        let (f, g) = (1.0 - chi * chi / r0 * c2, dt - chi.powi(3) / mu * c3);
        let r = add(self.r.map(|x| f * x), g, self.v);
        let rn = norm(r);
        let fd = mu / (rn * r0) * (alpha * chi.powi(3) * c3 - chi);
        let gd = 1.0 - chi * chi / rn * c2;
        Orbit { time, r, v: add(self.r.map(|x| fd * x), gd, self.v) }
    }

    /// From the observer to the place where the object is seen at `time`, au.
    pub fn seen_from(&self, observer: V3, time: f64) -> V3 {
        let mut d = sub(self.r, observer);
        for _ in 0..3 {
            d = sub(self.at(time - LIGHT * norm(d)).r, observer);
        }
        d
    }

    /// Semi-major axis (negative if unbound), eccentricity, and inclination to the ecliptic in degrees.
    pub fn shape(&self) -> (f64, f64, f64) {
        let r = norm(self.r);
        let a = 1.0 / (2.0 / r - dot(self.v, self.v) / GM);
        let (p, v) = (self.r, self.v);
        let h = [p[1] * v[2] - p[2] * v[1], p[2] * v[0] - p[0] * v[2], p[0] * v[1] - p[1] * v[0]];
        let e = (1.0 - dot(h, h) / (GM * a)).max(0.0).sqrt();
        let (s, c) = 23.439_291_1f64.to_radians().sin_cos();
        (a, e, (dot(h, [0.0, -s, c]) / norm(h)).clamp(-1.0, 1.0).acos().to_degrees())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kepler_returns_after_one_period_and_conserves_energy() {
        // Pericentre of an ellipse with a = 45, e = 0.3.
        let (a, e) = (45.0f64, 0.3f64);
        let q = a * (1.0 - e);
        let v = (GM * (2.0 / q - 1.0 / a)).sqrt();
        let o = Orbit { time: 100.0, r: [q, 0.0, 0.0], v: [0.0, v, 0.0] };
        let period = std::f64::consts::TAU * (a.powi(3) / GM).sqrt();
        let back = o.at(100.0 + period);
        assert!(norm(sub(back.r, o.r)) < 1e-8);
        let half = o.at(100.0 + 0.5 * period);
        assert!((half.r[0] + a * (1.0 + e)).abs() < 1e-8);
        assert!((o.at(5000.0).shape().0 - a).abs() < 1e-9 && (o.shape().1 - e).abs() < 1e-9);
        let there = o.at(777.0).at(100.0);
        assert!(norm(sub(there.r, o.r)) < 1e-11);
    }

    #[test]
    fn unbound_orbits_keep_their_energy() {
        let o = Orbit { time: 0.0, r: [40.0, 3.0, 1.0], v: [0.01, 0.012, 0.0] };
        let e = |o: &Orbit| dot(o.v, o.v) / 2.0 - GM / norm(o.r);
        assert!(e(&o) > 0.0 && (e(&o.at(4000.0)) - e(&o)).abs() < 1e-15);
    }

    #[test]
    fn plane_inverts() {
        let p = Plane::new(268.5, -28.7);
        let (ra, dec) = p.ra_dec(p.project(direction(269.0, -28.1)));
        assert!((ra - 269.0).abs() < 1e-11 && (dec + 28.1).abs() < 1e-11);
    }
}
