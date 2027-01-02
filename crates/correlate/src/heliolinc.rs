//! Holman et al. (2018) HelioLinC heliocentric curved-orbit tracklet linking.
//!
//! Short-arc tracklets built on local tangent planes are projected onto a grid of
//! heliocentric `(r, r_dot)` hypotheses, light-time corrected, propagated with the
//! exact two-body Kepler solver ([`Orbit::at`]) to a common reference epoch `t_ref`,
//! and clustered in 3D barycentric position and velocity via spatial cell hashing.
//! Candidate clusters are then refined with a damped Gauss–Newton / Levenberg–Marquardt
//! 6-parameter Keplerian orbit fit and exact `6×6` covariance matrix.

use crate::MAS;
use crate::link::Sighting;
use crate::orbit::{LIGHT, Orbit, Plane, V3, add, direction, dot, norm, ra_dec, sub};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};

const RAD_DAY_TO_ARCSEC_HR: f64 = 180.0 / std::f64::consts::PI * 3600.0 / 24.0;
const ARCSEC_HR_TO_RAD_DAY: f64 = 1.0 / RAD_DAY_TO_ARCSEC_HR;

/// Parameters controlling short-arc tracklet construction.
#[derive(Clone, Copy, Debug)]
pub struct TrackletOptions {
    /// Minimum time separation between tracklet endpoints (days).
    pub min_dt: f64,
    /// Maximum time separation between tracklet endpoints (days).
    pub max_dt: f64,
    /// Minimum angular speed (arcsec/hr).
    pub min_rate_arcsec_hr: f64,
    /// Maximum angular speed (arcsec/hr).
    pub max_rate_arcsec_hr: f64,
    /// Merge collinear multi-point short arcs within `max_dt` into single tracklets.
    pub merge_collinear: bool,
    /// Maximum sky residual (arcsec) when merging additional collinear detections.
    pub merge_tol_arcsec: f64,
}

impl Default for TrackletOptions {
    fn default() -> Self {
        TrackletOptions {
            min_dt: 0.005,
            max_dt: 0.5,
            min_rate_arcsec_hr: 0.2,
            max_rate_arcsec_hr: 15.0,
            merge_collinear: true,
            merge_tol_arcsec: 0.15,
        }
    }
}

/// A short-arc tracklet built from two or more sightings.
#[derive(Clone, Debug)]
pub struct Tracklet {
    /// Original sighting indices in time order.
    pub members: Vec<usize>,
    /// Reference epoch of the tracklet (TDB at the observer, days).
    pub time: f64,
    /// ICRS right ascension at `time` (degrees).
    pub ra: f64,
    /// ICRS declination at `time` (degrees).
    pub dec: f64,
    /// Eastward tangent-plane angular rate `cos(dec) * dRA/dt` (rad/day).
    pub v_ra_rad_day: f64,
    /// Northward tangent-plane angular rate `dDec/dt` (rad/day).
    pub v_dec_rad_day: f64,
    /// Barycentric observer position at `time` (au).
    pub observer: V3,
    /// Barycentric observer velocity estimated from endpoint finite difference (au/day).
    pub v_observer: V3,
}

/// Heliocentric distance and radial-velocity hypothesis for HelioLinC projection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Hypothesis {
    pub r_au: f64,
    pub r_dot_au_day: f64,
}

/// Barycentric state of a tracklet propagated to a common reference epoch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectedState {
    pub r: V3,
    pub v: V3,
}

/// Parameters controlling HelioLinC hypothesis search, clustering, and orbit fitting.
#[derive(Clone, Debug)]
pub struct HelioLincOptions {
    pub tracklet: TrackletOptions,
    /// Heliocentric distance hypotheses (au).
    pub r_grid_au: Vec<f64>,
    /// Heliocentric radial-velocity hypotheses (au/day).
    pub r_dot_grid_au_day: Vec<f64>,
    /// Common reference epoch (TDB days). If `None`, uses the midpoint of sighting times.
    pub t_ref: Option<f64>,
    /// 3D spatial clustering radius at `t_ref` (au).
    pub cluster_radius_au: f64,
    /// 3D velocity consistency radius at `t_ref` (au/day).
    pub cluster_vel_au_day: f64,
    /// Minimum number of distinct-epoch tracklets required to form a cluster.
    pub min_tracklets: usize,
    /// Minimum time gap between tracklets to count as distinct epochs (days).
    pub min_epoch_gap_days: f64,
    /// Minimum total unique detections in a reported orbit cluster.
    pub min_detections: usize,
    /// Maximum reduced chi-squared of the full 6-parameter Keplerian fit.
    pub max_chi2_red: f64,
    /// Residual threshold in units of `sigma_mas` for outlier rejection and orbit growing.
    pub outlier_sigma: f64,
}

/// Builds a logarithmically spaced distance grid from `r_min` to `r_max` (inclusive).
pub fn log_r_grid(r_min: f64, r_max: f64, step_factor: f64) -> Vec<f64> {
    if !(r_min > 0.0 && r_max >= r_min && step_factor > 1.0) {
        return Vec::new();
    }
    let n = ((r_max / r_min).ln() / step_factor.ln()).ceil().max(1.0) as usize;
    (0..=n).map(|i| r_min * (r_max / r_min).powf(i as f64 / n as f64)).collect()
}

/// Builds a linearly spaced radial-velocity grid from `lo` to `hi` (inclusive).
pub fn linear_r_dot_grid(lo: f64, hi: f64, step: f64) -> Vec<f64> {
    if !(hi >= lo && step > 0.0) {
        return Vec::new();
    }
    let n = ((hi - lo) / step).round().max(1.0) as usize;
    if hi == lo {
        return vec![lo];
    }
    (0..=n).map(|i| lo + (hi - lo) * (i as f64 / n as f64)).collect()
}

impl Default for HelioLincOptions {
    fn default() -> Self {
        HelioLincOptions {
            tracklet: TrackletOptions::default(),
            r_grid_au: log_r_grid(25.0, 150.0, 1.06),
            r_dot_grid_au_day: linear_r_dot_grid(-0.0025, 0.0025, 0.0005),
            t_ref: None,
            cluster_radius_au: 0.025,
            cluster_vel_au_day: 0.0015,
            min_tracklets: 3,
            min_epoch_gap_days: 0.5,
            min_detections: 6,
            max_chi2_red: 5.0,
            outlier_sigma: 5.0,
        }
    }
}

/// A linked moving-object cluster with a fitted Keplerian orbit and covariance.
#[derive(Clone, Debug)]
pub struct OrbitCluster {
    /// Original sighting indices belonging to this cluster, sorted by time.
    pub members: Vec<usize>,
    /// Number of distinct-epoch groups among the fitted detections.
    pub n_tracklets: usize,
    /// Best-fit barycentric Keplerian state at `t_ref`.
    pub orbit: Orbit,
    /// Packed upper-triangular `6×6` covariance matrix of `[rx, ry, rz, vx, vy, vz]`
    /// at `orbit.time`, in row-major order `(0,0)..(0,5), (1,1)..(1,5), ..., (5,5)`.
    /// Units are `au²`, `au²/day`, and `au²/day²`.
    pub cov_upper: [f64; 21],
    /// Time span from the earliest to the latest member sighting (days).
    pub arc_days: f64,
    /// Total sky residual RMS across member sightings, `sqrt(sum(dx² + dy²) / N)` (mas).
    pub rms_mas: f64,
    /// Weighted chi-squared of the Keplerian orbit fit.
    pub chi2: f64,
    /// Reduced chi-squared `chi2 / max(2 * members.len() - 6, 1)`.
    pub chi2_red: f64,
    /// The `(r, r_dot)` hypothesis that seeded this cluster.
    pub seed_hypothesis: Hypothesis,
}

impl OrbitCluster {
    /// Unpacks [`Self::cov_upper`] into a full symmetric `6×6` matrix.
    pub fn cov_matrix(&self) -> [[f64; 6]; 6] {
        unpack_upper(&self.cov_upper)
    }
}

fn pack_upper(m: &[[f64; 6]; 6]) -> [f64; 21] {
    let mut out = [0.0; 21];
    let mut k = 0;
    for (i, row) in m.iter().enumerate() {
        for &val in &row[i..] {
            out[k] = val;
            k += 1;
        }
    }
    out
}

fn unpack_upper(u: &[f64; 21]) -> [[f64; 6]; 6] {
    let mut m = [[0.0; 6]; 6];
    let mut k = 0;
    for i in 0..6 {
        for j in i..6 {
            m[i][j] = u[k];
            m[j][i] = u[k];
            k += 1;
        }
    }
    m
}

fn chord_angle(a: V3, b: V3) -> f64 {
    let half = 0.5 * norm(sub(b, a));
    2.0 * half.clamp(0.0, 1.0).asin()
}

fn fit_tracklet_state(sightings: &[Sighting], dirs: &[V3], members: &[usize]) -> Option<Tracklet> {
    if members.len() < 2 {
        return None;
    }
    let first = &sightings[members[0]];
    let last = &sightings[members[members.len() - 1]];
    let dt = last.time - first.time;
    if !(dt > 0.0 && dt.is_finite()) {
        return None;
    }
    let t_mid = 0.5 * (first.time + last.time);
    let observer = std::array::from_fn(|k| 0.5 * (first.observer[k] + last.observer[k]));
    let v_observer = std::array::from_fn(|k| (last.observer[k] - first.observer[k]) / dt);

    let mut mean_dir = [0.0; 3];
    for &idx in members {
        mean_dir = add(mean_dir, 1.0, dirs[idx]);
    }
    if norm(mean_dir) < 1e-12 {
        return None;
    }
    let (ra_c, dec_c) = ra_dec(mean_dir);
    let plane = Plane::new(ra_c, dec_c);

    if members.len() == 2 {
        let p0 = plane.project(dirs[members[0]]);
        let p1 = plane.project(dirs[members[1]]);
        let (x0, y0) = (0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]));
        let (vx, vy) = ((p1[0] - p0[0]) / dt, (p1[1] - p0[1]) / dt);
        let (ra, dec) = plane.ra_dec([x0, y0]);
        let fit_plane = Plane::new(ra, dec);
        let w = [x0, y0, 1.0];
        let dw = [vx, vy, 0.0];
        let n2 = dot(w, w);
        let n = n2.sqrt();
        let proj = dot(w, dw) / n2;
        let du_sky = plane.to_sky(std::array::from_fn(|k| (dw[k] - proj * w[k]) / n));
        let mut v_ra = dot(du_sky, fit_plane.east);
        let mut v_dec = dot(du_sky, fit_plane.north);
        // Match exact great-circle angular speed when endpoint separation is wide.
        let raw = v_ra.hypot(v_dec);
        let exact = chord_angle(dirs[members[0]], dirs[members[1]]) / dt;
        if raw > 0.0 {
            let scale = exact / raw;
            v_ra *= scale;
            v_dec *= scale;
        }
        return Some(Tracklet {
            members: members.to_vec(),
            time: t_mid,
            ra,
            dec,
            v_ra_rad_day: v_ra,
            v_dec_rad_day: v_dec,
            observer,
            v_observer,
        });
    }

    // Weighted linear regression on the tangent plane around `t_mid`.
    let (mut sw, mut st, mut stt) = (0.0, 0.0, 0.0);
    let (mut sx, mut stx, mut sy, mut sty) = (0.0, 0.0, 0.0, 0.0);
    for &idx in members {
        let s = &sightings[idx];
        let sigma = if s.sigma_mas > 0.0 && s.sigma_mas.is_finite() { s.sigma_mas } else { 1.0 };
        let w = 1.0 / (sigma * sigma);
        let tau = s.time - t_mid;
        let p = plane.project(dirs[idx]);
        sw += w;
        st += w * tau;
        stt += w * tau * tau;
        sx += w * p[0];
        stx += w * tau * p[0];
        sy += w * p[1];
        sty += w * tau * p[1];
    }
    let det = sw * stt - st * st;
    if !(det > 0.0 && det.is_finite()) {
        return None;
    }
    let x0 = (stt * sx - st * stx) / det;
    let vx = (sw * stx - st * sx) / det;
    let y0 = (stt * sy - st * sty) / det;
    let vy = (sw * sty - st * sy) / det;

    let (ra, dec) = plane.ra_dec([x0, y0]);
    let fit_plane = Plane::new(ra, dec);
    let w_vec = [x0, y0, 1.0];
    let dw_vec = [vx, vy, 0.0];
    let n2 = dot(w_vec, w_vec);
    let n = n2.sqrt();
    let proj = dot(w_vec, dw_vec) / n2;
    let du_sky = plane.to_sky(std::array::from_fn(|k| (dw_vec[k] - proj * w_vec[k]) / n));

    Some(Tracklet {
        members: members.to_vec(),
        time: t_mid,
        ra,
        dec,
        v_ra_rad_day: dot(du_sky, fit_plane.east),
        v_dec_rad_day: dot(du_sky, fit_plane.north),
        observer,
        v_observer,
    })
}

fn fits_rate(rate_rad_day: f64, opt: &TrackletOptions) -> bool {
    let rate_arcsec_hr = rate_rad_day * RAD_DAY_TO_ARCSEC_HR;
    rate_arcsec_hr >= opt.min_rate_arcsec_hr && rate_arcsec_hr <= opt.max_rate_arcsec_hr
}

/// Builds short-arc tracklets from detections separated by `min_dt..=max_dt` days
/// with angular speeds in `[min_rate_arcsec_hr, max_rate_arcsec_hr]`.
///
/// Angular positions and velocities are computed on a local gnomonic [`Plane`],
/// avoiding RA=0/360 wrap and polar singularities.
pub fn build_tracklets(sightings: &[Sighting], opt: &TrackletOptions) -> Vec<Tracklet> {
    if sightings.len() < 2 || !(opt.max_dt > 0.0 && opt.max_dt >= opt.min_dt && opt.max_rate_arcsec_hr >= opt.min_rate_arcsec_hr && opt.min_rate_arcsec_hr >= 0.0) {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..sightings.len())
        .filter(|&i| {
            let s = &sightings[i];
            s.time.is_finite() && s.ra.is_finite() && s.dec.is_finite() && s.observer.iter().all(|v| v.is_finite())
        })
        .collect();
    order.sort_by(|&a, &b| sightings[a].time.total_cmp(&sightings[b].time).then_with(|| a.cmp(&b)));

    let dirs: Vec<V3> = sightings.iter().map(|s| direction(s.ra, s.dec)).collect();
    let max_rate_rad_day = opt.max_rate_arcsec_hr * ARCSEC_HR_TO_RAD_DAY;
    let min_rate_rad_day = opt.min_rate_arcsec_hr * ARCSEC_HR_TO_RAD_DAY;

    let mut pairs: Vec<(usize, usize, f64)> = Vec::new();
    for pos_a in 0..order.len() {
        let a = order[pos_a];
        let sa = &sightings[a];
        for &b in &order[pos_a + 1..] {
            let sb = &sightings[b];
            let dt = sb.time - sa.time;
            if dt > opt.max_dt {
                break;
            }
            if dt <= 0.0 || dt < opt.min_dt {
                continue;
            }
            if sa.source.is_some() && sa.source == sb.source {
                continue;
            }
            let max_sep = max_rate_rad_day * dt;
            let min_sep = min_rate_rad_day * dt;
            let chord = norm(sub(dirs[b], dirs[a]));
            // Since theta >= chord, reject immediately when chord exceeds max_sep.
            if chord > max_sep {
                continue;
            }
            let theta = 2.0 * (0.5 * chord).clamp(0.0, 1.0).asin();
            if theta < min_sep || theta > max_sep {
                continue;
            }
            pairs.push((a, b, dt));
        }
    }

    if !opt.merge_collinear || pairs.is_empty() {
        return pairs.into_iter().filter_map(|(a, b, _)| fit_tracklet_state(sightings, &dirs, &[a, b])).collect();
    }

    // Build adjacency from sighting index -> sorted neighbor indices in the time window for collinear merging.
    let mut adj: HashMap<usize, Vec<usize>> = HashMap::new();
    for &(a, b, _) in &pairs {
        adj.entry(a).or_default().push(b);
        adj.entry(b).or_default().push(a);
    }

    let mut covered: HashSet<(usize, usize)> = HashSet::new();
    let mut out = Vec::new();
    let tol_rad_floor = opt.merge_tol_arcsec.max(0.0) * 1e3 * MAS;

    for &(a, b, _) in &pairs {
        let key = if a < b { (a, b) } else { (b, a) };
        if covered.contains(&key) {
            continue;
        }
        let Some(base) = fit_tracklet_state(sightings, &dirs, &[a, b]) else { continue };
        let mut members = vec![a, b];
        let mut cur = base;

        // Gather candidate sightings connected to `a` or `b` within `opt.max_dt`.
        let mut candidates: Vec<usize> = Vec::new();
        for seed in [a, b] {
            if let Some(list) = adj.get(&seed) {
                candidates.extend(list.iter().copied());
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        candidates.sort_by(|&u, &v| sightings[u].time.total_cmp(&sightings[v].time).then_with(|| u.cmp(&v)));

        for c in candidates {
            if members.contains(&c) {
                continue;
            }
            let sc = &sightings[c];
            if members.iter().any(|&m| {
                let sm = &sightings[m];
                (sm.time - sc.time).abs() == 0.0 || (sm.source.is_some() && sm.source == sc.source)
            }) {
                continue;
            }
            let t_lo = members.iter().map(|&m| sightings[m].time).fold(sc.time, f64::min);
            let t_hi = members.iter().map(|&m| sightings[m].time).fold(sc.time, f64::max);
            if t_hi - t_lo > opt.max_dt {
                continue;
            }
            let plane = Plane::new(cur.ra, cur.dec);
            let dt_c = sc.time - cur.time;
            let p_obs = plane.components(dirs[c]);
            if p_obs[2] <= 0.0 {
                continue;
            }
            let pred_x = cur.v_ra_rad_day * dt_c;
            let pred_y = cur.v_dec_rad_day * dt_c;
            let sep = (p_obs[0] / p_obs[2] - pred_x).hypot(p_obs[1] / p_obs[2] - pred_y);
            let sig_c = if sc.sigma_mas > 0.0 && sc.sigma_mas.is_finite() { sc.sigma_mas * MAS } else { 0.0 };
            let tol = tol_rad_floor.max(4.0 * sig_c);
            if sep > tol {
                continue;
            }
            let mut trial = members.clone();
            trial.push(c);
            trial.sort_by(|&u, &v| sightings[u].time.total_cmp(&sightings[v].time).then_with(|| u.cmp(&v)));
            let Some(refit) = fit_tracklet_state(sightings, &dirs, &trial) else { continue };
            if !fits_rate(refit.v_ra_rad_day.hypot(refit.v_dec_rad_day), opt) {
                continue;
            }
            let refit_plane = Plane::new(refit.ra, refit.dec);
            let all_ok = trial.iter().all(|&m| {
                let sm = &sightings[m];
                let pm = refit_plane.components(dirs[m]);
                if pm[2] <= 0.0 {
                    return false;
                }
                let tau = sm.time - refit.time;
                let res = (pm[0] / pm[2] - refit.v_ra_rad_day * tau).hypot(pm[1] / pm[2] - refit.v_dec_rad_day * tau);
                let sig_m = if sm.sigma_mas > 0.0 && sm.sigma_mas.is_finite() { sm.sigma_mas * MAS } else { 0.0 };
                res <= tol_rad_floor.max(4.0 * sig_m)
            });
            if all_ok {
                members = trial;
                cur = refit;
            }
        }

        for i in 0..members.len() {
            for j in i + 1..members.len() {
                let (u, v) = (members[i], members[j]);
                covered.insert(if u < v { (u, v) } else { (v, u) });
            }
        }
        out.push(cur);
    }

    out
}

/// Projects a tracklet onto a heliocentric `(r, r_dot)` hypothesis and propagates
/// the resulting light-time-corrected 3D barycentric state to `t_ref`.
///
/// Solves the exact outward observer-to-object range `Δ > 0` from
/// `|r_obs + Δ ρ̂|² = r²`, sets `t_emit = t_obs - Δ * LIGHT`, solves the range rate
/// `Δ̇` from the radial velocity constraint `r · v = r ṙ` (including the light-time
/// rate factor `1 - Δ̇ * LIGHT` to match [`Orbit::seen_from`]), and propagates via
/// [`Orbit::at`].
pub fn project_tracklet(tr: &Tracklet, hyp: &Hypothesis, t_ref: f64) -> Option<ProjectedState> {
    let r_mag = hyp.r_au;
    let r_dot = hyp.r_dot_au_day;
    if !(r_mag > 0.0 && r_mag.is_finite() && r_dot.is_finite() && t_ref.is_finite() && tr.time.is_finite()) {
        return None;
    }

    let plane = Plane::new(tr.ra, tr.dec);
    let rho_hat = plane.centre;
    let rho_dot = add(plane.east.map(|x| tr.v_ra_rad_day * x), tr.v_dec_rad_day, plane.north);

    // Solve |r_obs + Delta * rho_hat|^2 = r_mag^2 for the outward root Delta > 0.
    let b = dot(tr.observer, rho_hat);
    let disc = b * b - (dot(tr.observer, tr.observer) - r_mag * r_mag);
    if !(disc >= 0.0 && disc.is_finite()) {
        return None;
    }
    let sqrt_disc = disc.sqrt();
    let delta = -b + sqrt_disc;
    if !(delta > 0.0 && delta.is_finite()) {
        return None;
    }

    let r_emit = add(tr.observer, delta, rho_hat);
    let t_emit = tr.time - delta * LIGHT;

    // d/dt_obs (r_obs + Delta rho_hat) = v_obs + Delta_dot rho_hat + Delta rho_dot = v * (1 - Delta_dot * LIGHT).
    // Imposing r_emit . v = r_mag * r_dot gives a closed-form equation for Delta_dot:
    //   Delta_dot * (r_emit . rho_hat + r_mag * r_dot * LIGHT) = r_mag * r_dot - r_emit . (v_obs + Delta rho_dot)
    let rhs = r_mag * r_dot - dot(r_emit, add(tr.v_observer, delta, rho_dot));
    let denom = sqrt_disc + r_mag * r_dot * LIGHT;
    if !(denom.abs() > 1e-9 * r_mag && denom.is_finite()) {
        return None;
    }
    let delta_dot = rhs / denom;
    let lt_factor = 1.0 - delta_dot * LIGHT;
    if !(lt_factor > 0.5 && lt_factor.is_finite()) {
        return None;
    }
    let v_base = add(add(tr.v_observer, delta_dot, rho_hat), delta, rho_dot);
    let v_emit = v_base.map(|x| x / lt_factor);

    let prop = Orbit { time: t_emit, r: r_emit, v: v_emit }.at(t_ref);
    if prop.r.iter().all(|v| v.is_finite()) && prop.v.iter().all(|v| v.is_finite()) {
        Some(ProjectedState { r: prop.r, v: prop.v })
    } else {
        None
    }
}

/// Counts distinct epochs separated by at least `min_gap_days`.
fn count_distinct_epochs(mut times: Vec<f64>, min_gap_days: f64) -> usize {
    if times.is_empty() {
        return 0;
    }
    times.sort_by(f64::total_cmp);
    let mut count = 1;
    let mut last = times[0];
    for t in times.into_iter().skip(1) {
        if t - last >= min_gap_days {
            count += 1;
            last = t;
        }
    }
    count
}

type M6 = [[f64; 6]; 6];

/// Scales and inverts a symmetric positive-definite `6×6` matrix via Cholesky decomposition.
fn invert_spd_6(m: &M6) -> Option<M6> {
    let mut s = [0.0; 6];
    for i in 0..6 {
        if !(m[i][i] > 0.0 && m[i][i].is_finite()) {
            return None;
        }
        s[i] = 1.0 / m[i][i].sqrt();
    }
    let mut l = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..=i {
            let v = 0.5 * (m[i][j] + m[j][i]) * s[i] * s[j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if !(v > 1e-14 && v.is_finite()) {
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
    for i in 0..6 {
        for j in (i + 1)..6 {
            let avg = 0.5 * (out[i][j] + out[j][i]);
            out[i][j] = avg;
            out[j][i] = avg;
        }
    }
    if out.iter().flatten().all(|v| v.is_finite()) { Some(out) } else { None }
}

/// Solves `(H + diag) x = rhs` via scaled Cholesky without panicking on singular matrices.
fn solve_spd_6(h: &M6, rhs: &[f64; 6], lambda: f64) -> Option<[f64; 6]> {
    let mut damped = *h;
    for (i, row) in damped.iter_mut().enumerate() {
        let d = row[i].abs().max(1e-24);
        row[i] = d * (1.0 + lambda);
    }
    let inv = invert_spd_6(&damped)?;
    let mut x = [0.0; 6];
    for i in 0..6 {
        x[i] = (0..6).map(|j| inv[i][j] * rhs[j]).sum();
    }
    if x.iter().all(|v| v.is_finite()) { Some(x) } else { None }
}

fn state_to_orbit(t_ref: f64, x: &[f64; 6]) -> Orbit {
    Orbit { time: t_ref, r: [x[0], x[1], x[2]], v: [x[3], x[4], x[5]] }
}

fn orbit_to_state(o: &Orbit) -> [f64; 6] {
    [o.r[0], o.r[1], o.r[2], o.v[0], o.v[1], o.v[2]]
}

struct ObsPoint {
    time: f64,
    observer: V3,
    plane: Plane,
    inv_sigma_rad: f64,
}

impl ObsPoint {
    fn from_sighting(s: &Sighting) -> Option<Self> {
        if !(s.time.is_finite()
            && s.ra.is_finite()
            && s.dec.is_finite()
            && s.sigma_mas > 0.0
            && s.sigma_mas.is_finite()
            && s.observer.iter().all(|v| v.is_finite()))
        {
            return None;
        }
        Some(ObsPoint {
            time: s.time,
            observer: s.observer,
            plane: Plane::new(s.ra, s.dec),
            inv_sigma_rad: 1.0 / (s.sigma_mas * MAS),
        })
    }

    /// Residual `[dx, dy]` (predicted - observed) in radians on the sighting's local tangent plane.
    fn residual(&self, orbit: &Orbit) -> Option<[f64; 2]> {
        let d = orbit.seen_from(self.observer, self.time);
        if !d.iter().all(|v| v.is_finite()) {
            return None;
        }
        let c = self.plane.components(d);
        if !(c[2] > 0.0 && c[2].is_finite()) {
            return None;
        }
        Some([c[0] / c[2], c[1] / c[2]])
    }
}

struct FitResult {
    orbit: Orbit,
    cov_upper: [f64; 21],
    chi2: f64,
    chi2_red: f64,
    rms_mas: f64,
}

/// Evaluates objective, normal matrix `J^T W J`, and RHS `-J^T W r` with central finite differences.
fn eval_normal_system(
    points: &[ObsPoint],
    members: &[usize],
    t_ref: f64,
    x: &[f64; 6],
    span_days: f64,
    robust_c: Option<f64>,
) -> Option<(f64, f64, M6, [f64; 6])> {
    let orbit = state_to_orbit(t_ref, x);
    let r_norm = norm(orbit.r);
    if !(r_norm > 0.1 && r_norm.is_finite()) {
        return None;
    }
    let h_r = 1e-5 * r_norm.max(1.0);
    let h_v = 1e-5 * r_norm.max(1.0) / span_days.max(1.0);
    let steps = [h_r, h_r, h_r, h_v, h_v, h_v];

    let mut xp_orbits = [orbit; 6];
    let mut xm_orbits = [orbit; 6];
    for k in 0..6 {
        let mut xp = *x;
        let mut xm = *x;
        xp[k] += steps[k];
        xm[k] -= steps[k];
        xp_orbits[k] = state_to_orbit(t_ref, &xp);
        xm_orbits[k] = state_to_orbit(t_ref, &xm);
    }

    let mut obj = 0.0;
    let mut chi2 = 0.0;
    let mut h_mat = [[0.0; 6]; 6];
    let mut rhs = [0.0; 6];

    for &idx in members {
        let pt = &points[idx];
        let res = pt.residual(&orbit)?;
        let z0 = res[0] * pt.inv_sigma_rad;
        let z1 = res[1] * pt.inv_sigma_rad;
        let z2 = z0 * z0 + z1 * z1;
        chi2 += z2;

        // Optional Cauchy IRLS weighting to stay resilient against a stray false tracklet.
        let irls = match robust_c {
            Some(c) => {
                let c2 = c * c;
                obj += c2 * (1.0 + z2 / c2).ln();
                1.0 / (1.0 + z2 / c2)
            }
            None => {
                obj += z2;
                1.0
            }
        };
        let w = irls * pt.inv_sigma_rad * pt.inv_sigma_rad;

        let mut jac = [[0.0; 6]; 2];
        for k in 0..6 {
            let rp = pt.residual(&xp_orbits[k])?;
            let rm = pt.residual(&xm_orbits[k])?;
            let inv_2h = 0.5 / steps[k];
            jac[0][k] = (rp[0] - rm[0]) * inv_2h;
            jac[1][k] = (rp[1] - rm[1]) * inv_2h;
        }
        for (a, &ra) in res.iter().enumerate() {
            let row = &jac[a];
            for c in 0..6 {
                let wc = w * row[c];
                rhs[c] -= wc * ra;
                for d in c..6 {
                    h_mat[c][d] += wc * row[d];
                }
            }
        }
    }
    for i in 0..6 {
        for j in (i + 1)..6 {
            h_mat[j][i] = h_mat[i][j];
        }
    }
    Some((obj, chi2, h_mat, rhs))
}

fn eval_chi2(points: &[ObsPoint], members: &[usize], orbit: &Orbit, robust_c: Option<f64>) -> Option<(f64, f64, f64)> {
    let mut obj = 0.0;
    let mut chi2 = 0.0;
    let mut sum_mas2 = 0.0;
    for &idx in members {
        let pt = &points[idx];
        let res = pt.residual(orbit)?;
        let z2 = (res[0] * res[0] + res[1] * res[1]) * pt.inv_sigma_rad * pt.inv_sigma_rad;
        chi2 += z2;
        sum_mas2 += (res[0] * res[0] + res[1] * res[1]) / (MAS * MAS);
        obj += match robust_c {
            Some(c) => {
                let c2 = c * c;
                c2 * (1.0 + z2 / c2).ln()
            }
            None => z2,
        };
    }
    let rms_mas = (sum_mas2 / members.len().max(1) as f64).sqrt();
    Some((obj, chi2, rms_mas))
}

fn run_lm(points: &[ObsPoint], members: &[usize], t_ref: f64, init: Orbit, robust_c: Option<f64>, max_iters: usize) -> Option<(Orbit, f64, f64, M6)> {
    if members.len() < 4 {
        return None;
    }
    let (t_min, t_max) = members.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &i| (a.min(points[i].time), b.max(points[i].time)));
    let span_days = (t_max - t_min).max(1e-3);

    let mut x = orbit_to_state(&init.at(t_ref));
    let mut lambda = 1e-3;
    let (mut obj, _, mut h_mat, mut rhs) = eval_normal_system(points, members, t_ref, &x, span_days, robust_c)?;

    for _ in 0..max_iters {
        let mut accepted = false;
        for _ in 0..8 {
            let Some(delta) = solve_spd_6(&h_mat, &rhs, lambda) else {
                lambda *= 10.0;
                if lambda > 1e14 {
                    break;
                }
                continue;
            };
            let trial_x = std::array::from_fn(|k| x[k] + delta[k]);
            let trial_orbit = state_to_orbit(t_ref, &trial_x);
            if !(norm(trial_orbit.r) > 0.1 && norm(trial_orbit.r).is_finite()) {
                lambda *= 10.0;
                continue;
            }
            let Some((trial_obj, _, _)) = eval_chi2(points, members, &trial_orbit, robust_c) else {
                lambda *= 10.0;
                continue;
            };
            if trial_obj < obj {
                let improvement = obj - trial_obj;
                x = trial_x;
                obj = trial_obj;
                lambda = (lambda * 0.3).max(1e-12);
                let rel_step = (0..6).map(|k| delta[k].abs() / x[k].abs().max(if k < 3 { 1.0 } else { 1e-4 })).fold(0.0, f64::max);
                let sys = eval_normal_system(points, members, t_ref, &x, span_days, robust_c)?;
                h_mat = sys.2;
                rhs = sys.3;
                accepted = true;
                if rel_step < 1e-10 || improvement < 1e-9 * obj.max(1.0) {
                    let orbit = state_to_orbit(t_ref, &x);
                    let (_, final_chi2, rms_mas) = eval_chi2(points, members, &orbit, None)?;
                    return Some((orbit, final_chi2, rms_mas, h_mat));
                }
                break;
            }
            lambda *= 5.0;
            if lambda > 1e14 {
                break;
            }
        }
        if !accepted {
            break;
        }
    }

    let orbit = state_to_orbit(t_ref, &x);
    let (_, final_chi2, rms_mas) = eval_chi2(points, members, &orbit, None)?;
    // Re-evaluate un-damped normal matrix at final solution for exact covariance.
    let (_, _, final_h, _) = eval_normal_system(points, members, t_ref, &x, span_days, None)?;
    Some((orbit, final_chi2, rms_mas, final_h))
}

fn fit_and_prune(
    points: &[ObsPoint],
    sightings: &[Sighting],
    mut members: Vec<usize>,
    t_ref: f64,
    init: Orbit,
    opt: &HelioLincOptions,
) -> Option<(Vec<usize>, FitResult)> {
    // Robust first pass resists stray false tracklets inside the spatial-velocity cluster.
    let (mut orbit, _, _, _) = run_lm(points, &members, t_ref, init, Some(4.0), 15).or_else(|| run_lm(points, &members, t_ref, init, None, 20))?;

    let gate2 = opt.outlier_sigma * opt.outlier_sigma;
    loop {
        if members.len() < opt.min_detections.max(4) {
            return None;
        }
        let (o, chi2, rms_mas, h_mat) = run_lm(points, &members, t_ref, orbit, None, 25)?;
        orbit = o;
        let mut worst = (0usize, 0.0f64);
        for (k, &idx) in members.iter().enumerate() {
            let pt = &points[idx];
            let res = pt.residual(&orbit)?;
            let z2 = (res[0] * res[0] + res[1] * res[1]) * pt.inv_sigma_rad * pt.inv_sigma_rad;
            if z2 > worst.1 {
                worst = (k, z2);
            }
        }
        if worst.1 > gate2 {
            members.remove(worst.0);
            continue;
        }
        let epochs = count_distinct_epochs(members.iter().map(|&i| sightings[i].time).collect(), opt.min_epoch_gap_days);
        if epochs < opt.min_tracklets {
            return None;
        }
        let dof = (2 * members.len()).saturating_sub(6).max(1) as f64;
        let chi2_red = chi2 / dof;
        if !(chi2_red <= opt.max_chi2_red && chi2_red.is_finite()) {
            return None;
        }
        let cov = invert_spd_6(&h_mat)?;
        return Some((
            members,
            FitResult {
                orbit,
                cov_upper: pack_upper(&cov),
                chi2,
                chi2_red,
                rms_mas,
            },
        ));
    }
}

fn grow_members(points: &[ObsPoint], sightings: &[Sighting], current: &[usize], orbit: &Orbit, outlier_sigma: f64) -> Vec<usize> {
    let gate2 = outlier_sigma * outlier_sigma;
    let mut best_by_time_or_source: Vec<(usize, f64)> = Vec::new();
    let mut kept = current.to_vec();
    let in_kept: HashSet<usize> = current.iter().copied().collect();

    for (i, pt) in points.iter().enumerate() {
        if in_kept.contains(&i) {
            continue;
        }
        let Some(res) = pt.residual(orbit) else { continue };
        let z2 = (res[0] * res[0] + res[1] * res[1]) * pt.inv_sigma_rad * pt.inv_sigma_rad;
        if z2 > gate2 {
            continue;
        }
        let s = &sightings[i];
        let conflict = kept.iter().any(|&j| {
            let sj = &sightings[j];
            sj.time == s.time || (s.source.is_some() && sj.source == s.source)
        });
        if !conflict {
            best_by_time_or_source.push((i, z2));
        }
    }
    best_by_time_or_source.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
    for (i, _) in best_by_time_or_source {
        let s = &sightings[i];
        let conflict = kept.iter().any(|&j| {
            let sj = &sightings[j];
            sj.time == s.time || (s.source.is_some() && sj.source == s.source)
        });
        if !conflict {
            kept.push(i);
        }
    }
    kept.sort_by(|&a, &b| sightings[a].time.total_cmp(&sightings[b].time).then_with(|| a.cmp(&b)));
    kept
}

fn component_median(mut vals: Vec<f64>) -> f64 {
    vals.sort_by(f64::total_cmp);
    let n = vals.len();
    if n % 2 == 1 { vals[n / 2] } else { 0.5 * (vals[n / 2 - 1] + vals[n / 2]) }
}

fn seed_state(projected: &[ProjectedState], idxs: &[usize]) -> (V3, V3) {
    let r = std::array::from_fn(|k| component_median(idxs.iter().map(|&i| projected[i].r[k]).collect()));
    let v = std::array::from_fn(|k| component_median(idxs.iter().map(|&i| projected[i].v[k]).collect()));
    (r, v)
}

/// Shortest time, in days, that sightings must cover for `min_tracklets` separate epochs. Less can never be linked.
pub fn needed_span_days(opt: &HelioLincOptions) -> f64 {
    opt.min_tracklets.saturating_sub(1) as f64 * opt.min_epoch_gap_days
}

/// Runs HelioLinC across the configured `(r, r_dot)` hypothesis grid in parallel
/// using Rayon, clusters projected tracklets at `t_ref`, fits exact 6-parameter
/// Keplerian orbits with `6×6` covariance matrices, and deduplicates overlapping clusters.
pub fn link_heliolinc(sightings: &[Sighting], opt: &HelioLincOptions) -> Vec<OrbitCluster> {
    if sightings.len() < opt.min_detections.max(4)
        || opt.min_tracklets == 0
        || !(opt.cluster_radius_au > 0.0 && opt.cluster_vel_au_day > 0.0)
    {
        return Vec::new();
    }

    let (t_min, t_max) = sightings
        .iter()
        .filter(|s| s.time.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| (a.min(s.time), b.max(s.time)));
    if !(t_min.is_finite() && t_max.is_finite()) {
        return Vec::new();
    }
    if t_max - t_min < needed_span_days(opt) {
        return Vec::new();
    }
    let t_ref = opt.t_ref.unwrap_or(0.5 * (t_min + t_max));

    let tracklets = build_tracklets(sightings, &opt.tracklet);
    if tracklets.len() < opt.min_tracklets {
        return Vec::new();
    }

    let points: Vec<Option<ObsPoint>> = sightings.iter().map(ObsPoint::from_sighting).collect();
    // Map only valid sightings; keep a dense `ObsPoint` vector via placeholder fallback guarded by `valid`.
    let valid_mask: Vec<bool> = points.iter().map(Option::is_some).collect();
    let dense_points: Vec<ObsPoint> = points
        .into_iter()
        .map(|p| {
            p.unwrap_or_else(|| ObsPoint {
                time: 0.0,
                observer: [0.0; 3],
                plane: Plane::new(0.0, 0.0),
                inv_sigma_rad: 0.0,
            })
        })
        .collect();

    let mut hyps = Vec::with_capacity(opt.r_grid_au.len() * opt.r_dot_grid_au_day.len());
    for &r_au in &opt.r_grid_au {
        for &r_dot_au_day in &opt.r_dot_grid_au_day {
            if r_au > 0.0 && r_au.is_finite() && r_dot_au_day.is_finite() {
                hyps.push(Hypothesis { r_au, r_dot_au_day });
            }
        }
    }
    if hyps.is_empty() {
        return Vec::new();
    }

    let r_rad = opt.cluster_radius_au;
    let r_rad2 = r_rad * r_rad;
    let v_rad2 = opt.cluster_vel_au_day * opt.cluster_vel_au_day;
    let inv_cell = 1.0 / r_rad;

    let mut candidates: Vec<OrbitCluster> = hyps
        .par_iter()
        .flat_map_iter(|&hyp| {
            let mut tr_idxs = Vec::new();
            let mut projected = Vec::new();
            for (ti, tr) in tracklets.iter().enumerate() {
                if let Some(state) = project_tracklet(tr, &hyp, t_ref) {
                    tr_idxs.push(ti);
                    projected.push(state);
                }
            }
            if projected.len() < opt.min_tracklets {
                return Vec::new();
            }

            let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::with_capacity(projected.len());
            for (pi, st) in projected.iter().enumerate() {
                let cell = [
                    (st.r[0] * inv_cell).floor() as i64,
                    (st.r[1] * inv_cell).floor() as i64,
                    (st.r[2] * inv_cell).floor() as i64,
                ];
                grid.entry(cell).or_default().push(pi);
            }

            let mut seen_sets: HashSet<Vec<usize>> = HashSet::new();
            let mut found = Vec::new();

            for st_i in &projected {
                let base_cell = [
                    (st_i.r[0] * inv_cell).floor() as i64,
                    (st_i.r[1] * inv_cell).floor() as i64,
                    (st_i.r[2] * inv_cell).floor() as i64,
                ];
                let mut neighbors = Vec::new();
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            let c = [base_cell[0] + dx, base_cell[1] + dy, base_cell[2] + dz];
                            if let Some(bucket) = grid.get(&c) {
                                for &pj in bucket {
                                    let dr = sub(projected[pj].r, st_i.r);
                                    if dot(dr, dr) > r_rad2 {
                                        continue;
                                    }
                                    let dv = sub(projected[pj].v, st_i.v);
                                    if dot(dv, dv) <= v_rad2 {
                                        neighbors.push(pj);
                                    }
                                }
                            }
                        }
                    }
                }
                if neighbors.len() < opt.min_tracklets {
                    continue;
                }
                let epochs = count_distinct_epochs(neighbors.iter().map(|&pj| tracklets[tr_idxs[pj]].time).collect(), opt.min_epoch_gap_days);
                if epochs < opt.min_tracklets {
                    continue;
                }

                let mut members: Vec<usize> = neighbors
                    .iter()
                    .flat_map(|&pj| tracklets[tr_idxs[pj]].members.iter().copied())
                    .filter(|&i| valid_mask[i])
                    .collect();
                members.sort_unstable();
                members.dedup();
                if members.len() < opt.min_detections.max(4) || !seen_sets.insert(members.clone()) {
                    continue;
                }
                members.sort_by(|&a, &b| sightings[a].time.total_cmp(&sightings[b].time).then_with(|| a.cmp(&b)));

                let (r0, v0) = seed_state(&projected, &neighbors);
                if !(norm(r0) > 0.1 && norm(r0).is_finite()) {
                    continue;
                }
                let init = Orbit { time: t_ref, r: r0, v: v0 };
                let Some((mut kept, mut fit)) = fit_and_prune(&dense_points, sightings, members, t_ref, init, opt) else {
                    continue;
                };

                // Grow any missed valid detections along the converged orbit and refit once.
                let grown = grow_members(&dense_points, sightings, &kept, &fit.orbit, opt.outlier_sigma);
                if grown.len() > kept.len()
                    && let Some((refit_members, refit)) = fit_and_prune(&dense_points, sightings, grown, t_ref, fit.orbit, opt)
                    && (refit_members.len() > kept.len() || refit.chi2_red < fit.chi2_red)
                {
                    kept = refit_members;
                    fit = refit;
                }

                kept.sort_by(|&a, &b| sightings[a].time.total_cmp(&sightings[b].time).then_with(|| a.cmp(&b)));
                let arc_days = sightings[kept[kept.len() - 1]].time - sightings[kept[0]].time;
                let n_tracklets = count_distinct_epochs(kept.iter().map(|&i| sightings[i].time).collect(), opt.min_epoch_gap_days);

                found.push(OrbitCluster {
                    members: kept,
                    n_tracklets,
                    orbit: fit.orbit,
                    cov_upper: fit.cov_upper,
                    arc_days,
                    rms_mas: fit.rms_mas,
                    chi2: fit.chi2,
                    chi2_red: fit.chi2_red,
                    seed_hypothesis: hyp,
                });
            }
            found
        })
        .collect();

    // Deduplicate overlapping clusters keeping highest member count, then lowest chi2_red.
    candidates.sort_by(|a, b| {
        b.members
            .len()
            .cmp(&a.members.len())
            .then_with(|| a.chi2_red.total_cmp(&b.chi2_red))
            .then_with(|| a.rms_mas.total_cmp(&b.rms_mas))
            .then_with(|| a.members.cmp(&b.members))
    });

    let mut used = vec![false; sightings.len()];
    let mut accepted = Vec::new();
    for c in candidates {
        if c.members.iter().any(|&i| used[i]) {
            continue;
        }
        for &i in &c.members {
            used[i] = true;
        }
        accepted.push(c);
    }
    accepted
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbit::GM;
    use crate::sim;

    #[test]
    fn project_tracklet_round_trips_exact_curved_l2_orbit() {
        let t_obs = sim::season_middle();
        let t_ref = t_obs + 14.0;
        let r0 = [44.0, -5.0, 9.0];
        let v_circ = (GM / norm(r0)).sqrt();
        // Inclined, slightly eccentric 45 AU TNO orbit.
        let true_orbit = Orbit {
            time: t_obs,
            r: r0,
            v: [0.12 * v_circ, 0.96 * v_circ, 0.25 * v_circ],
        };

        // True emission time and state for observer at L2.
        let obs = sim::roman(t_obs);
        let d_true = true_orbit.seen_from(obs, t_obs);
        let delta_true = norm(d_true);
        let t_emit = t_obs - delta_true * LIGHT;
        let emit_state = true_orbit.at(t_emit);
        let r_emit = norm(emit_state.r);
        let r_dot_emit = dot(emit_state.r, emit_state.v) / r_emit;

        // Compute tangent-plane velocity via symmetric finite difference at `t_obs`.
        let eps = 1e-4;
        let (ra, dec) = ra_dec(d_true);
        let plane = Plane::new(ra, dec);
        let dm = true_orbit.seen_from(sim::roman(t_obs - eps), t_obs - eps);
        let dp = true_orbit.seen_from(sim::roman(t_obs + eps), t_obs + eps);
        let pm = plane.project(dm);
        let pp = plane.project(dp);
        let v_obs = std::array::from_fn(|k| (sim::roman(t_obs + eps)[k] - sim::roman(t_obs - eps)[k]) / (2.0 * eps));

        let tr = Tracklet {
            members: vec![0, 1],
            time: t_obs,
            ra,
            dec,
            v_ra_rad_day: (pp[0] - pm[0]) / (2.0 * eps),
            v_dec_rad_day: (pp[1] - pm[1]) / (2.0 * eps),
            observer: obs,
            v_observer: v_obs,
        };
        let hyp = Hypothesis { r_au: r_emit, r_dot_au_day: r_dot_emit };
        let proj = project_tracklet(&tr, &hyp, t_ref).expect("valid outward intersection");
        let expected = true_orbit.at(t_ref);

        let dr = norm(sub(proj.r, expected.r));
        let dv = norm(sub(proj.v, expected.v));
        assert!(dr < 1e-8, "position error {dr:.3e} au");
        assert!(dv < 1e-9, "velocity error {dv:.3e} au/day");

        // Line of sight that misses a tiny inner sphere returns None.
        assert!(project_tracklet(&tr, &Hypothesis { r_au: 0.2, r_dot_au_day: 0.0 }, t_ref).is_none());
    }

    #[test]
    fn build_tracklets_handles_ra_wrap_and_pole() {
        let t0 = 5000.0;
        // Across RA = 359.999 -> 0.001 deg (~7.2 arcsec/hr over 1 hr).
        let dt = 1.0 / 24.0;
        let wrap = vec![
            Sighting { time: t0, ra: 359.999, dec: 0.0, sigma_mas: 10.0, observer: [1.0, 0.0, 0.0], source: None },
            Sighting { time: t0 + dt, ra: 0.001, dec: 0.0, sigma_mas: 10.0, observer: [1.0, 0.0, 0.0], source: None },
        ];
        let trs = build_tracklets(&wrap, &TrackletOptions::default());
        assert_eq!(trs.len(), 1);
        let speed = trs[0].v_ra_rad_day.hypot(trs[0].v_dec_rad_day) * RAD_DAY_TO_ARCSEC_HR;
        assert!((speed - 7.2).abs() < 0.05, "wrap speed {speed}");

        // Near the north celestial pole (dec = 89.999 deg).
        let pole = vec![
            Sighting { time: t0, ra: 0.0, dec: 89.999, sigma_mas: 10.0, observer: [0.0, 1.0, 0.0], source: None },
            Sighting { time: t0 + dt, ra: 180.0, dec: 89.999, sigma_mas: 10.0, observer: [0.0, 1.0, 0.0], source: None },
        ];
        let pole_trs = build_tracklets(&pole, &TrackletOptions::default());
        assert_eq!(pole_trs.len(), 1);
        let pole_speed = pole_trs[0].v_ra_rad_day.hypot(pole_trs[0].v_dec_rad_day) * RAD_DAY_TO_ARCSEC_HR;
        assert!((pole_speed - 7.2).abs() < 0.05, "pole speed {pole_speed}");
    }

    #[test]
    fn build_tracklets_merges_three_collinear_points() {
        let t0 = 5000.0;
        let step = 0.02;
        let rate_deg_day = 2.0 / 3600.0 * 24.0;
        let sightings: Vec<Sighting> = (0..3)
            .map(|k| Sighting {
                time: t0 + k as f64 * step,
                ra: 120.0 + k as f64 * step * rate_deg_day,
                dec: -10.0,
                sigma_mas: 5.0,
                observer: sim::roman(t0 + k as f64 * step),
                source: None,
            })
            .collect();
        let trs = build_tracklets(&sightings, &TrackletOptions::default());
        assert_eq!(trs.len(), 1);
        assert_eq!(trs[0].members, vec![0, 1, 2]);
    }
}
