//! Per-source summary of many light curves at once.

use crate::clip::sigma_clipped_stats;
use crate::ls::{self, Grid, Peak, Prepared};
use crate::mag::flux_to_mag;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub zero_point: f64,
    pub sigma: f64,
    pub maxiters: usize,
    /// Highest trial frequency in cycles per day. Zero skips the period search.
    pub fmax: f64,
    pub samples_per_peak: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Summary {
    /// Epochs with a positive flux, a positive error and a finite time.
    pub n: usize,
    /// Inverse-variance weighted mean magnitude and its error.
    pub mean_mag: f64,
    pub mean_mag_err: f64,
    pub clipped: crate::clip::Clipped,
    /// Chi-squared per degree of freedom about the weighted mean; far above 1 means variable.
    pub chi2_red: f64,
    /// Highest Lomb-Scargle peak. NaN with fewer than five usable epochs.
    pub peak: Peak,
}

#[derive(Default)]
struct Scratch {
    t: Vec<f64>,
    f: Vec<f64>,
    e: Vec<f64>,
    m: Vec<f64>,
    me: Vec<f64>,
    sort: Vec<f64>,
    power: Vec<f64>,
    ls: ls::Workspace,
}

/// Source `i` is the epochs `offsets[i]..offsets[i + 1]`.
pub fn summarize(time: &[f64], flux: &[f64], err: &[f64], offsets: &[usize], opt: Options) -> Vec<Summary> {
    assert!(time.len() == flux.len() && time.len() == err.len());
    let n = offsets.len().saturating_sub(1);
    (0..n)
        .into_par_iter()
        .map_init(Scratch::default, |s, i| {
            let r = offsets[i]..offsets[i + 1];
            one(&time[r.clone()], &flux[r.clone()], &err[r], opt, s)
        })
        .collect()
}

fn one(time: &[f64], flux: &[f64], err: &[f64], opt: Options, s: &mut Scratch) -> Summary {
    s.t.clear();
    s.f.clear();
    s.e.clear();
    for ((&t, &f), &e) in time.iter().zip(flux).zip(err) {
        if t.is_finite() && f.is_finite() && f > 0.0 && e.is_finite() && e > 0.0 {
            s.t.push(t);
            s.f.push(f);
            s.e.push(e);
        }
    }
    let n = s.t.len();
    s.m.resize(n, 0.0);
    s.me.resize(n, 0.0);
    flux_to_mag(&s.f, &s.e, opt.zero_point, &mut s.m, &mut s.me);
    let (mut sw, mut swm) = (0.0, 0.0);
    for (m, e) in s.m.iter().zip(&s.me) {
        sw += 1.0 / (e * e);
        swm += m / (e * e);
    }
    let mean = swm / sw;
    let chi2: f64 = s.m.iter().zip(&s.me).map(|(m, e)| ((m - mean) / e).powi(2)).sum();
    let clipped = sigma_clipped_stats(&s.m, opt.sigma, opt.maxiters, &mut s.sort);
    let mut peak = Peak { freq: f64::NAN, power: f64::NAN, fap: f64::NAN };
    if n >= 5 && opt.fmax > 0.0 {
        let grid = Grid::auto(&s.t, opt.samples_per_peak, opt.fmax);
        if grid.n > 0 {
            s.power.resize(grid.n, 0.0);
            ls::power_into(&Prepared::new(&s.t, &s.m, &s.me), grid, &mut s.ls, &mut s.power);
            peak = ls::best_peak(&s.t, &s.me, grid, &s.power);
        }
    }
    Summary {
        n,
        mean_mag: mean,
        mean_mag_err: if n > 0 { sw.sqrt().recip() } else { f64::NAN },
        clipped,
        chi2_red: if n > 1 { chi2 / (n - 1) as f64 } else { f64::NAN },
        peak,
    }
}
