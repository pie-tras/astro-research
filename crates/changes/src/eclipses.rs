//! Eclipses that change. Gaia's table of eclipsing binaries gives the shape of each light curve. We
//! fit the depth of that shape separately to the first and the second half of the mission.

use crate::{magnitude, median, spread};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, Float64Array, Int64Array, RecordBatch};
use arrow::compute::{cast, concat_batches};
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use bytes::Bytes;
use gaiaphot::remote;
use parquet::arrow::{ArrowWriter, arrow_reader::ParquetRecordBatchReaderBuilder};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::ops::Range;
use std::sync::Arc;

/// Eclipses as two Gaussians in phase, and a cosine for the stars' stretched shape, in magnitudes.
#[derive(Clone, Copy, Debug)]
pub struct Shape {
    pub source: i64,
    /// Barycentric days since JD 2455197.5, as the light curves.
    pub reference_time: f64,
    pub frequency: f64,
    /// Phase, width (sigma) and depth of each eclipse. The depth is 0 if there is none.
    pub eclipse: [[f64; 3]; 2],
    /// Amplitude and phase of the cosine, which has half the period.
    pub cosine: [f64; 2],
}

impl Shape {
    pub fn depth(&self) -> f64 {
        self.eclipse[0][2].max(self.eclipse[1][2])
    }

    fn eclipses(&self, phase: f64) -> f64 {
        let one = |e: &[f64; 3]| {
            let d = (phase - e[0] + 0.5).rem_euclid(1.0) - 0.5;
            e[2] * (-0.5 * (d / e[1]).powi(2)).exp()
        };
        self.eclipse.iter().filter(|e| e[2] > 0.0).map(one).sum()
    }

    fn stretch(&self, phase: f64) -> f64 {
        self.cosine[0] * (2.0 * std::f64::consts::TAU * (phase - self.cosine[1])).cos()
    }

    /// Magnitudes above the brightest level.
    pub fn model(&self, phase: f64) -> f64 {
        self.eclipses(phase) + self.stretch(phase)
    }

    pub fn phase(&self, t: f64) -> f64 {
        ((t - self.reference_time) * self.frequency).rem_euclid(1.0)
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Change {
    pub source_id: i64,
    pub grade: Grade,
    pub g_mag: f64,
    pub period: f64,
    /// Depth of the deeper eclipse in each half, magnitudes, and errors.
    pub depth: [f64; 2],
    pub depth_err: [f64; 2],
    /// Difference over its error.
    pub sigma: f64,
    /// Points in eclipse in each half.
    pub points: [usize; 2],
    /// Where the halves meet.
    pub time: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Grade {
    Strong,
    Weak,
}

/// Fewest points in eclipse in each half, and fewest separate visits they come from.
const MIN_POINTS: usize = 3;
const MIN_VISITS: usize = 2;
const MIN_DEPTH: f64 = 0.05;

/// Real eclipses differ from two Gaussians by about this share of their depth, at each point.
const SHAPE_ERROR: f64 = 0.1;

struct Fit {
    /// Depth in units of the shape's usual one, and its error.
    depth: [f64; 2],
    /// Typical distance of the points in eclipse from the fit, in the same units.
    misfit: f64,
}

/// Fit the depth of the shape, and return every fit that the points allow. The eclipses may come a little
/// early or late, since a slightly wrong period would otherwise make them look shallow.
fn fits(s: &Shape, t: &[f64], y: &[f64], w: &[f64]) -> Vec<Fit> {
    let phase: Vec<f64> = t.iter().map(|&t| s.phase(t)).collect();
    let width = s.eclipse.iter().filter(|e| e[2] > 0.0).map(|e| e[1]).fold(f64::INFINITY, f64::min).min(0.05);
    let full = s.depth();
    let mut all: Vec<(f64, f64, Fit)> = Vec::new();
    for step in -4..=4 {
        let shift = step as f64 * 0.375 * width;
        let m: Vec<f64> = phase.iter().map(|p| s.eclipses(p + shift) / full).collect();
        let w: Vec<f64> = w.iter().zip(&m).map(|(w, m)| 1.0 / (1.0 / w + (SHAPE_ERROR * full * m).powi(2))).collect();
        let mut sum = [0.0; 5];
        for ((&m, &y), &w) in m.iter().zip(y).zip(&w) {
            for (s, x) in sum.iter_mut().zip([1.0, m, m * m, y, m * y]) {
                *s += w * x;
            }
        }
        let [n, sm, smm, sy, smy] = sum;
        let det = n * smm - sm * sm;
        if det <= 1e-12 * n * smm {
            continue;
        }
        let a = (n * smy - sm * sy) / det;
        let b = (sy - a * sm) / n;
        let r: Vec<f64> = m.iter().zip(y).map(|(m, y)| y - a * m - b).collect();
        // Absolute residuals: one strange point must not choose the shift.
        let cost: f64 = r.iter().zip(&w).map(|(r, w)| r.abs() * w.sqrt()).sum();
        let noise = (spread(&r) * median(&mut w.to_vec()).sqrt()).max(1.0);
        let mut inside: Vec<f64> = m.iter().zip(&r).filter(|x| *x.0 > 0.4).map(|x| x.1.abs() / full).collect();
        all.push((cost, noise, Fit { depth: [a / full, (n / det).sqrt() * noise / full], misfit: median(&mut inside) }));
    }
    let best = all.iter().map(|f| f.0).fold(f64::INFINITY, f64::min);
    all.into_iter().filter(|f| f.0 < best + 3.0 * f.1).map(|f| f.2).collect()
}

/// What [`test`] says of a star.
pub enum Outcome {
    /// Too few points in eclipse.
    Untested,
    Steady,
    Changed(Change),
}

/// Points of the shallow half that show the change without trusting the shape: a point of the deep half that lies
/// farther from the middle of the same eclipse is nevertheless fainter, by at least `least` magnitudes.
fn witnesses(s: &Shape, phase: &[f64], y: &[f64], inside: &[bool], shallow: Range<usize>, deep: Range<usize>, least: f64) -> usize {
    let near = |i: usize, e: &[f64; 3]| ((phase[i] - e[0] + 0.5).rem_euclid(1.0) - 0.5).abs() / e[1];
    let mut found = 0;
    for e in s.eclipse.iter().filter(|e| e[2] > 0.0) {
        for i in shallow.clone().filter(|&i| inside[i] && near(i, e) < 1.5) {
            found += deep.clone().any(|j| near(j, e) < 2.5 && near(j, e) > near(i, e) + 0.2 && y[j] - y[i] > least) as usize;
        }
    }
    found
}

/// Compare the two halves. The eclipses of the second half are first multiplied by `keep`, to test the test:
/// 1 changes nothing and 0 takes them out.
pub fn test(s: &Shape, t: &[f64], flux: &[f64], err: &[f64], keep: f64) -> Outcome {
    let depth = s.depth();
    let good: Vec<usize> = (0..t.len()).filter(|&i| flux[i] > 0.0 && err[i] > 0.0 && flux[i].is_finite() && err[i].is_finite()).collect();
    if depth < MIN_DEPTH || good.len() < 24 || s.frequency.is_nan() || s.frequency <= 0.0 {
        return Outcome::Untested;
    }
    let t: Vec<f64> = good.iter().map(|&i| t[i]).collect();
    // Points come in order of time.
    let cut = t.len() / 2;
    let time = 0.5 * (t[cut - 1] + t[cut]);
    let inside: Vec<bool> = t.iter().map(|&t| s.eclipses(s.phase(t)) > 0.4 * depth).collect();
    let points = [&inside[..cut], &inside[cut..]].map(|h| h.iter().filter(|x| **x).count());
    let visits = [0..cut, cut..t.len()].map(|h| {
        let at: Vec<f64> = h.filter(|&i| inside[i]).map(|i| t[i]).collect();
        1 + at.windows(2).filter(|w| w[1] - w[0] > 0.5).count()
    });
    if points.iter().any(|&p| p < MIN_POINTS) || visits.iter().any(|&v| v < MIN_VISITS) {
        return Outcome::Untested;
    }
    let mags: Vec<f64> = good.iter().map(|&i| magnitude(flux[i])).collect();
    let y: Vec<f64> = (0..t.len())
        .map(|i| {
            let p = s.phase(t[i]);
            mags[i] - s.stretch(p) - if i >= cut { (1.0 - keep) * s.eclipses(p) } else { 0.0 }
        })
        .collect();
    let w: Vec<f64> = good.iter().map(|&i| (1.0857 * err[i] / flux[i]).powi(-2)).collect();
    let halves = [fits(s, &t[..cut], &y[..cut], &w[..cut]), fits(s, &t[cut..], &y[cut..], &w[cut..])];
    // The two fits that agree best: a change counts only if no allowed pair of fits does without it.
    let difference = |a: &Fit, b: &Fit| (b.depth[0] - a.depth[0]) / a.depth[1].hypot(b.depth[1]);
    let Some((first, second)) =
        halves[0].iter().flat_map(|a| halves[1].iter().map(move |b| (a, b))).min_by(|x, y| difference(x.0, x.1).abs().total_cmp(&difference(y.0, y.1).abs()))
    else {
        return Outcome::Untested;
    };
    let (sigma, a, b) = (difference(first, second), first.depth, second.depth);
    let (small, large) = (a[0].min(b[0]), a[0].max(b[0]));
    // Where the shape does not describe either half, its depth means nothing.
    if small < -0.2 || first.misfit.max(second.misfit) > 0.3 * (large - small) {
        return Outcome::Steady;
    }
    let phase: Vec<f64> = t.iter().map(|&t| s.phase(t)).collect();
    let (shallow, deep) = if a[0] < b[0] { (0..cut, cut..t.len()) } else { (cut..t.len(), 0..cut) };
    let witnesses = witnesses(s, &phase, &y, &inside, shallow, deep, 0.5 * (large - small.max(0.0)) * depth);
    let grade = match sigma.abs() {
        s if s >= 5.5 && small < 0.7 * large && witnesses >= 2 => Grade::Strong,
        s if s >= 4.0 && small < 0.8 * large && witnesses >= 1 => Grade::Weak,
        _ => return Outcome::Steady,
    };
    Outcome::Changed(Change {
        source_id: s.source,
        grade,
        g_mag: median(&mut mags.clone()),
        period: 1.0 / s.frequency,
        depth: [a[0] * depth, b[0] * depth],
        depth_err: [a[1] * depth, b[1] * depth],
        sigma,
        points,
        time,
    })
}

const TABLE: &str = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariEclipsingBinary";
const COLUMNS: [&str; 11] = [
    "source_id", "reference_time", "frequency", "geom_model_gaussian1_phase", "geom_model_gaussian1_sigma", "geom_model_gaussian1_depth",
    "geom_model_gaussian2_phase", "geom_model_gaussian2_sigma", "geom_model_gaussian2_depth", "geom_model_cosine_half_period_amplitude",
    "geom_model_cosine_half_period_phase",
];

/// Download Gaia's table of eclipsing binaries, 0.4 GB, and keep the columns we use as one small file.
pub fn download() -> Result<Vec<u8>> {
    let listing = String::from_utf8(remote::get(&format!("{TABLE}/_data_file_sizes.txt"))?)?;
    let files: Vec<&str> = listing.lines().filter_map(|l| l.split_whitespace().next()).map(|p| p.trim_start_matches("./")).collect();
    ensure!(!files.is_empty(), "the list of eclipsing binaries is empty");
    let parts = remote::in_io_pool(|| {
        files
            .par_iter()
            .map(|f| {
                let data = Bytes::from(remote::get(&format!("{TABLE}/{f}"))?);
                let r = ParquetRecordBatchReaderBuilder::try_new(data)?.build()?;
                r.map(|b| narrow(&b?)).collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()
    })?
    .concat();
    let all = concat_batches(&parts.first().context("no eclipsing binaries")?.schema(), &parts)?;
    let mut w = ArrowWriter::try_new(Vec::new(), all.schema(), None)?;
    w.write(&all)?;
    Ok(w.into_inner()?)
}

fn narrow(b: &RecordBatch) -> Result<RecordBatch> {
    let ids = cast(b.column_by_name(COLUMNS[0]).context("no source_id")?, &DataType::Int64)?;
    let mut columns: Vec<(&str, ArrayRef)> = vec![(COLUMNS[0], Arc::new(ids.as_primitive::<Int64Type>().clone()) as ArrayRef)];
    for name in &COLUMNS[1..] {
        let c = cast(b.column_by_name(name).with_context(|| format!("no column {name}"))?, &DataType::Float64)?;
        columns.push((name, Arc::new(c.as_primitive::<Float64Type>().iter().collect::<Float64Array>())));
    }
    Ok(RecordBatch::try_from_iter_with_nullable(columns.into_iter().map(|(n, c)| (n, c, true)))?)
}

/// Read the file made by [`download`]. Sorted by source.
pub fn read(data: Vec<u8>) -> Result<Vec<Shape>> {
    let mut out = Vec::new();
    for b in ParquetRecordBatchReaderBuilder::try_new(Bytes::from(data))?.build()? {
        let b = b?;
        let id: &Int64Array = b.column(0).as_primitive();
        let c: Vec<&Float64Array> = (1..COLUMNS.len()).map(|i| b.column(i).as_primitive()).collect();
        let get = |k: usize, i: usize| if c[k].is_null(i) { f64::NAN } else { c[k].value(i) };
        for i in 0..b.num_rows() {
            let eclipse = [2, 5].map(|k| {
                let e = [get(k, i), get(k + 1, i), get(k + 2, i)];
                if e.iter().all(|x| x.is_finite()) && e[1] > 0.0 && e[2] > 0.0 { e } else { [0.0, 1.0, 0.0] }
            });
            let cosine = [get(8, i), get(9, i)].map(|x| if x.is_finite() { x } else { 0.0 });
            out.push(Shape { source: id.value(i), reference_time: get(0, i), frequency: get(1, i), eclipse, cosine });
        }
    }
    out.sort_by_key(|s| s.source);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn star(second: f64, late: f64) -> (Shape, Vec<f64>, Vec<f64>, Vec<f64>) {
        let s = Shape { source: 1, reference_time: 1700.0, frequency: 0.37, eclipse: [[0.1, 0.03, 0.5], [0.6, 0.03, 0.3]], cosine: [0.02, 0.0] };
        let t: Vec<f64> = (0..120).map(|i| 1700.0 + 16.37 * i as f64).collect();
        let f = (0..t.len()).map(|i| {
            let p = s.phase(t[i]);
            let k = if i < 60 { 1.0 } else { second };
            10f64.powf(-0.4 * (15.0 + k * s.eclipses(p + late) + s.stretch(p) + 0.004 * (i as f64 * 1.7).sin() - crate::G_ZERO))
        });
        let f: Vec<f64> = f.collect();
        let e = f.iter().map(|f| 0.003 * f).collect();
        (s, t, f, e)
    }

    #[test]
    fn tells_changing_from_steady_eclipses() {
        for (second, change) in [(1.0, false), (0.0, true), (0.5, true), (2.0, true)] {
            let (s, t, f, e) = star(second, 0.0);
            match test(&s, &t, &f, &e, 1.0) {
                Outcome::Changed(c) => {
                    assert!(change && c.grade == Grade::Strong, "{second}: {c:?}");
                    assert!((c.depth[1] - 0.5 * second).abs() < 0.03, "{c:?}");
                }
                Outcome::Steady => assert!(!change, "{second}"),
                Outcome::Untested => panic!("untested"),
            }
        }
    }

    #[test]
    fn late_eclipses_are_not_shallow_ones() {
        let (s, t, f, e) = star(1.0, 0.02);
        assert!(matches!(test(&s, &t, &f, &e, 1.0), Outcome::Steady));
        assert!(matches!(test(&s, &t, &f, &e, 0.0), Outcome::Changed(_)));
    }
}
