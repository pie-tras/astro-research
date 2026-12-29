//! Cone selections from the Gaia DR3 source table on the public STScI bucket (HATS layout).

use crate::remote::{self, RemoteParquet};
use anyhow::{Context, Result, ensure};
use arrow::array::{AsArray, BooleanArray, RecordBatch};
use arrow::datatypes::{Float32Type, Float64Type};
use cdshealpix::nested;
use rayon::prelude::*;

pub const DR3_HATS: &str = "https://stpubdata.s3.amazonaws.com/gaia/gaia_dr3/public/hats/gaia";
/// HATS sorts each file on the order-29 HEALPix index of the source position.
const HATS_INDEX: &str = "_healpix_29";

pub const DEFAULT_COLUMNS: &[&str] = &[
    "source_id",
    "ra",
    "dec",
    "parallax",
    "parallax_error",
    "pmra",
    "pmdec",
    "phot_g_mean_flux",
    "phot_g_mean_flux_error",
    "phot_g_mean_mag",
    "phot_bp_mean_flux",
    "phot_bp_mean_flux_error",
    "phot_bp_mean_mag",
    "phot_rp_mean_flux",
    "phot_rp_mean_flux_error",
    "phot_rp_mean_mag",
    "phot_bp_rp_excess_factor",
    "phot_variable_flag",
    "has_epoch_photometry",
];

#[derive(Clone, Copy, Debug)]
pub struct Cone {
    pub ra: f64,
    pub dec: f64,
    pub radius: f64,
}

/// Angular separation in degrees (Vincenty form, accurate at every scale).
pub fn separation(ra1: f64, dec1: f64, ra2: f64, dec2: f64) -> f64 {
    let (sdl, cdl) = (ra2 - ra1).to_radians().sin_cos();
    let (s1, c1) = dec1.to_radians().sin_cos();
    let (s2, c2) = dec2.to_radians().sin_cos();
    let y = (c2 * sdl).hypot(c1 * s2 - s1 * c2 * cdl);
    y.atan2(s1 * s2 + c1 * c2 * cdl).to_degrees()
}

/// Inclusive order-29 index ranges that together cover the cone.
fn cover(cone: Cone) -> Vec<(i64, i64)> {
    // Cells about an eighth of the radius across keep the overshoot small and the list short.
    let depth = (0..=20u8).find(|&d| 58.6 / f64::from(1u32 << d) < cone.radius / 8.0).unwrap_or(20);
    let (lon, lat) = (cone.ra.to_radians(), cone.dec.to_radians());
    let bmoc = nested::cone_coverage_approx(depth, lon, lat, cone.radius.to_radians());
    let shift = 2 * (29 - depth);
    let mut out: Vec<(i64, i64)> = Vec::new();
    for h in bmoc.flat_iter() {
        let (a, b) = ((h << shift) as i64, (((h + 1) << shift) - 1) as i64);
        match out.last_mut() {
            Some(l) if l.1 + 1 == a => l.1 = b,
            _ => out.push((a, b)),
        }
    }
    out
}

/// Sources inside the cone, optionally no fainter than `gmax`. `columns` are returned in file order.
pub fn dr3_cone(cone: Cone, gmax: Option<f64>, columns: &[&str]) -> Result<Vec<RecordBatch>> {
    ensure!((0.0..360.0).contains(&cone.ra) && cone.dec.abs() <= 90.0, "ra must be in [0, 360) and dec in [-90, 90]");
    ensure!(cone.radius > 0.0 && cone.radius <= 30.0, "radius must be in (0, 30] degrees");
    let ranges = cover(cone);
    let listing = String::from_utf8(remote::get(&format!("{DR3_HATS}/partition_info.csv"))?)?;
    let files: Vec<String> = listing
        .lines()
        .skip(1)
        .map(|l| {
            let mut f = l.split(',').map(|x| x.trim().parse::<u64>());
            match (f.next(), f.next()) {
                (Some(Ok(o)), Some(Ok(p))) if o <= 29 => Ok((o, p)),
                _ => anyhow::bail!("unexpected line in partition_info.csv: {l}"),
            }
        })
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .filter(|&(o, p)| {
            let s = 2 * (29 - o);
            let (a, b) = ((p << s) as i64, (((p + 1) << s) - 1) as i64);
            ranges.iter().any(|&(x, y)| x <= b && y >= a)
        })
        .map(|(o, p)| format!("{DR3_HATS}/dataset/Norder={o}/Dir={}/Npix={p}.parquet", p / 10_000 * 10_000))
        .collect();

    let mut need: Vec<&str> = columns.to_vec();
    for c in ["ra", "dec"].into_iter().chain(gmax.map(|_| "phot_g_mean_mag")) {
        if !need.contains(&c) {
            need.push(c);
        }
    }
    let open = remote::in_io_pool(|| files.par_iter().map(|u| RemoteParquet::open(u)).collect::<Result<Vec<_>>>())?;
    let mut jobs = Vec::new();
    for f in &open {
        for g in f.prune(HATS_INDEX, &ranges)? {
            jobs.push((f, g));
        }
    }
    let batches = jobs
        .par_iter()
        .map(|(f, g)| select(&f.read(*g, &need)?, cone, gmax, columns))
        .collect::<Result<Vec<_>>>()?;
    Ok(batches)
}

fn select(b: &RecordBatch, cone: Cone, gmax: Option<f64>, columns: &[&str]) -> Result<RecordBatch> {
    let f64s = |n: &str| Ok::<_, anyhow::Error>(b.column_by_name(n).context("missing column")?.as_primitive::<Float64Type>());
    let (ra, dec) = (f64s("ra")?, f64s("dec")?);
    let mut keep: BooleanArray = ra
        .values()
        .iter()
        .zip(dec.values())
        .map(|(&r, &d)| Some((d - cone.dec).abs() <= cone.radius && separation(cone.ra, cone.dec, r, d) <= cone.radius))
        .collect();
    if let Some(gmax) = gmax {
        let g = b.column_by_name("phot_g_mean_mag").context("missing column")?.as_primitive::<Float32Type>();
        // A source without a G magnitude does not pass a magnitude limit.
        let bright: BooleanArray = g.iter().map(|m| Some(m.is_some_and(|m| f64::from(m) <= gmax))).collect();
        keep = arrow::compute::and(&keep, &bright)?;
    }
    let schema = b.schema();
    let wanted: Vec<usize> = (0..schema.fields().len()).filter(|&i| columns.contains(&schema.field(i).name().as_str())).collect();
    Ok(arrow::compute::filter_record_batch(&b.project(&wanted)?, &keep)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn separation_known_values() {
        assert!((separation(0.0, 0.0, 90.0, 0.0) - 90.0).abs() < 1e-12);
        assert!((separation(10.0, 90.0, 200.0, -90.0) - 180.0).abs() < 1e-12);
        assert!((separation(359.9999, 0.0, 0.0001, 0.0) - 0.0002).abs() < 1e-12);
    }

    #[test]
    fn cover_contains_the_cone() {
        for &(ra, dec, radius) in &[(56.75, 24.12, 1.0), (0.01, -89.9, 0.5), (359.99, 0.0, 0.01), (200.0, 41.0, 10.0)] {
            let r = cover(Cone { ra, dec, radius });
            assert!(r.windows(2).all(|w| w[0].1 < w[1].0));
            for i in 0..500 {
                // Points on a tangent-plane spiral, kept if they fall inside the cone.
                let (rho, th) = (radius * i as f64 / 500.0, i as f64);
                let d = dec + rho * th.sin();
                let a = (ra + rho * th.cos() / d.to_radians().cos().max(1e-3)).rem_euclid(360.0);
                if d.abs() < 90.0 && separation(ra, dec, a, d) <= radius {
                    let h = nested::hash(29, a.to_radians(), d.to_radians()) as i64;
                    assert!(r.iter().any(|&(x, y)| x <= h && h <= y), "{ra} {dec} {radius}: {a} {d}");
                }
            }
        }
    }
}
