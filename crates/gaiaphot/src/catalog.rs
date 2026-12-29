//! Selections from the Gaia source tables and the DR4 light curves, straight from the bulk files.
//!
//! * DR4: ESA's CDN. Files are grouped by HEALPix region and sorted by `source_id`, whose upper bits
//!   are the order-12 HEALPix pixel of the source.
//! * DR3: the public STScI bucket on AWS, in HATS layout, sorted by order-29 HEALPix pixel.

use crate::ccd::Star;
use crate::remote::{self, KeyRanges, RemoteParquet};
use anyhow::{Context, Result, ensure};
use arrow::array::{AsArray, BooleanArray, RecordBatch};
use arrow::compute::{and, filter_record_batch};
use arrow::datatypes::{Float32Type, Float64Type, Int64Type};
use cdshealpix::nested;
use rayon::prelude::*;
use std::sync::Mutex;

pub const DR3_HATS: &str = "https://stpubdata.s3.amazonaws.com/gaia/gaia_dr3/public/hats/gaia";
pub const DR4_SOURCES: &str = "https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource";
pub const DR4_EPOCHS: &str = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry";
/// Per-CCD fluxes. The bulk files hold the sources brighter than G = 16.
pub const DR4_CCD: &str = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/EpochPhotometryCcdGoldenSample";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Release {
    Dr3,
    Dr4,
}

/// Positions, astrometry and photometry: the columns both releases have.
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
    "phot_variable_flag",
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

/// Inclusive order-29 pixel ranges that together cover the cone.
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

/// Bits of a `source_id` below its order-12 pixel, and of an order-29 pixel below the same.
const ID_BITS: u32 = 35;
const PIX_BITS: u32 = 2 * (29 - 12);

/// The `source_id`s that can lie in the cone. The pixel in an identifier comes from the position at
/// which the source was first seen, so the cone is widened to allow for motion since then.
fn source_id_ranges(cone: Cone) -> Vec<(i64, i64)> {
    const MARGIN: f64 = 2.0 / 60.0;
    let mut out: Vec<(i64, i64)> = Vec::new();
    for (a, b) in cover(Cone { radius: cone.radius + MARGIN, ..cone }) {
        let (a, b) = (a >> PIX_BITS << ID_BITS, (((b >> PIX_BITS) + 1) << ID_BITS) - 1);
        match out.last_mut() {
            Some(l) if a <= l.1 + 1 => l.1 = l.1.max(b),
            _ => out.push((a, b)),
        }
    }
    out
}

fn overlap(ranges: KeyRanges, (lo, hi): (i64, i64)) -> bool {
    ranges.iter().any(|&(a, b)| a <= hi && b >= lo)
}

/// The `source_id`s a DR4 region holds. A region is named by its HEALPix base cell in hexadecimal
/// followed by one base-4 digit per order.
fn region_ids(region: &str) -> Option<(i64, i64)> {
    let mut pix = i64::from(region.chars().next()?.to_digit(12)?);
    for c in region.chars().skip(1) {
        pix = pix * 4 + i64::from(c.to_digit(4)?);
    }
    let shift = ID_BITS + 2 * 12u32.checked_sub(region.len() as u32 - 1)?;
    Some((pix << shift, ((pix + 1) << shift) - 1))
}

/// Files of a DR4 product whose region overlaps the `source_id` ranges.
fn dr4_files(product: &str, ranges: KeyRanges) -> Result<Vec<String>> {
    let listing = String::from_utf8(remote::get(&format!("{product}/_data_file_sizes.txt"))?)?;
    let mut files = Vec::new();
    for line in listing.lines() {
        let path = line.split_whitespace().next().unwrap_or_default().trim_start_matches("./");
        let region = path.split('/').find_map(|p| p.strip_prefix("region="));
        let ids = region.and_then(region_ids).with_context(|| format!("unexpected line in the file list: {line}"))?;
        if overlap(ranges, ids) {
            files.push(format!("{product}/{path}"));
        }
    }
    ensure!(!files.is_empty(), "no file of {product} covers the request");
    Ok(files)
}

fn dr3_files(ranges: KeyRanges) -> Result<Vec<String>> {
    let listing = String::from_utf8(remote::get(&format!("{DR3_HATS}/partition_info.csv"))?)?;
    let mut files = Vec::new();
    for line in listing.lines().skip(1) {
        let mut f = line.split(',').map(|x| x.trim().parse::<i64>());
        let (Some(Ok(order @ 0..=29)), Some(Ok(pix))) = (f.next(), f.next()) else {
            anyhow::bail!("unexpected line in partition_info.csv: {line}");
        };
        let shift = 2 * (29 - order);
        if overlap(ranges, (pix << shift, ((pix + 1) << shift) - 1)) {
            files.push(format!("{DR3_HATS}/dataset/Norder={order}/Dir={}/Npix={pix}.parquet", pix / 10_000 * 10_000));
        }
    }
    Ok(files)
}

/// Read `columns` of every row whose `key` may be in `ranges`, and pass each piece to `keep`.
fn scan(
    files: &[String],
    key: &str,
    ranges: KeyRanges,
    columns: &[&str],
    keep: impl Fn(&RecordBatch) -> Result<RecordBatch> + Sync,
) -> Result<Vec<RecordBatch>> {
    let open = remote::in_io_pool(|| {
        files
            .par_iter()
            .map(|u| {
                let mut f = RemoteParquet::open(u, key, columns)?;
                let groups = f.prune(ranges);
                if !groups.is_empty() {
                    f.load_page_index()?;
                }
                Ok((f, groups))
            })
            .collect::<Result<Vec<_>>>()
    })?;
    let jobs: Vec<_> = open.iter().flat_map(|(f, groups)| groups.iter().map(move |&g| (f, g))).collect();
    remote::in_io_pool(|| jobs.par_iter().map(|(f, g)| keep(&f.read(*g, ranges)?)).collect())
}

fn project(b: &RecordBatch, columns: &[&str]) -> Result<RecordBatch> {
    let schema = b.schema();
    let wanted: Vec<usize> =
        (0..schema.fields().len()).filter(|&i| columns.contains(&schema.field(i).name().as_str())).collect();
    Ok(b.project(&wanted)?)
}

/// `columns` plus those in `extra` that it lacks.
fn with<'a>(columns: &[&'a str], extra: &[&'a str]) -> Vec<&'a str> {
    let mut all = columns.to_vec();
    all.extend(extra.iter().filter(|c| !columns.contains(c)));
    all
}

/// Sources inside the cone, optionally no fainter than `gmax`. `columns` are returned in file order.
pub fn cone(release: Release, cone: Cone, gmax: Option<f64>, columns: &[&str]) -> Result<Vec<RecordBatch>> {
    ensure!((0.0..360.0).contains(&cone.ra) && cone.dec.abs() <= 90.0, "ra must be in [0, 360) and dec in [-90, 90]");
    ensure!(cone.radius > 0.0 && cone.radius <= 30.0, "radius must be in (0, 30] degrees");
    let need = with(columns, if gmax.is_some() { &["ra", "dec", "phot_g_mean_mag"] } else { &["ra", "dec"] });
    let keep = |b: &RecordBatch| project(&filter_record_batch(b, &in_cone(b, cone, gmax)?)?, columns);
    match release {
        Release::Dr4 => {
            let ranges = source_id_ranges(cone);
            scan(&dr4_files(DR4_SOURCES, &ranges)?, "source_id", &ranges, &need, keep)
        }
        Release::Dr3 => {
            let ranges = cover(cone);
            scan(&dr3_files(&ranges)?, "_healpix_29", &ranges, &need, keep)
        }
    }
}

fn in_cone(b: &RecordBatch, cone: Cone, gmax: Option<f64>) -> Result<BooleanArray> {
    let column = |n: &str| b.column_by_name(n).with_context(|| format!("no column {n}"));
    let (ra, dec) = (column("ra")?.as_primitive::<Float64Type>(), column("dec")?.as_primitive::<Float64Type>());
    let near: BooleanArray = ra
        .values()
        .iter()
        .zip(dec.values())
        .map(|(&r, &d)| Some((d - cone.dec).abs() <= cone.radius && separation(cone.ra, cone.dec, r, d) <= cone.radius))
        .collect();
    let Some(gmax) = gmax else { return Ok(near) };
    // A source without a G magnitude does not pass a magnitude limit.
    let g = column("phot_g_mean_mag")?.as_primitive::<Float32Type>();
    let bright: BooleanArray = g.iter().map(|m| Some(m.is_some_and(|m| f64::from(m) <= gmax))).collect();
    Ok(and(&near, &bright)?)
}

/// DR4 sources in the order-12 cell (51 arcsec) of each given source and in the cells around it, sorted by file.
pub fn dr4_around(source_ids: &[i64], columns: &[&str]) -> Result<Vec<RecordBatch>> {
    let ranges = cells_around(source_ids)?;
    scan(&dr4_files(DR4_SOURCES, &ranges)?, "source_id", &ranges, &with(columns, &["source_id"]), |b| {
        let id = b.column_by_name("source_id").context("no column source_id")?.as_primitive::<Int64Type>();
        let inside = |i: i64| ranges.partition_point(|r| r.1 < i) < ranges.partition_point(|r| r.0 <= i);
        let keep: BooleanArray = id.iter().map(|i| Some(i.is_some_and(inside))).collect();
        project(&filter_record_batch(b, &keep)?, columns)
    })
}

fn cells_around(source_ids: &[i64]) -> Result<Vec<(i64, i64)>> {
    ensure!(!source_ids.is_empty() && source_ids.iter().all(|&i| i > 0 && i >> ID_BITS < 12 << 24), "give at least one source_id, all positive");
    let mut cells: Vec<i64> = Vec::new();
    for i in source_ids {
        cells.extend(nested::neighbours(12, (i >> ID_BITS) as u64, true).values_vec().into_iter().map(|c| c as i64));
    }
    cells.sort_unstable();
    cells.dedup();
    Ok(cells.iter().map(|c| (c << ID_BITS, ((c + 1) << ID_BITS) - 1)).collect())
}

/// DR4 epoch photometry of the given sources, one row per transit, grouped by source.
pub fn dr4_epochs(source_ids: &[i64], columns: &[&str]) -> Result<Vec<RecordBatch>> {
    let mut ids = source_ids.to_vec();
    ids.sort_unstable();
    ids.dedup();
    ensure!(ids.first().is_some_and(|&i| i > 0), "give at least one source_id, all positive");
    let ranges: Vec<(i64, i64)> = ids.iter().map(|&i| (i, i)).collect();
    let files = dr4_files(DR4_EPOCHS, &ranges)?;
    scan(&files, "source_id", &ranges, &with(columns, &["source_id"]), |b| {
        let id = b.column_by_name("source_id").context("no column source_id")?.as_primitive::<Int64Type>();
        let keep: BooleanArray = id.iter().map(|i| Some(i.is_some_and(|i| ids.binary_search(&i).is_ok()))).collect();
        project(&filter_record_batch(b, &keep)?, columns)
    })
}

/// Inclusive `source_id` range of a HEALPix pixel (nested scheme) of the given order, at most 12.
pub fn pixel_ids(order: u8, pixel: i64) -> Result<(i64, i64)> {
    ensure!(order <= 12 && (0..12i64 << (2 * order)).contains(&pixel), "no pixel {pixel} at order {order}");
    let shift = ID_BITS + 2 * (12 - u32::from(order));
    Ok((pixel << shift, ((pixel + 1) << shift) - 1))
}

/// Search the DR4 per-CCD fluxes of every star in the `source_id` ranges for one-time events.
/// Each piece is searched and dropped as it arrives, so memory use does not grow with the area.
pub fn dr4_ccd_events(ranges: KeyRanges, opt: crate::events::Options) -> Result<Vec<Star>> {
    let stars = Mutex::new(Vec::new());
    scan(&dr4_files(DR4_CCD, ranges)?, "source_id", ranges, crate::ccd::COLUMNS, |b| {
        let inside = |id: i64| overlap(ranges, (id, id));
        stars.lock().unwrap().extend(crate::ccd::search(b, inside, opt)?);
        Ok(RecordBatch::new_empty(b.schema()))
    })?;
    let mut stars = stars.into_inner().unwrap();
    stars.sort_by_key(|s: &Star| s.source_id);
    Ok(stars)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cells_around_a_source() {
        let id = (5_000_000i64 << ID_BITS) + 77;
        let cells = cells_around(&[id, id + 1]).unwrap();
        assert_eq!(cells.len(), 9);
        assert!(cells.windows(2).all(|w| w[0].1 < w[1].0) && cells.iter().any(|c| c.0 <= id && id <= c.1));
        assert!(cells_around(&[-1]).is_err() && cells_around(&[]).is_err());
    }

    #[test]
    fn separation_known_values() {
        assert!((separation(0.0, 0.0, 90.0, 0.0) - 90.0).abs() < 1e-12);
        assert!((separation(10.0, 90.0, 200.0, -90.0) - 180.0).abs() < 1e-12);
        assert!((separation(359.9999, 0.0, 0.0001, 0.0) - 0.0002).abs() < 1e-12);
    }

    #[test]
    fn regions_of_known_sources() {
        // Source and the region whose file holds it, from the DR4 file statistics.
        let (lo, hi) = region_ids("130").unwrap();
        assert!(lo <= 1_018_644_991_391_491_712 && 1_021_123_909_074_504_704 <= hi);
        assert_eq!(region_ids("000").unwrap().0, 0);
        assert_eq!(region_ids("B333").unwrap().1, (12i64 << 59) - 1);
        assert!(region_ids("C00").is_none() && region_ids("14").is_none() && region_ids("").is_none());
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
