//! MPC ADES 2022 PSV/XML export, TDB→UTC conversion, and known-body cross-matching.
//!
//! The rest of `correlate` counts positions from the barycentre of the solar system. The Minor Planet Center accepts a
//! telescope's position only from the centre of the Earth (`ctr = 399`), so [`AdesObservation::observer_km`] is that.
//! [`crate::observer::earth`] gives the difference.
//!
//! These functions write text. Nothing here sends anything.

use crate::heliolinc::OrbitCluster;
use crate::orbit::{Orbit, direction, dot, norm, ra_dec};
use anyhow::{Context, Result, ensure};
use photdata::time::EPOCH_MJD;
use std::collections::HashMap;
use std::fmt::Write as _;

/// IERS leap-second steps `(year, month, day, tai_minus_utc_seconds)` valid from 1972 through 2027+.
const LEAP_SECONDS: &[(i32, u32, u32, i64)] = &[
    (1972, 1, 1, 10),
    (1972, 7, 1, 11),
    (1973, 1, 1, 12),
    (1974, 1, 1, 13),
    (1975, 1, 1, 14),
    (1976, 1, 1, 15),
    (1977, 1, 1, 16),
    (1978, 1, 1, 17),
    (1979, 1, 1, 18),
    (1980, 1, 1, 19),
    (1981, 7, 1, 20),
    (1982, 7, 1, 21),
    (1983, 7, 1, 22),
    (1985, 7, 1, 23),
    (1988, 1, 1, 24),
    (1990, 1, 1, 25),
    (1991, 1, 1, 26),
    (1992, 7, 1, 27),
    (1993, 7, 1, 28),
    (1994, 7, 1, 29),
    (1996, 1, 1, 30),
    (1997, 7, 1, 31),
    (1999, 1, 1, 32),
    (2006, 1, 1, 33),
    (2009, 1, 1, 34),
    (2012, 7, 1, 35),
    (2015, 7, 1, 36),
    (2017, 1, 1, 37),
];

const MJD_UNIX_EPOCH: i64 = 40587;
const TT_MINUS_TAI_S: f64 = 32.184;
const MS_PER_DAY: i64 = 86_400_000;

/// Howard Hinnant's proleptic Gregorian `(year, month, day)` -> days since 1970-01-01.
fn days_from_civil(y: i32, m: u32, d: u32) -> i64 {
    let y = i64::from(y) - i64::from(m <= 2);
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let m = i64::from(m);
    let d = i64::from(d);
    let doy = (153 * (if m > 2 { m - 3 } else { m + 9 }) + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// Howard Hinnant's days since 1970-01-01 -> proleptic Gregorian `(year, month, day)`.
fn civil_from_days(z: i64) -> (i32, u32, u32) {
    let z = z + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = y + i64::from(m <= 2);
    (y as i32, m as u32, d as u32)
}

fn mjd_from_civil(y: i32, m: u32, d: u32) -> i64 {
    days_from_civil(y, m, d) + MJD_UNIX_EPOCH
}

/// Converts TDB days since JD 2455197.5 (MJD 55197.0) to ISO 8601 UTC `YYYY-MM-DDTHH:MM:SS.sssZ`.
///
/// Accounts for the periodic `TDB - TT` term, the exact `TT - TAI = 32.184 s` offset,
/// and IERS leap seconds from 1972 through 2027+.
pub fn tdb_to_iso_utc(t_tdb: f64) -> String {
    let mjd_tdb = EPOCH_MJD + t_tdb;
    let n = mjd_tdb - 51544.5;
    let g = (357.529 + 0.98560028 * n).to_radians();
    let tdb_minus_tt_s = 0.001657 * g.sin() + 0.000022 * (2.0 * g).sin();
    let mjd_tai = mjd_tdb - (tdb_minus_tt_s + TT_MINUS_TAI_S) / 86400.0;

    // Walk leap seconds to find `TAI - UTC` and check whether `mjd_tai` lies inside a positive leap second.
    let mut tai_utc_s = LEAP_SECONDS[0].3;
    for &(y, m, d, leap) in LEAP_SECONDS.iter().skip(1) {
        let step_mjd = mjd_from_civil(y, m, d) as f64;
        let leap_start_tai = step_mjd + (leap - 1) as f64 / 86400.0;
        let leap_end_tai = step_mjd + leap as f64 / 86400.0;
        if mjd_tai >= leap_end_tai {
            tai_utc_s = leap;
        } else if mjd_tai >= leap_start_tai {
            let ms = ((mjd_tai - leap_start_tai) * 86_400_000.0).round() as i64;
            if ms >= 1000 {
                return format!("{y:04}-{m:02}-{d:02}T00:00:00.000Z");
            }
            let (py, pm, pd) = civil_from_days(mjd_from_civil(y, m, d) - 1 - MJD_UNIX_EPOCH);
            return format!("{py:04}-{pm:02}-{pd:02}T23:59:60.{ms:03}Z");
        } else {
            break;
        }
    }

    let mjd_utc = mjd_tai - tai_utc_s as f64 / 86400.0;
    let mut day = mjd_utc.floor() as i64;
    let mut ms_of_day = ((mjd_utc - day as f64) * MS_PER_DAY as f64).round() as i64;
    if ms_of_day >= MS_PER_DAY {
        day += 1;
        ms_of_day -= MS_PER_DAY;
    } else if ms_of_day < 0 {
        day -= 1;
        ms_of_day += MS_PER_DAY;
    }
    let (y, m, d) = civil_from_days(day - MJD_UNIX_EPOCH);
    let hh = ms_of_day / 3_600_000;
    let mm = (ms_of_day / 60_000) % 60;
    let ss = (ms_of_day / 1000) % 60;
    let ms = ms_of_day % 1000;
    format!("{y:04}-{m:02}-{d:02}T{hh:02}:{mm:02}:{ss:02}.{ms:03}Z")
}

/// One optical astrometric observation in MPC ADES 2022 representation.
#[derive(Clone, Debug, PartialEq)]
pub struct AdesObservation {
    pub perm_id: Option<String>,
    pub prov_id: Option<String>,
    pub trk_sub: String,
    pub mode: String,
    pub stn: String,
    pub obs_time_utc: String,
    pub ra: f64,
    pub dec: f64,
    pub rms_ra: Option<f64>,
    pub rms_dec: Option<f64>,
    pub ast_cat: String,
    pub mag: Option<f64>,
    pub rms_mag: Option<f64>,
    /// The center's own code of the filter, at most 3 characters. Goes with `mag` only.
    pub band: Option<String>,
    /// Position of a telescope in space from the centre of the Earth, ICRS axes, km (`sys=ICRF_KM`, `ctr=399`).
    pub observer_km: Option<[f64; 3]>,
    /// Free text, such as the telescope's own name of the filter.
    pub remarks: Option<String>,
}

/// Who and what made the observations, for the head of a report (`obsContext`).
#[derive(Clone, Debug, PartialEq)]
pub struct AdesContext {
    /// MPC observatory code. 289 is the Roman Space Telescope, 500 the centre of the Earth.
    pub stn: String,
    /// Initials and surname of whoever sends the report.
    pub submitter: String,
    pub observers: String,
    pub measurers: String,
    pub telescope_design: String,
    /// Metres.
    pub aperture: f64,
    pub detector: String,
}

const COLS: &[&str] = &[
    "permID", "provID", "trkSub", "mode", "stn", "sys", "ctr", "pos1", "pos2", "pos3", "obsTime", "ra", "dec", "rmsRA", "rmsDec",
    "astCat", "mag", "rmsMag", "band", "remarks",
];
const POSITION: std::ops::Range<usize> = 5..10;

/// Checks the rules of the submission format that the types do not hold. Breaking one gets a whole report refused.
fn check(obs: &[AdesObservation]) -> Result<()> {
    ensure!(!obs.is_empty(), "no observations to export");
    for o in obs {
        let name = &o.trk_sub;
        ensure!(
            (1..=8).contains(&name.len()) && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '.' || c == '_'),
            "`{name}` cannot be a tracklet name: 1 to 8 letters, digits, `.` or `_`"
        );
        ensure!(o.stn.len() >= 3 && o.stn.chars().all(|c| c.is_ascii_alphanumeric()), "`{}` is no MPC observatory code", o.stn);
        ensure!(o.ra.is_finite() && (-90.0..=90.0).contains(&o.dec), "{} has no valid position", o.obs_time_utc);
        if let Some(b) = &o.band {
            ensure!(o.mag.is_some(), "a band needs a magnitude");
            ensure!((1..=3).contains(&b.len()), "`{b}` is no MPC band code (at most 3 characters); put the telescope's own name into the remarks");
        }
        if let Some(p) = o.observer_km {
            ensure!(p.iter().all(|v| v.abs() < 5e7), "the telescope position must be measured from the centre of the Earth, in km: {p:?}");
        }
    }
    Ok(())
}

/// One observation in the order of `COLS`, empty where nothing is known.
fn cells(o: &AdesObservation) -> Vec<String> {
    let text = |v: &Option<String>| v.clone().unwrap_or_default();
    let number = |v: Option<f64>, digits: usize| v.map_or_else(String::new, |x| format!("{x:.digits$}"));
    let [sys, ctr, p1, p2, p3] = match o.observer_km {
        Some([x, y, z]) => ["ICRF_KM".into(), "399".into(), format!("{x:+.2}"), format!("{y:+.2}"), format!("{z:+.2}")],
        None => Default::default(),
    };
    let ra = format!("{:.8}", o.ra.rem_euclid(360.0));
    vec![
        text(&o.perm_id),
        text(&o.prov_id),
        o.trk_sub.clone(),
        o.mode.clone(),
        o.stn.clone(),
        sys,
        ctr,
        p1,
        p2,
        p3,
        o.obs_time_utc.clone(),
        if ra == "360.00000000" { "0.00000000".into() } else { ra },
        format!("{:.8}", o.dec),
        number(o.rms_ra, 4),
        number(o.rms_dec, 4),
        o.ast_cat.clone(),
        number(o.mag, 3),
        number(o.rms_mag, 3),
        text(&o.band),
        text(&o.remarks),
    ]
}

/// The head of a report: sections, each with its fields.
fn head(ctx: &AdesContext) -> Vec<(&'static str, Vec<(&'static str, String)>)> {
    vec![
        ("observatory", vec![("mpcCode", ctx.stn.clone())]),
        ("submitter", vec![("name", ctx.submitter.clone())]),
        ("observers", vec![("name", ctx.observers.clone())]),
        ("measurers", vec![("name", ctx.measurers.clone())]),
        (
            "telescope",
            vec![("design", ctx.telescope_design.clone()), ("aperture", format!("{}", ctx.aperture)), ("detector", ctx.detector.clone())],
        ),
    ]
}

/// Keeps text from being read as a new column or line.
fn plain(s: &str) -> String {
    s.chars().map(|c| if c == '|' || c.is_control() { ' ' } else { c }).collect()
}

/// Formats observations as MPC ADES 2022 pipe-separated values (PSV).
///
/// When any observation supplies `observer_km`, the columns `sys|ctr|pos1|pos2|pos3` are written with `sys=ICRF_KM` and
/// `ctr=399`, the centre of the Earth. The submission format allows no other centre.
pub fn format_psv(ctx: &AdesContext, obs: &[AdesObservation]) -> Result<String> {
    check(obs)?;
    let has_sc = obs.iter().any(|o| o.observer_km.is_some());
    let mut out = String::from("# version=2022\n");
    for (section, fields) in head(ctx) {
        let _ = writeln!(out, "# {section}");
        for (name, value) in fields {
            let _ = writeln!(out, "! {name} {}", plain(&value));
        }
    }
    let mut line = |cells: Vec<String>| {
        let kept: Vec<String> = cells.into_iter().enumerate().filter(|(i, _)| has_sc || !POSITION.contains(i)).map(|(_, c)| plain(&c)).collect();
        out.push_str(&kept.join("|"));
        out.push('\n');
    };
    line(COLS.iter().map(|c| c.to_string()).collect());
    obs.iter().for_each(|o| line(cells(o)));
    Ok(out)
}

/// Parses an MPC ADES 2022 PSV document into [`AdesObservation`] records.
pub fn parse_psv(text: &str) -> Result<Vec<AdesObservation>> {
    let mut header: Option<HashMap<&str, usize>> = None;
    let mut header_len = 0usize;
    let mut out = Vec::new();

    for (line_no, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with('!') {
            continue;
        }
        let parts: Vec<&str> = raw_line.split('|').map(str::trim).collect();
        if header.is_none() {
            let map: HashMap<&str, usize> = parts.iter().enumerate().map(|(i, &name)| (name, i)).collect();
            for req in ["trkSub", "mode", "stn", "obsTime", "ra", "dec", "astCat"] {
                ensure!(map.contains_key(req), "ADES PSV missing required column `{req}`");
            }
            header_len = parts.len();
            header = Some(map);
            continue;
        }

        let cols = header.as_ref().expect("header checked above");
        ensure!(parts.len() == header_len, "ADES PSV line {}: expected {header_len} columns, got {}", line_no + 1, parts.len());

        let get_opt = |name: &str| -> Option<String> {
            let &idx = cols.get(name)?;
            let s = parts[idx];
            (!s.is_empty()).then(|| s.to_string())
        };
        let get_req = |name: &str| -> Result<String> {
            let &idx = cols.get(name).with_context(|| format!("missing column `{name}`"))?;
            let s = parts[idx];
            ensure!(!s.is_empty(), "ADES PSV line {}: empty required column `{name}`", line_no + 1);
            Ok(s.to_string())
        };
        let parse_f64 = |name: &str, s: &str| -> Result<f64> {
            let v: f64 = s.parse().with_context(|| format!("ADES PSV line {}: invalid float `{s}` in `{name}`", line_no + 1))?;
            ensure!(v.is_finite(), "ADES PSV line {}: non-finite float in `{name}`", line_no + 1);
            Ok(v)
        };
        let get_f64_opt = |name: &str| -> Result<Option<f64>> {
            match get_opt(name) {
                Some(s) => Ok(Some(parse_f64(name, &s)?)),
                None => Ok(None),
            }
        };

        let ra = parse_f64("ra", &get_req("ra")?)?;
        let dec = parse_f64("dec", &get_req("dec")?)?;
        ensure!((-90.0..=90.0).contains(&dec), "ADES PSV line {}: dec {dec} out of [-90, 90]", line_no + 1);

        let p1 = get_f64_opt("pos1")?;
        let p2 = get_f64_opt("pos2")?;
        let p3 = get_f64_opt("pos3")?;
        let observer_km = match (p1, p2, p3) {
            (None, None, None) => None,
            (Some(x), Some(y), Some(z)) if get_opt("ctr").as_deref() == Some("399") && get_opt("sys").as_deref() == Some("ICRF_KM") => Some([x, y, z]),
            (Some(_), Some(_), Some(_)) => anyhow::bail!("ADES PSV line {}: telescope position is not `ICRF_KM` from the centre of the Earth (399)", line_no + 1),
            _ => anyhow::bail!("ADES PSV line {}: incomplete spacecraft position (pos1/pos2/pos3)", line_no + 1),
        };

        out.push(AdesObservation {
            perm_id: get_opt("permID"),
            prov_id: get_opt("provID"),
            trk_sub: get_req("trkSub")?,
            mode: get_req("mode")?,
            stn: get_req("stn")?,
            obs_time_utc: get_req("obsTime")?,
            ra,
            dec,
            rms_ra: get_f64_opt("rmsRA")?,
            rms_dec: get_f64_opt("rmsDec")?,
            ast_cat: get_req("astCat")?,
            mag: get_f64_opt("mag")?,
            rms_mag: get_f64_opt("rmsMag")?,
            band: get_opt("band"),
            observer_km,
            remarks: get_opt("remarks"),
        });
    }
    ensure!(header.is_some(), "ADES PSV contained no header row");
    Ok(out)
}

fn escape_xml(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            c => out.push(c),
        }
    }
    out
}

/// Formats observations as an MPC ADES 2022 XML document in the layout of the center's submission schema (`submit.xsd`):
/// one `obsBlock` with the head (`obsContext`) and the observations (`obsData`), their elements in the schema's order.
pub fn format_xml(ctx: &AdesContext, obs: &[AdesObservation]) -> Result<String> {
    check(obs)?;
    let mut out = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<ades version=\"2022\">\n  <obsBlock>\n    <obsContext>\n");
    for (section, fields) in head(ctx) {
        let _ = write!(out, "      <{section}>");
        for (name, value) in fields {
            let _ = write!(out, "<{name}>{}</{name}>", escape_xml(&value));
        }
        let _ = writeln!(out, "</{section}>");
    }
    out.push_str("    </obsContext>\n    <obsData>\n");
    for o in obs {
        out.push_str("      <optical>\n");
        for (name, value) in COLS.iter().zip(cells(o)).filter(|(_, v)| !v.is_empty()) {
            let _ = writeln!(out, "        <{name}>{}</{name}>", escape_xml(&value));
        }
        out.push_str("      </optical>\n");
    }
    out.push_str("    </obsData>\n  </obsBlock>\n</ades>\n");
    Ok(out)
}

/// Known Solar System body represented by its barycentric Keplerian orbit.
#[derive(Clone, Debug)]
pub struct KnownBody {
    pub name: String,
    pub orbit: Orbit,
}

fn sep_arcsec(ra1: f64, dec1: f64, ra2: f64, dec2: f64) -> f64 {
    let a = direction(ra1, dec1);
    let b = direction(ra2, dec2);
    let cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    norm(cross).atan2(dot(a, b)).to_degrees() * 3600.0
}

/// Cross-matches each fitted cluster against known bodies by propagating every
/// known orbit to `cluster.orbit.time` and comparing barycentric sky positions.
///
/// Returns `Some((name, separation_arcsec))` for the closest match within
/// `max_sep_arcsec`, or `None` if no known body falls within the threshold.
pub fn match_known_bodies(
    clusters: &[OrbitCluster],
    known: &[KnownBody],
    max_sep_arcsec: f64,
) -> Vec<Option<(String, f64)>> {
    clusters
        .iter()
        .map(|cluster| {
            let (ra_c, dec_c) = ra_dec(cluster.orbit.r);
            known
                .iter()
                .filter_map(|body| {
                    let b_at = body.orbit.at(cluster.orbit.time);
                    if !b_at.r.iter().all(|v| v.is_finite()) {
                        return None;
                    }
                    let (ra_b, dec_b) = ra_dec(b_at.r);
                    let sep = sep_arcsec(ra_c, dec_c, ra_b, dec_b);
                    (sep <= max_sep_arcsec).then(|| (body.name.clone(), sep))
                })
                .min_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::heliolinc::Hypothesis;
    use crate::orbit::GM;

    fn context() -> AdesContext {
        AdesContext {
            stn: "289".into(),
            submitter: "A. Nobody".into(),
            observers: "A. Nobody".into(),
            measurers: "A. Nobody".into(),
            telescope_design: "Three-mirror anastigmat".into(),
            aperture: 2.4,
            detector: "HgCdTe".into(),
        }
    }

    #[test]
    fn tdb_to_iso_utc_matches_known_epochs_and_leap_second() {
        // 2017-01-01T00:00:00.000Z has MJD_UTC = 57754.0, TT - UTC = 69.184 s.
        // At 2017-01-01, mean anomaly g ≈ -2.6 deg -> TDB - TT ≈ -0.075 ms.
        let mjd_utc = 57754.0;
        let t_tdb = (mjd_utc - EPOCH_MJD) + (32.184 + 37.0) / 86400.0;
        let iso = tdb_to_iso_utc(t_tdb);
        assert!(iso.starts_with("2017-01-01T00:00:00.00"), "got {iso}");

        // 2016-12-31T23:59:60.500Z (the 2016 leap second, TAI - UTC stepping 36 -> 37).
        let leap_tai = 57754.0 + 36.5 / 86400.0;
        let leap_tdb = (leap_tai - EPOCH_MJD) + 32.184 / 86400.0;
        let leap_iso = tdb_to_iso_utc(leap_tdb);
        assert_eq!(leap_iso, "2016-12-31T23:59:60.500Z");

        // 1972-07-01T00:00:00.000Z (MJD 41499, TAI - UTC = 11 s).
        let mjd_1972 = 41499.0;
        let t_1972 = (mjd_1972 - EPOCH_MJD) + (32.184 + 11.0) / 86400.0;
        let iso_1972 = tdb_to_iso_utc(t_1972);
        assert!(iso_1972.starts_with("1972-07-01T00:00:00.00") || iso_1972.starts_with("1972-06-30T23:59:59.99"), "got {iso_1972}");

        // 2027-01-02T08:15:00.000Z (MJD 61407.34375, TAI - UTC = 37 s).
        let mjd_2027 = mjd_from_civil(2027, 1, 2) as f64 + (8.0 * 3600.0 + 15.0 * 60.0) / 86400.0;
        let t_2027 = (mjd_2027 - EPOCH_MJD) + (32.184 + 37.0) / 86400.0;
        let iso_2027 = tdb_to_iso_utc(t_2027);
        assert!(iso_2027.starts_with("2027-01-02T08:15:00.00"), "got {iso_2027}");
    }

    #[test]
    fn psv_round_trip_with_and_without_observer_km() {
        let obs = vec![
            AdesObservation {
                perm_id: Some("134340".into()),
                prov_id: None,
                trk_sub: "TRK0001".into(),
                mode: "CCD".into(),
                stn: "500".into(),
                obs_time_utc: "2026-09-30T01:23:45.678Z".into(),
                ra: 268.51234567,
                dec: -28.76543210,
                rms_ra: Some(0.0123),
                rms_dec: Some(0.0156),
                ast_cat: "GaiaDR3".into(),
                mag: Some(24.125),
                rms_mag: Some(0.085),
                band: Some("W".into()),
                observer_km: Some([-431_683.22, 1_032_107.1, 602_773.33]),
                remarks: Some("F146".into()),
            },
            AdesObservation {
                perm_id: None,
                prov_id: Some("2026 AB1".into()),
                trk_sub: "TRK0002".into(),
                mode: "CCD".into(),
                stn: "500".into(),
                obs_time_utc: "2026-09-30T02:00:00.000Z".into(),
                ra: 268.52,
                dec: -28.76,
                rms_ra: None,
                rms_dec: None,
                ast_cat: "UNK".into(),
                mag: None,
                rms_mag: None,
                band: None,
                observer_km: None,
                remarks: None,
            },
        ];

        // Mixed slice (includes spacecraft columns).
        let psv = format_psv(&context(), &obs).unwrap();
        assert!(psv.starts_with("# version=2022\n"));
        assert!(psv.contains("|ICRF_KM|399|-431683.22|+1032107.10|+602773.33|"));
        let parsed = parse_psv(&psv).expect("parse mixed PSV");
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed[0].perm_id, obs[0].perm_id);
        assert_eq!(parsed[0].observer_km, obs[0].observer_km);
        assert!((parsed[0].ra - obs[0].ra).abs() < 1e-8);
        assert_eq!(parsed[1].observer_km, None);
        assert_eq!(parsed[1].prov_id, obs[1].prov_id);

        // Ground-only slice (omits spacecraft columns).
        let ground_psv = format_psv(&context(), &obs[1..]).unwrap();
        assert!(!ground_psv.contains("pos1"));
        let parsed_ground = parse_psv(&ground_psv).expect("parse ground PSV");
        assert_eq!(parsed_ground, obs[1..]);
    }

    #[test]
    fn xml_escapes_special_chars_and_emits_spacecraft_tags() {
        let obs = vec![AdesObservation {
            perm_id: None,
            prov_id: Some("A&B<C>\"D\"'E'".into()),
            trk_sub: "T1".into(),
            mode: "CCD".into(),
            stn: "500".into(),
            obs_time_utc: "2026-09-30T00:00:00.000Z".into(),
            ra: 10.0,
            dec: -20.0,
            rms_ra: Some(0.01),
            rms_dec: Some(0.02),
            ast_cat: "UNK".into(),
            mag: None,
            rms_mag: None,
            band: None,
            observer_km: Some([1.0, 2.0, 3.0]),
            remarks: Some("F146 <deep>".into()),
        }];
        let xml = format_xml(&context(), &obs).unwrap();
        assert!(xml.contains("<ades version=\"2022\">"));
        assert!(xml.contains("<provID>A&amp;B&lt;C&gt;&quot;D&quot;&apos;E&apos;</provID>"));
        assert!(xml.contains("<remarks>F146 &lt;deep&gt;</remarks>"));
        assert!(xml.contains("<sys>ICRF_KM</sys>"));
        assert!(xml.contains("<ctr>399</ctr>"));
        assert!(xml.contains("<pos1>+1.00</pos1>"));
        assert!(xml.contains("<pos2>+2.00</pos2>"));
        assert!(xml.contains("<pos3>+3.00</pos3>"));
    }

    #[test]
    fn refuses_what_the_center_would_refuse() {
        let good = AdesObservation {
            perm_id: None,
            prov_id: None,
            trk_sub: "TRK0001".into(),
            mode: "CMO".into(),
            stn: "289".into(),
            obs_time_utc: "2026-09-30T00:00:00.000Z".into(),
            ra: 10.0,
            dec: -20.0,
            rms_ra: None,
            rms_dec: None,
            ast_cat: "UNK".into(),
            mag: Some(25.0),
            rms_mag: None,
            band: Some("W".into()),
            observer_km: Some([-431_683.22, 1_032_107.1, 602_773.33]),
            remarks: None,
        };
        let ok = |o: AdesObservation| format_xml(&context(), std::slice::from_ref(&o)).is_ok() && format_psv(&context(), &[o]).is_ok();
        assert!(ok(good.clone()));
        assert!(!ok(AdesObservation { band: Some("F146".into()), ..good.clone() }));
        assert!(!ok(AdesObservation { mag: None, ..good.clone() }));
        assert!(!ok(AdesObservation { trk_sub: "TOO-LONG-NAME".into(), ..good.clone() }));
        // Counted from the barycentre instead of the Earth.
        assert!(!ok(AdesObservation { observer_km: Some([149_597_870.0, 0.0, 0.0]), ..good.clone() }));
        assert!(format_xml(&context(), &[]).is_err());

        // In the schema the place comes before the time, and everything sits in one block.
        let xml = format_xml(&context(), &[good]).unwrap();
        let order = ["<obsBlock>", "<obsContext>", "<mpcCode>289<", "<obsData>", "<optical>", "<stn>", "<sys>", "<pos3>", "<obsTime>", "<ra>", "<astCat>", "<band>"];
        let at: Vec<usize> = order.iter().map(|k| xml.find(k).unwrap_or_else(|| panic!("no {k}"))).collect();
        assert!(at.is_sorted(), "{at:?}");
    }

    #[test]
    fn match_known_bodies_hits_and_misses() {
        let r = [40.0, 0.0, 0.0];
        let v = [0.0, (GM / 40.0).sqrt(), 0.0];
        let orbit = Orbit { time: 100.0, r, v };
        let cluster = OrbitCluster {
            members: vec![0, 1, 2, 3, 4, 5],
            n_tracklets: 3,
            orbit: orbit.at(120.0),
            cov_upper: [0.0; 21],
            arc_days: 30.0,
            rms_mas: 5.0,
            chi2: 6.0,
            chi2_red: 1.0,
            seed_hypothesis: Hypothesis { r_au: 40.0, r_dot_au_day: 0.0 },
        };
        let shifted = Orbit { time: 100.0, r: [40.0, 0.01, 0.0], v };
        let known = vec![
            KnownBody { name: "exact_tno".into(), orbit },
            KnownBody { name: "shifted_tno".into(), orbit: shifted },
        ];
        let hit = match_known_bodies(std::slice::from_ref(&cluster), &known, 1.0);
        assert_eq!(hit[0].as_ref().map(|m| m.0.as_str()), Some("exact_tno"));
        assert!(hit[0].as_ref().unwrap().1 < 1e-6);

        let miss = match_known_bodies(&[cluster], &known[1..], 5.0);
        assert_eq!(miss, vec![None]);
    }
}
