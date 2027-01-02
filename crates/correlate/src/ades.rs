//! MPC ADES 2022 PSV/XML export, TDB→UTC conversion, and known-body cross-matching.
//!
//! Barycentric spacecraft positions passed in [`AdesObservation::observer_km`] are
//! exported in ADES `ICRF_KM` coordinates with NAIF center `ctr = 0` (Solar System
//! Barycenter), matching the coordinate frame used throughout `correlate`.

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
    pub band: Option<String>,
    /// Barycentric ICRS observer position in km (exported as `sys=ICRF_KM`, `ctr=0`).
    pub observer_km: Option<[f64; 3]>,
}

const BASE_COLS: &[&str] = &[
    "permID", "provID", "trkSub", "mode", "stn", "obsTime", "ra", "dec", "rmsRA", "rmsDec", "astCat", "mag", "rmsMag", "band",
];
const SPACECRAFT_COLS: &[&str] = &["sys", "ctr", "pos1", "pos2", "pos3"];

/// Formats observations as MPC ADES 2022 pipe-separated values (PSV).
///
/// When any observation supplies `observer_km`, spacecraft columns
/// `sys|ctr|pos1|pos2|pos3` are emitted with `sys=ICRF_KM` and `ctr=0`
/// (Solar System Barycenter, since `observer_km` is barycentric ICRS km).
pub fn format_psv(obs: &[AdesObservation]) -> String {
    let has_sc = obs.iter().any(|o| o.observer_km.is_some());
    let mut out = String::from("# version=2022\n");
    out.push_str(&BASE_COLS.join("|"));
    if has_sc {
        out.push('|');
        out.push_str(&SPACECRAFT_COLS.join("|"));
    }
    out.push('\n');

    fn opt_str(v: &Option<String>) -> &str {
        v.as_deref().unwrap_or("")
    }
    for o in obs {
        let opt_fmt = |v: Option<f64>, prec: usize| v.map_or_else(String::new, |x| format!("{x:.prec$}"));
        let _ = write!(
            out,
            "{}|{}|{}|{}|{}|{}|{:.8}|{:.8}|{}|{}|{}|{}|{}|{}",
            opt_str(&o.perm_id),
            opt_str(&o.prov_id),
            o.trk_sub,
            o.mode,
            o.stn,
            o.obs_time_utc,
            o.ra,
            o.dec,
            opt_fmt(o.rms_ra, 4),
            opt_fmt(o.rms_dec, 4),
            o.ast_cat,
            opt_fmt(o.mag, 3),
            opt_fmt(o.rms_mag, 3),
            opt_str(&o.band),
        );
        if has_sc {
            match o.observer_km {
                Some([x, y, z]) => {
                    let _ = write!(out, "|ICRF_KM|0|{x:.3}|{y:.3}|{z:.3}");
                }
                None => out.push_str("|||||"),
            }
        }
        out.push('\n');
    }
    out
}

/// Parses an MPC ADES 2022 PSV document into [`AdesObservation`] records.
pub fn parse_psv(text: &str) -> Result<Vec<AdesObservation>> {
    let mut header: Option<HashMap<&str, usize>> = None;
    let mut header_len = 0usize;
    let mut out = Vec::new();

    for (line_no, raw_line) in text.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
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
            (Some(x), Some(y), Some(z)) => Some([x, y, z]),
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

/// Formats observations as a well-formed MPC ADES 2022 XML document.
///
/// Escapes `&`, `<`, `>`, `"`, and `'` in all text elements, and emits
/// `<sys>ICRF_KM</sys><ctr>0</ctr><pos1>...</pos1><pos2>...</pos2><pos3>...</pos3>`
/// when `observer_km` is present (barycentric ICRS km).
pub fn format_xml(obs: &[AdesObservation]) -> String {
    let mut out = String::from("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<ades version=\"2022\">\n");
    for o in obs {
        out.push_str("  <optical>\n");
        let push_text = |buf: &mut String, tag: &str, val: &str| {
            let _ = writeln!(buf, "    <{tag}>{}</{tag}>", escape_xml(val));
        };
        if let Some(ref v) = o.perm_id {
            push_text(&mut out, "permID", v);
        }
        if let Some(ref v) = o.prov_id {
            push_text(&mut out, "provID", v);
        }
        push_text(&mut out, "trkSub", &o.trk_sub);
        push_text(&mut out, "mode", &o.mode);
        push_text(&mut out, "stn", &o.stn);
        push_text(&mut out, "obsTime", &o.obs_time_utc);
        let _ = writeln!(out, "    <ra>{:.8}</ra>", o.ra);
        let _ = writeln!(out, "    <dec>{:.8}</dec>", o.dec);
        if let Some(v) = o.rms_ra {
            let _ = writeln!(out, "    <rmsRA>{v:.4}</rmsRA>");
        }
        if let Some(v) = o.rms_dec {
            let _ = writeln!(out, "    <rmsDec>{v:.4}</rmsDec>");
        }
        push_text(&mut out, "astCat", &o.ast_cat);
        if let Some(v) = o.mag {
            let _ = writeln!(out, "    <mag>{v:.3}</mag>");
        }
        if let Some(v) = o.rms_mag {
            let _ = writeln!(out, "    <rmsMag>{v:.3}</rmsMag>");
        }
        if let Some(ref v) = o.band {
            push_text(&mut out, "band", v);
        }
        if let Some([x, y, z]) = o.observer_km {
            out.push_str("    <sys>ICRF_KM</sys>\n");
            out.push_str("    <ctr>0</ctr>\n");
            let _ = writeln!(out, "    <pos1>{x:.3}</pos1>");
            let _ = writeln!(out, "    <pos2>{y:.3}</pos2>");
            let _ = writeln!(out, "    <pos3>{z:.3}</pos3>");
        }
        out.push_str("  </optical>\n");
    }
    out.push_str("</ades>\n");
    out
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
                band: Some("F146".into()),
                observer_km: Some([149_597_870.123, -12_345_678.456, 3_456_789.789]),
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
            },
        ];

        // Mixed slice (includes spacecraft columns).
        let psv = format_psv(&obs);
        assert!(psv.starts_with("# version=2022\n"));
        assert!(psv.contains("|ICRF_KM|0|149597870.123|-12345678.456|3456789.789"));
        let parsed = parse_psv(&psv).expect("parse mixed PSV");
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed[0].perm_id, obs[0].perm_id);
        assert_eq!(parsed[0].observer_km, obs[0].observer_km);
        assert!((parsed[0].ra - obs[0].ra).abs() < 1e-8);
        assert_eq!(parsed[1].observer_km, None);
        assert_eq!(parsed[1].prov_id, obs[1].prov_id);

        // Ground-only slice (omits spacecraft columns).
        let ground_psv = format_psv(&obs[1..]);
        assert!(!ground_psv.contains("pos1"));
        let parsed_ground = parse_psv(&ground_psv).expect("parse ground PSV");
        assert_eq!(parsed_ground, obs[1..]);
    }

    #[test]
    fn xml_escapes_special_chars_and_emits_spacecraft_tags() {
        let obs = vec![AdesObservation {
            perm_id: None,
            prov_id: Some("A&B<C>\"D\"'E'".into()),
            trk_sub: "T&1".into(),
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
            band: Some("R".into()),
            observer_km: Some([1.0, 2.0, 3.0]),
        }];
        let xml = format_xml(&obs);
        assert!(xml.contains("<ades version=\"2022\">"));
        assert!(xml.contains("<provID>A&amp;B&lt;C&gt;&quot;D&quot;&apos;E&apos;</provID>"));
        assert!(xml.contains("<trkSub>T&amp;1</trkSub>"));
        assert!(xml.contains("<sys>ICRF_KM</sys>"));
        assert!(xml.contains("<ctr>0</ctr>"));
        assert!(xml.contains("<pos1>1.000</pos1>"));
        assert!(xml.contains("<pos2>2.000</pos2>"));
        assert!(xml.contains("<pos3>3.000</pos3>"));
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
