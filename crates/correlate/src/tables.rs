//! Events in, links out: the common photometry tables of `docs/photometry-format.md`.

use crate::lens::{self, SiteFit, Source, Value};
use crate::link::{self, Group, Sighting};
use crate::orbit::{Orbit, Plane, V3, direction, observer_time, ra_dec};
use crate::track::{self, Exposure, Point, Star};
use crate::{AU_KM, MAS};
use anyhow::{Context, Result, ensure};
use photdata::column::*;
use photdata::coverage;
use photdata::schema::Table;
use photdata::store::{Origin, Store};
use photdata::{id, time};
use serde_json::{Value as Json, json};
use std::collections::{HashMap, HashSet};

/// TT minus UTC in days, since 2017.
const TT_UTC: f64 = 69.184 / 86400.0;

/// One row of `links`, with its rows of `link_members`.
#[derive(Clone, Debug, Default)]
pub struct Row {
    pub link_id: i64,
    pub hypothesis: String,
    pub score: f64,
    pub expected_false: f64,
    pub orbit: Option<Orbit>,
    pub params: Json,
    pub members: Vec<MemberRow>,
}

#[derive(Clone, Debug)]
pub struct MemberRow {
    pub event_id: Option<i64>,
    pub dataset: Option<String>,
    pub source_id: Option<i64>,
    pub exposure_id: Option<i64>,
    /// Barycentric, as everywhere in the tables.
    pub time: f64,
    pub ra: f64,
    pub dec: f64,
    pub residual: f64,
    pub weight: f64,
}

impl Default for MemberRow {
    fn default() -> Self {
        let n = f64::NAN;
        MemberRow { event_id: None, dataset: None, source_id: None, exposure_id: None, time: n, ra: n, dec: n, residual: n, weight: n }
    }
}

pub fn write(store: &Store, section: &str, settings: &str, links: &[Row]) -> Result<()> {
    let origin = Origin {
        dataset: "all".into(),
        section: section.into(),
        software: format!("correlate {}", env!("CARGO_PKG_VERSION")),
        more: vec![("settings".into(), settings.into())],
    };
    let orbit = |f: fn(&Orbit) -> f64| f64s(links.iter().map(move |l| l.orbit.as_ref().map_or(f64::NAN, f)));
    let rows = Table::Links.batch(vec![
        ("link_id", i64s(links.iter().map(|l| l.link_id))),
        ("hypothesis", strings(links.iter().map(|l| &l.hypothesis))),
        ("n_members", i32s(links.iter().map(|l| l.members.len() as i32))),
        ("score", f64s(links.iter().map(|l| l.score))),
        ("expected_false", f64s(links.iter().map(|l| l.expected_false))),
        ("orbit_time", orbit(|o| o.time)),
        ("orbit_x", orbit(|o| o.r[0])),
        ("orbit_y", orbit(|o| o.r[1])),
        ("orbit_z", orbit(|o| o.r[2])),
        ("orbit_vx", orbit(|o| o.v[0])),
        ("orbit_vy", orbit(|o| o.v[1])),
        ("orbit_vz", orbit(|o| o.v[2])),
        ("params", string_opt(links.iter().map(|l| (!l.params.is_null()).then(|| l.params.to_string())))),
    ])?;
    let m: Vec<(i64, &MemberRow)> = links.iter().flat_map(|l| l.members.iter().map(move |m| (l.link_id, m))).collect();
    let number = |f: fn(&MemberRow) -> f64| f64s(m.iter().map(move |m| f(m.1)));
    let members = Table::LinkMembers.batch(vec![
        ("link_id", i64s(m.iter().map(|m| m.0))),
        ("event_id", i64_opt(m.iter().map(|m| m.1.event_id))),
        ("source_id", i64_opt(m.iter().map(|m| m.1.source_id))),
        ("exposure_id", i64_opt(m.iter().map(|m| m.1.exposure_id))),
        ("dataset", string_opt(m.iter().map(|m| m.1.dataset.as_ref()))),
        ("time", number(|m| m.time)),
        ("ra", number(|m| m.ra)),
        ("dec", number(|m| m.dec)),
        ("residual", number(|m| m.residual)),
        ("weight", number(|m| m.weight)),
    ])?;
    store.write(Table::LinkMembers, &origin, &members)?;
    store.write(Table::Links, &origin, &rows)?;
    Ok(())
}

pub fn read(store: &Store) -> Result<Vec<Row>> {
    let mut out = Vec::new();
    let names = ["link_id", "hypothesis", "score", "expected_false", "orbit_time", "orbit_x", "orbit_y", "orbit_z", "orbit_vx", "orbit_vy", "orbit_vz", "params"];
    for b in store.read(Table::Links, None, &names, None)? {
        let (ids, hypothesis, params) = (ids(&b, "link_id")?, texts(&b, "hypothesis")?, texts(&b, "params")?);
        let n: Vec<Vec<f64>> = names[2..11].iter().map(|c| numbers(&b, c)).collect::<Result<_>>()?;
        for i in 0..ids.len() {
            out.push(Row {
                link_id: ids[i],
                hypothesis: hypothesis[i].clone().unwrap_or_default(),
                score: n[0][i],
                expected_false: n[1][i],
                orbit: n[2..].iter().all(|c| c[i].is_finite()).then(|| Orbit { time: n[2][i], r: [n[3][i], n[4][i], n[5][i]], v: [n[6][i], n[7][i], n[8][i]] }),
                params: params[i].as_deref().and_then(|p| serde_json::from_str(p).ok()).unwrap_or(Json::Null),
                members: Vec::new(),
            });
        }
    }
    let place: HashMap<i64, usize> = out.iter().enumerate().map(|(i, l)| (l.link_id, i)).collect();
    for b in store.read(Table::LinkMembers, None, &["link_id", "event_id", "source_id", "exposure_id", "dataset", "time", "ra", "dec", "residual", "weight"], None)? {
        let (link, event) = (ids(&b, "link_id")?, integers(&b, "event_id")?);
        let (source, exposure, dataset) = (integers(&b, "source_id")?, integers(&b, "exposure_id")?, texts(&b, "dataset")?);
        let n = |c| numbers(&b, c);
        let (t, ra, dec, residual, weight) = (n("time")?, n("ra")?, n("dec")?, n("residual")?, n("weight")?);
        for i in 0..link.len() {
            let Some(&l) = place.get(&link[i]) else { continue };
            out[l].members.push(MemberRow {
                event_id: event[i],
                dataset: dataset[i].clone(),
                source_id: source[i],
                exposure_id: exposure[i],
                time: t[i],
                ra: ra[i],
                dec: dec[i],
                residual: residual[i],
                weight: weight[i],
            });
        }
    }
    out.iter_mut().for_each(|l| l.members.sort_by(|a, b| a.time.total_cmp(&b.time)));
    Ok(out)
}

/// Time at the telescope, TDB in the tables' count of days.
pub fn at_telescope(e: &coverage::Exposure, towards: V3) -> f64 {
    if e.mjd_utc.is_finite() { e.mjd_utc + TT_UTC - time::EPOCH_MJD } else { observer_time(e.time, e.observer, towards) }
}

/// A circle on the sky, degrees.
#[derive(Clone, Copy, Debug)]
pub struct Circle {
    pub ra: f64,
    pub dec: f64,
    pub radius: f64,
}

impl Circle {
    fn holds(&self, ra: f64, dec: f64) -> bool {
        photdata::sky::separation(self.ra, self.dec, ra, dec) <= self.radius
    }
}

/// What the orbit search reads.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Input {
    /// Events of the kind `dip`. Rejected, unconfirmed and known ones are left out.
    Dips,
    /// Single detections that no event explains yet.
    Detections,
    /// As `Detections`, plus those already linked within one run as a moving object.
    Moving,
}

pub struct Sightings {
    pub list: Vec<Sighting>,
    rows: Vec<MemberRow>,
    /// Left out because nothing says where the telescope was.
    pub no_observer: usize,
}

/// Reads the sightings of a dataset inside a circle. Where the table gives no error of a place, `sigma_mas` is the
/// floor and `blur_mas` over the significance is added to it in squares.
pub fn sightings(store: &Store, dataset: &str, input: Input, circle: Option<Circle>, sigma_mas: f64, blur_mas: f64) -> Result<Sightings> {
    let exposures = coverage::exposures(store, Some(dataset))?;
    let by_id: HashMap<i64, &coverage::Exposure> = exposures.iter().map(|e| (e.exposure_id, e)).collect();
    let mut out = Sightings { list: Vec::new(), rows: Vec::new(), no_observer: 0 };
    let mut add = |time: f64, exposure: Option<&coverage::Exposure>, ra: f64, dec: f64, errors: [f64; 2], snr: f64, row: MemberRow| {
        if circle.is_some_and(|c| !c.holds(ra, dec)) {
            return;
        }
        let Some(e) = exposure.filter(|e| e.observer[0].is_finite()) else {
            out.no_observer += 1;
            return;
        };
        let given = ((errors[0].powi(2) + errors[1].powi(2)) / 2.0).sqrt();
        let sigma_mas = if given > 0.0 { given } else { sigma_mas.hypot(blur_mas / snr) };
        let source = row.source_id;
        out.list.push(Sighting { time: at_telescope(e, direction(ra, dec)), ra, dec, sigma_mas, observer: e.observer, source });
        out.rows.push(MemberRow { time, dataset: Some(dataset.into()), ..row });
    };
    if input == Input::Dips {
        for b in store.read(Table::Events, Some(dataset), &["event_id", "source_id", "kind", "vet_status", "time_peak", "ra", "dec", "ra_err", "dec_err", "snr"], None)? {
            let (ids, source, kind, vet) = (ids(&b, "event_id")?, integers(&b, "source_id")?, texts(&b, "kind")?, texts(&b, "vet_status")?);
            let n = |c| numbers(&b, c);
            let (t, ra, dec, era, edec) = (n("time_peak")?, n("ra")?, n("dec")?, n("ra_err")?, n("dec_err")?);
            let snr = n("snr")?;
            for i in 0..ids.len() {
                if kind[i].as_deref() != Some("dip") || matches!(vet[i].as_deref(), Some("reject" | "known" | "unconfirmed")) {
                    continue;
                }
                // The exposure whose middle is nearest, within half a minute.
                let k = exposures.partition_point(|e| e.time < t[i]);
                let near = exposures[k.saturating_sub(1)..(k + 1).min(exposures.len())].iter().min_by(|a, b| (a.time - t[i]).abs().total_cmp(&(b.time - t[i]).abs()));
                let near = near.filter(|e| (e.time - t[i]).abs() < 30.0 / 86400.0);
                let row = MemberRow { event_id: Some(ids[i]), source_id: source[i], exposure_id: near.map(|e| e.exposure_id), ..Default::default() };
                add(t[i], near, ra[i], dec[i], [era[i], edec[i]], snr[i], row);
            }
        }
    } else {
        let mut moving = HashSet::new();
        if input == Input::Moving {
            for b in store.read(Table::Events, Some(dataset), &["event_id", "kind"], None)? {
                moving.extend(ids(&b, "event_id")?.into_iter().zip(texts(&b, "kind")?).filter(|e| e.1.as_deref() == Some("moving")).map(|e| e.0));
            }
        }
        for b in store.read(Table::Detections, Some(dataset), &["exposure_id", "event_id", "snr", "forced", "flag", "time", "ra", "dec", "ra_err", "dec_err"], None)? {
            let (exposure, event, forced, flag) = (ids(&b, "exposure_id")?, integers(&b, "event_id")?, truths(&b, "forced")?, flags(&b, "flag")?);
            let n = |c| numbers(&b, c);
            let (snr, t, ra, dec, era, edec) = (n("snr")?, n("time")?, n("ra")?, n("dec")?, n("ra_err")?, n("dec_err")?);
            for i in 0..exposure.len() {
                if forced[i] || flag[i] != 0 || snr[i] <= 0.0 || event[i].is_some_and(|e| !moving.contains(&e)) {
                    continue;
                }
                let row = MemberRow { event_id: event[i], exposure_id: Some(exposure[i]), ..Default::default() };
                add(t[i], by_id.get(&exposure[i]).copied(), ra[i], dec[i], [era[i], edec[i]], snr[i], row);
            }
        }
    }
    Ok(out)
}

/// Searches for unknown orbits, and measures how often chance does as well.
pub fn orbits(s: &Sightings, input: Input, opt: &link::Options, rounds: usize) -> Vec<Row> {
    let chance = link::chance_scores(&s.list, opt, rounds, 1);
    link::link(&s.list, opt).iter().map(|g| orbit_row(s, input, g, link::expected_false(g.score, &chance, rounds), rounds)).collect()
}

fn orbit_row(s: &Sightings, input: Input, g: &Group, expected_false: f64, rounds: usize) -> Row {
    let hypothesis = if input == Input::Dips { "occultation_track" } else { "moving_object" };
    let members: Vec<MemberRow> = g
        .members
        .iter()
        .zip(&g.residuals)
        .map(|(&i, r)| {
            let v = &s.list[i];
            let (ra, dec) = ra_dec(g.orbit.seen_from(v.observer, v.time));
            MemberRow { ra, dec, residual: r[0].hypot(r[1]), weight: 1.0, ..s.rows[i].clone() }
        })
        .collect();
    // Detections have no identifier of their own, so exposure and place stand in for it.
    let key = |m: &MemberRow| match m.event_id {
        Some(e) if input == Input::Dips => e,
        _ => id::hash(&format!("{}|{:.6}|{:.6}", m.exposure_id.unwrap_or(0), m.ra, m.dec)),
    };
    let (a, e, tilt) = g.orbit.shape();
    Row {
        link_id: id::link(hypothesis, &members.iter().map(key).collect::<Vec<_>>()),
        hypothesis: hypothesis.into(),
        score: g.score,
        expected_false,
        orbit: Some(g.orbit),
        params: json!({ "chi2": g.chi2, "free": 2 * g.members.len() as i64 - 6, "a_au": a, "e": e, "tilt_deg": tilt,
            "distance_au": crate::orbit::norm(g.orbit.r), "distance_err_au": g.distance_err, "searched": s.list.len(), "shuffles": rounds }),
        members,
    }
}

/// Sums the dips along a known orbit. `sigma_mas` is the error of a star's place where the table gives none.
pub fn known(store: &Store, dataset: &str, orbit: &Orbit, name: &str, sigma_mas: f64, opt: &track::Options) -> Result<(track::Sum, Row)> {
    let mut exposures = coverage::exposures(store, Some(dataset))?;
    exposures.retain(|e| e.observer[0].is_finite() && e.exposure_s.is_finite());
    ensure!(!exposures.is_empty(), "no exposure of {dataset} says where the telescope was and how long it looked");
    let middle = &exposures[exposures.len() / 2];
    let towards = orbit.seen_from(middle.observer, middle.time);
    let (ra, dec) = ra_dec(towards);
    let plane = Plane::new(ra, dec);
    let list: Vec<Exposure> = exposures.iter().map(|e| Exposure { time: at_telescope(e, crate::orbit::unit(towards)), seconds: e.exposure_s, observer: e.observer }).collect();
    // Cells of an arcsecond that the object or a side track comes near.
    let arcsec = 1e3 * MAS;
    let reach = (opt.control_far + 0.5).ceil() as i64;
    let mut cells = HashSet::new();
    let mut centres = HashSet::new();
    for e in &list {
        let p = plane.project(orbit.seen_from(e.observer, e.time));
        let c = p.map(|v| (v / arcsec).floor() as i64);
        if centres.insert(c) {
            (-reach..=reach).for_each(|i| (-reach..=reach).for_each(|j| {
                cells.insert([c[0] + i, c[1] + j]);
            }));
        }
    }
    let mut stars: Vec<Star> = Vec::new();
    let mut row_of: HashMap<i64, usize> = HashMap::new();
    let year = time::julian_year(middle.time);
    for b in store.read(Table::Sources, Some(dataset), &["source_id", "ra", "dec", "epoch", "ra_err", "dec_err", "pm_ra", "pm_dec", "ref_flux"], None)? {
        let ids = ids(&b, "source_id")?;
        let n = |c| numbers(&b, c);
        let (ra, dec, epoch, era, edec, pra, pdec, flux) = (n("ra")?, n("dec")?, n("epoch")?, n("ra_err")?, n("dec_err")?, n("pm_ra")?, n("pm_dec")?, n("ref_flux")?);
        for i in 0..ids.len() {
            let zero = |v: f64| if v.is_finite() { v } else { 0.0 };
            let dt = year - epoch[i];
            let d = dec[i] + zero(pdec[i]) * dt / 3.6e6;
            let r = ra[i] + zero(pra[i]) * dt / 3.6e6 / d.to_radians().cos();
            if (r - ra[i]).abs() > 1.0 || !(flux[i] > 0.0) || crate::orbit::dot(direction(r, d), plane.centre) < 0.5 {
                continue;
            }
            let p = plane.project(direction(r, d));
            if cells.contains(&p.map(|v| (v / arcsec).floor() as i64)) && !row_of.contains_key(&ids[i]) {
                let given = ((era[i].powi(2) + edec[i].powi(2)) / 2.0).sqrt();
                row_of.insert(ids[i], stars.len());
                stars.push(Star { id: ids[i], ra: r, dec: d, sigma_mas: if given > 0.0 { given } else { sigma_mas }, flux: flux[i], fraction: 1.0 });
            }
        }
    }
    ensure!(!stars.is_empty(), "no star of {dataset} lies near this track");
    let index: HashMap<i64, usize> = exposures.iter().enumerate().map(|(i, e)| (e.exposure_id, i)).collect();
    let mut want: Vec<i64> = row_of.keys().copied().collect();
    want.sort_unstable();
    let mut points: Vec<Vec<Point>> = vec![Vec::new(); stars.len()];
    for b in store.read(Table::Measurements, Some(dataset), &["source_id", "exposure_id", "flux", "flux_err", "flag"], Some(("source_id", &want)))? {
        let (ids, exposure, flag) = (ids(&b, "source_id")?, integers(&b, "exposure_id")?, flags(&b, "flag")?);
        let (f, e) = (numbers(&b, "flux")?, numbers(&b, "flux_err")?);
        for i in 0..ids.len() {
            let Some(&k) = exposure[i].and_then(|e| index.get(&e)) else { continue };
            let s = row_of[&ids[i]];
            if flag[i] == 0 && f[i].is_finite() && e[i] > 0.0 {
                points[s].push(Point { exposure: k, flux: f[i] / stars[s].flux, error: e[i] / stars[s].flux });
            }
        }
    }
    points.iter_mut().for_each(|p| p.sort_by_key(|p| p.exposure));
    let r = track::sum(orbit, &list, &stars, &points, opt).context("nothing to add up")?;
    let members = r
        .crossings
        .iter()
        .map(|c| MemberRow {
            dataset: Some(dataset.into()),
            source_id: Some(stars[c.star].id),
            exposure_id: Some(exposures[c.exposure].exposure_id),
            time: exposures[c.exposure].time,
            ra: stars[c.star].ra,
            dec: stars[c.star].dec,
            residual: c.offset[0].hypot(c.offset[1]),
            weight: c.predicted,
            ..Default::default()
        })
        .collect();
    let row = Row {
        link_id: id::hash(&format!("occultation_track|{dataset}|{name}")),
        hypothesis: "occultation_track".into(),
        score: r.score,
        expected_false: r.chance,
        orbit: Some(*orbit),
        params: json!({ "object": name, "diameter_km": 2.0 * r.radius_km, "diameter_low_km": 2.0 * r.radius_range.0, "diameter_high_km": 2.0 * r.radius_range.1,
            "side_tracks": r.controls.len(), "best_side_track": r.controls.first(), "stars": stars.len(), "own_flux": r.own_flux,
            "size_mas": r.radius_km / AU_KM / crate::orbit::norm(towards) / MAS }),
        members,
    };
    Ok((r, row))
}

/// An event, as far as links between telescopes need it.
struct Seen {
    event_id: i64,
    dataset: String,
    source_id: i64,
    kind: String,
    time: f64,
    ra: f64,
    dec: f64,
    params: Json,
}

/// Events of matched sources, by object, for objects with events in more than one dataset.
fn by_object(store: &Store, separation: f64) -> Result<Vec<(i64, f64, Vec<Seen>)>> {
    let mut object: HashMap<(String, i64), (i64, f64)> = HashMap::new();
    for b in store.read(Table::Objects, None, &["object_id", "dataset", "source_id", "relation", "separation", "probability"], None)? {
        let (o, set, s, relation) = (ids(&b, "object_id")?, texts(&b, "dataset")?, ids(&b, "source_id")?, texts(&b, "relation")?);
        let (far, p) = (numbers(&b, "separation")?, numbers(&b, "probability")?);
        for i in 0..o.len() {
            if relation[i].as_deref() != Some("blend") && !(far[i] > separation) {
                object.insert((set[i].clone().unwrap_or_default(), s[i]), (o[i], p[i]));
            }
        }
    }
    let mut found: HashMap<i64, (f64, Vec<Seen>)> = HashMap::new();
    for b in store.read(Table::Events, None, &["event_id", "dataset", "source_id", "kind", "vet_status", "time_peak", "ra", "dec", "params"], None)? {
        let (e, set, s, kind) = (ids(&b, "event_id")?, texts(&b, "dataset")?, integers(&b, "source_id")?, texts(&b, "kind")?);
        let (vet, params) = (texts(&b, "vet_status")?, texts(&b, "params")?);
        let (t, ra, dec) = (numbers(&b, "time_peak")?, numbers(&b, "ra")?, numbers(&b, "dec")?);
        for i in 0..e.len() {
            let (Some(source_id), Some(dataset)) = (s[i], set[i].clone()) else { continue };
            if vet[i].as_deref() == Some("reject") {
                continue;
            }
            let Some(&(o, p)) = object.get(&(dataset.clone(), source_id)) else { continue };
            let entry = found.entry(o).or_insert((1.0, Vec::new()));
            entry.0 = entry.0.min(p);
            let params = params[i].as_deref().and_then(|p| serde_json::from_str(p).ok()).unwrap_or(Json::Null);
            entry.1.push(Seen { event_id: e[i], dataset, source_id, kind: kind[i].clone().unwrap_or_default(), time: t[i], ra: ra[i], dec: dec[i], params });
        }
    }
    let mut out: Vec<_> = found.into_iter().filter(|(_, (_, e))| e.iter().any(|x| x.dataset != e[0].dataset)).map(|(o, (p, e))| (o, p, e)).collect();
    out.sort_by_key(|o| o.0);
    Ok(out)
}

impl Seen {
    fn member(&self) -> MemberRow {
        MemberRow {
            event_id: Some(self.event_id),
            dataset: Some(self.dataset.clone()),
            source_id: Some(self.source_id),
            time: self.time,
            ra: self.ra,
            dec: self.dec,
            ..Default::default()
        }
    }
    /// The microlensing fit saved with the event: `t0`, `te`, `u0`, `rho` if measured, and `cov`, rows in that order.
    fn fit(&self) -> Option<SiteFit> {
        let n = |k: &str| self.params.get(k)?.as_f64();
        let rows = self.params.get("cov")?.as_array()?;
        let mut cov = [[0.0; 4]; 4];
        for (i, r) in rows.iter().take(4).enumerate() {
            for (j, v) in r.as_array()?.iter().take(4).enumerate() {
                cov[i][j] = v.as_f64().unwrap_or(f64::NAN);
            }
        }
        let rho = n("rho").filter(|_| cov[3][3] > 0.0);
        Some(SiteFit { t0: n("t0")?, te: n("te")?, u0: n("u0")?.abs(), rho, cov })
    }
}

/// One link per object that has events in more than one dataset. The score is the probability that the sources match.
pub fn same_object(store: &Store, separation: f64) -> Result<Vec<Row>> {
    let row = |(object, probability, events): (i64, f64, Vec<Seen>)| Row {
        link_id: id::link("same_object", &events.iter().map(|e| e.event_id).collect::<Vec<_>>()),
        hypothesis: "same_object".into(),
        score: probability,
        expected_false: f64::NAN,
        orbit: None,
        params: json!({ "object_id": object }),
        members: events.iter().map(Seen::member).collect(),
    };
    Ok(by_object(store, separation)?.into_iter().map(row).collect())
}

fn triple(v: &Value) -> Json {
    json!([v.mid, v.low, v.high])
}

/// Pairs of microlensing fits of one star from two telescopes. `source` gives the star's size and distance.
///
/// Also returns the number of pairs left out because a telescope's position at that time is not known.
pub fn lenses(store: &Store, separation: f64, source: &Source, slowest: f64) -> Result<(Vec<Row>, usize)> {
    let mut sites: HashMap<String, Vec<coverage::Exposure>> = HashMap::new();
    let (mut out, mut lost) = (Vec::new(), 0);
    for (_, _, events) in by_object(store, separation)? {
        let fits: Vec<(&Seen, SiteFit)> = events.iter().filter(|e| e.kind == "microlensing").filter_map(|e| Some((e, e.fit()?))).collect();
        for (i, (a, fa)) in fits.iter().enumerate() {
            for (b, fb) in fits[i + 1..].iter().filter(|b| b.0.dataset != a.dataset) {
                // Both telescopes at the time that the first saw the peak.
                let mut place = |set: &str| -> Result<Option<V3>> {
                    if !sites.contains_key(set) {
                        sites.insert(set.into(), coverage::exposures(store, Some(set))?);
                    }
                    // Gaia's own orbit is known to 50 km. Its exposures hold only the L2 point, typically 280,000 km away from it.
                    if let Some(p) = set.starts_with("gaia").then(|| crate::observer::position(set, fa.t0)).flatten() {
                        return Ok(Some(p));
                    }
                    let list = &sites[set];
                    let near = list.iter().filter(|e| e.observer[0].is_finite()).min_by(|x, y| (x.time - fa.t0).abs().total_cmp(&(y.time - fa.t0).abs()));
                    Ok(near.and_then(|e| interpolate(list, e, fa.t0)).or_else(|| crate::observer::position(set, fa.t0)))
                };
                let (Some(pa), Some(pb)) = (place(&a.dataset)?, place(&b.dataset)?) else {
                    lost += 1;
                    continue;
                };
                let source = Source { ra: a.ra, dec: a.dec, ..*source };
                let Some(p) = lens::compare(fa, fb, crate::orbit::sub(pb, pa), &source) else { continue };
                if p.shift.mid.abs() > lens::longest_shift(p.baseline, slowest) {
                    continue;
                }
                let solution = |s: &lens::Solution| {
                    json!({ "same_side": s.same_side, "pi_e": triple(&s.pi_e), "speed_km_s": triple(&s.speed),
                        "mass_jupiter": s.mass_jupiter.as_ref().map(triple), "distance_kpc": s.distance_kpc.as_ref().map(triple) })
                };
                out.push(Row {
                    link_id: id::link("two_site_lens", &[a.event_id, b.event_id]),
                    hypothesis: "two_site_lens".into(),
                    score: -0.5 * p.chi2,
                    expected_false: f64::NAN,
                    orbit: None,
                    params: json!({ "baseline_au": p.baseline, "shift_days": triple(&p.shift), "chi2": p.chi2, "shared": p.shared,
                        "solutions": p.solutions.iter().map(solution).collect::<Vec<_>>() }),
                    members: vec![a.member(), b.member()],
                });
            }
        }
    }
    Ok((out, lost))
}

/// Telescope position at a time, from two exposures around it no more than ten days away.
fn interpolate(list: &[coverage::Exposure], near: &coverage::Exposure, t: f64) -> Option<V3> {
    if (near.time - t).abs() > 10.0 {
        return None;
    }
    // Another exposure on the other side, or else the nearest at least a tenth of a day from the first.
    let other = list
        .iter()
        .filter(|e| e.observer[0].is_finite() && (e.time - near.time).abs() > 0.1)
        .min_by(|x, y| ((x.time - t).abs() + if (x.time - t) * (near.time - t) > 0.0 { 5.0 } else { 0.0 }).total_cmp(&((y.time - t).abs() + if (y.time - t) * (near.time - t) > 0.0 { 5.0 } else { 0.0 })));
    let Some(o) = other else { return ((near.time - t).abs() < 0.2).then_some(near.observer) };
    let k = (t - near.time) / (o.time - near.time);
    Some(std::array::from_fn(|i| near.observer[i] + k * (o.observer[i] - near.observer[i])))
}
