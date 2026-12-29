//! Events and links from the common photometry tables (`docs/photometry-format.md`).
//!
//! Events that came from a `diffphot` run open with that run's images. All others show their light curve only.

use crate::link_demo::path;
use crate::links::{Curve, CurvePoint, Detail, Link, LinkSource, Member};
use crate::model::{Epoch, Event, EventSource, ImageKey, Rings};
use crate::image::Image;
use crate::run::Runs;
use anyhow::{Context, Result, bail};
use correlate::orbit::direction;
use correlate::tables::{self, Row};
use correlate::track::Exposure;
use photdata::column::{ids, integers, numbers, texts};
use photdata::coverage;
use photdata::schema::Table;
use photdata::store::Store;
use photdata::time::EPOCH_MJD;
use serde_json::Value;
use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;

/// Events without images that are listed, most significant first.
const MOST: usize = 20_000;

struct Curved {
    dataset: String,
    source_id: i64,
    band: String,
    time: (f64, f64),
}

pub struct Stored {
    store: Store,
    runs: Runs,
    /// Those of `runs`, then the rest.
    events: Vec<Event>,
    curved: Vec<Curved>,
    left_out: usize,
    links: Vec<Row>,
    listed: Vec<Link>,
    /// Row of `events` by event_id.
    place: HashMap<i64, usize>,
}

fn hypothesis(name: &str, known: bool) -> &str {
    match name {
        "occultation_track" if known => "Known track",
        "occultation_track" => "Unknown orbit",
        "moving_object" => "Moving object",
        "two_site_lens" => "Lens from two places",
        "same_object" => "Same star, several telescopes",
        other => other,
    }
}

impl Stored {
    pub fn open(root: PathBuf) -> Result<Stored> {
        let store = Store::new(root);
        let mut dirs: Vec<PathBuf> = Vec::new();
        let mut native: HashMap<(PathBuf, String), i64> = HashMap::new();
        let mut rest: Vec<(i64, Event, Curved)> = Vec::new();
        let names = ["event_id", "dataset", "band", "kind", "source_id", "ra", "dec", "snr", "time_start", "time_end", "vet_status", "run_path", "native_id"];
        for b in store.read(Table::Events, None, &names, None)? {
            let id = ids(&b, "event_id")?;
            let t = |c| texts(&b, c);
            let (set, band, kind, vet, run, own) = (t("dataset")?, t("band")?, t("kind")?, t("vet_status")?, t("run_path")?, t("native_id")?);
            let source = integers(&b, "source_id")?;
            let n = |c| numbers(&b, c);
            let (ra, dec, snr, start, end) = (n("ra")?, n("dec")?, n("snr")?, n("time_start")?, n("time_end")?);
            for i in 0..id.len() {
                if let (Some(run), Some(own)) = (&run[i], &own[i]) {
                    let dir = store.root.join(run);
                    if dir.join("events.parquet").exists() {
                        if !dirs.contains(&dir) {
                            dirs.push(dir.clone());
                        }
                        native.insert((dir, own.clone()), id[i]);
                        continue;
                    }
                }
                if vet[i].as_deref() == Some("reject") {
                    continue;
                }
                let (Some(source_id), Some(dataset), Some(band)) = (source[i], set[i].clone(), band[i].clone()) else { continue };
                let status = vet[i].as_ref().map_or(String::new(), |v| format!(" ({v})"));
                let event = Event {
                    id: id[i].to_string(),
                    kind: format!("{}{status}", kind[i].as_deref().unwrap_or("unknown")),
                    dataset: format!("{dataset} {band}"),
                    ra: ra[i],
                    dec: dec[i],
                    significance: snr[i],
                    flux_label: "Flux (µJy)".into(),
                    baseline: 0.0,
                    time_scale: "TDB".into(),
                    sky: None,
                };
                rest.push((id[i], event, Curved { dataset, source_id, band, time: (start[i], end[i]) }));
            }
        }
        rest.sort_by(|a, b| b.1.significance.total_cmp(&a.1.significance));
        let left_out = rest.len().saturating_sub(MOST);
        rest.truncate(MOST);
        let runs = Runs::open(&dirs)?;
        let mut events = runs.events().to_vec();
        let mut place = HashMap::new();
        for (i, e) in events.iter().enumerate() {
            if let Some(&id) = native.get(&(runs.directory(i).to_path_buf(), e.id.clone())) {
                place.insert(id, i);
            }
        }
        let mut curved = Vec::new();
        for (id, e, c) in rest {
            place.insert(id, events.len());
            events.push(e);
            curved.push(c);
        }
        let links = tables::read(&store)?;
        let listed = links
            .iter()
            .map(|l| Link {
                id: l.link_id.to_string(),
                kind: hypothesis(&l.hypothesis, l.params.get("object").is_some()).into(),
                members: l.members.len(),
                score: l.score,
                expected_false: Some(l.expected_false).filter(|f| f.is_finite()),
            })
            .collect();
        Ok(Stored { store, runs, events, curved, left_out, links, listed, place })
    }

    fn curve(&self, dataset: &str, source_id: i64, band: Option<&str>, name: String) -> Result<Curve> {
        let mut all = self.store.light_curves(dataset, &[source_id], true)?;
        all.retain(|l| band.is_none_or(|b| b == l.band));
        // Transients have no normal flux to divide by.
        let best = all.into_iter().max_by_key(|l| l.time.len()).unwrap_or_default();
        let points = (0..best.time.len())
            .filter(|&i| best.flag[i] == 0)
            .map(|i| CurvePoint { mjd: EPOCH_MJD + best.time[i], flux: best.flux[i], flux_err: best.flux_err[i], member: false })
            .collect();
        Ok(Curve { name, points, model: Vec::new() })
    }

    /// The flux of a moving object at each of its detections, relative to its mean in each band.
    fn moving_curve(&self, l: &Row, datasets: &[String]) -> Result<Curve> {
        let near = |a: f64, b: f64| (a - b).abs() < 3e-3;
        let mut rows: Vec<(String, CurvePoint)> = Vec::new();
        let exposures: Vec<i64> = l.members.iter().filter_map(|m| m.exposure_id).collect();
        for set in datasets {
            for b in self.store.read(Table::Detections, Some(set), &["exposure_id", "band", "time", "ra", "dec", "flux", "flux_err"], None)? {
                let (e, band) = (ids(&b, "exposure_id")?, texts(&b, "band")?);
                let n = |c| numbers(&b, c);
                let (t, ra, dec, f, s) = (n("time")?, n("ra")?, n("dec")?, n("flux")?, n("flux_err")?);
                for i in (0..e.len()).filter(|&i| exposures.contains(&e[i])) {
                    // Within a tenth of an arcsecond of the predicted place in that exposure.
                    let mine = l.members.iter().any(|m| m.exposure_id == Some(e[i]) && near(m.time, t[i]) && (m.ra - ra[i]).abs() < 3e-5 && (m.dec - dec[i]).abs() < 3e-5);
                    if mine && f[i].is_finite() {
                        rows.push((band[i].clone().unwrap_or_default(), CurvePoint { mjd: EPOCH_MJD + t[i], flux: f[i], flux_err: s[i], member: true }));
                    }
                }
            }
        }
        let mut mean: HashMap<String, (f64, f64)> = HashMap::new();
        for (b, p) in &rows {
            let w = p.flux_err.powi(-2);
            let m = mean.entry(b.clone()).or_default();
            (m.0, m.1) = (m.0 + w * p.flux, m.1 + w);
        }
        let mut points: Vec<CurvePoint> = rows
            .into_iter()
            .map(|(b, p)| {
                let m = mean[&b].0 / mean[&b].1;
                CurvePoint { flux: p.flux / m, flux_err: p.flux_err / m, ..p }
            })
            .collect();
        points.sort_by(|a, b| a.mjd.total_cmp(&b.mjd));
        Ok(Curve { name: "Object".into(), points, model: Vec::new() })
    }
}

impl EventSource for Stored {
    fn title(&self) -> String {
        let name = self.store.root.file_name().map_or("Store".into(), |n| n.to_string_lossy().into_owned());
        if self.left_out > 0 { format!("{name} ({} weaker events not listed)", self.left_out) } else { name }
    }
    fn events(&self) -> &[Event] {
        &self.events
    }
    fn epochs(&self, event: usize) -> Result<Vec<Epoch>> {
        let with_images = self.runs.events().len();
        if event < with_images {
            return self.runs.epochs(event);
        }
        let c = &self.curved[event - with_images];
        let mut out = Vec::new();
        for l in self.store.light_curves(&c.dataset, &[c.source_id], false)?.into_iter().filter(|l| l.band == c.band) {
            let mut sorted: Vec<f64> = l.flux.iter().copied().filter(|f| f.is_finite()).collect();
            sorted.sort_by(f64::total_cmp);
            let middle = sorted.get(sorted.len() / 2).copied().unwrap_or(f64::NAN);
            for i in 0..l.time.len() {
                out.push(Epoch {
                    mjd: EPOCH_MJD + l.time[i],
                    band: l.band.clone(),
                    flux: l.flux[i],
                    flux_err: l.flux_err[i],
                    snr: (l.flux[i] - middle) / l.flux_err[i],
                    problem: (l.flag[i] != 0).then(|| format!("flag {}", l.flag[i])),
                    detected: l.time[i] >= c.time.0 - 1e-6 && l.time[i] <= c.time.1 + 1e-6,
                    x: 0.0,
                    y: 0.0,
                    rings: Rings { aperture: 0.0, annulus_in: 0.0, annulus_out: 0.0 },
                    images: [None, None, None],
                });
            }
        }
        out.sort_by(|a, b| a.mjd.total_cmp(&b.mjd));
        Ok(out)
    }
    fn image(&self, key: &ImageKey) -> Result<Image> {
        self.runs.image(key)
    }
}

/// `[middle, low, high]` as text.
fn triple(v: Option<&Value>, unit: &str) -> Option<String> {
    let a: Vec<f64> = v?.as_array()?.iter().filter_map(Value::as_f64).collect();
    let [m, lo, hi] = a[..] else { return None };
    Some(format!("{m:.3} ({lo:.3} to {hi:.3}) {unit}"))
}

fn facts(l: &Row) -> Vec<(String, String)> {
    let n = |k: &str| l.params.get(k).and_then(Value::as_f64);
    let mut out: Vec<(String, String)> = Vec::new();
    let mut add = |k: &str, v: Option<String>| {
        if let Some(v) = v {
            out.push((k.into(), v));
        }
    };
    add("Object", l.params.get("object").and_then(Value::as_str).map(String::from));
    add("Distance", n("distance_au").map(|d| n("distance_err_au").map_or(format!("{d:.1} au"), |e| format!("{d:.1} ± {e:.1} au"))));
    add("Diameter", n("diameter_km").map(|d| format!("{d:.0} km ({:.0} to {:.0})", n("diameter_low_km").unwrap_or(d), n("diameter_high_km").unwrap_or(d))));
    add("Best side track", n("best_side_track").map(|v| format!("{v:.1}")));
    add("Fit", n("chi2").and_then(|c| Some(format!("chi² {c:.0} for {:.0} free", n("free").or(n("shared"))?))));
    add("Searched", n("searched").map(|v| format!("{v:.0}")));
    add("Time shift", triple(l.params.get("shift_days"), "days"));
    for s in l.params.get("solutions").and_then(Value::as_array).into_iter().flatten() {
        let side = if s.get("same_side") == Some(&Value::Bool(true)) { "Same side" } else { "Opposite sides" };
        let parts = [triple(s.get("mass_jupiter"), "Jupiter masses"), triple(s.get("distance_kpc"), "kpc")];
        let text = parts.into_iter().flatten().collect::<Vec<_>>().join(", ");
        add(side, if text.is_empty() { triple(s.get("pi_e"), "parallax") } else { Some(text) });
    }
    out
}

impl LinkSource for Stored {
    fn links(&self) -> &[Link] {
        &self.listed
    }

    fn detail(&self, link: usize) -> Result<Detail> {
        let l = self.links.get(link).context("no such link")?;
        if l.members.is_empty() {
            bail!("The table link_members has no rows for this link");
        }
        let mut d = Detail { facts: facts(l), overlay: l.hypothesis != "occultation_track", ..Default::default() };
        let mut datasets: Vec<String> = l.members.iter().filter_map(|m| m.dataset.clone()).collect();
        datasets.sort();
        datasets.dedup();
        if let Some(o) = &l.orbit {
            let (first, last) = (l.members[0].time, l.members[l.members.len() - 1].time);
            let mut seen = Vec::new();
            for set in &datasets {
                for e in coverage::exposures(&self.store, Some(set))? {
                    // The orbit is only good near the events that made it.
                    if e.observer[0].is_finite() && e.time >= first - 1.0 && e.time <= last + 1.0 {
                        let towards = direction(l.members[0].ra, l.members[0].dec);
                        seen.push(Exposure { time: tables::at_telescope(&e, towards), seconds: 0.0, observer: e.observer });
                    }
                }
            }
            d.path = path(o, &seen, EPOCH_MJD);
        }
        let moving = l.hypothesis == "moving_object";
        let whole = l.hypothesis != "occultation_track";
        if moving {
            d.curves.push(self.moving_curve(l, &datasets)?);
        }
        let mut drawn: HashMap<(String, i64), usize> = HashMap::new();
        for m in &l.members {
            let mjd = EPOCH_MJD + m.time;
            let mut curve = moving.then_some(0);
            if let (Some(set), Some(source)) = (&m.dataset, m.source_id) {
                let key = (set.clone(), source);
                if whole && drawn.contains_key(&key) {
                    curve = Some(drawn[&key]);
                } else {
                    let mut c = self.curve(set, source, None, if whole { set.clone() } else { format!("Star {source}") })?;
                    if !whole {
                        // Two hours on each side, with the predicted dip.
                        c.points.retain(|p| (p.mjd - mjd).abs() < 2.0 / 24.0);
                        c.model = c.points.iter().map(|p| [p.mjd, if (p.mjd - mjd).abs() < 1e-4 && m.weight.is_finite() { 1.0 - m.weight } else { 1.0 }]).collect();
                    }
                    drawn.insert(key, d.curves.len());
                    curve = Some(d.curves.len());
                    d.curves.push(c);
                }
            }
            if let Some(p) = curve.and_then(|c| d.curves[c].points.iter_mut().min_by(|a, b| (a.mjd - mjd).abs().total_cmp(&(b.mjd - mjd).abs()))) {
                p.member |= (p.mjd - mjd).abs() < 1e-3;
            }
            let name = match (&m.dataset, m.source_id) {
                (Some(set), Some(s)) => format!("{set} star {s}"),
                (Some(set), None) => format!("{set} detection"),
                _ => "Event".into(),
            };
            d.members.push(Member {
                name,
                mjd,
                ra: m.ra,
                dec: m.dec,
                residual: None,
                distance: Some(m.residual).filter(|r| r.is_finite()),
                sigma: None,
                curve,
                event: m.event_id.and_then(|e| self.place.get(&e).copied()),
            });
        }
        Ok(d)
    }
}

/// Opens a store as both the event list and the list of links.
pub fn open(root: PathBuf) -> Result<Arc<Stored>> {
    Ok(Arc::new(Stored::open(root)?))
}
