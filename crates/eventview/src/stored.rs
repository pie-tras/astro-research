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
use std::collections::{HashMap, HashSet};
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

/// Options controlling how a photometry store is opened.
#[derive(Clone, Copy, Debug, Default)]
pub struct StoreOptions {
    /// Optional cap on image-less events (most significant first). `None` loads every event.
    pub limit: Option<usize>,
    /// When true, also load events with `vet_status == "reject"` for auditing.
    pub include_rejected: bool,
}

struct Curved {
    dataset: String,
    source_id: i64,
    band: String,
    time: (f64, f64),
}

struct StoreMeta {
    event_id: i64,
    dataset: String,
    band: String,
    vet_status: Option<String>,
}

struct ObjectsIndex {
    by_source: HashMap<(String, i64), Vec<i64>>,
    by_object: HashMap<i64, Vec<(String, i64)>>,
}

pub struct Stored {
    store: Store,
    runs: Runs,
    /// Indices into `self.runs.events()` for the leading image-backed entries of `self.events`.
    run_events: Vec<usize>,
    /// Accepted events of `runs`, then the rest.
    events: Vec<Event>,
    curved: Vec<Curved>,
    left_out: usize,
    has_objects: bool,
    objects: Mutex<Option<ObjectsIndex>>,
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

fn rank_snr(v: f64) -> f64 {
    let s = v.abs();
    if s.is_nan() { f64::NEG_INFINITY } else { s }
}

impl Stored {
    pub fn open(root: PathBuf) -> Result<Stored> {
        Self::open_with(root, StoreOptions::default())
    }

    pub fn open_with(root: PathBuf, options: StoreOptions) -> Result<Stored> {
        let store = Store::new(root);
        let has_objects = !store.files(Table::Objects, None)?.is_empty();
        let mut dirs: Vec<PathBuf> = Vec::new();
        let mut native: HashMap<(PathBuf, String), StoreMeta> = HashMap::new();
        let mut rejected_native: HashSet<(PathBuf, String)> = HashSet::new();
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
                let is_rejected = vet[i].as_deref() == Some("reject");
                if let (Some(run), Some(own)) = (&run[i], &own[i]) {
                    let dir = store.root.join(run);
                    if dir.join("events.parquet").exists() {
                        if !options.include_rejected && is_rejected {
                            rejected_native.insert((dir, own.clone()));
                            continue;
                        }
                        if !dirs.contains(&dir) {
                            dirs.push(dir.clone());
                        }
                        native.insert(
                            (dir, own.clone()),
                            StoreMeta {
                                event_id: id[i],
                                dataset: set[i].clone().unwrap_or_default(),
                                band: band[i].clone().unwrap_or_default(),
                                vet_status: vet[i].clone(),
                            },
                        );
                        continue;
                    }
                }
                if !options.include_rejected && is_rejected {
                    continue;
                }
                let (Some(source_id), Some(dataset), Some(band)) = (source[i], set[i].clone(), band[i].clone()) else { continue };
                let event = Event {
                    id: id[i].to_string(),
                    kind: kind[i].clone().unwrap_or_else(|| "unknown".into()),
                    dataset: format!("{dataset} {band}"),
                    band: Some(band.clone()),
                    store_event_id: Some(id[i]),
                    store_dataset: Some(dataset.clone()),
                    vet_status: vet[i].clone(),
                    ra: ra[i],
                    dec: dec[i],
                    significance: snr[i],
                    flux_label: "Flux (µJy)".into(),
                    baseline: f64::NAN,
                    time_scale: "TDB".into(),
                    sky: None,
                };
                rest.push((id[i], event, Curved { dataset, source_id, band, time: (start[i], end[i]) }));
            }
        }
        rest.sort_by(|a, b| rank_snr(b.1.significance).total_cmp(&rank_snr(a.1.significance)));
        let left_out = match options.limit.filter(|&n| n > 0) {
            Some(max) => {
                let extra = rest.len().saturating_sub(max);
                rest.truncate(max);
                extra
            }
            None => 0,
        };
        let runs = Runs::open(&dirs)?;
        let mut events = Vec::with_capacity(runs.events().len() + rest.len());
        let mut run_events = Vec::with_capacity(runs.events().len());
        let mut place = HashMap::new();
        for (run_idx, mut e) in runs.events().iter().cloned().enumerate() {
            let key = (runs.directory(run_idx).to_path_buf(), e.id.clone());
            if !options.include_rejected && rejected_native.contains(&key) {
                continue;
            }
            if let Some(meta) = native.get(&key) {
                e.vet_status = meta.vet_status.clone();
                e.store_event_id = Some(meta.event_id);
                e.store_dataset = (!meta.dataset.is_empty()).then(|| meta.dataset.clone());
                if !meta.band.is_empty() {
                    e.band = Some(meta.band.clone());
                }
                place.insert(meta.event_id, events.len());
            }
            run_events.push(run_idx);
            events.push(e);
        }
        let mut curved = Vec::with_capacity(rest.len());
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
        Ok(Stored { store, runs, run_events, events, curved, left_out, has_objects, objects: Mutex::new(None), links, listed, place })
    }

    /// Number of weaker image-less events omitted due to `StoreOptions::limit`.
    pub fn left_out(&self) -> usize {
        self.left_out
    }

    /// Lazily loads and indexes `Table::Objects`, excluding contaminating `"blend"` neighbors.
    fn objects_index(&self) -> Result<std::sync::MutexGuard<'_, Option<ObjectsIndex>>> {
        let mut guard = self.objects.lock().unwrap_or_else(|e| e.into_inner());
        if guard.is_none() {
            let mut by_source: HashMap<(String, i64), Vec<i64>> = HashMap::new();
            let mut by_object: HashMap<i64, Vec<(String, i64)>> = HashMap::new();
            for b in self.store.read(Table::Objects, None, &["object_id", "dataset", "source_id", "relation"], None)? {
                let (oid, ds, sid, rel) = (ids(&b, "object_id")?, texts(&b, "dataset")?, ids(&b, "source_id")?, texts(&b, "relation")?);
                for i in 0..oid.len() {
                    if rel[i].as_deref() == Some("blend") {
                        continue;
                    }
                    let Some(d) = &ds[i] else { continue };
                    let pair = (d.clone(), sid[i]);
                    let oids = by_source.entry(pair.clone()).or_default();
                    if !oids.contains(&oid[i]) {
                        oids.push(oid[i]);
                    }
                    let members = by_object.entry(oid[i]).or_default();
                    if !members.contains(&pair) {
                        members.push(pair);
                    }
                }
            }
            *guard = Some(ObjectsIndex { by_source, by_object });
        }
        Ok(guard)
    }

    /// Finds `(dataset, source_id)` members matched to `(dataset, source_id)` via `Table::Objects`.
    fn matched_sources(&self, dataset: &str, source_id: i64) -> Result<Vec<(String, i64)>> {
        let mut targets = vec![(dataset.to_string(), source_id)];
        if !self.has_objects {
            return Ok(targets);
        }
        let guard = self.objects_index()?;
        let Some(index) = guard.as_ref() else {
            return Ok(targets);
        };
        let Some(obj_ids) = index.by_source.get(&(dataset.to_string(), source_id)) else {
            return Ok(targets);
        };
        for oid in obj_ids {
            if let Some(members) = index.by_object.get(oid) {
                for pair in members {
                    if !targets.contains(pair) {
                        targets.push(pair.clone());
                    }
                }
            }
        }
        Ok(targets)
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
        if let Some(&run_idx) = self.run_events.get(event) {
            return self.runs.epochs(run_idx);
        }
        let c = &self.curved[event - self.run_events.len()];
        let targets = self.matched_sources(&c.dataset, c.source_id)?;
        let mut curves = Vec::new();
        for (ds, sid) in &targets {
            curves.extend(self.store.light_curves(ds, &[*sid], false)?);
        }
        let multi_dataset = curves.iter().any(|l| l.dataset != c.dataset);
        let label_for = |ds: &str, band: &str| {
            if multi_dataset { format!("{ds} {band}") } else { band.to_string() }
        };
        let primary_label = label_for(&c.dataset, &c.band);

        let mut out = Vec::new();
        for l in curves {
            let mut sorted: Vec<f64> = l
                .flux
                .iter()
                .zip(&l.flag)
                .filter(|(f, fl)| f.is_finite() && **fl == 0)
                .map(|(f, _)| *f)
                .collect();
            if sorted.is_empty() {
                sorted = l.flux.iter().copied().filter(|f| f.is_finite()).collect();
            }
            sorted.sort_by(f64::total_cmp);
            let middle = sorted.get(sorted.len() / 2).copied().unwrap_or(f64::NAN);
            let band_label = label_for(&l.dataset, &l.band);
            let is_event_band = l.dataset == c.dataset && l.band == c.band;
            for i in 0..l.time.len() {
                let mjd = EPOCH_MJD + l.time[i];
                if !mjd.is_finite() {
                    continue;
                }
                let snr = if l.flux_err[i].is_finite() && l.flux_err[i] > 0.0 {
                    (l.flux[i] - middle) / l.flux_err[i]
                } else {
                    f64::NAN
                };
                out.push(Epoch {
                    mjd,
                    band: band_label.clone(),
                    flux: l.flux[i],
                    flux_err: l.flux_err[i],
                    snr,
                    problem: (l.flag[i] != 0).then(|| format!("flag {}", l.flag[i])),
                    // Only the searched band itself was part of the detection; other bands are context.
                    detected: is_event_band && l.time[i] >= c.time.0 - 1e-6 && l.time[i] <= c.time.1 + 1e-6,
                    x: 0.0,
                    y: 0.0,
                    rings: Rings { aperture: 0.0, annulus_in: 0.0, annulus_out: 0.0 },
                    images: [None, None, None],
                });
            }
        }
        out.sort_by(|a, b| {
            a.mjd
                .total_cmp(&b.mjd)
                .then_with(|| (a.band != primary_label).cmp(&(b.band != primary_label)))
                .then_with(|| a.band.cmp(&b.band))
        });
        Ok(out)
    }
    fn image(&self, key: &ImageKey) -> Result<Image> {
        self.runs.image(key)
    }
    fn labels_path(&self, _event: usize) -> Option<PathBuf> {
        Some(self.store.root.join("labels.jsonl"))
    }
    fn all_labels_paths(&self) -> Vec<PathBuf> {
        vec![self.store.root.join("labels.jsonl")]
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
    open_with(root, StoreOptions::default())
}

/// Opens a store with explicit loading options.
pub fn open_with(root: PathBuf, options: StoreOptions) -> Result<Arc<Stored>> {
    Ok(Arc::new(Stored::open_with(root, options)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use arrow::array::{ArrayRef, BooleanArray, Float64Array, Int32Array, Int64Array, RecordBatch, StringArray};
    use parquet::{arrow::ArrowWriter, file::metadata::KeyValue, file::properties::WriterProperties};
    use photdata::column::{f64s, i32s, i64_opt, i64s, same, string_opt, strings};
    use photdata::store::Origin;

    fn origin(dataset: &str, section: &str) -> Origin {
        Origin { dataset: dataset.into(), section: section.into(), software: "test".into(), more: vec![] }
    }

    fn write_run_table(path: &std::path::Path, columns: Vec<(&str, ArrayRef)>) {
        let batch = RecordBatch::try_from_iter_with_nullable(columns.into_iter().map(|(n, c)| (n, c, true))).unwrap();
        let notes = [("format_version", "1"), ("dataset", "ecliptic"), ("instrument", "Roman WFI01"), ("filter", "F146"), ("flux_unit", "uJy")];
        let notes = notes.iter().map(|(k, v)| KeyValue::new(k.to_string(), v.to_string())).collect();
        let properties = WriterProperties::builder().set_key_value_metadata(Some(notes)).build();
        let mut w = ArrowWriter::try_new(std::fs::File::create(path).unwrap(), batch.schema(), Some(properties)).unwrap();
        w.write(&batch).unwrap();
        w.close().unwrap();
    }

    #[test]
    fn loads_all_bands_and_cross_matched_objects_on_shared_tdb_axis() {
        let root = std::env::temp_dir().join(format!("eventview-multiband-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);

        // Gaia star 42 measured in G, BP, RP.
        let gaia_meas = Table::Measurements
            .batch(vec![
                ("dataset", same("gaia_dr4", 6)),
                ("source_id", i64s([42; 6])),
                ("band", strings(["G", "G", "BP", "BP", "RP", "RP"])),
                ("time", f64s([10.0, 20.0, 10.0, 20.0, 10.0, 20.0])),
                ("flux", f64s([1000.0, 800.0, 400.0, 320.0, 1500.0, 1200.0])),
                ("flux_err", f64s([10.0; 6])),
                ("flag", i32s([0; 6])),
            ])
            .unwrap();
        store.write(Table::Measurements, &origin("gaia_dr4", "s0"), &gaia_meas).unwrap();

        // ZTF star 99 measured in zr.
        let ztf_meas = Table::Measurements
            .batch(vec![
                ("dataset", same("ztf", 2)),
                ("source_id", i64s([99, 99])),
                ("band", strings(["zr", "zr"])),
                ("time", f64s([15.0, 20.5])),
                ("flux", f64s([500.0, 410.0])),
                ("flux_err", f64s([5.0, 5.0])),
                ("flag", i32s([0, 0])),
            ])
            .unwrap();
        store.write(Table::Measurements, &origin("ztf", "s0"), &ztf_meas).unwrap();

        // Event triggered on Gaia G only, around time = 20.0.
        let events = Table::Events
            .batch(vec![
                ("event_id", i64s([1001])),
                ("healpix29", i64s([1])),
                ("dataset", same("gaia_dr4", 1)),
                ("band", same("G", 1)),
                ("search", same("dip", 1)),
                ("kind", same("dip", 1)),
                ("source_id", i64_opt([Some(42)])),
                ("ra", f64s([120.0])),
                ("dec", f64s([-30.0])),
                ("time_start", f64s([19.5])),
                ("time_peak", f64s([20.0])),
                ("time_end", f64s([21.0])),
                ("snr", f64s([20.0])),
                ("n_points", i32s([1])),
                ("vet_status", string_opt([Some("pass")])),
            ])
            .unwrap();
        store.write(Table::Events, &origin("gaia_dr4", "s0"), &events).unwrap();

        // First open without Objects table: should return G, BP, RP with crisp band names.
        let stored_single = Stored::open(root.clone()).unwrap();
        assert_eq!(stored_single.labels_path(0), Some(root.join("labels.jsonl")));
        assert_eq!(stored_single.events().len(), 1);
        assert_eq!(stored_single.events()[0].vet_status.as_deref(), Some("pass"));
        assert_eq!(stored_single.events()[0].band.as_deref(), Some("G"));
        assert_eq!(stored_single.events()[0].store_event_id, Some(1001));
        assert_eq!(stored_single.events()[0].store_dataset.as_deref(), Some("gaia_dr4"));
        let epochs = stored_single.epochs(0).unwrap();
        assert_eq!(epochs.len(), 6);
        let bands = crate::curve::bands(&epochs);
        assert_eq!(bands, vec!["G", "BP", "RP"]);
        assert!(epochs.windows(2).all(|w| w[0].mjd <= w[1].mjd));
        // Only the searched band (G) at time=20.0 is marked detected; BP/RP are context only.
        let detected_bands: Vec<&str> = epochs.iter().filter(|e| e.detected).map(|e| e.band.as_str()).collect();
        assert_eq!(detected_bands, vec!["G"]);

        // Now add Objects cross-match linking Gaia 42 and ZTF 99 into object_id 777,
        // plus a contaminating ZTF 100 "blend" neighbor sharing object_id 777 that must be excluded.
        let blend_meas = Table::Measurements
            .batch(vec![
                ("dataset", same("ztf", 2)),
                ("source_id", i64s([100, 100])),
                ("band", strings(["zr", "zr"])),
                ("time", f64s([16.0, 22.0])),
                ("flux", f64s([9000.0, 9100.0])),
                ("flux_err", f64s([5.0, 5.0])),
                ("flag", i32s([0, 0])),
            ])
            .unwrap();
        store.write(Table::Measurements, &origin("ztf", "s1"), &blend_meas).unwrap();

        let blend_event = Table::Events
            .batch(vec![
                ("event_id", i64s([1002])),
                ("healpix29", i64s([2])),
                ("dataset", same("ztf", 1)),
                ("band", same("zr", 1)),
                ("search", same("dip", 1)),
                ("kind", same("dip", 1)),
                ("source_id", i64_opt([Some(100)])),
                ("ra", f64s([120.0])),
                ("dec", f64s([-30.0])),
                ("time_start", f64s([15.5])),
                ("time_peak", f64s([16.0])),
                ("time_end", f64s([16.5])),
                ("snr", f64s([10.0])),
                ("n_points", i32s([1])),
                ("vet_status", string_opt([Some("pass")])),
            ])
            .unwrap();
        store.write(Table::Events, &origin("ztf", "s0"), &blend_event).unwrap();

        let objects = Table::Objects
            .batch(vec![
                ("object_id", i64s([777, 777, 777])),
                ("source_id", i64s([42, 99, 100])),
                ("dataset", strings(["gaia_dr4", "ztf", "ztf"])),
                ("band", strings(["G", "zr", "zr"])),
                ("relation", strings(["anchor", "match", "blend"])),
                ("probability", f64s([1.0, 0.99, 0.01])),
            ])
            .unwrap();
        store.write(Table::Objects, &origin("cross", "s0"), &objects).unwrap();

        let stored_multi = Stored::open(root.clone()).unwrap();
        assert_eq!(stored_multi.events().len(), 2);
        // Event 0 (highest SNR 20.0) is Gaia 42: includes ZTF 99 match, excludes ZTF 100 blend.
        let epochs = stored_multi.epochs(0).unwrap();
        assert_eq!(epochs.len(), 8);
        let bands = crate::curve::bands(&epochs);
        assert_eq!(bands, vec!["gaia_dr4 G", "gaia_dr4 BP", "gaia_dr4 RP", "ztf zr"]);
        assert!(epochs.iter().all(|e| e.flux < 5000.0), "blend star flux must not leak into matched band");
        assert!(epochs.windows(2).all(|w| w[0].mjd <= w[1].mjd));
        let detected_bands: Vec<&str> = epochs.iter().filter(|e| e.detected).map(|e| e.band.as_str()).collect();
        assert_eq!(detected_bands, vec!["gaia_dr4 G"]);

        // Event 1 (SNR 10.0) is blend star ZTF 100: must not pull in anchor Gaia 42 or match ZTF 99.
        let blend_epochs = stored_multi.epochs(1).unwrap();
        assert_eq!(blend_epochs.len(), 2);
        assert_eq!(crate::curve::bands(&blend_epochs), vec!["zr"]);
        assert!(blend_epochs.iter().all(|e| e.flux >= 9000.0));

        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn image_backed_store_events_respect_vet_status_and_carry_store_ids() {
        let root = std::env::temp_dir().join(format!("eventview-roman-vet-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let run_dir = root.join("runs/roman_wfi01");
        std::fs::create_dir_all(&run_dir).unwrap();

        // Mini diffphot run with 3 events (native IDs 601, 602, 603).
        write_run_table(&run_dir.join("events.parquet"), vec![
            ("event_id", Arc::new(Int64Array::from(vec![601, 602, 603]))),
            ("kind", Arc::new(StringArray::from(vec![Some("transient"), Some("transient"), Some("variable")]))),
            ("ra", Arc::new(Float64Array::from(vec![267.0, 267.1, 267.2]))),
            ("dec", Arc::new(Float64Array::from(vec![-29.0, -29.1, -29.2]))),
            ("snr", Arc::new(Float64Array::from(vec![15.0, 12.0, 18.0]))),
            ("ref_flux", Arc::new(Float64Array::from(vec![None, None, Some(100.0)]))),
            ("cutout_path", Arc::new(StringArray::from(vec![Option::<&str>::None; 3]))),
        ]);
        write_run_table(&run_dir.join("event_epochs.parquet"), vec![
            ("event_id", Arc::new(Int64Array::from(vec![601, 602, 603]))),
            ("epoch", Arc::new(Int32Array::from(vec![Some(0), Some(0), Some(0)]))),
            ("mjd_utc", Arc::new(Float64Array::from(vec![61001.0, 61002.0, 61003.0]))),
            ("x", Arc::new(Float64Array::from(vec![10.0, 20.0, 30.0]))),
            ("y", Arc::new(Float64Array::from(vec![10.0, 20.0, 30.0]))),
            ("r_ap", Arc::new(Float64Array::from(vec![2.0; 3]))),
            ("r_in", Arc::new(Float64Array::from(vec![4.0; 3]))),
            ("r_out", Arc::new(Float64Array::from(vec![6.0; 3]))),
            ("flux", Arc::new(Float64Array::from(vec![10.0, 20.0, 30.0]))),
            ("flux_err", Arc::new(Float64Array::from(vec![1.0; 3]))),
            ("rel_flux", Arc::new(Float64Array::from(vec![None, None, Some(1.3)]))),
            ("rel_flux_err", Arc::new(Float64Array::from(vec![0.1; 3]))),
            ("detected", Arc::new(BooleanArray::from(vec![true, true, true]))),
            ("flag", Arc::new(Int32Array::from(vec![Some(0); 3]))),
            ("plane", Arc::new(Int32Array::from(vec![Option::<i32>::None; 3]))),
        ]);
        write_run_table(&run_dir.join("images.parquet"), vec![
            ("epoch", Arc::new(Int32Array::from(vec![Some(0)]))),
            ("science_path", Arc::new(StringArray::from(vec![Option::<&str>::None]))),
            ("diff_path", Arc::new(StringArray::from(vec![Option::<&str>::None]))),
        ]);

        // Store Events table marks 601 and 602 as "reject", and 603 as "pass".
        let store = Store::new(&root);
        let events = Table::Events
            .batch(vec![
                ("event_id", i64s([90001, 90002, 90003])),
                ("healpix29", i64s([1, 2, 3])),
                ("dataset", same("roman_1083", 3)),
                ("band", same("F146", 3)),
                ("search", same("diffphot", 3)),
                ("kind", strings(["transient", "transient", "variable"])),
                ("ra", f64s([267.0, 267.1, 267.2])),
                ("dec", f64s([-29.0, -29.1, -29.2])),
                ("time_start", f64s([1.0, 2.0, 3.0])),
                ("time_peak", f64s([1.0, 2.0, 3.0])),
                ("time_end", f64s([1.0, 2.0, 3.0])),
                ("snr", f64s([15.0, 12.0, 18.0])),
                ("n_points", i32s([1, 1, 1])),
                ("vet_status", string_opt([Some("reject"), Some("reject"), Some("pass")])),
                ("run_path", string_opt([Some("runs/roman_wfi01"); 3])),
                ("native_id", string_opt([Some("601"), Some("602"), Some("603")])),
            ])
            .unwrap();
        store.write(Table::Events, &origin("roman_1083", "s0"), &events).unwrap();

        // Default excludes rejected image-backed events and copies store metadata + vet_status.
        let default_open = Stored::open(root.clone()).unwrap();
        assert_eq!(default_open.events().len(), 1);
        let e = &default_open.events()[0];
        assert_eq!(e.id, "603");
        assert_eq!(e.vet_status.as_deref(), Some("pass"));
        assert_eq!(e.store_event_id, Some(90003));
        assert_eq!(e.store_dataset.as_deref(), Some("roman_1083"));
        assert_eq!(e.band.as_deref(), Some("F146"));
        // Verify Stored::epochs maps filtered index 0 -> run event 603 (MJD 61003.0).
        let ep = default_open.epochs(0).unwrap();
        assert_eq!(ep.len(), 1);
        assert_eq!(ep[0].mjd, 61003.0);

        // With include_rejected, all 3 image-backed events appear with their exact vet_status.
        let with_rej = Stored::open_with(root.clone(), StoreOptions { limit: None, include_rejected: true }).unwrap();
        assert_eq!(with_rej.events().len(), 3);
        let statuses: Vec<(&str, Option<&str>, Option<i64>)> = with_rej
            .events()
            .iter()
            .map(|ev| (ev.id.as_str(), ev.vet_status.as_deref(), ev.store_event_id))
            .collect();
        assert_eq!(statuses, vec![("601", Some("reject"), Some(90001)), ("602", Some("reject"), Some(90002)), ("603", Some("pass"), Some(90003))]);

        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn limit_demotes_nan_and_ranks_by_abs_snr() {
        assert!(rank_snr(f64::NAN).total_cmp(&rank_snr(0.0)).is_lt());
        assert!(rank_snr(-50.0).total_cmp(&rank_snr(20.0)).is_gt());

        let root = std::env::temp_dir().join(format!("eventview-snr-rank-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);

        let events = Table::Events
            .batch(vec![
                ("event_id", i64s([1, 2, 3, 4])),
                ("healpix29", i64s([1, 2, 3, 4])),
                ("dataset", same("gaia_dr4", 4)),
                ("band", same("G", 4)),
                ("search", same("dip", 4)),
                ("kind", same("dip", 4)),
                ("source_id", i64_opt([Some(1), Some(2), Some(3), Some(4)])),
                ("ra", f64s([10.0; 4])),
                ("dec", f64s([-20.0; 4])),
                ("time_start", f64s([1.0; 4])),
                ("time_peak", f64s([2.0; 4])),
                ("time_end", f64s([3.0; 4])),
                ("snr", f64s([2.0, 8.0, -50.0, 20.0])),
                ("n_points", i32s([2; 4])),
                ("vet_status", string_opt([Some("pass"); 4])),
            ])
            .unwrap();
        store.write(Table::Events, &origin("gaia_dr4", "s0"), &events).unwrap();

        let capped = Stored::open_with(root.clone(), StoreOptions { limit: Some(2), include_rejected: false }).unwrap();
        let kept_ids: Vec<&str> = capped.events().iter().map(|e| e.id.as_str()).collect();
        assert_eq!(kept_ids, vec!["3", "4"]);
        assert_eq!(capped.left_out(), 2);

        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn loads_more_than_20k_events_and_respects_limit_and_rejected() {
        let root = std::env::temp_dir().join(format!("eventview-scale-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let store = Store::new(&root);

        let n = 22_500usize;
        let rejected = 500usize;
        let events = Table::Events
            .batch(vec![
                ("event_id", i64s(0..n as i64)),
                ("healpix29", i64s(0..n as i64)),
                ("dataset", same("gaia_dr4", n)),
                ("band", same("G", n)),
                ("search", same("dip", n)),
                ("kind", same("dip", n)),
                ("source_id", i64_opt((0..n as i64).map(Some))),
                ("ra", f64s(vec![10.0; n])),
                ("dec", f64s(vec![-20.0; n])),
                ("time_start", f64s(vec![1.0; n])),
                ("time_peak", f64s(vec![2.0; n])),
                ("time_end", f64s(vec![3.0; n])),
                ("snr", f64s((0..n).map(|i| 5.0 + i as f64 * 0.01))),
                ("n_points", i32s(vec![2; n])),
                ("vet_status", string_opt((0..n).map(|i| if i < rejected { Some("reject") } else { Some("pass") }))),
            ])
            .unwrap();
        store.write(Table::Events, &origin("gaia_dr4", "s0"), &events).unwrap();

        // Default opens all non-rejected events (> 20,000) without silent truncation.
        let all = Stored::open(root.clone()).unwrap();
        assert_eq!(all.events().len(), n - rejected);
        assert_eq!(all.left_out(), 0);

        // Including rejected loads all 22,500 rows.
        let with_rej = Stored::open_with(root.clone(), StoreOptions { limit: None, include_rejected: true }).unwrap();
        assert_eq!(with_rej.events().len(), n);
        assert_eq!(with_rej.events().iter().filter(|e| e.vet_status.as_deref() == Some("reject")).count(), rejected);

        // Explicit limit truncates to the strongest N and reports left_out.
        let capped = Stored::open_with(root.clone(), StoreOptions { limit: Some(100), include_rejected: false }).unwrap();
        assert_eq!(capped.events().len(), 100);
        assert_eq!(capped.left_out(), n - rejected - 100);
        assert!(capped.title().contains("21900 weaker events not listed"));

        std::fs::remove_dir_all(&root).unwrap();
    }
}
