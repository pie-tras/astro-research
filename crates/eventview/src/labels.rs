//! Append-only human vetting verdicts and notes saved alongside a store or run (`labels.jsonl`).
//!
//! Each line is a standalone JSON object written in a single buffer, recording the timestamp,
//! event identifiers (including store `store_event_id`, `store_dataset`, and `band` when present),
//! coordinates, verdict label (`null` when unlabeled or cleared), and optional free-text note.
//! On startup all backing files are replayed in order so the latest record per event wins.

use crate::model::Event;
use anyhow::{Context, Result};
use eframe::egui::Color32;
use serde_json::{Map, Value, json};
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

/// Human vetting verdict for an event.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Label {
    Real,
    Artifact,
    Variable,
    Flare,
    Lens,
    Mover,
}

impl Label {
    pub const ALL: [Label; 6] = [
        Label::Real,
        Label::Artifact,
        Label::Variable,
        Label::Flare,
        Label::Lens,
        Label::Mover,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Label::Real => "real",
            Label::Artifact => "artifact",
            Label::Variable => "variable",
            Label::Flare => "flare",
            Label::Lens => "lens",
            Label::Mover => "mover",
        }
    }

    pub fn title(self) -> &'static str {
        match self {
            Label::Real => "Real",
            Label::Artifact => "Artifact",
            Label::Variable => "Variable",
            Label::Flare => "Flare",
            Label::Lens => "Lens",
            Label::Mover => "Mover",
        }
    }

    pub fn shortcut(self) -> &'static str {
        match self {
            Label::Real => "1",
            Label::Artifact => "2",
            Label::Variable => "3",
            Label::Flare => "4",
            Label::Lens => "5",
            Label::Mover => "6",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "real" => Some(Label::Real),
            "artifact" => Some(Label::Artifact),
            "variable" => Some(Label::Variable),
            "flare" => Some(Label::Flare),
            "lens" => Some(Label::Lens),
            "mover" => Some(Label::Mover),
            _ => None,
        }
    }

    pub fn color(self) -> Color32 {
        match self {
            Label::Real => Color32::from_rgb(0x2e, 0xcc, 0x71),
            Label::Artifact => Color32::from_rgb(0xe7, 0x4c, 0x3c),
            Label::Variable => Color32::from_rgb(0x4e, 0xa1, 0xf3),
            Label::Flare => Color32::from_rgb(0xf3, 0x9c, 0x12),
            Label::Lens => Color32::from_rgb(0xc0, 0x74, 0xf0),
            Label::Mover => Color32::from_rgb(0x2d, 0xd4, 0xbf),
        }
    }
}

/// Active human verdict and/or note for one event.
///
/// Whenever stored in `LabelStore`, at least one of `label.is_some()` or `!note.is_empty()` holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verdict {
    pub label: Option<Label>,
    pub note: String,
}

impl Verdict {
    fn is_empty(&self) -> bool {
        self.label.is_none() && self.note.is_empty()
    }
}

/// Result of a verdict/note mutation, used to maintain labeled counts in O(1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mutation {
    pub had_label: bool,
    pub has_label: bool,
}

#[derive(Default)]
struct FileVerdicts {
    by_store: HashMap<i64, Verdict>,
    /// Keyed by `dataset` -> `event_id` so lookups borrow `&str` without allocating.
    by_native: HashMap<String, HashMap<String, Verdict>>,
}

impl FileVerdicts {
    fn is_empty(&self) -> bool {
        self.by_store.is_empty() && self.by_native.is_empty()
    }

    fn count_labeled(&self) -> usize {
        self.by_store.values().filter(|v| v.label.is_some()).count()
            + self.by_native.values().flat_map(HashMap::values).filter(|v| v.label.is_some()).count()
    }

    fn get_store(&self, store_event_id: i64) -> Option<&Verdict> {
        self.by_store.get(&store_event_id)
    }

    fn get_native(&self, dataset: &str, event_id: &str) -> Option<&Verdict> {
        self.by_native.get(dataset)?.get(event_id)
    }

    fn remove_native(&mut self, dataset: &str, event_id: &str) {
        if let Some(inner) = self.by_native.get_mut(dataset) {
            inner.remove(event_id);
            if inner.is_empty() {
                self.by_native.remove(dataset);
            }
        }
    }

    fn set_entry(&mut self, store_event_id: Option<i64>, dataset: &str, event_id: &str, verdict: Option<Verdict>) {
        match (store_event_id, verdict) {
            (Some(sid), Some(v)) => {
                // Upgrade any legacy native-keyed entry so the canonical store key owns it.
                self.remove_native(dataset, event_id);
                self.by_store.insert(sid, v);
            }
            (Some(sid), None) => {
                self.by_store.remove(&sid);
                self.remove_native(dataset, event_id);
            }
            (None, Some(v)) => {
                self.by_native.entry(dataset.to_string()).or_default().insert(event_id.to_string(), v);
            }
            (None, None) => {
                self.remove_native(dataset, event_id);
            }
        }
    }
}

#[derive(Clone, Debug)]
struct EventMeta {
    path: Option<PathBuf>,
    dataset: String,
    event_id: String,
    band: Option<String>,
    store_event_id: Option<i64>,
    store_dataset: Option<String>,
    kind: String,
    ra: f64,
    dec: f64,
}

impl EventMeta {
    fn from_event(e: &Event, path: Option<PathBuf>) -> Self {
        Self {
            path,
            dataset: e.dataset.clone(),
            event_id: e.id.clone(),
            band: e.band.clone(),
            store_event_id: e.store_event_id,
            store_dataset: e.store_dataset.clone(),
            kind: e.kind.clone(),
            ra: e.ra,
            dec: e.dec,
        }
    }
}

struct UndoEntry {
    meta: EventMeta,
    previous: Option<Verdict>,
}

/// In-memory index backed by one or more append-only `labels.jsonl` files.
pub struct LabelStore {
    /// Explicit `--labels PATH` override; when `None`, each event writes to its own `target` path.
    override_path: Option<PathBuf>,
    files: HashMap<PathBuf, FileVerdicts>,
    /// In-memory verdicts when no backing file path exists (e.g. synthetic demos).
    ephemeral: FileVerdicts,
    history: Vec<UndoEntry>,
    skipped_lines: usize,
    last_error: Option<String>,
}

impl LabelStore {
    /// Opens a single `labels.jsonl` sidecar (used for `--labels PATH`, single stores, and tests).
    pub fn open(path: Option<PathBuf>) -> Self {
        let mut store = Self {
            override_path: path.clone(),
            files: HashMap::new(),
            ephemeral: FileVerdicts::default(),
            history: Vec::new(),
            skipped_lines: 0,
            last_error: None,
        };
        if let Some(p) = path {
            store.load_if_exists(&p);
        }
        store
    }

    /// Opens and loads all per-directory `labels.jsonl` sidecars for a multi-run or store source.
    pub fn open_many(paths: Vec<PathBuf>) -> Self {
        let mut store = Self {
            override_path: None,
            files: HashMap::new(),
            ephemeral: FileVerdicts::default(),
            history: Vec::new(),
            skipped_lines: 0,
            last_error: None,
        };
        for p in paths {
            store.load_if_exists(&p);
        }
        store
    }

    fn load_if_exists(&mut self, path: &Path) {
        if path.exists()
            && let Err(e) = self.load(path)
        {
            self.last_error = Some(format!("Could not read {}: {e:#}", path.display()));
        }
    }

    fn bucket(&self, path: Option<&Path>) -> Option<&FileVerdicts> {
        match path {
            Some(p) => self.files.get(p),
            None => Some(&self.ephemeral),
        }
    }

    fn bucket_mut(&mut self, path: Option<&Path>) -> &mut FileVerdicts {
        match path {
            Some(p) => {
                if !self.files.contains_key(p) {
                    self.files.insert(p.to_path_buf(), FileVerdicts::default());
                }
                self.files.get_mut(p).expect("inserted above")
            }
            None => &mut self.ephemeral,
        }
    }

    fn load(&mut self, path: &Path) -> Result<()> {
        let file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
        let mut bucket = self.files.remove(path).unwrap_or_default();
        for line in BufReader::new(file).lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            let Ok(v) = serde_json::from_str::<Value>(trimmed) else {
                self.skipped_lines += 1;
                continue;
            };
            let Some(event_id) = v.get("event_id").and_then(Value::as_str) else {
                self.skipped_lines += 1;
                continue;
            };
            let dataset = v.get("dataset").and_then(Value::as_str).unwrap_or_default();
            let store_event_id = v.get("store_event_id").and_then(Value::as_i64);
            let label = match v.get("label") {
                Some(Value::Null) => None,
                Some(Value::String(s)) => match Label::parse(s) {
                    Some(l) => Some(l),
                    None => {
                        self.skipped_lines += 1;
                        continue;
                    }
                },
                _ => {
                    self.skipped_lines += 1;
                    continue;
                }
            };
            let note = v.get("note").and_then(Value::as_str).unwrap_or_default().trim().to_string();
            let verdict = Verdict { label, note };
            let next = (!verdict.is_empty()).then_some(verdict);
            bucket.set_entry(store_event_id, dataset, event_id, next);
        }
        if !bucket.is_empty() {
            self.files.insert(path.to_path_buf(), bucket);
        }
        Ok(())
    }

    /// Resolves the target file path for an event (CLI `--labels` override takes precedence).
    pub fn effective_path(&self, target: Option<&Path>) -> Option<PathBuf> {
        self.override_path.clone().or_else(|| target.map(Path::to_path_buf))
    }

    /// Number of stored entries that carry a human `Label` (excluding note-only entries).
    pub fn count(&self) -> usize {
        self.ephemeral.count_labeled() + self.files.values().map(FileVerdicts::count_labeled).sum::<usize>()
    }

    /// True if no labels or notes are stored.
    pub fn is_empty(&self) -> bool {
        self.ephemeral.is_empty() && self.files.values().all(FileVerdicts::is_empty)
    }

    pub fn skipped_lines(&self) -> usize {
        self.skipped_lines
    }

    pub fn last_error(&self) -> Option<&str> {
        self.last_error.as_deref()
    }

    pub fn can_undo(&self) -> bool {
        !self.history.is_empty()
    }

    pub fn get(&self, event: &Event, target: Option<&Path>) -> Option<&Verdict> {
        let bucket = self.bucket(self.override_path.as_deref().or(target))?;
        if let Some(store_event_id) = event.store_event_id
            && let Some(v) = bucket.get_store(store_event_id)
        {
            return Some(v);
        }
        bucket.get_native(&event.dataset, &event.id)
    }

    /// Assigns (or updates) the human verdict and note for `event`, persisting immediately.
    pub fn set(&mut self, event: &Event, target: Option<&Path>, label: Label, note: String) -> Result<Mutation> {
        self.apply(event, target, Some(Verdict { label: Some(label), note: note.trim().to_string() }))
    }

    /// Updates only the note on `event` (preserving any existing label, or storing a note-only record).
    pub fn set_note(&mut self, event: &Event, target: Option<&Path>, note: String) -> Result<Mutation> {
        let label = self.get(event, target).and_then(|v| v.label);
        let note = note.trim().to_string();
        let next = if label.is_none() && note.is_empty() { None } else { Some(Verdict { label, note }) };
        self.apply(event, target, next)
    }

    /// Clears any verdict and note on `event`, recording a null-label / empty-note entry.
    pub fn clear(&mut self, event: &Event, target: Option<&Path>) -> Result<Mutation> {
        self.apply(event, target, None)
    }

    fn apply(&mut self, event: &Event, target: Option<&Path>, next: Option<Verdict>) -> Result<Mutation> {
        let path = self.effective_path(target);
        let meta = EventMeta::from_event(event, path);
        let current = self.get_by_meta(&meta).cloned();
        let had_label = current.as_ref().and_then(|v| v.label).is_some();
        let has_label = next.as_ref().and_then(|v| v.label).is_some();
        if current == next {
            return Ok(Mutation { had_label, has_label });
        }
        self.record(&meta, next.as_ref())?;
        self.bucket_mut(meta.path.as_deref()).set_entry(meta.store_event_id, &meta.dataset, &meta.event_id, next);
        self.history.push(UndoEntry { meta, previous: current });
        Ok(Mutation { had_label, has_label })
    }

    fn get_by_meta(&self, meta: &EventMeta) -> Option<&Verdict> {
        let bucket = self.bucket(meta.path.as_deref())?;
        if let Some(store_event_id) = meta.store_event_id
            && let Some(v) = bucket.get_store(store_event_id)
        {
            return Some(v);
        }
        bucket.get_native(&meta.dataset, &meta.event_id)
    }

    /// Reverts the last verdict/note change and appends the restored state to the log.
    pub fn undo(&mut self) -> Result<Option<Mutation>> {
        let Some(entry) = self.history.last() else {
            return Ok(None);
        };
        let meta = entry.meta.clone();
        let previous = entry.previous.clone();
        let had_label = self.get_by_meta(&meta).and_then(|v| v.label).is_some();
        let has_label = previous.as_ref().and_then(|v| v.label).is_some();
        self.record(&meta, previous.as_ref())?;
        self.history.pop();
        self.bucket_mut(meta.path.as_deref()).set_entry(meta.store_event_id, &meta.dataset, &meta.event_id, previous);
        Ok(Some(Mutation { had_label, has_label }))
    }

    fn record(&mut self, meta: &EventMeta, verdict: Option<&Verdict>) -> Result<()> {
        let Some(path) = &meta.path else {
            self.last_error = None;
            return Ok(());
        };
        let res = append_jsonl(path, meta, verdict);
        match &res {
            Ok(()) => self.last_error = None,
            Err(e) => self.last_error = Some(format!("Could not save label: {e:#}")),
        }
        res
    }
}

fn append_jsonl(path: &Path, meta: &EventMeta, verdict: Option<&Verdict>) -> Result<()> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent).with_context(|| format!("cannot create {}", parent.display()))?;
    }
    let ra = meta.ra.is_finite().then_some(meta.ra);
    let dec = meta.dec.is_finite().then_some(meta.dec);
    let mut obj = Map::with_capacity(11);
    obj.insert("timestamp_utc".into(), json!(utc_timestamp_now()));
    obj.insert("dataset".into(), json!(meta.dataset));
    obj.insert("event_id".into(), json!(meta.event_id));
    if let Some(band) = &meta.band {
        obj.insert("band".into(), json!(band));
    }
    if let Some(sid) = meta.store_event_id {
        obj.insert("store_event_id".into(), json!(sid));
    }
    if let Some(sds) = &meta.store_dataset {
        obj.insert("store_dataset".into(), json!(sds));
    }
    obj.insert("kind".into(), json!(meta.kind));
    obj.insert("ra".into(), json!(ra));
    obj.insert("dec".into(), json!(dec));
    obj.insert("label".into(), json!(verdict.and_then(|v| v.label).map(Label::as_str)));
    obj.insert("note".into(), json!(verdict.map_or("", |v| v.note.as_str())));

    let mut needs_newline = false;
    if let Ok(mut existing) = File::open(path)
        && let Ok(stat) = existing.metadata()
        && stat.len() > 0
        && existing.seek(SeekFrom::End(-1)).is_ok()
    {
        let mut last = [0u8; 1];
        if existing.read_exact(&mut last).is_ok() && last[0] != b'\n' {
            needs_newline = true;
        }
    }
    // Build the entire record in memory so O_APPEND emits it in one write() syscall.
    let mut buf = Vec::with_capacity(256);
    if needs_newline {
        buf.push(b'\n');
    }
    serde_json::to_writer(&mut buf, &Value::Object(obj))?;
    buf.push(b'\n');

    let mut file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .with_context(|| format!("cannot write {}", path.display()))?;
    file.write_all(&buf)?;
    file.flush()?;
    Ok(())
}

fn utc_timestamp_now() -> String {
    let secs = SystemTime::now().duration_since(UNIX_EPOCH).unwrap_or_default().as_secs();
    format_unix_utc(secs)
}

/// Formats Unix epoch seconds as RFC 3339 UTC (`YYYY-MM-DDTHH:MM:SSZ`).
fn format_unix_utc(secs: u64) -> String {
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let hour = rem / 3600;
    let minute = (rem % 3600) / 60;
    let second = rem % 60;
    // Civil date from days since 1970-01-01 (Howard Hinnant).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = y + i64::from(m <= 2);
    format!("{year:04}-{m:02}-{d:02}T{hour:02}:{minute:02}:{second:02}Z")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample_event(id: &str, dataset: &str) -> Event {
        Event {
            id: id.into(),
            kind: "dip".into(),
            dataset: dataset.into(),
            band: Some("G".into()),
            store_event_id: None,
            store_dataset: None,
            vet_status: Some("pass".into()),
            ra: 267.125,
            dec: -29.25,
            significance: 14.5,
            flux_label: "Flux (µJy)".into(),
            baseline: f64::NAN,
            time_scale: "TDB".into(),
            sky: None,
        }
    }

    #[test]
    fn persists_reloads_overrides_clears_and_undoes() {
        let path = std::env::temp_dir().join(format!("eventview-labels-{}.jsonl", std::process::id()));
        let _ = std::fs::remove_file(&path);
        let e1 = sample_event("101", "gaia_dr4 G");
        let e2 = sample_event("101", "roman F146"); // same numeric id, different dataset

        let mut store = LabelStore::open(Some(path.clone()));
        assert_eq!(store.count(), 0);
        assert_eq!(store.set(&e1, None, Label::Lens, "achromatic bump".into()).unwrap(), Mutation { had_label: false, has_label: true });
        assert_eq!(store.set(&e2, None, Label::Artifact, "diffraction spike".into()).unwrap(), Mutation { had_label: false, has_label: true });
        // Override e1 with a new label and note.
        assert_eq!(store.set(&e1, None, Label::Real, "confirmed".into()).unwrap(), Mutation { had_label: true, has_label: true });
        assert_eq!(store.count(), 2);
        assert_eq!(store.get(&e1, None), Some(&Verdict { label: Some(Label::Real), note: "confirmed".into() }));

        // Undo reverts e1 back to Lens and appends a record.
        assert_eq!(store.undo().unwrap(), Some(Mutation { had_label: true, has_label: true }));
        assert_eq!(store.get(&e1, None), Some(&Verdict { label: Some(Label::Lens), note: "achromatic bump".into() }));

        // Clear e2 and verify reload reproduces the exact final state.
        assert_eq!(store.clear(&e2, None).unwrap(), Mutation { had_label: true, has_label: false });
        assert!(store.get(&e2, None).is_none());

        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.skipped_lines(), 0);
        assert_eq!(reloaded.count(), 1);
        assert_eq!(reloaded.get(&e1, None), Some(&Verdict { label: Some(Label::Lens), note: "achromatic bump".into() }));
        assert!(reloaded.get(&e2, None).is_none());

        // Append-only log should contain all 5 mutations.
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text.lines().count(), 5);
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn preserves_note_without_label_across_reload_and_undo() {
        let path = std::env::temp_dir().join(format!("eventview-labels-note-{}.jsonl", std::process::id()));
        let _ = std::fs::remove_file(&path);
        let e = sample_event("505", "gaia_dr4 G");

        let mut store = LabelStore::open(Some(path.clone()));
        // Save a note without assigning a label.
        assert_eq!(store.set_note(&e, None, "check ZTF cutout".into()).unwrap(), Mutation { had_label: false, has_label: false });
        assert_eq!(store.count(), 0, "note-only entry should not count as labeled");
        assert_eq!(store.get(&e, None), Some(&Verdict { label: None, note: "check ZTF cutout".into() }));

        // Reload must NOT treat label:null + non-empty note as cleared.
        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.skipped_lines(), 0);
        assert_eq!(reloaded.get(&e, None), Some(&Verdict { label: None, note: "check ZTF cutout".into() }));

        // Clearing removes the note-only entry; undo restores it.
        store.clear(&e, None).unwrap();
        assert!(store.get(&e, None).is_none());
        let reloaded_cleared = LabelStore::open(Some(path.clone()));
        assert!(reloaded_cleared.get(&e, None).is_none());

        store.undo().unwrap();
        assert_eq!(store.get(&e, None), Some(&Verdict { label: None, note: "check ZTF cutout".into() }));
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn isolates_multi_run_labels_per_directory_independent_of_order() {
        let base = std::env::temp_dir().join(format!("eventview-multirun-labels-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let run_a = base.join("run_a/labels.jsonl");
        let run_b = base.join("run_b/labels.jsonl");
        let e_a = sample_event("1", "WFI F146 field");
        let e_b = sample_event("1", "WFI F146 field"); // colliding id & dataset across two runs

        let mut store = LabelStore::open_many(vec![run_a.clone(), run_b.clone()]);
        store.set(&e_a, Some(&run_a), Label::Lens, "in run a".into()).unwrap();
        store.set(&e_b, Some(&run_b), Label::Artifact, "in run b".into()).unwrap();
        assert!(run_a.exists() && run_b.exists());

        // Reopen run_b alone: sees its own Artifact label, not run_a's Lens.
        let alone_b = LabelStore::open_many(vec![run_b.clone()]);
        assert_eq!(alone_b.get(&e_b, Some(&run_b)), Some(&Verdict { label: Some(Label::Artifact), note: "in run b".into() }));

        // Reopen in reversed order (run_b, run_a): both keep their own labels cleanly.
        let reversed = LabelStore::open_many(vec![run_b.clone(), run_a.clone()]);
        assert_eq!(reversed.get(&e_a, Some(&run_a)), Some(&Verdict { label: Some(Label::Lens), note: "in run a".into() }));
        assert_eq!(reversed.get(&e_b, Some(&run_b)), Some(&Verdict { label: Some(Label::Artifact), note: "in run b".into() }));

        std::fs::remove_dir_all(&base).unwrap();
    }

    #[test]
    fn writes_store_event_id_dataset_and_band_and_reads_legacy_lines() {
        let path = std::env::temp_dir().join(format!("eventview-labels-storeid-{}.jsonl", std::process::id()));
        let _ = std::fs::remove_file(&path);
        // Seed a legacy line without store_event_id.
        std::fs::write(&path, "{\"dataset\":\"Roman WFI01 F146 ecliptic\",\"event_id\":\"606\",\"label\":\"real\",\"note\":\"legacy\"}\n").unwrap();

        let mut e = sample_event("606", "Roman WFI01 F146 ecliptic");
        e.band = Some("F146".into());
        e.store_event_id = Some(6_004_989_378_081_241_622);
        e.store_dataset = Some("roman_1083".into());

        // Legacy line is still found via fallback.
        let mut store = LabelStore::open(Some(path.clone()));
        assert_eq!(store.get(&e, None), Some(&Verdict { label: Some(Label::Real), note: "legacy".into() }));

        // Updating writes store_event_id, store_dataset, and band to JSONL.
        store.set(&e, None, Label::Lens, "updated".into()).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let last: Value = serde_json::from_str(text.lines().last().unwrap()).unwrap();
        assert_eq!(last["store_event_id"].as_i64(), Some(6_004_989_378_081_241_622));
        assert_eq!(last["store_dataset"].as_str(), Some("roman_1083"));
        assert_eq!(last["band"].as_str(), Some("F146"));
        assert_eq!(last["event_id"].as_str(), Some("606"));

        // Reopen finds the verdict by store_event_id even if the display dataset name changes.
        let mut renamed = e.clone();
        renamed.dataset = "Roman WFI01 F146 renamed".into();
        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.count(), 1);
        assert_eq!(reloaded.get(&renamed, None), Some(&Verdict { label: Some(Label::Lens), note: "updated".into() }));

        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn tolerates_malformed_lines_and_non_finite_coords() {
        let path = std::env::temp_dir().join(format!("eventview-labels-bad-{}.jsonl", std::process::id()));
        // Intentionally omit trailing newline and include a JSON object missing the "label" key.
        std::fs::write(
            &path,
            "not json\n{\"event_id\":\"1\",\"label\":\"unknown\"}\n{\"dataset\":\"d\",\"event_id\":\"7\"}\n\n{\"dataset\":\"d\",\"event_id\":\"7\",\"label\":\"flare\",\"note\":\"ok\"}",
        )
        .unwrap();

        let mut store = LabelStore::open(Some(path.clone()));
        assert_eq!(store.skipped_lines(), 3);
        assert_eq!(store.count(), 1);
        let mut e = sample_event("9", "d");
        e.ra = f64::NAN;
        e.dec = f64::INFINITY;
        store.set(&e, None, Label::Mover, "".into()).unwrap();

        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.skipped_lines(), 3);
        assert_eq!(reloaded.count(), 2);
        assert_eq!(reloaded.get(&sample_event("7", "d"), None).and_then(|v| v.label), Some(Label::Flare));
        assert_eq!(reloaded.get(&e, None).and_then(|v| v.label), Some(Label::Mover));
        std::fs::remove_file(&path).unwrap();
    }

    #[test]
    fn write_failure_preserves_state_and_allows_retry() {
        let dir_path = std::env::temp_dir().join(format!("eventview-labels-err-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir_path);
        std::fs::create_dir_all(&dir_path).unwrap();

        // Pointing labels_path at an existing directory forces append_jsonl to fail cleanly.
        let mut store = LabelStore::open(Some(dir_path.clone()));
        let e = sample_event("42", "gaia_dr4 G");
        assert!(store.set(&e, None, Label::Real, "retry me".into()).is_err());
        assert!(store.last_error().is_some());
        assert!(store.get(&e, None).is_none(), "failed write must not mutate in-memory verdicts");
        assert!(!store.can_undo(), "failed write must not push undo history");

        // Removing the blocking directory allows retrying the exact same verdict cleanly.
        std::fs::remove_dir(&dir_path).unwrap();
        store.set(&e, None, Label::Real, "retry me".into()).unwrap();
        assert!(store.last_error().is_none());
        assert_eq!(store.get(&e, None), Some(&Verdict { label: Some(Label::Real), note: "retry me".into() }));
        assert!(store.can_undo());

        // Reload confirms the retried write persisted.
        let reloaded = LabelStore::open(Some(dir_path.clone()));
        assert_eq!(reloaded.get(&e, None), Some(&Verdict { label: Some(Label::Real), note: "retry me".into() }));
        std::fs::remove_file(&dir_path).unwrap();
    }

    #[test]
    fn formats_utc_timestamps_correctly() {
        assert_eq!(format_unix_utc(0), "1970-01-01T00:00:00Z");
        assert_eq!(format_unix_utc(1_798_845_005), "2027-01-01T23:10:05Z");
    }
}
