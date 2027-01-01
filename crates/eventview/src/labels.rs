//! Append-only human vetting verdicts saved alongside a store or run (`labels.jsonl`).
//!
//! Each line is a standalone JSON object recording the timestamp, event identifier, coordinates,
//! verdict label (`null` when cleared), and optional free-text note. On startup the file is
//! replayed in order so the latest record for each `(dataset, event_id)` wins.

use crate::model::Event;
use anyhow::{Context, Result};
use eframe::egui::Color32;
use serde_json::{Value, json};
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

/// Active human verdict and optional note for one event.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Verdict {
    pub label: Label,
    pub note: String,
}

#[derive(Clone, Debug)]
struct EventMeta {
    dataset: String,
    event_id: String,
    kind: String,
    ra: f64,
    dec: f64,
}

impl EventMeta {
    fn from_event(e: &Event) -> Self {
        Self { dataset: e.dataset.clone(), event_id: e.id.clone(), kind: e.kind.clone(), ra: e.ra, dec: e.dec }
    }

    fn key(&self) -> (String, String) {
        (self.dataset.clone(), self.event_id.clone())
    }
}

struct UndoEntry {
    meta: EventMeta,
    previous: Option<Verdict>,
}

/// In-memory index backed by an optional append-only `labels.jsonl` file.
pub struct LabelStore {
    path: Option<PathBuf>,
    verdicts: HashMap<(String, String), Verdict>,
    history: Vec<UndoEntry>,
    skipped_lines: usize,
    last_error: Option<String>,
}

impl LabelStore {
    /// Opens an existing `labels.jsonl` sidecar if present, or starts empty.
    pub fn open(path: Option<PathBuf>) -> Self {
        let mut store = Self {
            path,
            verdicts: HashMap::new(),
            history: Vec::new(),
            skipped_lines: 0,
            last_error: None,
        };
        if let Some(p) = store.path.clone()
            && p.exists()
            && let Err(e) = store.load(&p)
        {
            store.last_error = Some(format!("Could not read {}: {e:#}", p.display()));
        }
        store
    }

    fn load(&mut self, path: &Path) -> Result<()> {
        let file = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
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
            let dataset = v.get("dataset").and_then(Value::as_str).unwrap_or_default().to_string();
            let key = (dataset, event_id.to_string());
            match v.get("label") {
                Some(Value::Null) => {
                    self.verdicts.remove(&key);
                }
                Some(Value::String(s)) => match Label::parse(s) {
                    Some(label) => {
                        let note = v.get("note").and_then(Value::as_str).unwrap_or_default().to_string();
                        self.verdicts.insert(key, Verdict { label, note });
                    }
                    None => {
                        self.skipped_lines += 1;
                    }
                },
                _ => {
                    self.skipped_lines += 1;
                }
            }
        }
        Ok(())
    }

    pub fn path(&self) -> Option<&Path> {
        self.path.as_deref()
    }

    pub fn count(&self) -> usize {
        self.verdicts.len()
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

    pub fn get(&self, event: &Event) -> Option<&Verdict> {
        self.verdicts.get(&(event.dataset.clone(), event.id.clone()))
    }

    /// Assigns (or updates) the human verdict and note for `event`, persisting immediately.
    pub fn set(&mut self, event: &Event, label: Label, note: String) -> Result<()> {
        let meta = EventMeta::from_event(event);
        let key = meta.key();
        let next = Verdict { label, note: note.trim().to_string() };
        if self.verdicts.get(&key) == Some(&next) {
            return Ok(());
        }
        self.record(&meta, Some(&next))?;
        let previous = self.verdicts.insert(key, next);
        self.history.push(UndoEntry { meta, previous });
        Ok(())
    }

    /// Clears any verdict on `event`, recording a null-label entry in the append-only log.
    pub fn clear(&mut self, event: &Event) -> Result<()> {
        let meta = EventMeta::from_event(event);
        let key = meta.key();
        if !self.verdicts.contains_key(&key) {
            return Ok(());
        }
        self.record(&meta, None)?;
        let previous = self.verdicts.remove(&key);
        self.history.push(UndoEntry { meta, previous });
        Ok(())
    }

    /// Reverts the last verdict change and appends the restored state to the log.
    /// Returns the `(dataset, event_id)` that was reverted, if any.
    pub fn undo(&mut self) -> Result<Option<(String, String)>> {
        let Some(entry) = self.history.last() else {
            return Ok(None);
        };
        let meta = entry.meta.clone();
        let previous = entry.previous.clone();
        self.record(&meta, previous.as_ref())?;
        self.history.pop();
        let key = meta.key();
        match previous {
            Some(v) => {
                self.verdicts.insert(key.clone(), v);
            }
            None => {
                self.verdicts.remove(&key);
            }
        }
        Ok(Some(key))
    }

    fn record(&mut self, meta: &EventMeta, verdict: Option<&Verdict>) -> Result<()> {
        let Some(path) = &self.path else {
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
    let line = json!({
        "timestamp_utc": utc_timestamp_now(),
        "dataset": meta.dataset,
        "event_id": meta.event_id,
        "kind": meta.kind,
        "ra": ra,
        "dec": dec,
        "label": verdict.map(|v| v.label.as_str()),
        "note": verdict.map_or("", |v| v.note.as_str()),
    });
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
    let mut file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .with_context(|| format!("cannot write {}", path.display()))?;
    if needs_newline {
        writeln!(file)?;
    }
    writeln!(file, "{line}")?;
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
        store.set(&e1, Label::Lens, "achromatic bump".into()).unwrap();
        store.set(&e2, Label::Artifact, "diffraction spike".into()).unwrap();
        // Override e1 with a new label and note.
        store.set(&e1, Label::Real, "confirmed".into()).unwrap();
        assert_eq!(store.count(), 2);
        assert_eq!(store.get(&e1), Some(&Verdict { label: Label::Real, note: "confirmed".into() }));

        // Undo reverts e1 back to Lens and appends a record.
        let reverted = store.undo().unwrap();
        assert_eq!(reverted, Some(("gaia_dr4 G".into(), "101".into())));
        assert_eq!(store.get(&e1), Some(&Verdict { label: Label::Lens, note: "achromatic bump".into() }));

        // Clear e2 and verify reload reproduces the exact final state.
        store.clear(&e2).unwrap();
        assert!(store.get(&e2).is_none());

        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.skipped_lines(), 0);
        assert_eq!(reloaded.count(), 1);
        assert_eq!(reloaded.get(&e1), Some(&Verdict { label: Label::Lens, note: "achromatic bump".into() }));
        assert!(reloaded.get(&e2).is_none());

        // Append-only log should contain all 5 mutations.
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text.lines().count(), 5);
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
        store.set(&e, Label::Mover, "".into()).unwrap();

        let reloaded = LabelStore::open(Some(path.clone()));
        assert_eq!(reloaded.skipped_lines(), 3);
        assert_eq!(reloaded.count(), 2);
        assert_eq!(reloaded.get(&sample_event("7", "d")).map(|v| v.label), Some(Label::Flare));
        assert_eq!(reloaded.get(&e).map(|v| v.label), Some(Label::Mover));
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
        assert!(store.set(&e, Label::Real, "retry me".into()).is_err());
        assert!(store.last_error().is_some());
        assert!(store.get(&e).is_none(), "failed write must not mutate in-memory verdicts");
        assert!(!store.can_undo(), "failed write must not push undo history");

        // Removing the blocking directory allows retrying the exact same verdict cleanly.
        std::fs::remove_dir(&dir_path).unwrap();
        store.set(&e, Label::Real, "retry me".into()).unwrap();
        assert!(store.last_error().is_none());
        assert_eq!(store.get(&e), Some(&Verdict { label: Label::Real, note: "retry me".into() }));
        assert!(store.can_undo());

        // Reload confirms the retried write persisted.
        let reloaded = LabelStore::open(Some(dir_path.clone()));
        assert_eq!(reloaded.get(&e), Some(&Verdict { label: Label::Real, note: "retry me".into() }));
        std::fs::remove_file(&dir_path).unwrap();
    }

    #[test]
    fn formats_utc_timestamps_correctly() {
        assert_eq!(format_unix_utc(0), "1970-01-01T00:00:00Z");
        assert_eq!(format_unix_utc(1_798_845_005), "2027-01-01T23:10:05Z");
    }
}
