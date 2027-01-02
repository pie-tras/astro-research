//! The window: event list, image panels, light curve.

use crate::curve::{self, PlotOptions};
use crate::frames::{Frames, Slot};
use crate::gpu::Gpu;
use crate::labels::{Label, LabelStore, Mutation, Verdict};
use crate::link_view::{Action, LinkView};
use crate::links::LinkSource;
use crate::model::{Epoch, Event, EventSource, Plane};
use crate::panels::{self, LimitCache, Scene, Settings};
use crate::theme;
use crate::view::View;
use eframe::egui::{self, Align, Button, CentralPanel, Color32, ComboBox, DragValue, Frame, Key, Layout, Margin, Panel, RichText, ScrollArea, Sense, Slider, Stroke, TextEdit, Ui, vec2};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

const PAGE_SIZE: usize = 1000;

#[derive(Clone, Copy, PartialEq)]
enum Fit {
    Event,
    Frame,
}

#[derive(Clone, PartialEq, Eq)]
enum StatusFilter {
    All,
    Unlabeled,
    Labeled,
    Human(Label),
    Vet(String),
}

impl StatusFilter {
    fn text(&self) -> String {
        match self {
            StatusFilter::All => "All statuses".into(),
            StatusFilter::Unlabeled => "Unlabeled".into(),
            StatusFilter::Labeled => "Any human label".into(),
            StatusFilter::Human(l) => format!("Label: {}", l.title()),
            StatusFilter::Vet(v) => format!("Vet: {v}"),
        }
    }
}

pub struct App {
    /// The page for linked events, if there are any.
    pub links: Option<LinkView>,
    pub show_links: bool,
    source: Arc<dyn EventSource>,
    frames: Frames,
    settings: Settings,
    labels: LabelStore,
    /// Cached single sidecar path when all events share one directory (avoids per-event PathBuf allocations on 1M+ lists).
    single_labels_path: Option<PathBuf>,
    multi_labels_paths: bool,

    /// All event indices pre-sorted by descending significance.
    order: Vec<usize>,
    /// Pre-lowercased text per event for fast zero-allocation filtering over >100k events.
    search_keys: Vec<String>,
    filter: String,
    kind: Option<String>,
    kinds: Vec<String>,
    dataset: Option<String>,
    datasets: Vec<String>,
    status_filter: StatusFilter,
    vet_statuses: Vec<String>,
    min_snr: f64,
    /// Events that pass the filter, most significant first.
    listed: Vec<usize>,
    /// Last known position of `self.event` in `listed`, so navigation keeps its place if labeling filters it out.
    last_listed_pos: Option<usize>,
    /// Number of events in `self.source` that currently have a human `Label` (maintained in O(1)).
    labeled_in_source: usize,
    page: usize,
    event: Option<usize>,
    scroll_to_event: bool,
    note_draft: String,

    epochs: Vec<Epoch>,
    primary_band: Option<String>,
    bands: Vec<String>,
    hidden_bands: HashSet<String>,
    relative_bands: bool,
    epoch: usize,
    problem: Option<String>,
    limits: LimitCache,

    view: View,
    fit: Option<Fit>,
    follow: bool,
    playing: bool,
    /// Time of the next step while playing, in seconds.
    next_step: f64,
    table: bool,
    /// The event and epoch that the table last scrolled to.
    revealed: Option<(usize, usize)>,
}

impl App {
    pub fn new(cc: &eframe::CreationContext<'_>, source: Arc<dyn EventSource>) -> Self {
        cc.egui_ctx.set_theme(egui::Theme::Dark);
        cc.egui_ctx.set_visuals_of(egui::Theme::Dark, theme::visuals());
        let gpu = Gpu::new(cc.wgpu_render_state.as_ref().expect("the viewer runs on wgpu"));
        let events = source.events();
        let mut kinds: Vec<String> = events.iter().map(|e| e.kind.clone()).collect();
        kinds.sort();
        kinds.dedup();
        let mut datasets: Vec<String> = events.iter().map(|e| e.dataset.clone()).collect();
        datasets.sort();
        datasets.dedup();
        let mut vet_statuses: Vec<String> = events.iter().filter_map(|e| e.vet_status.clone()).collect();
        vet_statuses.sort();
        vet_statuses.dedup();

        let mut order: Vec<usize> = (0..events.len()).collect();
        let rank = |i: &usize| {
            let s = events[*i].significance.abs();
            if s.is_nan() { f64::NEG_INFINITY } else { s }
        };
        order.sort_by(|a, b| rank(b).total_cmp(&rank(a)));
        let search_keys: Vec<String> = events
            .iter()
            .map(|e| format!("{} {} {} {}", e.id, e.kind, e.dataset, e.vet_status.as_deref().unwrap_or("")).to_lowercase())
            .collect();
        let all_paths = source.all_labels_paths();
        let multi_labels_paths = all_paths.len() > 1;
        let single_labels_path = (all_paths.len() == 1).then(|| all_paths[0].clone());
        let labels = LabelStore::open_many(all_paths);

        let mut app = Self {
            links: None,
            show_links: false,
            frames: Frames::new(source.clone(), cc.egui_ctx.clone(), gpu),
            source,
            settings: Settings::default(),
            labels,
            single_labels_path,
            multi_labels_paths,
            order,
            search_keys,
            filter: String::new(),
            kind: None,
            kinds,
            dataset: None,
            datasets,
            status_filter: StatusFilter::All,
            vet_statuses,
            min_snr: 0.0,
            listed: Vec::new(),
            last_listed_pos: None,
            labeled_in_source: 0,
            page: 0,
            event: None,
            scroll_to_event: false,
            note_draft: String::new(),
            epochs: Vec::new(),
            primary_band: None,
            bands: Vec::new(),
            hidden_bands: HashSet::new(),
            relative_bands: false,
            epoch: 0,
            problem: None,
            limits: LimitCache::new(),
            view: View { x: 0.0, y: 0.0, zoom: 1.0 },
            fit: None,
            follow: true,
            playing: false,
            next_step: 0.0,
            table: false,
            revealed: None,
        };
        app.recount_labeled();
        app.apply_filter();
        if let Some(&first) = app.listed.first() {
            app.select_event(first);
        }
        app
    }

    /// Adds the page for linked events.
    pub fn with_links(mut self, links: Arc<dyn LinkSource>) -> Self {
        self.links = Some(LinkView::new(links));
        self
    }

    /// Overrides the sidecar `labels.jsonl` path used to load and persist human vetting verdicts.
    pub fn with_labels(mut self, path: Option<PathBuf>) -> Self {
        self.single_labels_path = path.clone();
        self.multi_labels_paths = false;
        self.labels = LabelStore::open(path);
        if let Some(i) = self.event {
            self.note_draft = self.verdict_of(i).map_or(String::new(), |v| v.note.clone());
        }
        self.recount_labeled();
        self.apply_filter();
        self
    }

    fn target_path_for(&self, event: usize) -> Option<PathBuf> {
        if self.multi_labels_paths {
            self.source.labels_path(event)
        } else {
            self.single_labels_path.clone()
        }
    }

    fn verdict_of(&self, event: usize) -> Option<&Verdict> {
        if self.labels.is_empty() {
            return None;
        }
        let e = self.source.events().get(event)?;
        if self.multi_labels_paths {
            let p = self.source.labels_path(event);
            self.labels.get(e, p.as_deref())
        } else {
            self.labels.get(e, self.single_labels_path.as_deref())
        }
    }

    /// Full scan used only at startup and when switching label files; interactive edits update in O(1).
    fn recount_labeled(&mut self) {
        self.labeled_in_source = if self.labels.count() == 0 {
            0
        } else {
            (0..self.source.events().len())
                .filter(|&i| self.verdict_of(i).and_then(|v| v.label).is_some())
                .count()
        };
    }

    fn apply_mutation(&mut self, m: Mutation) {
        match (m.had_label, m.has_label) {
            (false, true) => self.labeled_in_source += 1,
            (true, false) => self.labeled_in_source = self.labeled_in_source.saturating_sub(1),
            _ => {}
        }
    }

    /// Persists any edited vetting note on the currently selected event (even without a label).
    pub fn flush_note(&mut self) {
        let Some(i) = self.event else { return };
        let Some(e) = self.source.events().get(i).cloned() else { return };
        let target = self.target_path_for(i);
        let current_note = self.labels.get(&e, target.as_deref()).map_or("", |v| v.note.as_str());
        if current_note != self.note_draft.trim()
            && let Ok(m) = self.labels.set_note(&e, target.as_deref(), self.note_draft.clone())
        {
            self.note_draft = self.labels.get(&e, target.as_deref()).map_or(String::new(), |v| v.note.clone());
            self.apply_mutation(m);
            if !self.filter.is_empty() {
                self.apply_filter();
            }
        }
    }

    /// Sets the in-progress note draft text (for UI/test helpers; persisted on blur, switch, or exit).
    pub fn set_note_draft(&mut self, note: impl Into<String>) {
        self.note_draft = note.into();
    }

    /// Current human verdict and/or note for an event index, if any.
    pub fn label_of(&self, event: usize) -> Option<&Verdict> {
        self.verdict_of(event)
    }

    /// Number of events in the current source carrying a human label (maintained in O(1)).
    pub fn labeled_count(&self) -> usize {
        self.labeled_in_source
    }

    /// Number of events currently matching the sidebar filters.
    pub fn listed_len(&self) -> usize {
        self.listed.len()
    }

    /// Assigns a human vetting label to the currently selected event and persists it.
    pub fn set_label(&mut self, label: Label) {
        let Some(i) = self.event else { return };
        let e = self.source.events()[i].clone();
        let target = self.target_path_for(i);
        if let Ok(m) = self.labels.set(&e, target.as_deref(), label, self.note_draft.clone()) {
            self.note_draft = self.labels.get(&e, target.as_deref()).map_or(String::new(), |v| v.note.clone());
            self.apply_mutation(m);
            if self.status_filter_depends_on_labels() || !self.filter.is_empty() {
                self.apply_filter();
            }
        }
    }

    /// Clears the human vetting label and note on the currently selected event.
    pub fn clear_label(&mut self) {
        let Some(i) = self.event else { return };
        let e = self.source.events()[i].clone();
        let target = self.target_path_for(i);
        if let Ok(m) = self.labels.clear(&e, target.as_deref()) {
            self.note_draft.clear();
            self.apply_mutation(m);
            if self.status_filter_depends_on_labels() || !self.filter.is_empty() {
                self.apply_filter();
            }
        }
    }

    /// Undoes the most recent human vetting change and syncs the draft note.
    pub fn undo_label(&mut self) {
        if let Ok(Some(m)) = self.labels.undo() {
            if let Some(i) = self.event {
                self.note_draft = self.verdict_of(i).map_or(String::new(), |v| v.note.clone());
            }
            self.apply_mutation(m);
            if self.status_filter_depends_on_labels() || !self.filter.is_empty() {
                self.apply_filter();
            }
        }
    }

    /// Jumps to the next unlabeled event in the current filtered list (wrapping around).
    pub fn next_unlabeled(&mut self) {
        let n = self.listed.len();
        if n == 0 {
            return;
        }
        let start = match self.listed.iter().position(|e| Some(*e) == self.event) {
            Some(p) => (p + 1) % n,
            None => self.last_listed_pos.unwrap_or(0) % n,
        };
        for offset in 0..n {
            let idx = self.listed[(start + offset) % n];
            if self.verdict_of(idx).and_then(|v| v.label).is_none() {
                if Some(idx) != self.event {
                    self.select_event(idx);
                    self.scroll_to_event = true;
                }
                return;
            }
        }
    }

    fn status_filter_depends_on_labels(&self) -> bool {
        matches!(self.status_filter, StatusFilter::Unlabeled | StatusFilter::Labeled | StatusFilter::Human(_))
    }

    fn has_active_filters(&self) -> bool {
        !self.filter.is_empty()
            || self.kind.is_some()
            || self.dataset.is_some()
            || self.status_filter != StatusFilter::All
            || self.min_snr > 0.0
    }

    fn apply_filter(&mut self) {
        let events = self.source.events();
        let words: Vec<String> = self.filter.split_whitespace().map(str::to_lowercase).collect();
        let need_verdict = !self.labels.is_empty() && (self.status_filter_depends_on_labels() || !words.is_empty());
        self.listed.clear();
        for &i in &self.order {
            let e = &events[i];
            if let Some(k) = &self.kind
                && *k != e.kind
            {
                continue;
            }
            if let Some(d) = &self.dataset
                && *d != e.dataset
            {
                continue;
            }
            if self.min_snr > 0.0 && !(e.significance.is_finite() && e.significance.abs() >= self.min_snr) {
                continue;
            }
            let verdict = if !need_verdict {
                None
            } else if self.multi_labels_paths {
                let p = self.source.labels_path(i);
                self.labels.get(e, p.as_deref())
            } else {
                self.labels.get(e, self.single_labels_path.as_deref())
            };
            let human_label = verdict.and_then(|v| v.label);
            let status_ok = match &self.status_filter {
                StatusFilter::All => true,
                StatusFilter::Unlabeled => human_label.is_none(),
                StatusFilter::Labeled => human_label.is_some(),
                StatusFilter::Human(want) => human_label == Some(*want),
                StatusFilter::Vet(want) => e.vet_status.as_deref() == Some(want.as_str()),
            };
            if !status_ok {
                continue;
            }
            if !words.is_empty() {
                let key = &self.search_keys[i];
                let matches = words.iter().all(|w| {
                    key.contains(w)
                        || verdict.is_some_and(|v| {
                            v.label.is_some_and(|l| l.as_str().contains(w)) || v.note.to_lowercase().contains(w)
                        })
                });
                if !matches {
                    continue;
                }
            }
            self.listed.push(i);
        }
        if let Some(cur) = self.event {
            if let Some(pos) = self.listed.iter().position(|&e| e == cur) {
                self.last_listed_pos = Some(pos);
            } else if let Some(pos) = self.last_listed_pos {
                self.last_listed_pos = Some(pos.min(self.listed.len()));
            }
        } else {
            self.last_listed_pos = None;
        }
        let pages = self.listed.len().div_ceil(PAGE_SIZE).max(1);
        self.page = self.page.min(pages - 1);
    }

    pub fn select_event(&mut self, event: usize) {
        self.flush_note();
        self.event = Some(event);
        self.last_listed_pos = self.listed.iter().position(|&e| e == event);
        self.limits.clear();
        self.frames.clear_failed();
        self.hidden_bands.clear();
        self.playing = false;
        let event_data = self.source.events().get(event).cloned();
        self.note_draft = self.verdict_of(event).map_or(String::new(), |v| v.note.clone());
        match self.source.epochs(event) {
            Ok(epochs) => {
                self.problem = epochs.is_empty().then(|| "This event has no measurements".into());
                self.epochs = epochs;
            }
            Err(e) => {
                self.problem = Some(format!("Could not read this event\n{e:#}"));
                self.epochs.clear();
            }
        }
        self.primary_band = event_data.as_ref().and_then(|e| curve::event_band_label(e, &self.epochs));
        self.bands = curve::bands_ordered(&self.epochs, self.primary_band.as_deref());
        // Overlay multi-band absolute-flux light curves (e.g. Gaia G/BP/RP + ZTF) on a relative scale by default.
        self.relative_bands = self.bands.len() > 1 && event_data.as_ref().is_some_and(|e| !e.baseline.is_finite());
        // Open on the event's own band, preferring detected measurements over outliers in other bands.
        self.epoch = curve::initial_epoch(&self.epochs, self.primary_band.as_deref());
        self.fit = Some(Fit::Event);
    }

    pub fn select_epoch(&mut self, epoch: usize) {
        if epoch >= self.epochs.len() || epoch == self.epoch {
            return;
        }
        if self.follow {
            // Keep any offset the user has panned to, guarding non-finite positions.
            let dx = self.epochs[epoch].x - self.epochs[self.epoch].x;
            let dy = self.epochs[epoch].y - self.epochs[self.epoch].y;
            if dx.is_finite() && dy.is_finite() && self.view.x.is_finite() && self.view.y.is_finite() {
                self.view.x += dx;
                self.view.y += dy;
            }
        }
        self.epoch = epoch;
    }

    /// The selected event and epoch.
    pub fn selected(&self) -> (Option<usize>, usize) {
        (self.event, self.epoch)
    }

    /// True once every requested image has been opened and drawn.
    pub fn idle(&self) -> bool {
        self.frames.idle()
    }

    fn has_images(&self) -> bool {
        self.epochs.iter().any(|e| e.images.iter().any(Option::is_some))
    }

    fn step_epoch(&mut self, by: isize) {
        let n = self.epochs.len() as isize;
        if n > 0 {
            self.select_epoch((self.epoch as isize + by).rem_euclid(n) as usize);
        }
    }

    fn step_event(&mut self, by: isize) {
        let next = match self.listed.iter().position(|e| Some(*e) == self.event) {
            Some(i) => i.saturating_add_signed(by),
            None => {
                let p = self.last_listed_pos.unwrap_or(0).min(self.listed.len());
                if by > 0 { p.saturating_add((by - 1) as usize) } else { p.saturating_add_signed(by) }
            }
        };
        if let Some(&event) = self.listed.get(next).filter(|e| Some(**e) != self.event) {
            self.select_event(event);
            self.scroll_to_event = true;
        }
    }

    fn keys(&mut self, ctx: &egui::Context) {
        if ctx.egui_wants_keyboard_input() {
            return;
        }
        let (undo, plain, pressed) = ctx.input(|i| {
            let undo = i.modifiers.command && i.key_pressed(Key::Z);
            let plain = !i.modifiers.command && !i.modifiers.ctrl && !i.modifiers.alt;
            let keys = [
                Key::ArrowLeft,
                Key::ArrowRight,
                Key::ArrowUp,
                Key::ArrowDown,
                Key::Space,
                Key::E,
                Key::F,
                Key::R,
                Key::U,
                Key::Num0,
                Key::Num1,
                Key::Num2,
                Key::Num3,
                Key::Num4,
                Key::Num5,
                Key::Num6,
            ]
            .map(|k| i.key_pressed(k));
            (undo, plain, keys)
        });
        if undo {
            self.undo_label();
            return;
        }
        if !plain {
            return;
        }
        if pressed[0] {
            self.step_epoch(-1);
        }
        if pressed[1] {
            self.step_epoch(1);
        }
        if pressed[2] {
            self.step_event(-1);
        }
        if pressed[3] {
            self.step_event(1);
        }
        if pressed[4] {
            self.playing = !self.playing;
        }
        if pressed[5] {
            self.fit = Some(Fit::Event);
        }
        if pressed[6] {
            self.fit = Some(Fit::Frame);
        }
        if pressed[7] {
            self.settings.rings = !self.settings.rings;
        }
        if pressed[8] {
            self.next_unlabeled();
        }
        if pressed[9] {
            self.clear_label();
        }
        for (k, label) in Label::ALL.into_iter().enumerate() {
            if pressed[10 + k] {
                self.set_label(label);
            }
        }
    }

    fn event_list(&mut self, ui: &mut Ui) {
        ui.add_space(4.0);
        ui.label(RichText::new(self.source.title()).strong().size(15.0));
        ui.add_space(4.0);
        let mut changed = ui
            .add(TextEdit::singleline(&mut self.filter).hint_text("Filter by id, kind, dataset, or note").desired_width(f32::INFINITY))
            .changed();
        ui.horizontal(|ui| {
            let label = ui.weak("Kind").id;
            let shown = self.kind.as_deref().unwrap_or("All kinds");
            let combo = ComboBox::from_id_salt("kind").width(ui.available_width()).selected_text(shown).show_ui(ui, |ui| {
                changed |= ui.selectable_value(&mut self.kind, None, "All kinds").changed();
                for k in &self.kinds {
                    changed |= ui.selectable_value(&mut self.kind, Some(k.clone()), k).changed();
                }
            });
            combo.response.labelled_by(label);
        });
        if self.datasets.len() > 1 {
            ui.horizontal(|ui| {
                let label = ui.weak("Set").id;
                let shown = self.dataset.as_deref().unwrap_or("All datasets");
                let combo = ComboBox::from_id_salt("dataset").width(ui.available_width()).selected_text(shown).show_ui(ui, |ui| {
                    changed |= ui.selectable_value(&mut self.dataset, None, "All datasets").changed();
                    for d in &self.datasets {
                        changed |= ui.selectable_value(&mut self.dataset, Some(d.clone()), d).changed();
                    }
                });
                combo.response.labelled_by(label);
            });
        }
        ui.horizontal(|ui| {
            let label = ui.weak("Vet").id;
            let shown = self.status_filter.text();
            let combo = ComboBox::from_id_salt("status").width(ui.available_width()).selected_text(shown).show_ui(ui, |ui| {
                changed |= ui.selectable_value(&mut self.status_filter, StatusFilter::All, "All statuses").changed();
                changed |= ui.selectable_value(&mut self.status_filter, StatusFilter::Unlabeled, "Unlabeled").changed();
                changed |= ui.selectable_value(&mut self.status_filter, StatusFilter::Labeled, "Any human label").changed();
                for l in Label::ALL {
                    changed |= ui.selectable_value(&mut self.status_filter, StatusFilter::Human(l), format!("Label: {}", l.title())).changed();
                }
                for v in &self.vet_statuses {
                    changed |= ui.selectable_value(&mut self.status_filter, StatusFilter::Vet(v.clone()), format!("Vet: {v}")).changed();
                }
            });
            combo.response.labelled_by(label);
        });
        ui.horizontal(|ui| {
            let label = ui.weak("Min σ").id;
            let drag = ui.add(DragValue::new(&mut self.min_snr).range(0.0..=10_000.0).speed(0.5).max_decimals(1));
            changed |= drag.changed();
            drag.labelled_by(label);
            if self.has_active_filters() && ui.small_button("Reset").clicked() {
                self.filter.clear();
                self.kind = None;
                self.dataset = None;
                self.status_filter = StatusFilter::All;
                self.min_snr = 0.0;
                changed = true;
            }
        });
        if changed {
            self.apply_filter();
        }
        ui.horizontal(|ui| {
            let summary = if self.labeled_in_source > 0 {
                format!("{} of {} · {} labeled", self.listed.len(), self.source.events().len(), self.labeled_in_source)
            } else {
                format!("{} of {} events", self.listed.len(), self.source.events().len())
            };
            ui.weak(summary);
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| ui.weak("peak"));
        });

        let total = self.listed.len();
        let page_count = total.div_ceil(PAGE_SIZE).max(1);
        let mut reveal_row = None;
        if std::mem::take(&mut self.scroll_to_event)
            && let Some(at) = self.listed.iter().position(|e| Some(*e) == self.event)
        {
            self.page = at / PAGE_SIZE;
            reveal_row = Some(at % PAGE_SIZE);
        }
        self.page = self.page.min(page_count - 1);
        let page_start = self.page * PAGE_SIZE;
        let page_end = (page_start + PAGE_SIZE).min(total);
        if total > PAGE_SIZE {
            ui.horizontal(|ui| {
                if ui.add_enabled(self.page > 0, Button::new("Prev").small()).clicked() {
                    self.page -= 1;
                }
                ui.weak(format!("{}-{} (p.{}/{})", page_start + 1, page_end, self.page + 1, page_count));
                if ui.add_enabled(self.page + 1 < page_count, Button::new("Next").small()).clicked() {
                    self.page += 1;
                }
            });
        }

        let row = 38.0;
        let mut area = ScrollArea::vertical().id_salt(("event_list", self.page)).auto_shrink(false);
        if let Some(local) = reveal_row {
            let step = row + ui.spacing().item_spacing.y;
            area = area.vertical_scroll_offset((local as f32 * step - 0.4 * ui.available_height()).max(0.0));
        }
        let mut clicked = None;
        let page_slice = &self.listed[page_start..page_end];
        area.show_rows(ui, row, page_slice.len(), |ui, rows| {
            for &i in &page_slice[rows] {
                let e = &self.source.events()[i];
                let (rect, response) = ui.allocate_exact_size(vec2(ui.available_width(), row), Sense::click());
                response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, Some(i) == self.event, &e.id));
                if Some(i) == self.event {
                    ui.painter().rect_filled(rect, 4.0, ui.visuals().selection.bg_fill);
                } else if response.hovered() {
                    ui.painter().rect_filled(rect, 4.0, theme::GRID);
                }
                let ink = if Some(i) == self.event { theme::INK } else { theme::MUTED };
                let font = egui::FontId::proportional;
                let p = ui.painter().with_clip_rect(rect.shrink2(vec2(6.0, 0.0)));
                p.text(rect.left_top() + vec2(8.0, 4.0), egui::Align2::LEFT_TOP, &e.id, font(13.0), theme::INK);
                let subtitle = match &e.vet_status {
                    Some(v) => format!("{} ({v})", e.kind),
                    None => e.kind.clone(),
                };
                p.text(rect.left_bottom() + vec2(8.0, -4.0), egui::Align2::LEFT_BOTTOM, subtitle, font(11.5), ink);
                let verdict = self.verdict_of(i);
                let badge = verdict.and_then(|v| {
                    v.label
                        .map(|l| (l.as_str(), l.color()))
                        .or_else(|| (!v.note.is_empty()).then_some(("note", theme::MUTED)))
                });
                let sig_pos = if badge.is_some() { rect.right_top() + vec2(-8.0, 4.0) } else { rect.right_center() + vec2(-8.0, 0.0) };
                let sig_align = if badge.is_some() { egui::Align2::RIGHT_TOP } else { egui::Align2::RIGHT_CENTER };
                p.text(sig_pos, sig_align, format!("{:.1}σ", e.significance), font(13.0), theme::INK);
                if let Some((text, color)) = badge {
                    p.text(rect.right_bottom() + vec2(-8.0, -4.0), egui::Align2::RIGHT_BOTTOM, text, font(11.0), color);
                }
                if response.clicked() {
                    clicked = Some(i);
                }
            }
        });
        if let Some(i) = clicked {
            self.select_event(i);
        }
    }

    fn header(&mut self, ui: &mut Ui) {
        let current: Option<(usize, Event)> = self.event.and_then(|i| self.source.events().get(i).cloned().map(|e| (i, e)));
        if let Some((idx, e)) = &current {
            let verdict = self.verdict_of(*idx).cloned();
            let active_label = verdict.as_ref().and_then(|v| v.label);
            let has_verdict_or_note = verdict.is_some();
            let target_path = self.labels.effective_path(self.target_path_for(*idx).as_deref());

            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new(&e.id).strong().size(17.0));
                ui.label(&e.kind);
                if let Some(v) = &e.vet_status {
                    ui.weak(format!("({v})"));
                }
                ui.weak(&e.dataset);
                ui.weak("RA");
                ui.label(format!("{:.6}°", e.ra));
                ui.weak("Dec");
                ui.label(format!("{:+.6}°", e.dec));
                if let Some(l) = active_label {
                    ui.separator();
                    ui.label(RichText::new(l.title()).strong().color(l.color()));
                }
            });

            // Human vetting verdict bar.
            let mut chosen: Option<Label> = None;
            let mut clear = false;
            let mut undo = false;
            let mut jump_unlabeled = false;
            let mut commit_note = false;
            ui.horizontal_wrapped(|ui| {
                ui.weak("Verdict:");
                for l in Label::ALL {
                    let selected = active_label == Some(l);
                    let mut btn = Button::new(RichText::new(format!("{} {}", l.shortcut(), l.title())).color(if selected { Color32::BLACK } else { theme::INK }));
                    if selected {
                        btn = btn.fill(l.color());
                    } else {
                        btn = btn.stroke(Stroke::new(1.0, l.color().gamma_multiply(0.6)));
                    }
                    if ui.add(btn).on_hover_text(format!("Key {}", l.shortcut())).clicked() {
                        chosen = Some(l);
                    }
                }
                if ui.add_enabled(has_verdict_or_note, Button::new("Clear")).on_hover_text("Key 0").clicked() {
                    clear = true;
                }
                if ui.add_enabled(self.labels.can_undo(), Button::new("Undo")).on_hover_text("Ctrl+Z").clicked() {
                    undo = true;
                }
                if ui.button("Next unlabeled").on_hover_text("Key U").clicked() {
                    jump_unlabeled = true;
                }
                let note_resp = ui.add(TextEdit::singleline(&mut self.note_draft).hint_text("Vetting note…").desired_width(180.0));
                if note_resp.lost_focus() {
                    commit_note = true;
                }
                if let Some(err) = self.labels.last_error() {
                    ui.label(RichText::new(err).color(Color32::from_rgb(0xe7, 0x4c, 0x3c)));
                } else if let Some(path) = &target_path {
                    let label_name = short_label_path(path, self.multi_labels_paths);
                    let skipped = self.labels.skipped_lines();
                    let status = if skipped > 0 {
                        format!("Saving to {label_name} ({skipped} skipped)")
                    } else {
                        format!("Saving to {label_name}")
                    };
                    ui.weak(status).on_hover_text(path.display().to_string());
                } else {
                    ui.weak("(in-memory; pass --labels PATH to save)");
                }
            });
            if clear {
                self.clear_label();
            } else if undo {
                self.undo_label();
            } else if let Some(l) = chosen {
                self.set_label(l);
            } else if commit_note {
                self.flush_note();
            }
            if jump_unlabeled {
                self.next_unlabeled();
            }
        }
        if self.has_images() {
            ui.horizontal_wrapped(|ui| {
                if ui.button("Fit event").on_hover_text("E").clicked() {
                    self.fit = Some(Fit::Event);
                }
                if ui.button("Fit frame").on_hover_text("F").clicked() {
                    self.fit = Some(Fit::Frame);
                }
                ui.checkbox(&mut self.follow, "Follow target");
                ui.checkbox(&mut self.settings.rings, "Rings").on_hover_text("R");
                ui.separator();
                ui.checkbox(&mut self.settings.asinh, "Asinh stretch");
                ui.checkbox(&mut self.settings.inverted, "Invert gray");
                ui.checkbox(&mut self.settings.blue_red, "Colored difference").on_hover_text("Blue is fainter than the reference, red is brighter");
                ui.add(Slider::new(&mut self.settings.contrast, 0.1..=20.0).logarithmic(true).text("Contrast"));
                if ui.button("Reset stretch").on_hover_text("Recompute image brightness limits from the current epoch and reset contrast").clicked() {
                    self.limits.clear();
                    self.settings.contrast = 1.0;
                }
            });
        }
    }

    fn images(&mut self, ui: &mut Ui) {
        let area = ui.available_rect_before_wrap();
        ui.allocate_rect(area, Sense::hover());
        let panels = panels::split(area, 3);
        let e = &self.epochs[self.epoch];
        match self.fit {
            Some(Fit::Event) => {
                if e.x.is_finite() && e.y.is_finite() {
                    let radius = if e.rings.annulus_out.is_finite() && e.rings.annulus_out > 0.0 {
                        2.2 * e.rings.annulus_out
                    } else {
                        20.0
                    };
                    self.view = View::fit(panels[0].size(), e.x, e.y, radius);
                }
                self.fit = None;
            }
            Some(Fit::Frame) => {
                // Take the first image that opens; the reference comes first and is the largest.
                for key in e.images.iter().flatten() {
                    match self.frames.get(key) {
                        Slot::Loading => break,
                        Slot::Failed(_) => {}
                        Slot::Ready(f) => {
                            let (w, h) = (f.image.width as f64, f.image.height as f64);
                            let (x, y) = (f.image.x0 as f64 + (w - 1.0) / 2.0, f.image.y0 as f64 + (h - 1.0) / 2.0);
                            self.view = View::fit(panels[0].size(), x, y, (w.max(h) / 2.0).max(1.0));
                            self.fit = None;
                            break;
                        }
                    }
                }
            }
            None => {}
        }
        let scene = Scene { event: &self.source.events()[self.event.unwrap()], epochs: &self.epochs, selected: self.epoch, settings: &self.settings };
        for (rect, plane) in panels.into_iter().zip(Plane::ALL) {
            panels::show(ui, rect, plane, &scene, &mut self.view, &mut self.frames, &mut self.limits);
        }
        // Open the neighbours too, so that stepping does not wait.
        let n = self.epochs.len();
        for i in [(self.epoch + 1) % n, (self.epoch + n - 1) % n] {
            for key in self.epochs[i].images.iter().flatten() {
                self.frames.get(key);
            }
        }
    }

    fn light_curve(&mut self, ui: &mut Ui) {
        let Some(event) = self.event else { return };
        let events = self.source.clone();
        let event_data = &events.events()[event];
        let e = &self.epochs[self.epoch];
        let r = e.rings;
        let show_rings = r.annulus_out.is_finite() && r.annulus_out > 0.0;
        let status = format!("Epoch {} of {}   MJD {:.5}   {}", self.epoch + 1, self.epochs.len(), e.mjd, e.band);
        let key = [
            (theme::APERTURE, format!("aperture {} px", r.aperture)),
            (theme::ANNULUS, format!("sky annulus {} to {} px", r.annulus_in, r.annulus_out)),
        ];
        ui.horizontal_wrapped(|ui| {
            if ui.button("Previous").on_hover_text("Left arrow").clicked() {
                self.step_epoch(-1);
            }
            if ui.button(if self.playing { "Pause" } else { "Play" }).on_hover_text("Space").clicked() {
                self.playing = !self.playing;
            }
            if ui.button("Next").on_hover_text("Right arrow").clicked() {
                self.step_epoch(1);
            }
            ui.label(status);
            if show_rings {
                ui.add_space(8.0);
                for (color, text) in key {
                    let (rect, _) = ui.allocate_exact_size(vec2(14.0, 14.0), Sense::hover());
                    ui.painter().circle_stroke(rect.center(), 5.0, egui::Stroke::new(1.5, color));
                    ui.weak(text);
                }
            }
            ui.separator();
            ui.selectable_value(&mut self.table, false, "Graph");
            ui.selectable_value(&mut self.table, true, "Table");
            if !self.table {
                if self.bands.len() > 1 || !event_data.baseline.is_finite() {
                    ui.checkbox(&mut self.relative_bands, "Relative by band")
                        .on_hover_text("Divide each band by its median usable flux to compare across bands");
                }
                ui.add_space(8.0);
                curve::legend(ui, &self.bands, &mut self.hidden_bands, self.epochs.iter().any(|e| !e.usable()));
            }
        });
        let clicked = if self.table {
            let reveal = self.revealed != Some((event, self.epoch));
            self.revealed = Some((event, self.epoch));
            curve::table(ui, event_data, &self.epochs, self.epoch, reveal)
        } else {
            let opts = PlotOptions {
                hidden: &self.hidden_bands,
                relative_by_band: self.relative_bands,
                primary_band: self.primary_band.as_deref(),
            };
            curve::graph(ui, event, event_data, &self.epochs, &self.bands, self.epoch, &opts)
        };
        if let Some(i) = clicked {
            self.select_epoch(i);
            // The clicked row is already in sight.
            self.revealed = self.table.then_some((event, i));
        }
    }

    fn play(&mut self, ctx: &egui::Context) {
        if !self.playing || self.epochs.is_empty() {
            return;
        }
        // Wait for the images, so that none is skipped.
        let next = (self.epoch + 1) % self.epochs.len();
        let waiting = self.epochs[next].images.iter().flatten().any(|k| matches!(self.frames.get(k), Slot::Loading));
        let now = ctx.input(|i| i.time);
        if now >= self.next_step && !waiting {
            self.step_epoch(1);
            self.next_step = now + 0.15;
        }
        ctx.request_repaint_after(Duration::from_millis(30));
    }
}

fn short_label_path(path: &Path, include_parent: bool) -> String {
    let file = path.file_name().map_or("labels.jsonl".into(), |n| n.to_string_lossy().into_owned());
    if include_parent
        && let Some(dir) = path.parent().and_then(Path::file_name)
    {
        return format!("{}/{file}", dir.to_string_lossy());
    }
    file
}

impl Drop for App {
    fn drop(&mut self) {
        self.flush_note();
    }
}

impl eframe::App for App {
    fn on_exit(&mut self) {
        self.flush_note();
    }

    fn ui(&mut self, ui: &mut Ui, _: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        self.frames.begin();
        if let Some(links) = &mut self.links {
            let frame = Frame::new().fill(theme::SURFACE).inner_margin(Margin::symmetric(8, 4));
            Panel::top("pages").frame(frame).show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.show_links, false, "Events");
                    ui.selectable_value(&mut self.show_links, true, "Linked events");
                })
            });
            if self.show_links {
                if let Some(Action::OpenEvent(event)) = links.show(ui) {
                    self.show_links = false;
                    self.select_event(event);
                    self.scroll_to_event = true;
                }
                return;
            }
        }
        self.keys(&ctx);
        self.play(&ctx);
        let frame = Frame::new().fill(theme::SURFACE).inner_margin(Margin::same(8));
        Panel::left("events").default_size(240.0).size_range(180.0..=420.0).frame(frame).show(ui, |ui| self.event_list(ui));
        Panel::top("header").frame(frame).show_separator_line(false).show(ui, |ui| self.header(ui));
        if let Some(problem) = self.problem.clone() {
            CentralPanel::default().frame(frame).show(ui, |ui| ui.centered_and_justified(|ui| ui.weak(problem)));
        } else if self.epochs.is_empty() {
            CentralPanel::default().frame(frame).show(ui, |ui| ui.centered_and_justified(|ui| ui.weak("No events to show")));
        } else if self.has_images() {
            let half = ui.available_height() * 0.42;
            Panel::bottom("light curve").resizable(true).default_size(half).min_size(140.0).frame(frame).show(ui, |ui| self.light_curve(ui));
            CentralPanel::default().frame(frame).show(ui, |ui| self.images(ui));
        } else {
            // Image-less light curves (Gaia DR4, TESS, Kepler) use the full workspace.
            CentralPanel::default().frame(frame).show(ui, |ui| self.light_curve(ui));
        }
    }
}
