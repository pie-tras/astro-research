//! The window: event list, image panels, light curve.

use crate::frames::{Frames, Slot};
use crate::gpu::Gpu;
use crate::link_view::{Action, LinkView};
use crate::links::LinkSource;
use crate::model::{Epoch, EventSource, Plane};
use crate::panels::{self, LimitCache, Scene, Settings};
use crate::view::View;
use crate::{curve, theme};
use eframe::egui::{self, Align, CentralPanel, ComboBox, Frame, Key, Layout, Margin, Panel, RichText, ScrollArea, Sense, Slider, TextEdit, Ui, vec2};
use std::sync::Arc;
use std::time::Duration;

#[derive(Clone, Copy, PartialEq)]
enum Fit {
    Event,
    Frame,
}

pub struct App {
    /// The page for linked events, if there are any.
    pub links: Option<LinkView>,
    pub show_links: bool,
    source: Arc<dyn EventSource>,
    frames: Frames,
    settings: Settings,

    filter: String,
    kind: Option<String>,
    kinds: Vec<String>,
    /// Events that pass the filter, most significant first.
    listed: Vec<usize>,
    event: Option<usize>,
    scroll_to_event: bool,

    epochs: Vec<Epoch>,
    bands: Vec<String>,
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
        let mut kinds: Vec<String> = source.events().iter().map(|e| e.kind.clone()).collect();
        kinds.sort();
        kinds.dedup();
        let mut app = Self {
            links: None,
            show_links: false,
            frames: Frames::new(source.clone(), cc.egui_ctx.clone(), gpu),
            source,
            settings: Settings::default(),
            filter: String::new(),
            kind: None,
            kinds,
            listed: Vec::new(),
            event: None,
            scroll_to_event: false,
            epochs: Vec::new(),
            bands: Vec::new(),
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

    fn apply_filter(&mut self) {
        let events = self.source.events();
        let words: Vec<String> = self.filter.split_whitespace().map(str::to_lowercase).collect();
        self.listed = (0..events.len())
            .filter(|&i| {
                let e = &events[i];
                self.kind.as_ref().is_none_or(|k| *k == e.kind) && {
                    let text = format!("{} {} {}", e.id, e.kind, e.dataset).to_lowercase();
                    words.iter().all(|w| text.contains(w))
                }
            })
            .collect();
        let rank = |i: &usize| {
            let s = events[*i].significance.abs();
            if s.is_nan() { f64::NEG_INFINITY } else { s }
        };
        self.listed.sort_by(|a, b| rank(b).total_cmp(&rank(a)));
    }

    pub fn select_event(&mut self, event: usize) {
        self.event = Some(event);
        self.limits.clear();
        self.playing = false;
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
        self.bands = curve::bands(&self.epochs);
        // Open at the strongest measurement.
        let strength = |e: &Epoch| if e.usable() && e.snr.is_finite() { e.snr.abs() } else { -1.0 };
        self.epoch = (0..self.epochs.len()).max_by(|&a, &b| strength(&self.epochs[a]).total_cmp(&strength(&self.epochs[b]))).unwrap_or(0);
        self.fit = Some(Fit::Event);
    }

    pub fn select_epoch(&mut self, epoch: usize) {
        if epoch >= self.epochs.len() || epoch == self.epoch {
            return;
        }
        if self.follow {
            // Keep any offset the user has panned to.
            self.view.x += self.epochs[epoch].x - self.epochs[self.epoch].x;
            self.view.y += self.epochs[epoch].y - self.epochs[self.epoch].y;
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

    fn step_epoch(&mut self, by: isize) {
        let n = self.epochs.len() as isize;
        if n > 0 {
            self.select_epoch((self.epoch as isize + by).rem_euclid(n) as usize);
        }
    }

    fn step_event(&mut self, by: isize) {
        let at = self.listed.iter().position(|e| Some(*e) == self.event);
        let next = at.map_or(0, |i| i.saturating_add_signed(by));
        if let Some(&event) = self.listed.get(next).filter(|e| Some(**e) != self.event) {
            self.select_event(event);
            self.scroll_to_event = true;
        }
    }

    fn keys(&mut self, ctx: &egui::Context) {
        if ctx.egui_wants_keyboard_input() {
            return;
        }
        let pressed = |k| ctx.input(|i| i.key_pressed(k));
        if pressed(Key::ArrowLeft) {
            self.step_epoch(-1);
        }
        if pressed(Key::ArrowRight) {
            self.step_epoch(1);
        }
        if pressed(Key::ArrowUp) {
            self.step_event(-1);
        }
        if pressed(Key::ArrowDown) {
            self.step_event(1);
        }
        if pressed(Key::Space) {
            self.playing = !self.playing;
        }
        if pressed(Key::E) {
            self.fit = Some(Fit::Event);
        }
        if pressed(Key::F) {
            self.fit = Some(Fit::Frame);
        }
        if pressed(Key::R) {
            self.settings.rings = !self.settings.rings;
        }
    }

    fn event_list(&mut self, ui: &mut Ui) {
        ui.add_space(4.0);
        ui.label(RichText::new(self.source.title()).strong().size(15.0));
        ui.add_space(4.0);
        let mut changed = ui.add(TextEdit::singleline(&mut self.filter).hint_text("Filter by name, kind or data set").desired_width(f32::INFINITY)).changed();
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
        if changed {
            self.apply_filter();
        }
        ui.horizontal(|ui| {
            ui.weak(format!("{} of {} events", self.listed.len(), self.source.events().len()));
            ui.with_layout(Layout::right_to_left(Align::Center), |ui| ui.weak("peak"));
        });
        let row = 38.0;
        let mut area = ScrollArea::vertical().auto_shrink(false);
        if std::mem::take(&mut self.scroll_to_event) {
            let at = self.listed.iter().position(|e| Some(*e) == self.event).unwrap_or(0);
            let step = row + ui.spacing().item_spacing.y;
            area = area.vertical_scroll_offset((at as f32 * step - 0.4 * ui.available_height()).max(0.0));
        }
        let mut clicked = None;
        area.show_rows(ui, row, self.listed.len(), |ui, rows| {
            for &i in &self.listed[rows] {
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
                p.text(rect.left_bottom() + vec2(8.0, -4.0), egui::Align2::LEFT_BOTTOM, &e.kind, font(11.5), ink);
                p.text(rect.right_center() + vec2(-8.0, 0.0), egui::Align2::RIGHT_CENTER, format!("{:.1}σ", e.significance), font(13.0), theme::INK);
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
        if let Some(i) = self.event {
            let e = &self.source.events()[i];
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new(&e.id).strong().size(17.0));
                ui.label(&e.kind);
                ui.weak(&e.dataset);
                ui.weak("RA");
                ui.label(format!("{:.6}°", e.ra));
                ui.weak("Dec");
                ui.label(format!("{:+.6}°", e.dec));
            });
        }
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
        });
    }

    fn images(&mut self, ui: &mut Ui) {
        let area = ui.available_rect_before_wrap();
        ui.allocate_rect(area, Sense::hover());
        let panels = panels::split(area, 3);
        let e = &self.epochs[self.epoch];
        match self.fit {
            Some(Fit::Event) => {
                self.view = View::fit(panels[0].size(), e.x, e.y, 2.2 * e.rings.annulus_out);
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
                            self.view = View::fit(panels[0].size(), x, y, w.max(h) / 2.0);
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
            ui.add_space(8.0);
            for (color, text) in key {
                let (rect, _) = ui.allocate_exact_size(vec2(14.0, 14.0), Sense::hover());
                ui.painter().circle_stroke(rect.center(), 5.0, egui::Stroke::new(1.5, color));
                ui.weak(text);
            }
            ui.separator();
            ui.selectable_value(&mut self.table, false, "Graph");
            ui.selectable_value(&mut self.table, true, "Table");
            if !self.table {
                ui.add_space(8.0);
                curve::legend(ui, &self.bands, self.epochs.iter().any(|e| !e.usable()));
            }
        });
        let clicked = if self.table {
            let reveal = self.revealed != Some((event, self.epoch));
            self.revealed = Some((event, self.epoch));
            curve::table(ui, event_data, &self.epochs, self.epoch, reveal)
        } else {
            curve::graph(ui, event, event_data, &self.epochs, &self.bands, self.epoch)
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

impl eframe::App for App {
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
        Panel::left("events").default_size(230.0).size_range(170.0..=420.0).frame(frame).show(ui, |ui| self.event_list(ui));
        Panel::top("header").frame(frame).show_separator_line(false).show(ui, |ui| self.header(ui));
        if let Some(problem) = self.problem.clone() {
            CentralPanel::default().frame(frame).show(ui, |ui| ui.centered_and_justified(|ui| ui.weak(problem)));
        } else if self.epochs.is_empty() {
            CentralPanel::default().frame(frame).show(ui, |ui| ui.centered_and_justified(|ui| ui.weak("No events to show")));
        } else {
            let half = ui.available_height() * 0.42;
            Panel::bottom("light curve").resizable(true).default_size(half).min_size(140.0).frame(frame).show(ui, |ui| self.light_curve(ui));
            CentralPanel::default().frame(frame).show(ui, |ui| self.images(ui));
        }
    }
}
