//! The page for linked events: list, path on the sky, distances from the prediction, and light curves.

use crate::curve::message;
use crate::links::{Curve, Detail, Link, LinkSource, Member};
use crate::theme;
use correlate::MAS;
use correlate::orbit::{Plane, direction};
use eframe::egui::{self, Align2, CentralPanel, Color32, FontId, Frame, Key, Margin, Painter, Panel, Pos2, Rect, RichText, ScrollArea, Sense, Stroke, Ui, pos2, vec2};
use egui_plot::{Plot, PlotPoint, PlotTransform};
use std::sync::Arc;

pub struct LinkView {
    source: Arc<dyn LinkSource>,
    /// Most convincing first.
    order: Vec<usize>,
    link: Option<usize>,
    detail: Detail,
    member: usize,
    problem: Option<String>,
    /// Draw all light curves on one time axis.
    together: bool,
    scroll: bool,
}

/// What the page asks the window to do.
pub enum Action {
    OpenEvent(usize),
}

impl LinkView {
    pub fn new(source: Arc<dyn LinkSource>) -> Self {
        let links = source.links();
        let mut order: Vec<usize> = (0..links.len()).collect();
        let rank = |l: &Link| l.expected_false.unwrap_or(f64::INFINITY);
        order.sort_by(|&a, &b| rank(&links[a]).total_cmp(&rank(&links[b])).then(links[b].score.total_cmp(&links[a].score)));
        let first = order.first().copied();
        let mut view = LinkView { source, order, link: None, detail: Detail::default(), member: 0, problem: None, together: false, scroll: false };
        if let Some(l) = first {
            view.select(l);
        }
        view
    }

    pub fn select(&mut self, link: usize) {
        self.link = Some(link);
        self.member = 0;
        self.scroll = true;
        match self.source.detail(link) {
            Ok(d) => {
                self.together = d.overlay;
                self.problem = d.members.is_empty().then(|| "This group has no members".into());
                self.detail = d;
            }
            Err(e) => {
                self.problem = Some(format!("Could not read this group\n{e:#}"));
                self.detail = Detail::default();
            }
        }
    }

    pub fn select_member(&mut self, member: usize) {
        if member < self.detail.members.len() {
            self.member = member;
            self.scroll = true;
        }
    }

    /// The selected group and member.
    pub fn selected(&self) -> (Option<usize>, usize) {
        (self.link, self.member)
    }

    fn keys(&mut self, ctx: &egui::Context) {
        if ctx.egui_wants_keyboard_input() {
            return;
        }
        let pressed = |k| ctx.input(|i| i.key_pressed(k));
        let n = self.detail.members.len();
        if n > 0 && pressed(Key::ArrowLeft) {
            self.select_member((self.member + n - 1) % n);
        }
        if n > 0 && pressed(Key::ArrowRight) {
            self.select_member((self.member + 1) % n);
        }
        let at = self.order.iter().position(|l| Some(*l) == self.link).unwrap_or(0);
        for (key, next) in [(Key::ArrowUp, at.checked_sub(1)), (Key::ArrowDown, Some(at + 1))] {
            if let Some(&l) = next.filter(|_| pressed(key)).and_then(|i| self.order.get(i)) {
                self.select(l);
            }
        }
    }

    pub fn show(&mut self, ui: &mut Ui) -> Option<Action> {
        let ctx = ui.ctx().clone();
        self.keys(&ctx);
        let frame = Frame::new().fill(theme::SURFACE).inner_margin(Margin::same(8));
        Panel::left("links").default_size(230.0).size_range(170.0..=420.0).frame(frame).show(ui, |ui| self.list(ui));
        if let Some(why) = self.problem.clone().or(self.link.is_none().then(|| "No linked events to show".into())) {
            CentralPanel::default().frame(frame).show(ui, |ui| ui.centered_and_justified(|ui| ui.weak(why)));
            return None;
        }
        let action = Panel::top("link facts").frame(frame).show_separator_line(false).show(ui, |ui| self.header(ui)).inner;
        // One star that stays in place needs no map.
        let m = &self.detail.members;
        if self.detail.path.is_empty() && m.iter().all(|x| (x.ra - m[0].ra).abs() < 1e-3 && (x.dec - m[0].dec).abs() < 1e-3) {
            CentralPanel::default().frame(frame).show(ui, |ui| self.curves(ui));
            return action;
        }
        let half = ui.available_height() * 0.46;
        Panel::bottom("link curves").resizable(true).default_size(half).min_size(140.0).frame(frame).show(ui, |ui| self.curves(ui));
        CentralPanel::default().frame(frame).show(ui, |ui| self.places(ui));
        action
    }

    fn list(&mut self, ui: &mut Ui) {
        ui.weak(format!("{} groups", self.order.len()));
        let mut clicked = None;
        let row = 54.0;
        ScrollArea::vertical().auto_shrink(false).show_rows(ui, row, self.order.len(), |ui, rows| {
            for &i in &self.order[rows] {
                let l = &self.source.links()[i];
                let (rect, response) = ui.allocate_exact_size(vec2(ui.available_width(), row), Sense::click());
                let selected = Some(i) == self.link;
                response.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, selected, &l.id));
                if selected {
                    ui.painter().rect_filled(rect, 4.0, ui.visuals().selection.bg_fill);
                } else if response.hovered() {
                    ui.painter().rect_filled(rect, 4.0, theme::GRID);
                }
                let ink = if selected { theme::INK } else { theme::MUTED };
                let font = FontId::proportional;
                let p = ui.painter().with_clip_rect(rect.shrink2(vec2(6.0, 0.0)));
                p.text(rect.left_top() + vec2(8.0, 4.0), Align2::LEFT_TOP, &l.kind, font(13.0), theme::INK);
                p.text(rect.left_top() + vec2(8.0, 21.0), Align2::LEFT_TOP, format!("{}, {} events", l.id, l.members), font(11.5), ink);
                let odds = l.expected_false.map_or("chance not measured".into(), |f| format!("by chance: {}", odds(f)));
                p.text(rect.left_top() + vec2(8.0, 36.0), Align2::LEFT_TOP, odds, font(11.5), ink);
                if response.clicked() {
                    clicked = Some(i);
                }
            }
        });
        if let Some(l) = clicked {
            self.select(l);
        }
    }

    fn header(&mut self, ui: &mut Ui) -> Option<Action> {
        let l = &self.source.links()[self.link?];
        let mut action = None;
        ui.horizontal_wrapped(|ui| {
            ui.label(RichText::new(&l.kind).strong().size(17.0));
            ui.label(&l.id);
            if l.score.is_finite() {
                ui.weak("Score");
                ui.label(format!("{:.1}", l.score));
            }
        });
        ui.horizontal_wrapped(|ui| {
            for (name, value) in &self.detail.facts {
                ui.weak(name);
                ui.label(value);
                ui.add_space(10.0);
            }
        });
        let m = &self.detail.members[self.member];
        ui.horizontal_wrapped(|ui| {
            ui.label(format!("Event {} of {}", self.member + 1, self.detail.members.len()));
            ui.label(&m.name);
            ui.weak("MJD");
            ui.label(format!("{:.5}", m.mjd));
            ui.weak("RA");
            ui.label(format!("{:.7}°", m.ra));
            ui.weak("Dec");
            ui.label(format!("{:+.7}°", m.dec));
            if let Some(off) = m.residual.map(|r| r[0].hypot(r[1])).or(m.distance) {
                ui.weak("Off by");
                ui.label(format!("{off:.1} mas"));
            }
            if let Some(event) = m.event {
                if ui.button("Open images").clicked() {
                    action = Some(Action::OpenEvent(event));
                }
            }
        });
        action
    }

    /// The path on the sky, and how far each event is from it.
    fn places(&mut self, ui: &mut Ui) {
        let area = ui.available_rect_before_wrap();
        let off = self.detail.members.iter().any(|m| m.residual.is_some());
        let side = if off { area.height().min(0.36 * area.width()) } else { 0.0 };
        let sky = Rect::from_min_max(area.min, pos2(area.right() - side - if off { 8.0 } else { 0.0 }, area.bottom()));
        let id = self.link;
        let mut clicked = ui.scope_builder(egui::UiBuilder::new().max_rect(sky), |ui| sky_map(ui, id, &self.detail, self.member)).inner;
        if off {
            let r = Rect::from_min_max(pos2(area.right() - side, area.top()), area.max);
            clicked = clicked.or(target(ui, r, &self.detail.members, self.member));
        }
        if let Some(m) = clicked {
            self.select_member(m);
        }
    }

    fn curves(&mut self, ui: &mut Ui) {
        let mut clicked = None;
        ui.horizontal(|ui| {
            ui.selectable_value(&mut self.together, false, "Each event");
            ui.selectable_value(&mut self.together, true, "Shared time axis");
            ui.add_space(8.0);
            key(ui, |p, at| { p.circle_filled(at, 4.0, theme::BANDS[0]); }, "linked");
            key(ui, |p, at| { p.circle_stroke(at, 3.5, Stroke::new(1.5, theme::MUTED)); }, "other");
            key(ui, |p, at| { p.line_segment([at - vec2(6.0, 0.0), at + vec2(6.0, 0.0)], Stroke::new(2.0, theme::BANDS[1])); }, "predicted");
        });
        if self.detail.curves.is_empty() {
            let r = ui.available_rect_before_wrap();
            message(ui, r, "No light curves were saved for this group");
            return;
        }
        if self.together {
            clicked = shared(ui, self.link, &self.detail, self.member);
        } else {
            let width = 210.0f32.max((ui.available_width() - 40.0) / self.detail.members.len() as f32).min(420.0);
            let height = ui.available_height() - 12.0;
            let scroll = std::mem::take(&mut self.scroll);
            ScrollArea::horizontal().auto_shrink(false).show(ui, |ui| {
                ui.horizontal(|ui| {
                    for (i, m) in self.detail.members.iter().enumerate() {
                        let (rect, r) = ui.allocate_exact_size(vec2(width, height), Sense::click());
                        r.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, i == self.member, format!("Light curve of {}", m.name)));
                        if scroll && i == self.member {
                            ui.scroll_to_rect(rect, None);
                        }
                        if ui.is_rect_visible(rect) {
                            small(ui, rect, m, m.curve.and_then(|c| self.detail.curves.get(c)), i == self.member, r.hovered());
                        }
                        if r.clicked() {
                            clicked = Some(i);
                        }
                    }
                });
            });
        }
        if let Some(m) = clicked {
            self.select_member(m);
            self.scroll = false;
        }
    }
}

fn odds(f: f64) -> String {
    if f >= 0.1 { format!("{f:.1}") } else { format!("1 in {:.0} or less", 1.0 / f) }
}

fn key(ui: &mut Ui, draw: impl Fn(&Painter, Pos2), text: &str) {
    let (r, _) = ui.allocate_exact_size(vec2(14.0, 14.0), Sense::hover());
    draw(ui.painter(), r.center());
    ui.weak(text);
    ui.add_space(6.0);
}

fn dot(p: &Painter, at: Pos2, selected: bool) {
    p.circle(at, 4.5, theme::BANDS[0], Stroke::new(1.0, theme::SURFACE));
    if selected {
        p.circle_stroke(at, 8.0, Stroke::new(2.0, Color32::WHITE));
    }
}

/// The member nearest the pointer, if it was clicked.
fn pick(response: &egui::Response, at: impl Iterator<Item = Pos2>) -> Option<usize> {
    let pointer = response.interact_pointer_pos().filter(|_| response.clicked())?;
    let (i, d) = at.enumerate().map(|(i, p)| (i, p.distance(pointer))).min_by(|a, b| a.1.total_cmp(&b.1))?;
    (d < 24.0).then_some(i)
}

/// Places in arcsec from the middle, x to the west so that east is on the left.
fn sky_map(ui: &mut Ui, id: Option<usize>, d: &Detail, selected: usize) -> Option<usize> {
    let plane: Plane = crate::link_demo::map_plane(&d.members, &d.path);
    let place = |ra: f64, dec: f64| {
        let [x, y] = plane.project(direction(ra, dec));
        [-x / MAS / 1e3, y / MAS / 1e3]
    };
    let path: Vec<[f64; 2]> = d.path.iter().map(|p| place(p[1], p[2])).collect();
    let members: Vec<[f64; 2]> = d.members.iter().map(|m| place(m.ra, m.dec)).collect();
    let bounds = |k: usize| {
        let (lo, hi) = path.iter().chain(&members).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), p| (a.min(p[k]), b.max(p[k])));
        let pad = 0.06 * (hi - lo) + 0.5;
        (lo - pad, hi + pad)
    };
    let (x, y) = (bounds(0), bounds(1));
    let plot = Plot::new(("sky", id))
        .x_axis_label("Arcsec from the middle, east to the left")
        .y_axis_label("Arcsec north")
        .x_axis_formatter(|m, _| format!("{}", -m.value + 0.0))
        .default_x_bounds(x.0, x.1)
        .default_y_bounds(y.0, y.1)
        .show_x(false)
        .show_y(false)
        .show_crosshair(false)
        .show_background(false)
        .grid_color(theme::GRID)
        .label_formatter(|_| None)
        .show(ui, |_| ());
    let p = ui.painter().with_clip_rect(*plot.transform.frame());
    let at = |v: &[f64; 2]| plot.transform.position_from_point(&PlotPoint::new(v[0], v[1]));
    p.line(path.iter().map(at).collect(), Stroke::new(1.5, theme::BANDS[1]));
    // Marks at equal times show the speed along the path.
    let days = d.path.first().zip(d.path.last()).map_or(1.0, |(a, b)| b[0] - a[0]);
    let step = [0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0].into_iter().find(|s| days / s <= 9.0).unwrap_or(100.0);
    let digits = if step < 0.1 { 2 } else if step < 1.0 { 1 } else { 0 };
    for w in d.path.windows(2).zip(path.windows(2)) {
        let ((t0, t1), at0) = ((w.0[0][0], w.0[1][0]), at(&w.1[0]));
        if (t0 / step).floor() != (t1 / step).floor() {
            p.circle_filled(at0, 2.5, theme::BANDS[1]);
            p.text(at0 + vec2(6.0, 4.0), Align2::LEFT_TOP, format!("{:.digits$}", (t1 / step).floor() * step), FontId::proportional(10.5), theme::MUTED);
        }
    }
    members.iter().enumerate().filter(|m| m.0 != selected).for_each(|(_, m)| dot(&p, at(m), false));
    dot(&p, at(&members[selected]), true);
    pick(&plot.response, members.iter().map(at))
}

/// Offsets of all events from the prediction, on one scale.
fn target(ui: &mut Ui, rect: Rect, members: &[Member], selected: usize) -> Option<usize> {
    let response = ui.interact(rect, ui.scope_id().with("offsets"), Sense::click());
    let p = ui.painter().with_clip_rect(rect);
    p.rect_filled(rect, 0.0, theme::PAGE);
    let off = |m: &Member| m.residual.unwrap_or([f64::NAN; 2]);
    let size = members.iter().filter_map(|m| m.sigma).fold(0.0, f64::max);
    let far = members.iter().map(off).filter(|r| r[0].is_finite()).map(|r| r[0].hypot(r[1])).fold(size, f64::max).max(1e-3);
    let decade = 10f64.powf(far.log10().floor());
    let ring = [1.0, 2.0, 5.0, 10.0].into_iter().map(|m| m * decade).find(|r| *r >= far).unwrap();
    let c = rect.center() + vec2(0.0, 6.0);
    let scale = (0.5 * rect.width().min(rect.height() - 44.0) - 14.0).max(10.0) as f64 / ring;
    for f in [0.5, 1.0] {
        p.circle_stroke(c, (ring * f * scale) as f32, Stroke::new(1.0, theme::AXIS));
        p.text(c + vec2(0.0, -(ring * f * scale) as f32), Align2::CENTER_BOTTOM, format!("{}", ring * f), FontId::proportional(10.5), theme::MUTED);
    }
    let r = 0.5 * rect.width();
    p.line_segment([c - vec2(r, 0.0), c + vec2(r, 0.0)], Stroke::new(1.0, theme::GRID));
    p.line_segment([c - vec2(0.0, r), c + vec2(0.0, r)], Stroke::new(1.0, theme::GRID));
    let at = |m: &Member| {
        let v = off(m);
        if v[0].is_finite() { c + vec2(-(v[0] * scale) as f32, -(v[1] * scale) as f32) } else { pos2(f32::MAX, f32::MAX) }
    };
    members.iter().enumerate().filter(|m| m.0 != selected && off(m.1)[0].is_finite()).for_each(|(_, m)| dot(&p, at(m), false));
    if off(&members[selected])[0].is_finite() {
        dot(&p, at(&members[selected]), true);
    }
    p.text(rect.left_top() + vec2(8.0, 8.0), Align2::LEFT_TOP, "Distance from the prediction (mas)", FontId::proportional(12.0), theme::INK);
    pick(&response, members.iter().map(at))
}

/// Range of fluxes to show.
fn span<'a>(curves: impl Iterator<Item = &'a Curve>) -> (f64, f64) {
    let (mut lo, mut hi) = (1.0f64, 1.0f64);
    for c in curves {
        for q in c.points.iter().filter(|q| q.flux.is_finite()) {
            let e = if q.flux_err.is_finite() { q.flux_err } else { 0.0 };
            (lo, hi) = (lo.min(q.flux - e), hi.max(q.flux + e));
        }
        c.model.iter().for_each(|m| (lo, hi) = (lo.min(m[1]), hi.max(m[1])));
    }
    let pad = 0.06 * (hi - lo).max(1e-6);
    (lo - pad, hi + pad)
}

/// A light curve around one event, with hours from the event along the bottom.
fn small(ui: &Ui, rect: Rect, m: &Member, curve: Option<&Curve>, selected: bool, hovered: bool) {
    let p = ui.painter().with_clip_rect(rect);
    p.rect_filled(rect, 3.0, theme::PAGE);
    if selected || hovered {
        let c = if selected { Color32::WHITE } else { theme::AXIS };
        p.rect_stroke(rect, 3.0, Stroke::new(1.5, c), egui::StrokeKind::Inside);
    }
    let font = FontId::proportional;
    p.text(rect.left_top() + vec2(8.0, 6.0), Align2::LEFT_TOP, &m.name, font(12.0), theme::INK);
    p.text(rect.right_top() + vec2(-8.0, 6.0), Align2::RIGHT_TOP, format!("{:.3}", m.mjd), font(11.0), theme::MUTED);
    let Some(c) = curve else {
        message(ui, rect, "No light curve");
        return;
    };
    let plot = Rect::from_min_max(rect.min + vec2(42.0, 28.0), rect.max - vec2(10.0, 24.0));
    let (lo, hi) = span([c].into_iter());
    let times = c.points.iter().map(|q| q.mjd).chain(c.model.iter().map(|q| q[0]));
    let reach = times.map(|t| (t - m.mjd).abs()).fold(1e-3, f64::max) * 1.04;
    let at = |t: f64, f: f64| {
        pos2(
            plot.center().x + (0.5 * plot.width() as f64 * (t - m.mjd) / reach) as f32,
            plot.bottom() - (plot.height() as f64 * (f - lo) / (hi - lo)) as f32,
        )
    };
    let step = (hi - lo) / 3.0;
    let decade = 10f64.powf(step.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].into_iter().map(|k| k * decade).find(|s| *s >= step).unwrap();
    let digits = (-step.log10().floor()).max(0.0) as usize;
    let mut v = (lo / step).ceil() * step;
    while v <= hi {
        let y = at(m.mjd, v).y;
        p.hline(plot.x_range(), y, Stroke::new(1.0, theme::GRID));
        p.text(pos2(plot.left() - 4.0, y), Align2::RIGHT_CENTER, format!("{v:.digits$}"), font(10.5), theme::MUTED);
        v += step;
    }
    let hours = reach * 24.0;
    let mark = if hours < 1.5 { 0.5 } else if hours < 5.0 { 1.0 } else { (hours / 3.0).ceil() };
    for k in [-mark, 0.0, mark] {
        let x = at(m.mjd + k / 24.0, lo).x;
        p.text(pos2(x, plot.bottom() + 4.0), Align2::CENTER_TOP, format!("{k:+} h").replace("+0 h", "0 h"), font(10.5), theme::MUTED);
    }
    draw(&p, c, theme::BANDS[0], at);
}

fn draw(p: &Painter, c: &Curve, color: Color32, at: impl Fn(f64, f64) -> Pos2) {
    for q in c.points.iter().filter(|q| q.flux.is_finite()) {
        let ink = if q.member { color } else { theme::MUTED };
        if q.flux_err.is_finite() {
            p.line_segment([at(q.mjd, q.flux - q.flux_err), at(q.mjd, q.flux + q.flux_err)], Stroke::new(1.0, ink.gamma_multiply(0.7)));
        }
        if q.member { p.circle_filled(at(q.mjd, q.flux), 3.5, color) } else { p.circle_stroke(at(q.mjd, q.flux), 2.5, Stroke::new(1.2, ink)) };
    }
    p.line(c.model.iter().map(|m| at(m[0], m[1])).collect(), Stroke::new(1.5, theme::BANDS[1]));
}

/// All light curves on one time axis: in rows, or over each other if they show the same moment.
fn shared(ui: &mut Ui, id: Option<usize>, d: &Detail, selected: usize) -> Option<usize> {
    let of = |i: usize| d.members[i].curve.and_then(|c| d.curves.get(c));
    let ranges: Vec<(f64, f64)> = (0..d.members.len()).map(|i| of(i).map_or((0.0, 1.0), |c| span([c].into_iter()))).collect();
    let all = span(d.curves.iter());
    // Each row is one unit high. Lowest row last, so that time order reads downwards.
    let row = |i: usize, f: f64| {
        let (lo, hi) = ranges[i];
        (d.members.len() - 1 - i) as f64 + 0.08 + 0.84 * (f - lo) / (hi - lo)
    };
    let times = || d.curves.iter().flat_map(|c| c.points.iter().map(|q| q.mjd).chain(c.model.iter().map(|m| m[0])));
    let (first, last) = times().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), t| (a.min(t), b.max(t)));
    let origin = first.floor();
    let pad = 0.03 * (last - first).max(1e-3);
    let (lo, hi) = if d.overlay { all } else { (0.0, d.members.len() as f64) };
    let mut plot = Plot::new(("shared", id))
        .x_axis_label(format!("Days since MJD {origin}"))
        .default_x_bounds(first - origin - pad, last - origin + pad)
        .default_y_bounds(lo, hi)
        .show_x(false)
        .show_y(false)
        .show_crosshair(false)
        .show_background(false)
        .grid_color(theme::GRID)
        .label_formatter(|_| None);
    plot = if d.overlay { plot.y_axis_label("Flux / normal flux") } else { plot.show_axes([true, false]).show_grid([true, false]) };
    let shown = plot.show(ui, |_| ());
    let p = ui.painter().with_clip_rect(*shown.transform.frame());
    let t: PlotTransform = shown.transform;
    let place = |i: usize, time: f64, f: f64| t.position_from_point(&PlotPoint::new(time - origin, if d.overlay { f } else { row(i, f) }));
    let frame = *t.frame();
    for (i, m) in d.members.iter().enumerate() {
        if i == selected {
            let x = place(i, m.mjd, 1.0).x;
            p.vline(x, frame.y_range(), Stroke::new(1.0, theme::AXIS));
        }
        let Some(c) = of(i) else { continue };
        // Several events can share one light curve.
        let first = d.members.iter().position(|x| x.curve == m.curve) == Some(i);
        if d.overlay && !first {
            continue;
        }
        let row_of = m.curve.unwrap_or(0);
        let color = if d.overlay { [theme::BANDS[0], theme::BANDS[2]][row_of % 2] } else { theme::BANDS[0] };
        draw(&p, c, color, |time, f| place(i, time, f));
        if d.overlay {
            let at = frame.right_top() + vec2(-12.0, 10.0 + 18.0 * row_of as f32);
            p.text(at, Align2::RIGHT_TOP, &c.name, FontId::proportional(12.0), theme::INK);
            p.circle_filled(at + vec2(-10.0 - 7.5 * c.name.len() as f32, 8.0), 4.0, color);
        } else {
            let at = t.position_from_point(&PlotPoint::new(0.0, row(i, ranges[i].1)));
            p.text(pos2(frame.left() + 6.0, at.y), Align2::LEFT_TOP, &m.name, FontId::proportional(11.0), if i == selected { theme::INK } else { theme::MUTED });
        }
    }
    let pointer = shown.response.interact_pointer_pos().filter(|_| shown.response.clicked() && !d.overlay)?;
    let y = t.value_from_position(pointer).y;
    (0..d.members.len()).find(|&i| (d.members.len() - 1 - i) as f64 == y.floor())
}
