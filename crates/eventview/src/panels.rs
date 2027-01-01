//! The image panels and what is drawn over them.

use crate::curve::message;
use crate::frames::{Frames, Slot};
use crate::gpu::{ColorMap, Style};
use crate::image::{Image, Limits, auto_limits};
use crate::model::{Epoch, Event, Plane};
use crate::theme;
use crate::view::View;
use eframe::egui::{self, Align2, Color32, FontId, Painter, Pos2, Rect, Sense, Stroke, Ui, pos2, vec2};
use eframe::egui_wgpu::Callback;
use std::collections::HashMap;

pub struct Settings {
    pub asinh: bool,
    pub inverted: bool,
    pub blue_red: bool,
    pub contrast: f32,
    pub rings: bool,
}

impl Default for Settings {
    fn default() -> Self {
        Self { asinh: true, inverted: false, blue_red: true, contrast: 1.0, rings: true }
    }
}

impl Settings {
    fn style(&self, plane: Plane) -> Style {
        let color = match (plane, self.blue_red, self.inverted) {
            (Plane::Difference, true, _) => ColorMap::BlueRed,
            (Plane::Difference, false, false) => ColorMap::CentredGray,
            (Plane::Difference, false, true) => ColorMap::CentredGrayInverted,
            (_, _, false) => ColorMap::Gray,
            (_, _, true) => ColorMap::GrayInverted,
        };
        Style { color, asinh: self.asinh }
    }

    fn apply_contrast(&self, plane: Plane, l: Limits) -> Limits {
        match plane {
            Plane::Difference => Limits { lo: l.lo / self.contrast, hi: l.hi / self.contrast },
            _ => Limits { lo: l.lo, hi: l.lo + (l.hi - l.lo) / self.contrast },
        }
    }
}

/// Brightness ranges of the selected event. They are kept while stepping through epochs, so a
/// change in brightness on screen is a change in the data.
pub type LimitCache = HashMap<(Plane, String), Limits>;

pub struct Scene<'a> {
    pub event: &'a Event,
    pub epochs: &'a [Epoch],
    pub selected: usize,
    pub settings: &'a Settings,
}

fn limits_around(image: &Image, e: &Epoch, plane: Plane) -> Limits {
    if image.width == 0 || image.height == 0 {
        return Limits { lo: 0.0, hi: 1.0 };
    }
    let r = if e.rings.annulus_out.is_finite() { (2.2 * e.rings.annulus_out).max(20.0) } else { 20.0 }; // what "Fit event" shows
    let start = |c: f64, n: usize| {
        let c = if c.is_finite() { c } else { (n as f64) * 0.5 };
        (c - r).clamp(0.0, (n - 1) as f64) as usize
    };
    let side = (2.0 * r).max(1.0) as usize;
    let (_, _, near) = image.read_rect(start(e.x - image.x0 as f64, image.width), start(e.y - image.y0 as f64, image.height), side, side);
    auto_limits(&near, plane == Plane::Difference)
}

/// The reference and science images get the same range, taken from the science image, so that they
/// can be compared by eye.
fn shared_limits(own: &Image, e: &Epoch, plane: Plane, frames: &mut Frames, limits: &mut LimitCache) -> Limits {
    let group = if plane == Plane::Reference { Plane::Science } else { plane };
    let cache = (group, e.band.clone());
    if let Some(l) = limits.get(&cache) {
        return *l;
    }
    let science = if plane == Plane::Reference { e.images[Plane::Science as usize].as_ref() } else { None };
    let range = match science.map(|key| frames.get(key)) {
        // Decide once the science image is open.
        Some(Slot::Loading) => return limits_around(own, e, plane),
        Some(Slot::Ready(f)) => limits_around(&f.image, e, group),
        _ => limits_around(own, e, plane),
    };
    limits.insert(cache, range);
    range
}

/// Side-by-side panels with a gap between them.
pub fn split(area: Rect, n: usize) -> Vec<Rect> {
    if n == 0 {
        return Vec::new();
    }
    let gap = 6.0;
    let w = ((area.width() - gap * (n - 1) as f32) / n as f32).max(0.0);
    (0..n).map(|i| Rect::from_min_size(area.min + vec2(i as f32 * (w + gap), 0.0), vec2(w, area.height().max(0.0)))).collect()
}

/// Draws one panel and handles the pointer over it. Returns true if the user moved the view.
pub fn show(ui: &mut Ui, rect: Rect, plane: Plane, scene: &Scene, view: &mut View, frames: &mut Frames, limits: &mut LimitCache) -> bool {
    let epoch = &scene.epochs[scene.selected];
    let response = ui.interact(rect, ui.scope_id().with(plane.name()), Sense::click_and_drag());
    let mut moved = false;
    if response.dragged() {
        view.pan(response.drag_delta());
        moved = response.drag_delta() != egui::Vec2::ZERO;
    }
    if let Some(at) = response.hover_pos() {
        let factor = ui.input(|i| (i.smooth_scroll_delta().y as f64 * 0.005).exp() * i.zoom_delta() as f64);
        if factor != 1.0 && factor.is_finite() {
            view.zoom_about(rect, at, factor);
            moved = true;
        }
    }

    ui.painter().rect_filled(rect, 0.0, theme::PAGE);
    let painter = ui.painter().with_clip_rect(rect);
    let mut under_pointer = None;
    match &epoch.images[plane as usize] {
        None => message(ui, rect, "Not saved for this epoch"),
        Some(key) => match frames.get(key) {
            Slot::Loading => message(ui, rect, "Loading…"),
            Slot::Failed(why) => message(ui, rect, &format!("Could not open this image\n{why}")),
            Slot::Ready(frame) => {
                let frame = frame.clone();
                let range = shared_limits(&frame.image, epoch, plane, frames, limits);
                let range = scene.settings.apply_contrast(plane, range);
                match frames.draw(key, &frame, *view, rect, range, scene.settings.style(plane)) {
                    Some(draw) => {
                        painter.add(Callback::new_paint_callback(rect, draw));
                    }
                    None => message(ui, rect, "Preparing overview…"),
                }
                if let Some(at) = response.hover_pos() {
                    let (x, y) = view.to_image(rect, at);
                    let v = frame.image.pixel(x.round() as i64 - frame.image.x0, y.round() as i64 - frame.image.y0);
                    under_pointer = v.map(|v| (x, y, v));
                }
            }
        },
    }

    if scene.settings.rings {
        track(&painter, rect, view, scene);
        rings(&painter, rect, view, epoch);
    }
    tag(&painter, rect.left_top() + vec2(8.0, 8.0), Align2::LEFT_TOP, plane.name());
    if plane == Plane::Reference {
        compass(&painter, rect, view, scene.event);
    }
    if let Some((x, y, v)) = under_pointer {
        let value = if v.is_finite() { format!("{v:.3}") } else { "masked".into() };
        let dist = if epoch.x.is_finite() && epoch.y.is_finite() {
            format!("   {:.1} px from target", (x - epoch.x).hypot(y - epoch.y))
        } else {
            String::new()
        };
        tag(&painter, rect.left_bottom() + vec2(8.0, -8.0), Align2::LEFT_BOTTOM, &format!("{value}   x {x:.1}  y {y:.1}{dist}"));
    }
    moved
}

fn halo_circle(p: &Painter, at: Pos2, r: f32, color: Color32) {
    if !r.is_finite() || r <= 0.0 {
        return;
    }
    p.circle_stroke(at, r, Stroke::new(3.5, Color32::from_black_alpha(150)));
    p.circle_stroke(at, r, Stroke::new(1.5, color));
}

fn rings(p: &Painter, rect: Rect, view: &View, e: &Epoch) {
    if !(e.x.is_finite() && e.y.is_finite() && view.x.is_finite() && view.y.is_finite() && view.zoom.is_finite() && view.zoom > 0.0) {
        return;
    }
    if !(e.rings.annulus_out.is_finite() && e.rings.annulus_out > 0.0) {
        return;
    }
    let at = view.to_screen(rect, e.x, e.y);
    let r = |pixels: f64| (pixels * view.zoom) as f32;
    // Zoomed far out the rings would be a dot, so mark the place with a box instead.
    if r(e.rings.annulus_out) < 6.0 {
        let mark = Rect::from_center_size(at, vec2(16.0, 16.0));
        p.rect_stroke(mark, 0.0, Stroke::new(1.5, theme::APERTURE), egui::StrokeKind::Middle);
        return;
    }
    halo_circle(p, at, r(e.rings.annulus_in), theme::ANNULUS);
    halo_circle(p, at, r(e.rings.annulus_out), theme::ANNULUS);
    halo_circle(p, at, r(e.rings.aperture), theme::APERTURE);
}

/// The path of an object that moves between epochs.
fn track(p: &Painter, rect: Rect, view: &View, scene: &Scene) {
    if !(view.x.is_finite() && view.y.is_finite() && view.zoom.is_finite() && view.zoom > 0.0) {
        return;
    }
    let finite: Vec<&Epoch> = scene.epochs.iter().filter(|b| b.x.is_finite() && b.y.is_finite()).collect();
    let Some(&a) = finite.first() else { return };
    if !finite.iter().any(|b| (b.x - a.x).hypot(b.y - a.y) > 1.0) {
        return;
    }
    let points: Vec<Pos2> = finite.iter().map(|b| view.to_screen(rect, b.x, b.y)).collect();
    let color = theme::INK.gamma_multiply(0.6);
    for &at in &points {
        p.circle_filled(at, 2.0, color);
    }
    p.line(points, Stroke::new(1.0, color));
}

fn tag(p: &Painter, at: Pos2, align: Align2, text: &str) {
    let galley = p.layout_no_wrap(text.into(), FontId::proportional(12.0), theme::INK);
    let r = align.anchor_size(at, galley.size() + vec2(10.0, 4.0));
    p.rect_filled(r, 3.0, Color32::from_black_alpha(170));
    p.galley(r.min + vec2(5.0, 2.0), galley, theme::INK);
}

/// Directions on the sky and a scale bar.
fn compass(p: &Painter, rect: Rect, view: &View, event: &Event) {
    let Some(sky) = event.sky else { return };
    if !(sky.arcsec_per_pixel.is_finite()
        && sky.arcsec_per_pixel > 0.0
        && sky.north.iter().all(|v| v.is_finite())
        && sky.east.iter().all(|v| v.is_finite())
        && view.zoom.is_finite()
        && view.zoom > 0.0
        && rect.width() > 0.0
        && rect.height() > 0.0)
    {
        return;
    }
    let stroke = Stroke::new(1.5, theme::INK);
    let center = pos2(rect.right() - 40.0, rect.top() + 46.0);
    p.circle_filled(center, 34.0, Color32::from_black_alpha(140));
    for (v, name) in [(sky.north, "N"), (sky.east, "E")] {
        let d = vec2(v[0] as f32, -v[1] as f32);
        p.arrow(center, d * 18.0, stroke);
        p.text(center + d * 27.0, Align2::CENTER_CENTER, name, FontId::proportional(11.0), theme::INK);
    }
    // The longest round length that fits in a third of the panel.
    let points_per_arcsec = view.zoom / sky.arcsec_per_pixel;
    let room = rect.width() as f64 / 3.0 / points_per_arcsec;
    if !(room.is_finite() && room > 0.0) {
        return;
    }
    let decade = 10f64.powf(room.log10().floor());
    let length = [5.0, 2.0, 1.0].into_iter().map(|m| m * decade).find(|l| *l <= room).unwrap_or(decade);
    let w = (length * points_per_arcsec) as f32;
    if !(w.is_finite() && w > 0.0) {
        return;
    }
    let right = rect.right_bottom() + vec2(-14.0, -14.0);
    let label = if length >= 60.0 { format!("{}'", (length / 6.0).round() / 10.0) } else { format!("{length}\"") };
    p.rect_filled(Rect::from_min_max(right + vec2(-w - 6.0, -20.0), right + vec2(6.0, 6.0)), 3.0, Color32::from_black_alpha(170));
    p.line_segment([right - vec2(w, 0.0), right], Stroke::new(2.0, theme::INK));
    p.text(right + vec2(-0.5 * w, -4.0), Align2::CENTER_BOTTOM, label, FontId::proportional(11.0), theme::INK);
}
