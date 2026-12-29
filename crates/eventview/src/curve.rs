//! The light curve, as a graph and as a table.

use crate::model::{Epoch, Event};
use crate::theme;
use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, RichText, Sense, Stroke, Ui, pos2, vec2};
use egui_plot::{HLine, LineStyle, Plot, PlotPoint};

/// Height of a table row.
const ROW: f32 = 18.0;

/// Bands of a light curve in order of first appearance.
pub fn bands(epochs: &[Epoch]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for e in epochs {
        if !out.contains(&e.band) {
            out.push(e.band.clone());
        }
    }
    out
}

/// Colour repeats after three bands and the marker shape then changes, so each pair is unique.
fn marker(ui: &egui::Painter, at: Pos2, band: usize, filled: bool) {
    let color = theme::BANDS[band % 3];
    let stroke = Stroke::new(1.5, color);
    let fill = if filled { color } else { theme::SURFACE };
    let r = 4.0;
    match (band / 3 + band % 3) % 3 {
        0 => ui.circle(at, r, fill, stroke),
        1 => ui.rect(Rect::from_center_size(at, vec2(7.0, 7.0)), 0.0, fill, stroke, egui::StrokeKind::Middle),
        _ => {
            let points = vec![at + vec2(0.0, -4.8), at + vec2(4.6, 3.4), at + vec2(-4.6, 3.4)];
            ui.add(egui::Shape::convex_polygon(points, fill, stroke))
        }
    };
}

fn cross(ui: &egui::Painter, at: Pos2) {
    let s = Stroke::new(1.5, theme::MUTED);
    ui.line_segment([at + vec2(-3.5, -3.5), at + vec2(3.5, 3.5)], s);
    ui.line_segment([at + vec2(-3.5, 3.5), at + vec2(3.5, -3.5)], s);
}

pub fn legend(ui: &mut Ui, bands: &[String], any_flagged: bool) {
    let mut entry = |draw: &dyn Fn(&egui::Painter, Pos2), text: &str| {
        let (r, _) = ui.allocate_exact_size(vec2(12.0, 14.0), Sense::hover());
        draw(ui.painter(), r.center());
        ui.label(RichText::new(text).color(theme::MUTED));
        ui.add_space(6.0);
    };
    for (i, band) in bands.iter().enumerate() {
        entry(&|p, at| marker(p, at, i, true), band);
    }
    entry(&|p, at| { p.circle_filled(at, 4.0, theme::MUTED); }, "in detection");
    entry(&|p, at| { p.circle_stroke(at, 4.0, Stroke::new(1.5, theme::MUTED)); }, "other");
    if any_flagged {
        entry(&cross, "unreliable");
    }
}

fn describe(e: &Epoch, event: &Event) -> String {
    let value = if e.flux.is_finite() { format!("{:.5} ± {:.5}", e.flux, e.flux_err) } else { "no measurement".into() };
    let snr = if e.flux.is_finite() { format!(", {:+.1}σ", e.snr) } else { String::new() };
    let flag = e.problem.as_ref().map_or(String::new(), |p| format!("\nUnreliable: {p}"));
    format!("{value}{snr}\n{}  MJD {:.5} {}{flag}", e.band, e.mjd, event.time_scale)
}

/// Draws the graph. Returns the epoch that was clicked.
pub fn graph(ui: &mut Ui, id: usize, event: &Event, epochs: &[Epoch], bands: &[String], selected: usize) -> Option<usize> {
    let origin = epochs.first()?.mjd.floor();
    let last = epochs.last()?.mjd - origin;
    let first = epochs[0].mjd - origin;
    let pad = ((last - first) * 0.03).max(1e-3);
    // Unreliable points must not squash the scale.
    let (mut lo, mut hi) = (event.baseline, event.baseline);
    for e in epochs.iter().filter(|e| e.usable()) {
        let err = if e.flux_err.is_finite() { e.flux_err } else { 0.0 };
        lo = lo.min(e.flux - err);
        hi = hi.max(e.flux + err);
    }
    if lo == hi {
        (lo, hi) = (lo - 1.0, hi + 1.0);
    }
    let margin = 0.06 * (hi - lo);

    let plot = Plot::new(("light curve", id))
        .x_axis_label(format!("Days since MJD {origin} ({})", event.time_scale))
        .y_axis_label(event.flux_label.clone())
        .default_x_bounds(first - pad, last + pad)
        .default_y_bounds(lo - margin, hi + margin)
        .show_x(false)
        .show_y(false)
        .show_crosshair(false)
        .show_background(false)
        .grid_color(theme::GRID)
        .label_formatter(|_| None)
        .show(ui, |p| {
            p.hline(HLine::new("no change", event.baseline).color(theme::MUTED).width(1.5).style(LineStyle::Dashed { length: 6.0 }));
        });

    let frame = *plot.transform.frame();
    let painter = ui.painter().with_clip_rect(frame);
    let place = |e: &Epoch, y: f64| plot.transform.position_from_point(&PlotPoint::new(e.mjd - origin, y));
    let anchor = |e: &Epoch| {
        // Epochs without a flux sit on the bottom edge, so that they can still be opened.
        if e.flux.is_finite() { place(e, e.flux) } else { pos2(place(e, 0.0).x, frame.bottom() - 7.0) }
    };
    let x = place(&epochs[selected], 0.0).x;
    painter.vline(x, frame.y_range(), Stroke::new(1.0, theme::AXIS));

    for e in epochs.iter().filter(|e| e.flux.is_finite() && e.flux_err.is_finite()) {
        let band = bands.iter().position(|b| *b == e.band).unwrap_or(0);
        let color = if e.problem.is_some() { theme::MUTED } else { theme::BANDS[band % 3] };
        let ends = [place(e, e.flux - e.flux_err), place(e, e.flux + e.flux_err)];
        painter.line_segment(ends, Stroke::new(1.0, color.gamma_multiply(0.7)));
    }
    let point = |i: usize| {
        let e = &epochs[i];
        let band = bands.iter().position(|b| *b == e.band).unwrap_or(0);
        if e.usable() { marker(&painter, anchor(e), band, e.detected) } else { cross(&painter, anchor(e)) }
    };
    (0..epochs.len()).for_each(point);
    point(selected);
    painter.circle_stroke(anchor(&epochs[selected]), 8.0, Stroke::new(2.0, Color32::WHITE));

    let pointer = plot.response.hover_pos()?;
    let nearest = epochs.iter().enumerate().map(|(i, e)| (i, anchor(e).distance(pointer))).min_by(|a, b| a.1.total_cmp(&b.1))?;
    if nearest.1 > 24.0 {
        return None;
    }
    let e = &epochs[nearest.0];
    painter.circle_stroke(anchor(e), 6.5, Stroke::new(1.0, theme::INK));
    let clicked = plot.response.clicked();
    plot.response.on_hover_text_at_pointer(describe(e, event));
    clicked.then_some(nearest.0)
}

/// Every number behind the graph. `reveal` scrolls to the selected epoch. Returns the epoch that
/// was clicked.
pub fn table(ui: &mut Ui, event: &Event, epochs: &[Epoch], selected: usize, reveal: bool) -> Option<usize> {
    let mut clicked = None;
    let font = FontId::monospace(12.0);
    ui.spacing_mut().item_spacing.y = 0.0;
    let heading = ui.label(
        RichText::new(format!(
            "{:>14}  {:<6} {:>13} {:>12} {:>8}  {:>9} {:>9}  {:>5} {:>5} {:>5}",
            format!("MJD ({})", event.time_scale), "band", "flux", "error", "sigma", "x", "y", "ap", "in", "out"
        ))
        .font(font.clone())
        .color(theme::MUTED),
    );
    let mut area = egui::ScrollArea::vertical().auto_shrink(false);
    if reveal {
        area = area.vertical_scroll_offset((selected as f32 * ROW - 0.4 * ui.available_height()).max(0.0));
    }
    area.show_rows(ui, ROW, epochs.len(), |ui, rows| {
        for i in rows {
            let e = &epochs[i];
            let r = e.rings;
            let note = match &e.problem {
                Some(p) => format!("  unreliable: {p}"),
                None if e.detected => "  detected".into(),
                None => String::new(),
            };
            let text = format!(
                "{:>14.5}  {:<6} {:>13.5} {:>12.5} {:>8.1}  {:>9.2} {:>9.2}  {:>5.1} {:>5.1} {:>5.1}{note}",
                e.mjd, e.band, e.flux, e.flux_err, e.snr, e.x, e.y, r.aperture, r.annulus_in, r.annulus_out
            );
            let (rect, row) = ui.allocate_exact_size(vec2(ui.available_width(), ROW), Sense::click());
            row.widget_info(|| egui::WidgetInfo::selected(egui::Role::Button, true, i == selected, &text));
            if i == selected || row.hovered() {
                let fill = if i == selected { ui.visuals().selection.bg_fill } else { theme::GRID };
                ui.painter().rect_filled(rect, 2.0, fill);
            }
            ui.painter().text(pos2(heading.rect.left(), rect.center().y), Align2::LEFT_CENTER, text, font.clone(), theme::INK);
            if row.clicked() {
                clicked = Some(i);
            }
        }
    });
    clicked
}

pub fn message(ui: &Ui, rect: Rect, text: &str) {
    ui.painter().with_clip_rect(rect).text(rect.center(), Align2::CENTER_CENTER, text, FontId::proportional(13.0), theme::MUTED);
}
