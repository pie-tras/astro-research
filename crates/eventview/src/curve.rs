//! The light curve, as a graph and as a table.

use crate::model::{Epoch, Event};
use crate::theme;
use eframe::egui::{self, Align2, Color32, FontId, Pos2, Rect, RichText, Sense, Stroke, Ui, pos2, vec2};
use egui_plot::{HLine, LineStyle, Plot, PlotPoint};
use std::collections::{HashMap, HashSet};

/// Height of a table row.
const ROW: f32 = 18.0;

/// Options for drawing the light curve plot.
pub struct PlotOptions<'a> {
    /// Bands currently hidden by clicking their legend entries.
    pub hidden: &'a HashSet<String>,
    /// Divide each band by its median usable flux so bands with different absolute scales overlay cleanly.
    pub relative_by_band: bool,
    /// Band in which the event was detected (matching `Epoch::band`), if single-band.
    pub primary_band: Option<&'a str>,
}

/// Resolves the `Epoch::band` label corresponding to `event.band`, handling dataset-prefixed multi-survey bands.
pub fn event_band_label(event: &Event, epochs: &[Epoch]) -> Option<String> {
    let band = event.band.as_deref()?;
    if epochs.iter().any(|e| e.band == band) {
        return Some(band.to_string());
    }
    if let Some(ds) = event.store_dataset.as_deref() {
        let prefixed = format!("{ds} {band}");
        if epochs.iter().any(|e| e.band == prefixed) {
            return Some(prefixed);
        }
    }
    if epochs.iter().any(|e| e.band == event.dataset) {
        return Some(event.dataset.clone());
    }
    None
}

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

/// Bands of a light curve, putting `primary_band` first when present so it always receives color 0.
pub fn bands_ordered(epochs: &[Epoch], primary_band: Option<&str>) -> Vec<String> {
    let mut out = bands(epochs);
    if let Some(primary) = primary_band
        && let Some(pos) = out.iter().position(|b| b == primary)
        && pos > 0
    {
        let first = out.remove(pos);
        out.insert(0, first);
    }
    out
}

/// Chooses which epoch to open an event on: restricts to `primary_band` when present,
/// preferring usable `detected` points, then any `detected` point, then strongest usable `|snr|`.
pub fn initial_epoch(epochs: &[Epoch], primary_band: Option<&str>) -> usize {
    if epochs.is_empty() {
        return 0;
    }
    let restrict = primary_band.filter(|p| epochs.iter().any(|e| e.band == *p));
    let rank = |e: &Epoch| -> (u8, f64) {
        let tier = if e.detected && e.usable() {
            3
        } else if e.detected {
            2
        } else if e.usable() && e.snr.is_finite() {
            1
        } else {
            0
        };
        let snr = if e.snr.is_finite() { e.snr.abs() } else { -1.0 };
        (tier, snr)
    };
    epochs
        .iter()
        .enumerate()
        .filter(|(_, e)| restrict.is_none_or(|p| e.band == p))
        .max_by(|(_, a), (_, b)| {
            let (ta, sa) = rank(a);
            let (tb, sb) = rank(b);
            ta.cmp(&tb).then_with(|| sa.total_cmp(&sb))
        })
        .map_or(0, |(i, _)| i)
}

/// Median usable flux for each band, used when overlaying bands on a relative scale.
pub fn band_medians(epochs: &[Epoch]) -> HashMap<String, f64> {
    let mut by_band: HashMap<&str, Vec<f64>> = HashMap::new();
    for e in epochs.iter().filter(|e| e.usable()) {
        by_band.entry(e.band.as_str()).or_default().push(e.flux);
    }
    let mut out = HashMap::with_capacity(by_band.len());
    for (band, mut vals) in by_band {
        if vals.is_empty() {
            continue;
        }
        let mid = vals.len() / 2;
        let median = *vals.select_nth_unstable_by(mid, f64::total_cmp).1;
        if median.is_finite() && median > 0.0 {
            out.insert(band.to_string(), median);
        }
    }
    out
}

/// Colour repeats after three bands and the marker shape then changes, so each pair is unique.
fn marker(ui: &egui::Painter, at: Pos2, band: usize, filled: bool, muted: bool) {
    let color = if muted { theme::MUTED } else { theme::BANDS[band % 3] };
    let stroke = Stroke::new(1.5, color);
    let fill = if filled && !muted { color } else { theme::SURFACE };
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

/// An arrow at the graph's edge, for a point above or below it.
fn arrow(ui: &egui::Painter, at: Pos2, up: bool, color: Color32) {
    let d = if up { -1.0 } else { 1.0 };
    let s = Stroke::new(2.0, color);
    let tip = at + vec2(0.0, 5.0 * d);
    ui.line_segment([at - vec2(0.0, 5.0 * d), tip], s);
    ui.line_segment([tip + vec2(-4.0, -4.0 * d), tip], s);
    ui.line_segment([tip + vec2(4.0, -4.0 * d), tip], s);
}

/// Where to draw the arrows of points above (`true`) or below the graph. `places` are in order of time.
/// Arrows that would cover each other are stacked inwards.
fn edge_arrows(places: &[Pos2], frame: Rect) -> Vec<Option<(Pos2, bool)>> {
    const APART: f32 = 11.0;
    const STEP: f32 = 13.0;
    let mut last = [[f32::NEG_INFINITY; 6]; 2];
    let arrow = |at: &Pos2| {
        let up = at.y < frame.top();
        if !(up || at.y > frame.bottom()) || !frame.x_range().contains(at.x) {
            return None;
        }
        let rows = &mut last[usize::from(up)];
        let row = rows.iter().position(|x| at.x - x >= APART).unwrap_or(rows.len() - 1);
        rows[row] = at.x;
        let inwards = 8.0 + row as f32 * STEP;
        Some((pos2(at.x, if up { frame.top() + inwards } else { frame.bottom() - inwards }), up))
    };
    places.iter().map(arrow).collect()
}

pub fn legend(ui: &mut Ui, bands: &[String], hidden: &mut HashSet<String>, any_flagged: bool) {
    for (i, band) in bands.iter().enumerate() {
        let is_hidden = hidden.contains(band);
        let response = ui
            .horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                let (r, mr) = ui.allocate_exact_size(vec2(12.0, 14.0), Sense::click());
                marker(ui.painter(), r.center(), i, !is_hidden, is_hidden);
                let mut text = RichText::new(band).color(if is_hidden { theme::AXIS } else { theme::INK });
                if is_hidden {
                    text = text.strikethrough();
                }
                let lr = ui.add(egui::Label::new(text).sense(Sense::click()));
                mr.union(lr)
            })
            .inner;
        let tip = if is_hidden { "Click to show this band" } else { "Click to hide this band" };
        if response.on_hover_text(tip).clicked() {
            if is_hidden {
                hidden.remove(band);
            } else {
                hidden.insert(band.clone());
            }
        }
        ui.add_space(6.0);
    }
    let mut entry = |draw: &dyn Fn(&egui::Painter, Pos2), text: &str| {
        let (r, _) = ui.allocate_exact_size(vec2(12.0, 14.0), Sense::hover());
        draw(ui.painter(), r.center());
        ui.label(RichText::new(text).color(theme::MUTED));
        ui.add_space(6.0);
    };
    entry(&|p, at| { p.circle_filled(at, 4.0, theme::MUTED); }, "in detection");
    entry(&|p, at| { p.circle_stroke(at, 4.0, Stroke::new(1.5, theme::MUTED)); }, "other");
    if any_flagged {
        entry(&cross, "unreliable");
    }
}

fn describe(e: &Epoch, event: &Event, scale: Option<f64>) -> String {
    let value = if e.flux.is_finite() {
        match scale {
            Some(m) => format!("{:.4} ± {:.4}× median  ({:.4} ± {:.4})", e.flux / m, e.flux_err / m, e.flux, e.flux_err),
            None => format!("{:.5} ± {:.5}", e.flux, e.flux_err),
        }
    } else {
        "no measurement".into()
    };
    let snr = if e.flux.is_finite() && e.snr.is_finite() { format!(", {:+.1}σ", e.snr) } else { String::new() };
    let flag = e.problem.as_ref().map_or(String::new(), |p| format!("\nUnreliable: {p}"));
    format!("{value}{snr}\n{}  MJD {:.5} {}{flag}", e.band, e.mjd, event.time_scale)
}

fn can_normalize_visible(epochs: &[Epoch], medians: &HashMap<String, f64>, opts: &PlotOptions<'_>) -> bool {
    if !opts.relative_by_band {
        return false;
    }
    let visible_bands_with_usable: HashSet<&str> = epochs
        .iter()
        .filter(|e| e.usable() && !opts.hidden.contains(&e.band))
        .map(|e| e.band.as_str())
        .collect();
    !visible_bands_with_usable.is_empty() && visible_bands_with_usable.iter().all(|b| medians.contains_key(*b))
}

/// Computes default Y-axis bounds `(lo, hi)` before margin.
///
/// All usable points of the event's own band (plus any `detected` points) always fit in the scale.
/// Other overlaid bands (such as Gaia BP/RP) use percentile + robust-sigma bounds so single
/// unflagged outliers outside the event do not squash the rest of the light curve.
pub(crate) fn compute_y_bounds(
    event: &Event,
    epochs: &[Epoch],
    medians: &HashMap<String, f64>,
    normalized_any: bool,
    opts: &PlotOptions<'_>,
) -> (f64, f64) {
    let scale_of = |e: &Epoch| if normalized_any { medians.get(&e.band).copied() } else { None };
    let scaled = |e: &Epoch| -> (f64, f64) {
        match scale_of(e) {
            Some(m) => (e.flux / m, e.flux_err / m),
            None => (e.flux, e.flux_err),
        }
    };
    let baseline = if normalized_any {
        Some(1.0)
    } else if event.baseline.is_finite() {
        Some(event.baseline)
    } else {
        None
    };

    let (mut lo, mut hi) = baseline.map_or((f64::INFINITY, f64::NEG_INFINITY), |b| (b, b));
    let mut other_bands: HashMap<&str, Vec<f64>> = HashMap::new();
    for e in epochs.iter().filter(|e| e.usable() && !opts.hidden.contains(&e.band)) {
        let (y, err) = scaled(e);
        if !y.is_finite() {
            continue;
        }
        let is_primary = opts.primary_band.is_none_or(|p| e.band == p);
        if is_primary || e.detected {
            let err = if err.is_finite() { err.abs() } else { 0.0 };
            lo = lo.min(y - err);
            hi = hi.max(y + err);
        } else {
            other_bands.entry(e.band.as_str()).or_default().push(y);
        }
    }

    for mut vals in other_bands.into_values() {
        let n = vals.len();
        if n == 0 {
            continue;
        }
        vals.sort_by(f64::total_cmp);
        let med = vals[n / 2];
        if n <= 4 {
            lo = lo.min(med);
            hi = hi.max(med);
        } else {
            let p5 = vals[(n - 1) * 5 / 100];
            let p16 = vals[(n - 1) * 16 / 100];
            let p84 = vals[(n - 1) * 84 / 100];
            let p95 = vals[(n - 1) * 95 / 100];
            let sigma = (0.5 * (p84 - p16)).max(1e-6 * med.abs());
            lo = lo.min(p5.max(med - 6.0 * sigma));
            hi = hi.max(p95.min(med + 6.0 * sigma));
        }
    }

    if !lo.is_finite() || !hi.is_finite() {
        (0.0, 1.0)
    } else if (hi - lo).abs() < 1e-12 {
        (lo - 1.0, hi + 1.0)
    } else {
        (lo, hi)
    }
}

/// Draws the graph. Returns the epoch that was clicked.
pub fn graph(ui: &mut Ui, id: usize, event: &Event, epochs: &[Epoch], bands: &[String], selected: usize, opts: &PlotOptions<'_>) -> Option<usize> {
    let origin = epochs.first()?.mjd.floor();
    let last = epochs.last()?.mjd - origin;
    let first = epochs[0].mjd - origin;
    let pad = ((last - first) * 0.03).max(1e-3);

    let medians = if opts.relative_by_band { band_medians(epochs) } else { HashMap::new() };
    // Only switch to a dimensionless relative axis when every visible usable band can be normalized.
    let normalized_any = can_normalize_visible(epochs, &medians, opts);
    let scale_of = |e: &Epoch| if normalized_any { medians.get(&e.band).copied() } else { None };
    let scaled = |e: &Epoch| -> (f64, f64) {
        match scale_of(e) {
            Some(m) => (e.flux / m, e.flux_err / m),
            None => (e.flux, e.flux_err),
        }
    };
    let baseline = if normalized_any {
        Some(1.0)
    } else if event.baseline.is_finite() {
        Some(event.baseline)
    } else {
        None
    };

    let (lo, hi) = compute_y_bounds(event, epochs, &medians, normalized_any, opts);
    let margin = 0.06 * (hi - lo);

    let y_label = if normalized_any { "Flux / band median".to_string() } else { event.flux_label.clone() };
    let visible_mask: Vec<bool> = bands.iter().map(|b| !opts.hidden.contains(b)).collect();
    let plot = Plot::new(("light curve", id, normalized_any, visible_mask))
        .x_axis_label(format!("Days since MJD {origin} ({})", event.time_scale))
        .y_axis_label(y_label)
        .default_x_bounds(first - pad, last + pad)
        .default_y_bounds(lo - margin, hi + margin)
        .show_x(false)
        .show_y(false)
        .show_crosshair(false)
        .show_background(false)
        .grid_color(theme::GRID)
        .label_formatter(|_| None)
        .show(ui, |p| {
            if let Some(b) = baseline {
                p.hline(HLine::new("no change", b).color(theme::MUTED).width(1.5).style(LineStyle::Dashed { length: 6.0 }));
            }
        });

    let frame = *plot.transform.frame();
    let painter = ui.painter().with_clip_rect(frame);
    let place = |e: &Epoch, y: f64| plot.transform.position_from_point(&PlotPoint::new(e.mjd - origin, y));
    let natural: Vec<Pos2> = epochs
        .iter()
        .map(|e| {
            let (y, _) = scaled(e);
            if opts.hidden.contains(&e.band) {
                Pos2::new(f32::NAN, f32::NAN)
            } else if y.is_finite() {
                place(e, y)
            } else {
                // Epochs without a flux sit on the bottom edge, so that they can still be opened.
                pos2(place(e, 0.0).x, frame.bottom() - 7.0)
            }
        })
        .collect();
    // Points above or below the graph get an arrow at its edge, so that none is missed.
    let outside = edge_arrows(&natural, frame);
    let anchor = |i: usize| outside[i].map_or(natural[i], |(at, _)| at);
    let x = place(&epochs[selected], 0.0).x;
    painter.vline(x, frame.y_range(), Stroke::new(1.0, theme::AXIS));

    for e in epochs.iter().filter(|e| !opts.hidden.contains(&e.band)) {
        let (y, dy) = scaled(e);
        if !(y.is_finite() && dy.is_finite()) {
            continue;
        }
        let band = bands.iter().position(|b| *b == e.band).unwrap_or(0);
        let color = if e.problem.is_some() { theme::MUTED } else { theme::BANDS[band % 3] };
        let ends = [place(e, y - dy), place(e, y + dy)];
        painter.line_segment(ends, Stroke::new(1.0, color.gamma_multiply(0.7)));
    }
    let point = |i: usize| {
        let e = &epochs[i];
        if opts.hidden.contains(&e.band) {
            return;
        }
        let band = bands.iter().position(|b| *b == e.band).unwrap_or(0);
        if let Some((at, up)) = outside[i] {
            arrow(&painter, at, up, if e.usable() { theme::BANDS[band % 3] } else { theme::MUTED });
        } else if e.usable() {
            marker(&painter, anchor(i), band, e.detected, false);
        } else {
            cross(&painter, anchor(i));
        }
    };
    (0..epochs.len()).for_each(point);
    if !opts.hidden.contains(&epochs[selected].band) {
        point(selected);
        painter.circle_stroke(anchor(selected), 8.0, Stroke::new(2.0, Color32::WHITE));
    }

    let pointer = plot.response.hover_pos()?;
    let nearest = epochs
        .iter()
        .enumerate()
        .filter(|(_, e)| !opts.hidden.contains(&e.band))
        .map(|(i, _)| (i, anchor(i).distance(pointer)))
        .min_by(|a, b| a.1.total_cmp(&b.1))?;
    if nearest.1 > 24.0 {
        return None;
    }
    let e = &epochs[nearest.0];
    painter.circle_stroke(anchor(nearest.0), 6.5, Stroke::new(1.0, theme::INK));
    let clicked = plot.response.clicked();
    let note = outside[nearest.0].map_or("", |(_, up)| if up { "Above the graph: " } else { "Below the graph: " });
    plot.response.on_hover_text_at_pointer(format!("{note}{}", describe(e, event, scale_of(e))));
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
            "{:>14}  {:<12} {:>13} {:>12} {:>8}  {:>9} {:>9}  {:>5} {:>5} {:>5}",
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
                "{:>14.5}  {:<12} {:>13.5} {:>12.5} {:>8.1}  {:>9.2} {:>9.2}  {:>5.1} {:>5.1} {:>5.1}{note}",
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Rings;

    fn mk(mjd: f64, band: &str, flux: f64, problem: Option<&str>) -> Epoch {
        Epoch {
            mjd,
            band: band.into(),
            flux,
            flux_err: 1.0,
            snr: 0.0,
            problem: problem.map(String::from),
            detected: false,
            x: 0.0,
            y: 0.0,
            rings: Rings { aperture: 0.0, annulus_in: 0.0, annulus_out: 0.0 },
            images: [None, None, None],
        }
    }

    fn gaia_event() -> Event {
        Event {
            id: "4439241519105608929".into(),
            kind: "dip".into(),
            dataset: "gaia_dr4 G".into(),
            band: Some("G".into()),
            store_event_id: Some(4439241519105608929),
            store_dataset: Some("gaia_dr4".into()),
            vet_status: Some("pass".into()),
            ra: 267.0,
            dec: -29.0,
            significance: 18.0,
            flux_label: "Flux (µJy)".into(),
            baseline: f64::NAN,
            time_scale: "TDB".into(),
            sky: None,
        }
    }

    #[test]
    fn band_medians_skip_unusable_and_non_positive_bands() {
        let epochs = vec![
            mk(1.0, "G", 100.0, None),
            mk(2.0, "G", 120.0, None),
            mk(3.0, "G", 110.0, None),
            mk(4.0, "G", 9999.0, Some("flagged")),
            mk(1.0, "BP", 40.0, None),
            mk(2.0, "BP", 50.0, None),
            mk(3.0, "BP", 60.0, None),
            mk(1.0, "DIFF", -1.0, None),
            mk(2.0, "DIFF", 0.0, None),
        ];
        assert_eq!(bands(&epochs), vec!["G", "BP", "DIFF"]);
        let m = band_medians(&epochs);
        assert_eq!(m.get("G"), Some(&110.0));
        assert_eq!(m.get("BP"), Some(&50.0));
        assert!(!m.contains_key("DIFF"), "non-positive median must not normalize");

        // While non-positive DIFF is visible, do not mix dimensionless ratios with raw counts.
        let mut hidden = HashSet::new();
        assert!(!can_normalize_visible(&epochs, &m, &PlotOptions { hidden: &hidden, relative_by_band: true, primary_band: Some("G") }));
        // Hiding DIFF lets the remaining positive bands normalize cleanly.
        hidden.insert("DIFF".into());
        assert!(can_normalize_visible(&epochs, &m, &PlotOptions { hidden: &hidden, relative_by_band: true, primary_band: Some("G") }));
    }

    #[test]
    fn points_outside_the_graph_get_arrows_that_do_not_cover_each_other() {
        let frame = Rect::from_min_max(pos2(100.0, 50.0), pos2(500.0, 250.0));
        let places = [
            pos2(50.0, -900.0),  // left of the graph
            pos2(200.0, 150.0),  // inside
            pos2(300.0, -900.0), // above, three at the same time
            pos2(300.0, 20.0),
            pos2(303.0, 10.0),
            pos2(303.0, 400.0), // below
            pos2(400.0, -5.0),  // above, apart from the others
            Pos2::new(f32::NAN, f32::NAN), // hidden band
        ];
        let arrows = edge_arrows(&places, frame);
        assert_eq!(arrows.iter().map(|a| a.map(|(_, up)| up)).collect::<Vec<_>>(), [None, None, Some(true), Some(true), Some(true), Some(false), Some(true), None]);
        let at: Vec<Pos2> = arrows.iter().flatten().map(|(at, _)| *at).collect();
        assert!(at.iter().all(|p| frame.shrink(5.0).contains(*p)));
        for (i, a) in at.iter().enumerate() {
            assert!(at[..i].iter().all(|b| a.distance(*b) > 9.0), "arrows overlap: {at:?}");
        }
        assert_eq!(at[0].y, at[4].y, "an arrow on its own stays at the edge");
    }

    #[test]
    fn bp_and_rp_outliers_outside_event_do_not_hijack_selection_or_scale() {
        let event = gaia_event();
        let mut epochs = Vec::new();
        // 20 epochs spanning 500 days; real G dip is at day 450 (flux 650 vs median 1000).
        for k in 0..20 {
            let mjd = 60000.0 + k as f64 * 25.0;
            let in_dip = k == 18; // day 450
            let mut g = mk(mjd, "G", if in_dip { 650.0 } else { 1000.0 + (k % 3) as f64 * 5.0 }, None);
            g.flux_err = 10.0;
            g.snr = if in_dip { -35.0 } else { 0.5 };
            g.detected = in_dip;
            epochs.push(g);

            // BP has an unflagged 22x outlier at day 200 (k == 8), far outside the G event.
            let mut bp = mk(mjd, "BP", if k == 8 { 8800.0 } else { 400.0 + (k % 3) as f64 * 4.0 }, None);
            bp.flux_err = 8.0;
            bp.snr = if k == 8 { 1050.0 } else { 0.3 };
            epochs.push(bp);

            // RP has an unflagged outlier 425 days before the event (k == 1).
            let mut rp = mk(mjd, "RP", if k == 1 { 24000.0 } else { 1500.0 + (k % 3) as f64 * 10.0 }, None);
            rp.flux_err = 15.0;
            rp.snr = if k == 1 { 1500.0 } else { 0.4 };
            epochs.push(rp);
        }
        // Also add a stronger non-detected G blip to verify `detected` G points still win.
        let mut g_other = mk(60050.0, "G", 900.0, None);
        g_other.flux_err = 1.0;
        g_other.snr = -100.0;
        epochs.push(g_other);
        epochs.sort_by(|a, b| a.mjd.total_cmp(&b.mjd));

        let primary = event_band_label(&event, &epochs);
        assert_eq!(primary.as_deref(), Some("G"));

        // Initial epoch must land on the detected G dip at MJD 60450, not the BP/RP outliers or undetected G blip.
        let chosen = initial_epoch(&epochs, primary.as_deref());
        assert_eq!(epochs[chosen].band, "G");
        assert!(epochs[chosen].detected);
        assert_eq!(epochs[chosen].mjd, 60450.0);

        // Relative Y scale must stay near the G dip [~0.64, ~1.05], NOT stretched to 22x by BP/RP outliers.
        let hidden = HashSet::new();
        let opts = PlotOptions { hidden: &hidden, relative_by_band: true, primary_band: primary.as_deref() };
        let medians = band_medians(&epochs);
        let (lo, hi) = compute_y_bounds(&event, &epochs, &medians, true, &opts);
        assert!((0.5..=0.65).contains(&lo), "lo={lo}");
        assert!((1.0..2.0).contains(&hi), "BP/RP outliers stretched relative y-scale: hi={hi}");

        // Raw flux scale must also stay near [~400, ~1600], NOT stretched to 24000 by BP/RP outliers.
        let raw_opts = PlotOptions { hidden: &hidden, relative_by_band: false, primary_band: primary.as_deref() };
        let (raw_lo, raw_hi) = compute_y_bounds(&event, &epochs, &HashMap::new(), false, &raw_opts);
        assert!((350.0..=410.0).contains(&raw_lo), "raw_lo={raw_lo}");
        assert!((1500.0..2500.0).contains(&raw_hi), "BP/RP outliers stretched raw y-scale: raw_hi={raw_hi}");
    }
}
