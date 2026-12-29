//! Colours. The series colours stay distinguishable with colour-blind vision on this background.

use eframe::egui::{Color32, Visuals};

pub const SURFACE: Color32 = Color32::from_rgb(0x19, 0x19, 0x19);
pub const PAGE: Color32 = Color32::from_rgb(0x0b, 0x0b, 0x0b);
pub const INK: Color32 = Color32::from_rgb(0xef, 0xef, 0xef);
pub const MUTED: Color32 = Color32::from_rgb(0x9c, 0x9c, 0x9c);
pub const GRID: Color32 = Color32::from_rgb(0x30, 0x30, 0x30);
pub const AXIS: Color32 = Color32::from_rgb(0x47, 0x47, 0x47);
pub const APERTURE: Color32 = Color32::from_rgb(0xfb, 0xb3, 0x15);
pub const ANNULUS: Color32 = Color32::from_rgb(0x3f, 0xe0, 0xc0);
pub const BANDS: [Color32; 3] = [
    Color32::from_rgb(0x33, 0x8c, 0xed),
    Color32::from_rgb(0xe7, 0x66, 0x24),
    Color32::from_rgb(0x00, 0xa8, 0x88),
];

pub fn visuals() -> Visuals {
    let mut v = Visuals::dark();
    v.panel_fill = SURFACE;
    v.window_fill = SURFACE;
    v.extreme_bg_color = PAGE;
    v.override_text_color = Some(INK);
    v.weak_text_color = Some(MUTED);
    v.selection.bg_fill = Color32::from_rgb(0x17, 0x57, 0xac);
    v
}
