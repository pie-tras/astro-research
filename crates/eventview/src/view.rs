//! The mapping between image pixels and the screen, and the choice of tiles to draw.

use eframe::egui::{Pos2, Rect, Vec2, pos2};

/// Side of a texture tile, in pixels.
pub const TILE: usize = 512;

/// Shared by the three image panels, so they always show the same area.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct View {
    /// Image position at the middle of the panel.
    pub x: f64,
    pub y: f64,
    /// Screen points per image pixel.
    pub zoom: f64,
}

impl View {
    pub fn to_screen(self, panel: Rect, x: f64, y: f64) -> Pos2 {
        let c = panel.center();
        pos2(c.x + ((x - self.x) * self.zoom) as f32, c.y - ((y - self.y) * self.zoom) as f32)
    }

    pub fn to_image(self, panel: Rect, p: Pos2) -> (f64, f64) {
        let d = p - panel.center();
        (self.x + d.x as f64 / self.zoom, self.y - d.y as f64 / self.zoom)
    }

    /// Shows a circle of the given radius with nothing cut off.
    pub fn fit(panel: Vec2, x: f64, y: f64, radius: f64) -> Self {
        let side = panel.x.min(panel.y).max(1.0) as f64;
        View { x, y, zoom: (side / (2.0 * radius)).clamp(0.01, 200.0) }
    }

    pub fn pan(&mut self, drag: Vec2) {
        self.x -= drag.x as f64 / self.zoom;
        self.y += drag.y as f64 / self.zoom;
    }

    /// Zooms while keeping the image position under `at` in place.
    pub fn zoom_about(&mut self, panel: Rect, at: Pos2, factor: f64) {
        let (x, y) = self.to_image(panel, at);
        self.zoom = (self.zoom * factor).clamp(0.01, 200.0);
        let (nx, ny) = self.to_image(panel, at);
        self.x += x - nx;
        self.y += y - ny;
    }

    /// The halving level to draw. Never shrinks a level by more than rounding, so faint sources
    /// are averaged and not skipped.
    pub fn level(&self, pixels_per_point: f32, levels: usize) -> usize {
        let screen_pixels = self.zoom * pixels_per_point as f64;
        let wanted = (-screen_pixels.log2() - 1e-6).ceil().max(0.0) as usize;
        wanted.min(levels - 1)
    }

    /// Tiles of a `width` x `height` level that are visible in the panel, as column and row.
    pub fn tiles(&self, panel: Rect, level: usize, width: usize, height: usize) -> Vec<(usize, usize)> {
        let side = (TILE << level) as f64;
        let (x0, y0) = self.to_image(panel, panel.left_bottom());
        let (x1, y1) = self.to_image(panel, panel.right_top());
        let range = |a: f64, b: f64, n: usize| {
            let count = n.div_ceil(TILE) as f64;
            let first = ((a + 0.5) / side).floor().clamp(0.0, count);
            let end = ((b + 0.5) / side).ceil().clamp(0.0, count);
            first as usize..end as usize
        };
        let columns = range(x0, x1, width);
        range(y0, y1, height).flat_map(|r| columns.clone().map(move |c| (c, r))).collect()
    }

    /// Where a tile of `w` x `h` level pixels lands on screen.
    pub fn tile_rect(&self, panel: Rect, level: usize, tile: (usize, usize), w: usize, h: usize) -> Rect {
        let scale = (1usize << level) as f64;
        let x = (tile.0 * TILE) as f64 * scale - 0.5;
        let y = (tile.1 * TILE) as f64 * scale - 0.5;
        let a = self.to_screen(panel, x, y);
        let b = self.to_screen(panel, x + w as f64 * scale, y + h as f64 * scale);
        Rect::from_two_pos(a, b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PANEL: Rect = Rect { min: Pos2 { x: 100.0, y: 50.0 }, max: Pos2 { x: 500.0, y: 350.0 } };

    #[test]
    fn screen_and_image_positions_invert() {
        let v = View { x: 2044.0, y: 100.0, zoom: 3.0 };
        assert_eq!(v.to_screen(PANEL, 2044.0, 100.0), PANEL.center());
        assert!(v.to_screen(PANEL, 2044.0, 101.0).y < PANEL.center().y, "rows count upwards");
        let (x, y) = v.to_image(PANEL, v.to_screen(PANEL, 2050.0, 90.0));
        assert!((x - 2050.0).abs() < 1e-4 && (y - 90.0).abs() < 1e-4);
    }

    #[test]
    fn zoom_keeps_the_pointer_in_place() {
        let mut v = View { x: 10.0, y: 20.0, zoom: 2.0 };
        let at = pos2(180.0, 300.0);
        let before = v.to_image(PANEL, at);
        v.zoom_about(PANEL, at, 1.7);
        let after = v.to_image(PANEL, at);
        assert!((before.0 - after.0).abs() < 1e-9 && (before.1 - after.1).abs() < 1e-9);
    }

    #[test]
    fn only_visible_tiles_are_drawn() {
        let close = View { x: 2000.0, y: 2000.0, zoom: 8.0 };
        assert_eq!(close.level(1.0, 4), 0);
        assert_eq!(close.tiles(PANEL, 0, 4088, 4088), vec![(3, 3)]);
        let whole = View { x: 2043.5, y: 2043.5, zoom: 300.0 / 4088.0 };
        assert_eq!(whole.level(1.0, 4), 3);
        assert_eq!(whole.tiles(PANEL, 3, 511, 511), vec![(0, 0)]);
        assert!(View { x: -9000.0, y: 0.0, zoom: 1.0 }.tiles(PANEL, 0, 4088, 4088).is_empty());
    }

    #[test]
    fn a_pixel_centre_is_the_middle_of_its_square() {
        let v = View { x: 512.0, y: 0.0, zoom: 10.0 };
        let r = v.tile_rect(PANEL, 0, (1, 0), 1, 1);
        assert!((r.center() - PANEL.center()).length() < 1e-3 && (r.width() - 10.0).abs() < 1e-3);
    }
}
