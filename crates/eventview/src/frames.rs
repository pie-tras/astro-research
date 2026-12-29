//! Opens frames on worker threads and keeps recently used frames and tiles.

use crate::gpu::{Draw, Gpu, Style, Texture};
use crate::image::{Image, Limits};
use crate::model::{EventSource, ImageKey};
use crate::view::{TILE, View};
use eframe::egui::{Context, Rect};
use std::collections::HashMap;
use std::sync::mpsc::{Receiver, Sender, channel};
use std::sync::{Arc, OnceLock, atomic::{AtomicBool, Ordering}};

const HOST_BUDGET: usize = 1536 << 20;
const TILE_BUDGET: usize = 512; // about 1 MB each
const UPLOADS_PER_REPAINT: usize = 24;

pub struct Frame {
    pub image: Image,
    halved: OnceLock<Vec<Image>>,
    halving: AtomicBool,
}

impl Frame {
    fn level(&self, level: usize) -> Option<&Image> {
        match level {
            0 => Some(&self.image),
            n => self.halved.get()?.get(n - 1),
        }
    }
    fn level_count(&self) -> usize {
        let longest = self.image.width.max(self.image.height);
        1 + longest.div_ceil(TILE).next_power_of_two().ilog2() as usize
    }
    fn resident_bytes(&self) -> usize {
        self.image.resident_bytes() + self.halved.get().map_or(0, |l| l.iter().map(Image::resident_bytes).sum())
    }
}

pub enum Slot {
    Loading,
    Ready(Arc<Frame>),
    Failed(String),
}

#[derive(Clone, PartialEq, Eq, Hash)]
struct TileKey {
    image: ImageKey,
    level: usize,
    tile: (usize, usize),
}

pub struct Frames {
    source: Arc<dyn EventSource>,
    ctx: Context,
    gpu: Gpu,
    slots: HashMap<ImageKey, (Slot, u64)>,
    tiles: HashMap<TileKey, (Texture, u64)>,
    sender: Sender<(ImageKey, Slot)>,
    receiver: Receiver<(ImageKey, Slot)>,
    tick: u64,
    uploads: usize,
    /// Tiles and overviews that this repaint had to leave out.
    pending: usize,
}

impl Frames {
    pub fn new(source: Arc<dyn EventSource>, ctx: Context, gpu: Gpu) -> Self {
        let (sender, receiver) = channel();
        Self { source, ctx, gpu, slots: HashMap::new(), tiles: HashMap::new(), sender, receiver, tick: 0, uploads: 0, pending: 0 }
    }

    /// Call once per repaint, before anything else.
    pub fn begin(&mut self) {
        self.tick += 1;
        self.uploads = 0;
        self.pending = 0;
        while let Ok((key, slot)) = self.receiver.try_recv() {
            self.slots.insert(key, (slot, self.tick));
        }
        let previous = self.tick - 1;
        let mut used: usize = self.slots.values().map(|(s, _)| bytes(s)).sum();
        while used > HOST_BUDGET {
            let old = self.slots.iter().filter(|(_, (s, t))| *t < previous && bytes(s) > 0);
            let Some(key) = old.min_by_key(|(_, (_, t))| *t).map(|(k, _)| k.clone()) else { break };
            used -= bytes(&self.slots.remove(&key).unwrap().0);
        }
        if self.tiles.len() > TILE_BUDGET {
            let mut ages: Vec<u64> = self.tiles.values().map(|(_, t)| *t).collect();
            ages.sort_unstable();
            // Drop the older half, but nothing that was just on screen.
            let cut = ages[ages.len() / 2].min(previous);
            self.tiles.retain(|_, (_, t)| *t >= cut);
        }
    }

    pub fn idle(&self) -> bool {
        self.pending == 0 && self.slots.values().all(|(s, _)| !matches!(s, Slot::Loading))
    }

    /// Returns a frame, starting to open it if needed.
    pub fn get(&mut self, key: &ImageKey) -> &Slot {
        let tick = self.tick;
        let (slot, used) = self.slots.entry(key.clone()).or_insert_with(|| {
            let (source, sender, ctx, key) = (self.source.clone(), self.sender.clone(), self.ctx.clone(), key.clone());
            rayon::spawn(move || {
                let slot = match source.image(&key) {
                    Ok(image) => Slot::Ready(Arc::new(Frame { image, halved: OnceLock::new(), halving: AtomicBool::new(false) })),
                    Err(e) => Slot::Failed(format!("{e:#}")),
                };
                // The viewer may have closed, which is fine.
                let _ = sender.send((key, slot));
                ctx.request_repaint();
            });
            (Slot::Loading, tick)
        });
        *used = tick;
        slot
    }

    /// Prepares the visible part of a frame. Returns `None` while its overview is being computed.
    pub fn draw(&mut self, key: &ImageKey, frame: &Arc<Frame>, view: View, panel: Rect, limits: Limits, style: Style) -> Option<Draw> {
        // From here on positions are relative to the first pixel of this image.
        let view = View { x: view.x - frame.image.x0 as f64, y: view.y - frame.image.y0 as f64, ..view };
        let level = view.level(self.ctx.pixels_per_point(), frame.level_count());
        let Some(image) = frame.level(level) else {
            if !frame.halving.swap(true, Ordering::Relaxed) {
                let (frame, ctx) = (frame.clone(), self.ctx.clone());
                rayon::spawn(move || {
                    let _ = frame.halved.set(frame.image.pyramid(TILE));
                    ctx.request_repaint();
                });
            }
            self.pending += 1;
            return None;
        };
        let mut visible = Vec::new();
        for tile in view.tiles(panel, level, image.width, image.height) {
            let id = TileKey { image: key.clone(), level, tile };
            if !self.tiles.contains_key(&id) {
                if self.uploads == UPLOADS_PER_REPAINT {
                    self.pending += 1;
                    self.ctx.request_repaint();
                    continue;
                }
                self.uploads += 1;
                let (w, h, pixels) = image.read_rect(tile.0 * TILE, tile.1 * TILE, TILE, TILE);
                self.tiles.insert(id.clone(), (self.gpu.upload(w, h, &pixels), 0));
            }
            let (texture, used) = self.tiles.get_mut(&id).unwrap();
            *used = self.tick;
            visible.push((texture.clone(), view.tile_rect(panel, level, tile, texture.width, texture.height)));
        }
        Some(self.gpu.draw(panel, visible, limits, style))
    }
}

fn bytes(slot: &Slot) -> usize {
    match slot {
        Slot::Ready(f) => f.resident_bytes(),
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn level_count_matches_the_pyramid() {
        for (w, h) in [(1, 1), (512, 512), (513, 20), (4088, 4088), (4096, 4096), (5000, 300)] {
            let image = Image::from_vec(w, h, vec![0.0; w * h]).unwrap();
            let halved = image.pyramid(TILE).len();
            let frame = Frame { image, halved: OnceLock::new(), halving: AtomicBool::new(false) };
            assert_eq!(frame.level_count(), 1 + halved, "{w} x {h}");
        }
    }
}
