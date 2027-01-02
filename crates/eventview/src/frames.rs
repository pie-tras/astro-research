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
const MAX_MAPPED_SLOTS: usize = 64;
const MAX_FAILED_SLOTS: usize = 64;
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
        self.gpu.begin_frame();
        while let Ok((key, slot)) = self.receiver.try_recv() {
            self.slots.insert(key, (slot, self.tick));
        }
        let previous = self.tick - 1;
        evict_slots(&mut self.slots, previous, HOST_BUDGET, MAX_MAPPED_SLOTS, MAX_FAILED_SLOTS);
        if self.tiles.len() > TILE_BUDGET {
            let mut ages: Vec<u64> = self.tiles.values().map(|(_, t)| *t).collect();
            ages.sort_unstable();
            // Drop the older half, but nothing that was just on screen.
            let cut = ages[ages.len() / 2].min(previous);
            self.tiles.retain(|_, (_, t)| *t >= cut);
        }
    }

    /// Drops cached failed loads so re-selecting an event retries opening its images.
    pub fn clear_failed(&mut self) {
        self.slots.retain(|_, (s, _)| !matches!(s, Slot::Failed(_)));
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

fn evict_slots(slots: &mut HashMap<ImageKey, (Slot, u64)>, previous: u64, host_budget: usize, max_mapped: usize, max_failed: usize) {
    let mut used: usize = slots.values().map(|(s, _)| bytes(s)).sum();
    while used > host_budget {
        let old = slots.iter().filter(|(_, (s, t))| *t < previous && bytes(s) > 0);
        let Some(key) = old.min_by_key(|(_, (_, t))| *t).map(|(k, _)| k.clone()) else { break };
        used -= bytes(&slots.remove(&key).unwrap().0);
    }
    let mut mapped = slots.values().filter(|(s, _)| is_mapped(s)).count();
    while mapped > max_mapped {
        let old = slots.iter().filter(|(_, (s, t))| *t < previous && is_mapped(s));
        let Some(key) = old.min_by_key(|(_, (_, t))| *t).map(|(k, _)| k.clone()) else { break };
        slots.remove(&key);
        mapped -= 1;
    }
    let mut failed = slots.values().filter(|(s, _)| matches!(s, Slot::Failed(_))).count();
    while failed > max_failed {
        let old = slots.iter().filter(|(_, (s, t))| *t < previous && matches!(s, Slot::Failed(_)));
        let Some(key) = old.min_by_key(|(_, (_, t))| *t).map(|(k, _)| k.clone()) else { break };
        slots.remove(&key);
        failed -= 1;
    }
}

fn is_mapped(slot: &Slot) -> bool {
    matches!(slot, Slot::Ready(f) if f.image.is_mapped())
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
    use std::io::Write;

    #[test]
    fn level_count_matches_the_pyramid() {
        for (w, h) in [(1, 1), (512, 512), (513, 20), (4088, 4088), (4096, 4096), (5000, 300)] {
            let image = Image::from_vec(w, h, vec![0.0; w * h]).unwrap();
            let halved = image.pyramid(TILE).len();
            let frame = Frame { image, halved: OnceLock::new(), halving: AtomicBool::new(false) };
            assert_eq!(frame.level_count(), 1 + halved, "{w} x {h}");
        }
    }

    #[test]
    fn evicts_lru_mapped_and_failed_slots_without_dropping_active_ones() {
        let path = std::env::temp_dir().join(format!("eventview-lru-{}.bin", std::process::id()));
        {
            let mut f = std::fs::File::create(&path).unwrap();
            for v in [1.0f32, 2.0, 3.0, 4.0] {
                f.write_all(&v.to_be_bytes()).unwrap();
            }
        }
        let mut slots: HashMap<ImageKey, (Slot, u64)> = HashMap::new();
        for i in 0..6usize {
            let f = std::fs::File::open(&path).unwrap();
            let image = Image::from_file(&f, 0, 2, 2, true).unwrap();
            assert!(image.is_mapped());
            assert_eq!(image.resident_bytes(), 0);
            assert!(image.mapped_bytes() >= 16);
            let frame = Arc::new(Frame { image, halved: OnceLock::new(), halving: AtomicBool::new(false) });
            let key = ImageKey { file: path.clone(), hdu: String::new(), plane: i };
            // Entries 0..4 are old (ticks 1..5), entry 5 is active on the previous tick (10).
            let tick = if i < 5 { (i + 1) as u64 } else { 10 };
            slots.insert(key, (Slot::Ready(frame), tick));
        }
        for i in 0..4usize {
            let key = ImageKey { file: format!("missing-{i}").into(), hdu: String::new(), plane: 0 };
            slots.insert(key, (Slot::Failed("not found".into()), (i + 1) as u64));
        }

        evict_slots(&mut slots, 10, HOST_BUDGET, 3, 2);

        let mapped_planes: Vec<usize> = slots
            .iter()
            .filter(|(_, (s, _))| is_mapped(s))
            .map(|(k, _)| k.plane)
            .collect();
        assert_eq!(mapped_planes.len(), 3);
        // Oldest planes 0, 1, 2 were evicted; 3, 4 and active 5 remain.
        for kept in [3, 4, 5] {
            assert!(mapped_planes.contains(&kept), "expected plane {kept} to stay, got {mapped_planes:?}");
        }
        let failed_names: Vec<String> = slots
            .iter()
            .filter(|(_, (s, _))| matches!(s, Slot::Failed(_)))
            .map(|(k, _)| k.file.to_string_lossy().into_owned())
            .collect();
        assert_eq!(failed_names.len(), 2);
        assert!(failed_names.contains(&"missing-2".to_string()));
        assert!(failed_names.contains(&"missing-3".to_string()));

        // Active entries (tick >= previous) are never evicted even when over cap.
        evict_slots(&mut slots, 10, HOST_BUDGET, 0, 0);
        assert_eq!(slots.len(), 1);
        assert!(slots.contains_key(&ImageKey { file: path.clone(), hdu: String::new(), plane: 5 }));

        std::fs::remove_file(path).unwrap();
    }
}
