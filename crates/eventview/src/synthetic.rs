//! Made-up events on frames the size of a Roman detector, to try the viewer without data.
//!
//! Any part of a frame can be computed on its own, so the light curves are real aperture
//! photometry on the same pixels that the viewer shows.

use crate::image::Image;
use crate::model::{Epoch, Event, EventSource, ImageKey, Plane, Rings, SkyFrame};
use anyhow::{Context, Result};
use rayon::prelude::*;
use std::f64::consts::PI;

const SIZE: usize = 4088;
const NOISE: f32 = 4.0;
const SKY: f32 = 100.0;
const PSF: f64 = 1.1;

struct Campaign {
    start: f64,
    step_days: f64,
    epochs: usize,
    bands: &'static [&'static str],
    rings: Rings,
}

const CAMPAIGNS: [Campaign; 3] = [
    // Roman's Galactic bulge cadence.
    Campaign { start: 61450.0, step_days: 12.1 / 1440.0, epochs: 300, bands: &["F146"], rings: Rings { aperture: 3.0, annulus_in: 6.0, annulus_out: 10.0 } },
    Campaign { start: 61500.0, step_days: 2.5, epochs: 48, bands: &["F106", "F129", "F158"], rings: Rings { aperture: 3.5, annulus_in: 7.0, annulus_out: 12.0 } },
    Campaign { start: 61470.0, step_days: 0.01, epochs: 14, bands: &["F146"], rings: Rings { aperture: 3.0, annulus_in: 6.0, annulus_out: 10.0 } },
];

#[derive(Clone, Copy)]
enum Shape {
    Lens { peak: f64, width: f64, u0: f64 },
    Transit { period: f64, duration: f64, depth: f64, phase: f64 },
    Supernova { start: f64 },
    Moving { vx: f64, vy: f64 },
}

#[derive(Clone, Copy)]
struct Target {
    campaign: usize,
    x: f64,
    y: f64,
    /// Flux of the star, or the peak flux of something that has none in the reference.
    flux: f64,
    shape: Shape,
}

impl Target {
    /// Position, and flux minus the reference flux, `t` days into the campaign.
    fn at(&self, t: f64, band: usize) -> (f64, f64, f64) {
        let mut position = (self.x, self.y);
        let change = match self.shape {
            Shape::Lens { peak, width, u0 } => {
                let u = u0.hypot((t - peak) / width);
                self.flux * ((u * u + 2.0) / (u * (u * u + 4.0).sqrt()) - 1.0)
            }
            Shape::Transit { period, duration, depth, phase } => {
                let from_middle = (t - phase + 0.5 * period).rem_euclid(period) - 0.5 * period;
                let edge = 0.15 * duration;
                -self.flux * depth * ((0.5 * duration - from_middle.abs()) / edge).clamp(0.0, 1.0)
            }
            Shape::Supernova { start } => {
                let s = (t - start) / 12.0;
                let color = [1.0, 0.8, 0.55][band];
                if s > 0.0 { self.flux * color * 1.9 * s * s * (-s).exp() } else { 0.0 }
            }
            Shape::Moving { vx, vy } => {
                position = (self.x + vx * t, self.y + vy * t);
                self.flux
            }
        };
        (position.0, position.1, change)
    }
}

pub struct Synthetic {
    width: usize,
    height: usize,
    events: Vec<Event>,
    targets: Vec<Target>,
    stars: [Vec<(f64, f64, f64)>; 3],
}

impl Default for Synthetic {
    fn default() -> Self {
        Self::new()
    }
}

impl Synthetic {
    pub fn new() -> Self {
        Self::with_size(SIZE, SIZE)
    }

    /// Creates a synthetic sample with custom frame dimensions (minimum 384×384 so moving targets stay inside).
    pub fn with_size(width: usize, height: usize) -> Self {
        let width = width.max(384);
        let height = height.max(384);
        let mut rng = Rng::new(7);
        let mut targets = Vec::new();
        let (x_hi, y_hi) = ((width as f64 - 188.0).max(160.0), (height as f64 - 188.0).max(160.0));
        for i in 0..24 {
            let (x, y) = (rng.between(150.0, x_hi), rng.between(150.0, y_hi));
            targets.push(match i % 4 {
                0 => {
                    let shape = Shape::Lens { peak: rng.between(0.8, 1.7), width: rng.between(0.08, 0.3), u0: rng.between(0.15, 0.6) };
                    Target { campaign: 0, x, y, flux: rng.between(800.0, 4000.0), shape }
                }
                1 => {
                    let period = rng.between(0.7, 1.1);
                    let shape = Shape::Transit { period, duration: rng.between(0.08, 0.14), depth: rng.between(0.008, 0.02), phase: rng.between(0.2, 0.6) };
                    Target { campaign: 0, x, y, flux: rng.between(15000.0, 30000.0), shape }
                }
                2 => Target { campaign: 1, x, y, flux: rng.between(600.0, 3000.0), shape: Shape::Supernova { start: rng.between(15.0, 50.0) } },
                _ => {
                    let shape = Shape::Moving { vx: rng.between(-600.0, -200.0), vy: rng.between(-150.0, 150.0) };
                    Target { campaign: 2, x, y, flux: rng.between(400.0, 1500.0), shape }
                }
            });
        }
        let area_scale = (width as f64 * height as f64) / (SIZE as f64 * SIZE as f64);
        let stars = [0, 1, 2].map(|c| {
            let count = (([9000, 2500, 2500][c] as f64 * area_scale).round() as usize).max(100);
            let mut stars: Vec<_> = (0..count)
                .map(|_| (rng.between(0.0, width as f64), rng.between(0.0, height as f64), 150.0 * rng.uniform().max(1e-4).powf(-0.8)))
                .collect();
            // Stars that vary are in the reference too.
            let varying = targets.iter().filter(|t| t.campaign == c && matches!(t.shape, Shape::Lens { .. } | Shape::Transit { .. }));
            stars.extend(varying.map(|t| (t.x, t.y, t.flux)));
            stars
        });
        let mut made = Self { width, height, events: Vec::new(), targets, stars };
        made.events = (0..made.targets.len()).into_par_iter().map(|i| made.describe(i)).collect();
        made
    }

    fn describe(&self, i: usize) -> Event {
        let t = &self.targets[i];
        let peak = self.measure(i).iter().filter(|e| e.usable()).map(|e| e.snr.abs()).fold(0.0, f64::max);
        let (kind, flux_label) = match t.shape {
            Shape::Lens { .. } => ("Microlensing", "Flux / reference flux"),
            Shape::Transit { .. } => ("Transit", "Flux / reference flux"),
            Shape::Supernova { .. } => ("Supernova", "Difference flux (counts)"),
            Shape::Moving { .. } => ("Moving object", "Difference flux (counts)"),
        };
        let scale = 0.11 / 3600.0;
        let cx = (self.width as f64 - 1.0) * 0.5;
        let cy = (self.height as f64 - 1.0) * 0.5;
        let dec = -29.0 + (t.y - cy) * scale;
        let campaign = &CAMPAIGNS[t.campaign];
        let band = (campaign.bands.len() == 1).then(|| campaign.bands[0].to_string());
        Event {
            id: format!("SYN-{:03}", i + 1),
            kind: kind.into(),
            dataset: "Simulated".into(),
            band,
            store_event_id: None,
            store_dataset: None,
            vet_status: None,
            ra: 267.0 - (t.x - cx) * scale / dec.to_radians().cos(),
            dec,
            significance: peak,
            flux_label: flux_label.into(),
            baseline: if flux_label.starts_with("Flux /") { 1.0 } else { 0.0 },
            time_scale: "UTC".into(),
            sky: Some(SkyFrame { arcsec_per_pixel: 0.11, north: [0.0, 1.0], east: [-1.0, 0.0] }),
        }
    }

    fn measure(&self, i: usize) -> Vec<Epoch> {
        let target = &self.targets[i];
        let campaign = &CAMPAIGNS[target.campaign];
        let relative = matches!(target.shape, Shape::Lens { .. } | Shape::Transit { .. });
        let unit = if relative { target.flux } else { 1.0 };
        let r = campaign.rings;
        let measure = |n: usize| {
            let t = n as f64 * campaign.step_days;
            let (x, y, _) = target.at(t, n % campaign.bands.len());
            let half = r.annulus_out.ceil() as usize + 1;
            let (x0, y0) = (x.round() as usize - half, y.round() as usize - half);
            let side = 2 * half + 1;
            let cutout = self.render(target.campaign, n, Plane::Difference, x0, y0, side, side);
            let (mut sum, mut area, mut sky) = (0.0, 0.0, Vec::new());
            for (k, &v) in cutout.iter().enumerate() {
                let d = ((x0 + k % side) as f64 - x).hypot((y0 + k / side) as f64 - y);
                if d <= r.aperture {
                    sum += v as f64;
                    area += 1.0;
                } else if d >= r.annulus_in && d <= r.annulus_out && v.is_finite() {
                    sky.push(v);
                }
            }
            sky.sort_unstable_by(f32::total_cmp);
            let background = sky[sky.len() / 2] as f64;
            // Fraction of a Gaussian star's light that falls inside the aperture.
            let inside = 1.0 - (-0.5 * (r.aperture / PSF).powi(2)).exp();
            let sigma = NOISE as f64 * 2f64.sqrt();
            let flux = (sum - area * background) / inside / unit;
            let flux_err = sigma * (area + area * area * PI / 2.0 / sky.len() as f64).sqrt() / inside / unit;
            Epoch {
                mjd: campaign.start + t,
                band: campaign.bands[n % campaign.bands.len()].into(),
                flux: if relative { 1.0 + flux } else { flux },
                flux_err,
                snr: flux / flux_err,
                problem: (!flux.is_finite()).then(|| "masked pixels in the aperture".into()),
                detected: (flux / flux_err).abs() > 5.0,
                x,
                y,
                rings: r,
                images: Plane::ALL.map(|p| Some(ImageKey { file: format!("{}/{n}/{}", target.campaign, p.name()).into(), hdu: String::new(), plane: 0 })),
            }
        };
        (0..campaign.epochs).map(measure).collect()
    }

    /// Computes the pixels of any rectangle inside a frame.
    #[allow(clippy::too_many_arguments)]
    fn render(&self, campaign: usize, epoch: usize, plane: Plane, x0: usize, y0: usize, w: usize, h: usize) -> Vec<f32> {
        let mut out = vec![0.0f32; w * h];
        let seed = |n: usize| (campaign * 1000 + n) as u64;
        let mut add_noise = |seed: u64, sign: f32| {
            out.par_chunks_exact_mut(w).enumerate().for_each(|(i, row)| add_noise_row(seed, y0 + i, x0, row, sign));
        };
        if plane != Plane::Reference {
            add_noise(seed(epoch + 1), 1.0);
        }
        if plane != Plane::Science {
            add_noise(seed(0), if plane == Plane::Difference { -1.0 } else { 1.0 });
        }
        if plane != Plane::Difference {
            out.iter_mut().for_each(|v| *v += SKY);
            for &(x, y, flux) in &self.stars[campaign] {
                add_star(&mut out, x0, y0, w, x, y, flux);
            }
        }
        if plane != Plane::Reference {
            let c = &CAMPAIGNS[campaign];
            for t in self.targets.iter().filter(|t| t.campaign == campaign) {
                let (x, y, flux) = t.at(epoch as f64 * c.step_days, epoch % c.bands.len());
                add_star(&mut out, x0, y0, w, x, y, flux);
            }
            self.mask(campaign, epoch, &mut out, x0, y0, w);
        }
        out
    }

    /// Bad pixels: a dead column, and a cosmic ray near each target every so often.
    fn mask(&self, campaign: usize, epoch: usize, out: &mut [f32], x0: usize, y0: usize, w: usize) {
        for (i, t) in self.targets.iter().enumerate().filter(|(_, t)| t.campaign == campaign) {
            let (tx, ty, _) = t.at(epoch as f64 * CAMPAIGNS[campaign].step_days, 0);
            let mut hit = |x: f64, y: f64| {
                let (x, y) = (x as i64 - x0 as i64, y as i64 - y0 as i64);
                if x >= 0 && x < w as i64 && y >= 0 && y < (out.len() / w) as i64 {
                    out[y as usize * w + x as usize] = f32::NAN;
                }
            };
            for dy in 0..60 {
                hit(t.x + 14.0, t.y - 30.0 + dy as f64);
            }
            if (epoch + 7 * i) % 41 == 5 {
                for k in 0..6 {
                    hit(tx - 2.0 + k as f64, ty + 0.5 * k as f64);
                }
            }
        }
    }
}

impl EventSource for Synthetic {
    fn title(&self) -> String {
        "Simulated sample".into()
    }
    fn events(&self) -> &[Event] {
        &self.events
    }
    fn epochs(&self, event: usize) -> Result<Vec<Epoch>> {
        Ok(self.measure(event))
    }
    fn image(&self, key: &ImageKey) -> Result<Image> {
        let name = key.file.to_string_lossy();
        let mut parts = name.split('/');
        let mut next = || parts.next().context("bad image key");
        let (campaign, epoch, plane) = (next()?.parse()?, next()?.parse()?, next()?);
        let plane = Plane::ALL.into_iter().find(|p| p.name() == plane).context("bad image key")?;
        Image::from_vec(self.width, self.height, self.render(campaign, epoch, plane, 0, 0, self.width, self.height))
    }
}

fn add_star(out: &mut [f32], x0: usize, y0: usize, w: usize, x: f64, y: f64, flux: f64) {
    let h = out.len() / w;
    let reach = 7.0;
    let clip = |from: f64, start: usize, n: usize| {
        let a = (from - reach).ceil() as i64 - start as i64;
        let b = (from + reach).floor() as i64 + 1 - start as i64;
        a.clamp(0, n as i64) as usize..b.clamp(0, n as i64) as usize
    };
    let peak = flux / (2.0 * PI * PSF * PSF);
    for j in clip(y, y0, h) {
        for i in clip(x, x0, w) {
            let (dx, dy) = ((x0 + i) as f64 - x, (y0 + j) as f64 - y);
            out[j * w + i] += (peak * (-0.5 * (dx * dx + dy * dy) / (PSF * PSF)).exp()) as f32;
        }
    }
}

/// Adds Gaussian noise that depends only on the seed and the pixel's position in the frame.
fn add_noise_row(seed: u64, y: usize, x0: usize, row: &mut [f32], sign: f32) {
    const BLOCK: usize = 64;
    let end = x0 + row.len();
    for block in x0 / BLOCK..end.div_ceil(BLOCK) {
        let mut rng = Rng::new((seed << 32) ^ ((y as u64) << 12) ^ block as u64);
        for pair in 0..BLOCK / 2 {
            let radius = NOISE * (-2.0 * (1.0 - rng.uniform() as f32).max(1e-7).ln()).sqrt();
            let (s, c) = (rng.uniform() as f32 * std::f32::consts::TAU).sin_cos();
            let x = block * BLOCK + 2 * pair;
            for (x, v) in [(x, radius * c), (x + 1, radius * s)] {
                if x >= x0 && x < end {
                    row[x - x0] += sign * v;
                }
            }
        }
    }
}

/// SplitMix64.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        let mut r = Rng(seed);
        r.0 = r.next();
        r
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let z = (self.0 ^ (self.0 >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn between(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.uniform()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cutout_equals_the_same_part_of_the_frame() {
        let s = Synthetic::with_size(1024, 1024);
        let target = &s.targets[0];
        let (x, y) = (target.x as usize - 20, target.y as usize - 20);
        let key = s.epochs(0).unwrap()[5].images[2].clone().unwrap();
        let img = s.image(&key).unwrap();
        assert_eq!((img.width, img.height), (1024, 1024));
        let (_, _, frame) = img.read_rect(x, y, 41, 41);
        let cutout = s.render(target.campaign, 5, Plane::Difference, x, y, 41, 41);
        assert!(frame.iter().zip(&cutout).all(|(a, b)| a.to_bits() == b.to_bits()));
    }

    #[test]
    fn photometry_recovers_the_injected_flux() {
        let s = Synthetic::new();
        for (i, t) in s.targets.iter().enumerate() {
            let c = &CAMPAIGNS[t.campaign];
            let unit = if s.events[i].flux_label.starts_with("Difference") { 1.0 } else { t.flux };
            let pulls: Vec<f64> = s.epochs(i).unwrap().iter().enumerate().filter(|(_, e)| e.usable())
                .map(|(n, e)| (e.flux - s.events[i].baseline - t.at(n as f64 * c.step_days, n % c.bands.len()).2 / unit) / e.flux_err)
                .collect();
            let worst = pulls.iter().fold(0.0f64, |a, p| a.max(p.abs()));
            // Loose, since whole-pixel apertures lose a little light.
            assert!(worst < 12.0, "event {i}: {worst} sigma");
        }
    }
}
