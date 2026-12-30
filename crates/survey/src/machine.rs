//! What this computer and its connection can do, and the settings that follow.

use crate::config::Config;
use crate::manifest::Section;
use anyhow::{Result, ensure};
use gaiaphot::lightcurve;
use gaiaphot::remote;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::time::{Duration, Instant};

pub struct Machine {
    pub cpu: String,
    pub threads: usize,
    pub memory: u64,
}

impl Machine {
    pub fn look() -> Machine {
        use sysinfo::{CpuRefreshKind, MemoryRefreshKind, RefreshKind, System};
        let s = System::new_with_specifics(
            RefreshKind::nothing().with_memory(MemoryRefreshKind::nothing().with_ram()).with_cpu(CpuRefreshKind::nothing()),
        );
        Machine {
            cpu: s.cpus().first().map(|c| c.brand().trim().to_string()).unwrap_or_default(),
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
            memory: s.total_memory(),
        }
    }

    /// The way memory is sold.
    pub fn memory_text(&self) -> String {
        format!("{:.0} GB", self.memory as f64 / f64::from(1 << 30))
    }

    /// Leaves about a sixth of the processor to whoever sits in front of it.
    pub fn use_threads(&self) -> usize {
        if self.threads < 3 { self.threads } else { self.threads - (self.threads / 6).max(1) }
    }

    /// Each section being downloaded, waiting or computed takes up to about 1 GB.
    pub fn use_downloads(&self) -> usize {
        match self.memory / 1_000_000_000 {
            0..6 => 1,
            6..12 => 2,
            _ => 3,
        }
    }
}

/// The columns that are read are this share of a file.
pub const SHARE_READ: f64 = 0.67;

/// Bytes per second that the connection manages, from a few seconds of downloading.
pub fn download_speed(from: &Section) -> Result<f64> {
    const PIECE: u64 = 1 << 20;
    const TIME: Duration = Duration::from_secs(4);
    let (next, got, failed) = (AtomicU64::new(0), AtomicU64::new(0), AtomicBool::new(false));
    let start = Instant::now();
    std::thread::scope(|s| {
        for _ in 0..12 {
            s.spawn(|| {
                while start.elapsed() < TIME && !failed.load(Relaxed) {
                    let a = next.fetch_add(PIECE, Relaxed);
                    if a + PIECE > from.bytes {
                        return;
                    }
                    match remote::get_range(&from.url, &format!("{a}-{}", a + PIECE - 1)) {
                        Ok((b, _)) => got.fetch_add(b.len() as u64, Relaxed),
                        Err(_) => return failed.store(true, Relaxed),
                    };
                }
            });
        }
    });
    let got = got.load(Relaxed);
    ensure!(got > 0, "cannot download from ESA's Gaia server. Check the internet connection, or try again later");
    Ok(got as f64 / start.elapsed().as_secs_f64())
}

/// Seconds that a typical section takes to compute on the current thread pool (and optional GPU),
/// from searching made-up stars.
pub fn compute_time(cfg: &Config, gpu: Option<&gaiaphot::ls_gpu::GpuLs>) -> f64 {
    if cfg.period.fmax == 0.0 {
        return 1.0;
    }
    /// A real section takes about as long as this many of the stars below.
    const SECTION: f64 = 80_000.0;
    let points = 40;
    let stars = match gpu {
        Some(g) if !g.info().is_software => 2048,
        Some(_) => 128,
        None => 64 * rayon::current_num_threads(),
    };
    let noise = |i: usize| (i * 7919 % 1009) as f64 / 1009.0;
    let time: Vec<f64> = (0..stars * points).map(|i| 1700.0 + 50.0 * ((i % points) as f64 + noise(i))).collect();
    let flux: Vec<f64> = (0..stars * points).map(|i| 1000.0 + 5.0 * noise(i + 3)).collect();
    let err = vec![1.0; flux.len()];
    let offsets: Vec<usize> = (0..=stars).map(|s| s * points).collect();
    let opt = lightcurve::Options { zero_point: 25.0, sigma: 3.0, maxiters: 5, fmax: cfg.period.fmax, samples_per_peak: cfg.period.samples_per_peak };
    if gpu.is_some() {
        // Warm up GPU driver/pipeline cache before timing.
        let _ = lightcurve::try_summarize_with_gpu(&time, &flux, &err, &offsets, opt, gpu);
    }
    let (start, mut rounds) = (Instant::now(), 0);
    while start.elapsed() < Duration::from_millis(1500) {
        let _ = std::hint::black_box(lightcurve::try_summarize_with_gpu(&time, &flux, &err, &offsets, opt, gpu));
        rounds += 1;
    }
    let ls_s = start.elapsed().as_secs_f64() * SECTION / (rounds * stars) as f64;
    if gpu.is_some() { ls_s + 1.0 } else { ls_s }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn settings_leave_room() {
        let m = |threads, gb: u64| {
            let m = Machine { cpu: String::new(), threads, memory: gb * 1_000_000_000 };
            (m.use_threads(), m.use_downloads())
        };
        assert_eq!([m(24, 67), m(4, 8), m(1, 4)], [(20, 3), (3, 2), (1, 1)]);
    }
}
