//! Batched GPU Lomb-Scargle peak finder built on `wgpu` compute shaders.
//!
//! Designed for throughput on consumer/cloud GPUs with low FP64 rates (RTX 3080, Colab L4):
//! coarse frequency phases are precomputed in `f64` on CPU as 32-bit wrapping fixed-point turns,
//! the inner `FINE = 4` rotation/FMA scan and top-4 reduction run in `f32` on GPU, and the top-4
//! candidate bins plus low-frequency bins are refined in exact `f64` on CPU.

use crate::ls::{self, Grid, Prepared};
use anyhow::{Context, Result, bail};
use bytemuck::{Pod, Zeroable};
use std::sync::Mutex;

/// Maximum epochs per star handled on the GPU direct-sum path (fits in 6 KB workgroup shared memory).
/// Stars with more epochs run concurrently on CPU NUFFT.
pub const MAX_EPOCHS: usize = 256;

/// Number of top candidate frequency indices returned per star by the GPU kernel.
pub const TOP_K: usize = 4;

/// Maximum stars per GPU dispatch (~30–60 ms on RTX 3080, keeping desktop display & Ctrl-C responsive
/// and well within WebGPU's 65,535 workgroup limit and 128 MB storage buffer limit).
pub const BATCH_STARS: usize = 4096;

const SHADER: &str = include_str!("ls.wgsl");

/// Controls how [`GpuLs::new`] selects a GPU adapter.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GpuMode {
    /// Use a hardware GPU if available; return `Ok(None)` on CPU-only systems (skips software adapters).
    #[default]
    Auto,
    /// Require a hardware GPU; return an error if none is found.
    On,
    /// Use any adapter including software renderers such as Mesa `llvmpipe` (for tests and CI).
    ForceAny,
    /// Disable GPU acceleration.
    Off,
}

impl std::str::FromStr for GpuMode {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Ok(Self::Auto),
            "on" | "yes" | "true" | "1" => Ok(Self::On),
            "force" | "any" => Ok(Self::ForceAny),
            "off" | "no" | "false" | "0" => Ok(Self::Off),
            _ => Err(format!("unknown GPU mode `{s}` (expected auto, on, or off)")),
        }
    }
}

/// Metadata describing the selected GPU adapter.
#[derive(Clone, Debug)]
pub struct GpuInfo {
    pub name: String,
    pub backend: String,
    pub is_software: bool,
}

impl std::fmt::Display for GpuInfo {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} ({})", self.name, self.backend)
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub(crate) struct GpuStar {
    pub epoch_offset: u32,
    pub n_epochs: u32,
    pub n_freq: u32,
    pub start_freq: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
pub(crate) struct GpuEpoch {
    pub phase0: u32,
    pub dphase4: u32,
    pub dc: f32,
    pub ds: f32,
    pub w: f32,
    pub wy: f32,
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
struct GpuCandidate {
    idx: u32,
    power: f32,
}

#[inline]
fn turns_to_u32(f: f64, t: f64) -> u32 {
    let k = (f * t).round();
    let frac = f.mul_add(t, -k).rem_euclid(1.0);
    (frac * 4_294_967_296.0).round() as u64 as u32
}

/// Number of lowest-frequency bins evaluated in exact `f64` on CPU before handing `[start_freq, n)`
/// to the GPU, avoiding low-frequency `cc - c^2` cancellation near `f0 = 0.5 * df`.
#[inline]
pub(crate) fn low_freq_exact(samples_per_peak: f64) -> usize {
    ((1.5 * samples_per_peak).ceil() as usize).clamp(8, 32).next_multiple_of(4)
}

/// Packs one prepared light curve's epochs into GPU fixed-point/normalized records.
/// Caller guarantees `p.yy > 0.0 && p.yy.is_finite()` and `p.t.len() <= MAX_EPOCHS`.
pub(crate) fn pack_epochs(p: &Prepared, grid: Grid, out: &mut Vec<GpuEpoch>) {
    let inv_sqrt_yy = p.yy.sqrt().recip();
    let step4 = 4.0 * grid.df;
    for ((&t, &w), &wy) in p.t.iter().zip(&p.w).zip(&p.wy) {
        let phase0 = turns_to_u32(grid.f0, t);
        let dphase4 = turns_to_u32(step4, t);
        let k = (grid.df * t).round();
        let (ds, dc) = (std::f64::consts::TAU * grid.df.mul_add(t, -k)).sin_cos();
        out.push(GpuEpoch {
            phase0,
            dphase4,
            dc: dc as f32,
            ds: ds as f32,
            w: w as f32,
            wy: (wy * inv_sqrt_yy) as f32,
        });
    }
}

struct Scratch {
    star_buf: wgpu::Buffer,
    epoch_buf: wgpu::Buffer,
    out_buf: wgpu::Buffer,
    readback_buf: wgpu::Buffer,
    bind_group: wgpu::BindGroup,
    star_cap: usize,
    epoch_cap: usize,
}

/// Reusable `wgpu` compute context for batched Lomb-Scargle peak scanning.
pub struct GpuLs {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    bind_group_layout: wgpu::BindGroupLayout,
    scratch: Mutex<Scratch>,
    info: GpuInfo,
}

fn adapter_rank(info: &wgpu::AdapterInfo) -> Option<u8> {
    let dev = match info.device_type {
        wgpu::DeviceType::DiscreteGpu => 30,
        wgpu::DeviceType::IntegratedGpu => 20,
        wgpu::DeviceType::VirtualGpu => 15,
        wgpu::DeviceType::Cpu => 5,
        wgpu::DeviceType::Other => 10,
    };
    let api = match info.backend {
        wgpu::Backend::Vulkan | wgpu::Backend::Metal | wgpu::Backend::Dx12 => 3,
        _ => 1,
    };
    Some(dev + api)
}

fn allocate_scratch(
    device: &wgpu::Device,
    layout: &wgpu::BindGroupLayout,
    star_cap: usize,
    epoch_cap: usize,
) -> Scratch {
    let star_cap = star_cap.max(1);
    let epoch_cap = epoch_cap.max(1);
    let star_bytes = (star_cap * std::mem::size_of::<GpuStar>()) as u64;
    let epoch_bytes = (epoch_cap * std::mem::size_of::<GpuEpoch>()) as u64;
    let out_bytes = (star_cap * TOP_K * std::mem::size_of::<GpuCandidate>()) as u64;

    let star_buf = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("ls-stars"),
        size: star_bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    let epoch_buf = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("ls-epochs"),
        size: epoch_bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    let out_buf = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("ls-out"),
        size: out_bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
        mapped_at_creation: false,
    });
    let readback_buf = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("ls-readback"),
        size: out_bytes,
        usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    let bind_group = device.create_bind_group(&wgpu::BindGroupDescriptor {
        label: Some("ls-bind-group"),
        layout,
        entries: &[
            wgpu::BindGroupEntry { binding: 0, resource: star_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 1, resource: epoch_buf.as_entire_binding() },
            wgpu::BindGroupEntry { binding: 2, resource: out_buf.as_entire_binding() },
        ],
    });
    Scratch { star_buf, epoch_buf, out_buf, readback_buf, bind_group, star_cap, epoch_cap }
}

impl GpuLs {
    /// Initializes a GPU Lomb-Scargle context according to `mode`.
    /// Returns `Ok(None)` when `mode` is `Off`, or when `mode` is `Auto` and no hardware GPU is found.
    pub fn new(mode: GpuMode) -> Result<Option<Self>> {
        if mode == GpuMode::Off {
            return Ok(None);
        }
        let backends = wgpu::Backends::VULKAN | wgpu::Backends::METAL | wgpu::Backends::DX12;
        let instance = wgpu::Instance::new(wgpu::InstanceDescriptor {
            backends,
            ..wgpu::InstanceDescriptor::new_without_display_handle()
        });
        let mut adapters: Vec<wgpu::Adapter> = pollster::block_on(instance.enumerate_adapters(backends))
            .into_iter()
            .filter(|a| {
                let ty = a.get_info().device_type;
                mode == GpuMode::ForceAny
                    || matches!(ty, wgpu::DeviceType::DiscreteGpu | wgpu::DeviceType::IntegratedGpu | wgpu::DeviceType::VirtualGpu)
            })
            .collect();
        adapters.sort_by_key(|a| std::cmp::Reverse(adapter_rank(&a.get_info())));

        if adapters.is_empty() {
            return match mode {
                GpuMode::Auto => Ok(None),
                GpuMode::On => bail!("no hardware GPU adapter found (use `--gpu off` for CPU-only)"),
                GpuMode::ForceAny => bail!("no wgpu GPU or software Vulkan adapter found"),
                GpuMode::Off => Ok(None),
            };
        }

        let mut last_err = None;
        let mut opened = None;
        for adapter in adapters {
            let ainfo = adapter.get_info();
            match pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
                label: Some("gaiaphot-ls"),
                required_features: wgpu::Features::empty(),
                required_limits: wgpu::Limits::default(),
                ..Default::default()
            })) {
                Ok((device, queue)) => {
                    opened = Some((ainfo, device, queue));
                    break;
                }
                Err(e) => last_err = Some(anyhow::Error::new(e).context(format!("GPU `{}` failed to initialize", ainfo.name))),
            }
        }
        let Some((ainfo, device, queue)) = opened else {
            let err = last_err.unwrap_or_else(|| anyhow::anyhow!("failed to open GPU device"));
            if mode == GpuMode::Auto {
                eprintln!("warning: {err:#}; continuing on CPU");
                return Ok(None);
            }
            return Err(err);
        };
        let info = GpuInfo {
            name: ainfo.name.clone(),
            backend: format!("{:?}", ainfo.backend),
            is_software: ainfo.device_type == wgpu::DeviceType::Cpu,
        };

        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("gaiaphot-ls-wgsl"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("gaiaphot-ls-pipeline"),
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let bind_group_layout = pipeline.get_bind_group_layout(0);
        let scratch = allocate_scratch(&device, &bind_group_layout, 1024, 1024 * 64);

        Ok(Some(Self { device, queue, pipeline, bind_group_layout, scratch: Mutex::new(scratch), info }))
    }

    /// Reads `GAIAPHOT_GPU` (`auto`, `on`, `force`, `off`; default `auto`) and initializes [`GpuLs`].
    pub fn from_env() -> Result<Option<Self>> {
        let mode = match std::env::var("GAIAPHOT_GPU") {
            Ok(v) if !v.trim().is_empty() => v.parse::<GpuMode>().map_err(|e| anyhow::anyhow!("{e}"))?,
            _ => GpuMode::Auto,
        };
        Self::new(mode)
    }

    pub fn info(&self) -> &GpuInfo {
        &self.info
    }

    /// Runs one GPU batch (at most [`BATCH_STARS`] stars) and returns the top-[`TOP_K`] candidate
    /// frequency indices per star (`u32::MAX` for empty sentinel slots).
    pub(crate) fn scan_batch(&self, stars: &[GpuStar], epochs: &[GpuEpoch]) -> Result<Vec<[u32; TOP_K]>> {
        if stars.is_empty() {
            return Ok(Vec::new());
        }
        assert!(stars.len() <= BATCH_STARS, "batch exceeds BATCH_STARS ({BATCH_STARS})");

        let mut scratch = self.scratch.lock().expect("gpu scratch mutex poisoned");
        if stars.len() > scratch.star_cap || epochs.len() > scratch.epoch_cap {
            let new_stars = scratch.star_cap.max(stars.len()).next_power_of_two().min(BATCH_STARS);
            let new_epochs = scratch.epoch_cap.max(epochs.len()).next_power_of_two();
            *scratch = allocate_scratch(&self.device, &self.bind_group_layout, new_stars, new_epochs);
        }

        self.queue.write_buffer(&scratch.star_buf, 0, bytemuck::cast_slice(stars));
        if !epochs.is_empty() {
            self.queue.write_buffer(&scratch.epoch_buf, 0, bytemuck::cast_slice(epochs));
        }

        let out_bytes = (stars.len() * TOP_K * std::mem::size_of::<GpuCandidate>()) as u64;
        let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor { label: Some("ls-enc") });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some("ls-pass"),
                timestamp_writes: None,
            });
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &scratch.bind_group, &[]);
            pass.dispatch_workgroups(stars.len() as u32, 1, 1);
        }
        encoder.copy_buffer_to_buffer(&scratch.out_buf, 0, &scratch.readback_buf, 0, out_bytes);
        let sub = self.queue.submit(Some(encoder.finish()));

        let slice = scratch.readback_buf.slice(..out_bytes);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |res| {
            let _ = tx.send(res);
        });
        self.device
            .poll(wgpu::PollType::Wait { submission_index: Some(sub), timeout: None })
            .context("wgpu device poll failed")?;
        rx.recv().context("gpu readback channel closed")?.context("gpu buffer map failed")?;

        let raw = match slice.get_mapped_range() {
            Ok(r) => r,
            Err(e) => {
                scratch.readback_buf.unmap();
                return Err(e).context("gpu mapped range failed");
            }
        };
        let cands: &[GpuCandidate] = bytemuck::cast_slice(&raw);
        let mut out = Vec::with_capacity(stars.len());
        for chunk in cands.as_chunks::<TOP_K>().0 {
            out.push([chunk[0].idx, chunk[1].idx, chunk[2].idx, chunk[3].idx]);
        }
        drop(raw);
        scratch.readback_buf.unmap();
        Ok(out)
    }

    /// Evaluates exact `f64` GLS power on `[0, start_freq)` plus the GPU's top-K candidate indices
    /// and returns the exact winning [`ls::Peak`].
    pub(crate) fn refine_peak(
        t: &[f64],
        dy: &[f64],
        p: &Prepared,
        grid: Grid,
        start_freq: usize,
        cands: [u32; TOP_K],
    ) -> ls::Peak {
        let mut best_k = usize::MAX;
        let mut best_p = f64::NAN;
        let mut consider = |k: usize| {
            if k >= grid.n {
                return;
            }
            let z = ls::power_at(p, grid.freq(k));
            if z > best_p || (best_p.is_nan() && !z.is_nan()) || (z == best_p && k < best_k) {
                best_k = k;
                best_p = z;
            }
        };
        for k in 0..start_freq.min(grid.n) {
            consider(k);
        }
        for &c in &cands {
            if c != u32::MAX {
                consider(c as usize);
            }
        }
        if best_p.is_nan() || best_k >= grid.n {
            return ls::Peak { freq: f64::NAN, power: f64::NAN, fap: f64::NAN };
        }
        ls::Peak {
            freq: grid.freq(best_k),
            power: best_p,
            fap: ls::fap_baluev(best_p, grid.freq(grid.n - 1), t, dy),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lightcurve::{self, Options};

    fn test_gpu() -> GpuLs {
        GpuLs::new(GpuMode::ForceAny).expect("a GPU or Mesa Vulkan software adapter is required for GPU tests").expect("ForceAny returns Some")
    }

    /// Deterministic PRNG (SplitMix64) so tests are reproducible and offline.
    struct Rng(u64);
    impl Rng {
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn f64(&mut self) -> f64 {
            (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn gpu_matches_cpu_on_gaia_baseline_and_edge_cases() {
        let gpu = test_gpu();
        let mut rng = Rng(42);
        let (mut time, mut flux, mut err, mut offsets) = (Vec::new(), Vec::new(), Vec::new(), vec![0]);

        // 1) Variety of Gaia-like 5.5-year (~2,000 d) stars: low, mid, and near-fmax frequencies,
        //    both below and above NUFFT_FROM (90) and above MAX_EPOCHS (256, testing CPU fallback).
        let configs: &[(usize, f64, f64, f64)] = &[
            (25, 2000.0, 0.0007, 40.0),   // very low frequency (inside low_freq_exact)
            (55, 2000.0, 0.1371, 35.0),   // typical Gaia star, mid freq
            (70, 2000.0, 9.97321, 50.0),  // near fmax = 10 c/d (~10,000 turns!)
            (89, 1950.0, 4.32109, 25.0),  // just below NUFFT_FROM
            (120, 2000.0, 7.65432, 30.0), // above NUFFT_FROM, still on GPU
            (256, 1800.0, 2.63174, 20.0), // exact MAX_EPOCHS boundary
            (310, 1500.0, 3.27193, 25.0), // > MAX_EPOCHS -> CPU NUFFT fallback
            (4, 500.0, 1.0, 10.0),        // < 5 epochs -> NaN peak
        ];
        for &(n, span, freq, amp) in configs {
            let mut ts: Vec<f64> = (0..n).map(|_| 1700.0 + rng.f64() * span).collect();
            ts.sort_by(f64::total_cmp);
            for &t in &ts {
                let sig = amp * (std::f64::consts::TAU * (freq * t).fract()).sin();
                let noise = (rng.f64() - 0.5) * 6.0;
                time.push(t);
                flux.push(1000.0 + sig + noise);
                err.push(1.5 + rng.f64());
            }
            offsets.push(time.len());
        }

        // 2) Constant flux star (yy == 0 -> NaN peak).
        for i in 0..40 {
            time.push(1700.0 + i as f64 * 31.3);
            flux.push(500.0);
            err.push(1.0);
        }
        offsets.push(time.len());

        // 3) Evenly spaced cadence with exact aliases (matches ls.rs::even_cadence_and_perfect_sine).
        for i in 0..64 {
            let t = i as f64 * 0.125;
            time.push(t);
            flux.push(1000.0 + 100.0 * (std::f64::consts::TAU * 1.5 * t).sin());
            err.push(1.0);
        }
        offsets.push(time.len());

        // 4) Pure noise stars to verify random peak parity.
        for _ in 0..24 {
            let n = 45 + (rng.next_u64() % 40) as usize;
            let mut ts: Vec<f64> = (0..n).map(|_| 1700.0 + rng.f64() * 400.0).collect();
            ts.sort_by(f64::total_cmp);
            for &t in &ts {
                time.push(t);
                flux.push(1000.0 + (rng.f64() - 0.5) * 20.0);
                err.push(1.0 + rng.f64());
            }
            offsets.push(time.len());
        }

        let opt = Options { zero_point: 25.0, sigma: 3.0, maxiters: 5, fmax: 10.0, samples_per_peak: 5.0 };
        let cpu = lightcurve::summarize(&time, &flux, &err, &offsets, opt);
        let got = lightcurve::try_summarize_with_gpu(&time, &flux, &err, &offsets, opt, Some(&gpu)).unwrap();
        assert_eq!(cpu.len(), got.len());

        for (i, (c, g)) in cpu.iter().zip(&got).enumerate() {
            assert_eq!(c.n, g.n, "star {i} n");
            if c.peak.power.is_nan() {
                assert!(g.peak.power.is_nan(), "star {i} expected NaN peak, got {:?}", g.peak);
                continue;
            }
            assert!(
                (c.peak.power - g.peak.power).abs() < 1e-10,
                "star {i} power mismatch: cpu={} gpu={}",
                c.peak.power, g.peak.power
            );
            assert!(
                (c.peak.fap - g.peak.fap).abs() < 1e-10,
                "star {i} fap mismatch: cpu={} gpu={}",
                c.peak.fap, g.peak.fap
            );
            if i == 9 {
                // Evenly-spaced cadence (fs = 8 c/d): f and 8*k +- f have mathematically identical power.
                let alias_ok = [1.5, 6.5, 9.5].iter().any(|&f| (g.peak.freq - f).abs() < 0.05);
                assert!(alias_ok, "star 9 unexpected alias freq: {}", g.peak.freq);
            } else {
                assert!(
                    (c.peak.freq - g.peak.freq).abs() < 1e-12,
                    "star {i} freq mismatch: cpu={} gpu={} (cpu_p={}, gpu_p={})",
                    c.peak.freq, g.peak.freq, c.peak.power, g.peak.power
                );
            }
        }
    }

    #[test]
    fn gpu_handles_buffer_growth_above_initial_capacity() {
        let gpu = test_gpu();
        let mut rng = Rng(99);
        let (mut time, mut flux, mut err, mut offsets) = (Vec::new(), Vec::new(), Vec::new(), vec![0]);
        // 1,200 stars exceeds the initial 1,024-star scratch buffer allocation and tests reallocation.
        for s in 0..1200 {
            let n = 18 + (s % 12);
            let freq = 0.05 + 0.4 * rng.f64();
            let mut ts: Vec<f64> = (0..n).map(|_| rng.f64() * 80.0).collect();
            ts.sort_by(f64::total_cmp);
            for &t in &ts {
                let sig = 30.0 * (std::f64::consts::TAU * (freq * t).fract()).sin();
                time.push(t);
                flux.push(1000.0 + sig + (rng.f64() - 0.5) * 4.0);
                err.push(1.0);
            }
            offsets.push(time.len());
        }
        let opt = Options { zero_point: 25.0, sigma: 3.0, maxiters: 5, fmax: 0.5, samples_per_peak: 5.0 };
        let cpu = lightcurve::summarize(&time, &flux, &err, &offsets, opt);
        let got = lightcurve::try_summarize_with_gpu(&time, &flux, &err, &offsets, opt, Some(&gpu)).unwrap();
        assert_eq!(cpu.len(), got.len());
        for (i, (c, g)) in cpu.iter().zip(&got).enumerate() {
            assert!((c.peak.freq - g.peak.freq).abs() < 1e-12, "star {i}: cpu={} gpu={}", c.peak.freq, g.peak.freq);
            assert!((c.peak.power - g.peak.power).abs() < 1e-10, "star {i}: cpu_p={} gpu_p={}", c.peak.power, g.peak.power);
        }
    }

    #[test]
    fn gpu_mode_off_and_auto_skip_software() {
        assert!(GpuLs::new(GpuMode::Off).unwrap().is_none());
        if let Some(g) = GpuLs::new(GpuMode::Auto).unwrap() {
            assert!(!g.info().is_software, "Auto mode must never pick a software adapter");
        }
    }
}
