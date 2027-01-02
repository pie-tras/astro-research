//! `wgpu` compute backend for KBMOD-style shift-and-stack search.

use crate::stack::{self, Candidate, PixelBest, PsiPhiFrame, StackOptions, VelocityGrid};
use anyhow::{Context, Result, bail};
use bytemuck::{Pod, Zeroable};

pub use crate::{GpuInfo, GpuMode};

/// Maximum top-K positive epochs trimmed inside the WGSL shader.
/// Higher `trim_top_k` values fall back cleanly to exact CPU evaluation.
pub const MAX_GPU_TRIM_TOP_K: usize = 2;

/// Upper bound on velocities dispatched per GPU batch to keep individual submissions responsive.
const VEL_BATCH_CAP: usize = 1024;

const SHADER: &str = include_str!("shiftstack.wgsl");

#[repr(C)]
#[derive(Clone, Copy, Debug, Pod, Zeroable)]
struct GpuParams {
    nx: u32,
    ny: u32,
    n_epochs: u32,
    n_vel: u32,
    vel_offset: u32,
    min_epochs: u32,
    trim_top_k: u32,
    use_bilinear: u32,
    clip_sigma: f32,
    vx_steps: u32,
    _pad0: u32,
    _pad1: u32,
}

fn adapter_rank(info: &wgpu::AdapterInfo) -> u8 {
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
    dev + api
}

/// Reusable `wgpu` compute context for batched shift-and-stack searches.
pub struct GpuStacker {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    bind_group_layout: wgpu::BindGroupLayout,
    info: GpuInfo,
}

impl GpuStacker {
    /// Initializes a GPU shift-and-stack context according to `mode`.
    ///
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
                    || matches!(
                        ty,
                        wgpu::DeviceType::DiscreteGpu | wgpu::DeviceType::IntegratedGpu | wgpu::DeviceType::VirtualGpu
                    )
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
                label: Some("shiftstack-gpu"),
                required_features: wgpu::Features::empty(),
                required_limits: wgpu::Limits::default(),
                ..Default::default()
            })) {
                Ok((device, queue)) => {
                    opened = Some((ainfo, device, queue));
                    break;
                }
                Err(e) => {
                    last_err = Some(
                        anyhow::Error::new(e).context(format!("GPU `{}` failed to initialize", ainfo.name)),
                    );
                }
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
            label: Some("shiftstack-wgsl"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("shiftstack-pipeline"),
            layout: None,
            module: &module,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let bind_group_layout = pipeline.get_bind_group_layout(0);

        Ok(Some(Self { device, queue, pipeline, bind_group_layout, info }))
    }

    /// Reads `SHIFTSTACK_GPU` (`auto`, `on`, `force`, `off`; default `auto`) and initializes [`GpuStacker`].
    pub fn from_env() -> Result<Option<Self>> {
        let mode = match std::env::var("SHIFTSTACK_GPU") {
            Ok(v) if !v.trim().is_empty() => v.parse::<GpuMode>().map_err(|e| anyhow::anyhow!("{e}"))?,
            _ => GpuMode::Auto,
        };
        Self::new(mode)
    }

    pub fn info(&self) -> &GpuInfo {
        &self.info
    }

    /// Computes the per-pixel best velocity map on GPU, chunking velocities to respect
    /// `max_storage_buffer_binding_size`. Falls back to CPU when `opt.trim_top_k > MAX_GPU_TRIM_TOP_K`.
    pub fn best_map(
        &self,
        frames: &[PsiPhiFrame],
        reflex_shifts: &[(f64, f64)],
        grid: VelocityGrid,
        opt: StackOptions,
    ) -> Result<Vec<PixelBest>> {
        let (nx, ny) = stack::validate_inputs(frames, reflex_shifts, grid, opt)?;
        if opt.trim_top_k > MAX_GPU_TRIM_TOP_K {
            return stack::best_map_cpu(frames, reflex_shifts, grid, opt);
        }

        let npix = nx * ny;
        let max_binding = self.device.limits().max_storage_buffer_binding_size;
        let frames_elems = frames.len().checked_mul(npix).context("frame cube size overflow")?;
        let frames_bytes = (frames_elems * std::mem::size_of::<[f32; 2]>()) as u64;
        if frames_bytes > max_binding {
            bail!(
                "frame cube ({frames_bytes} bytes) exceeds device max_storage_buffer_binding_size ({max_binding} bytes)"
            );
        }
        let out_bytes = (npix * std::mem::size_of::<PixelBest>()) as u64;
        if out_bytes > max_binding {
            bail!(
                "output buffer ({out_bytes} bytes) exceeds device max_storage_buffer_binding_size ({max_binding} bytes)"
            );
        }

        let mut packed_frames = Vec::with_capacity(frames_elems);
        for f in frames {
            for (&psi, &phi) in f.psi.iter().zip(&f.phi) {
                packed_frames.push([psi, phi]);
            }
        }

        let t0 = frames[0].time_tdb;
        let packed_epochs: Vec<[f32; 4]> = frames
            .iter()
            .zip(reflex_shifts)
            .map(|(f, &(rx, ry))| [(f.time_tdb - t0) as f32, rx as f32, ry as f32, 0.0])
            .collect();
        let epochs_bytes = (packed_epochs.len() * std::mem::size_of::<[f32; 4]>()) as u64;
        if epochs_bytes > max_binding {
            bail!(
                "epoch buffer ({epochs_bytes} bytes) exceeds device max_storage_buffer_binding_size ({max_binding} bytes)"
            );
        }

        let velocities_f32: Vec<[f32; 2]> = grid
            .velocities()
            .into_iter()
            .map(|(vx, vy)| [vx as f32, vy as f32])
            .collect();
        let max_vels_per_batch = ((max_binding / std::mem::size_of::<[f32; 2]>() as u64) as usize)
            .clamp(1, VEL_BATCH_CAP);
        let batch_cap = velocities_f32.len().min(max_vels_per_batch).max(1);

        let params_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-params"),
            size: std::mem::size_of::<GpuParams>() as u64,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let frames_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-frames"),
            size: frames_bytes.max(8),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let epochs_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-epochs"),
            size: epochs_bytes.max(16),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let vel_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-velocities"),
            size: (batch_cap * std::mem::size_of::<[f32; 2]>()) as u64,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let out_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-out"),
            size: out_bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let readback_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("shiftstack-readback"),
            size: out_bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        let bind_group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("shiftstack-bind-group"),
            layout: &self.bind_group_layout,
            entries: &[
                wgpu::BindGroupEntry { binding: 0, resource: params_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 1, resource: frames_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 2, resource: epochs_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 3, resource: vel_buf.as_entire_binding() },
                wgpu::BindGroupEntry { binding: 4, resource: out_buf.as_entire_binding() },
            ],
        });

        self.queue.write_buffer(&frames_buf, 0, bytemuck::cast_slice(&packed_frames));
        self.queue.write_buffer(&epochs_buf, 0, bytemuck::cast_slice(&packed_epochs));

        let wg_x = (nx as u32).div_ceil(8);
        let wg_y = (ny as u32).div_ceil(8);
        let mut last_sub = None;

        for (batch_idx, chunk) in velocities_f32.chunks(batch_cap).enumerate() {
            let vel_offset = batch_idx * batch_cap;
            let params = GpuParams {
                nx: nx as u32,
                ny: ny as u32,
                n_epochs: frames.len() as u32,
                n_vel: chunk.len() as u32,
                vel_offset: vel_offset as u32,
                min_epochs: opt.min_epochs as u32,
                trim_top_k: opt.trim_top_k as u32,
                use_bilinear: u32::from(opt.use_bilinear),
                clip_sigma: opt.clip_sigma as f32,
                vx_steps: grid.vx_steps as u32,
                _pad0: 0,
                _pad1: 0,
            };
            self.queue.write_buffer(&params_buf, 0, bytemuck::bytes_of(&params));
            self.queue.write_buffer(&vel_buf, 0, bytemuck::cast_slice(chunk));

            let mut encoder = self.device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
                label: Some("shiftstack-enc"),
            });
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some("shiftstack-pass"),
                    timestamp_writes: None,
                });
                pass.set_pipeline(&self.pipeline);
                pass.set_bind_group(0, &bind_group, &[]);
                pass.dispatch_workgroups(wg_x, wg_y, 1);
            }
            if vel_offset + chunk.len() == velocities_f32.len() {
                encoder.copy_buffer_to_buffer(&out_buf, 0, &readback_buf, 0, out_bytes);
            }
            last_sub = Some(self.queue.submit(Some(encoder.finish())));
        }

        let slice = readback_buf.slice(..out_bytes);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |res| {
            let _ = tx.send(res);
        });
        self.device
            .poll(wgpu::PollType::Wait { submission_index: last_sub, timeout: None })
            .context("wgpu device poll failed")?;
        rx.recv().context("gpu readback channel closed")?.context("gpu buffer map failed")?;

        let raw = match slice.get_mapped_range() {
            Ok(r) => r,
            Err(e) => {
                readback_buf.unmap();
                return Err(e).context("gpu mapped range failed");
            }
        };
        let out: Vec<PixelBest> = bytemuck::cast_slice(&raw).to_vec();
        drop(raw);
        readback_buf.unmap();
        Ok(out)
    }

    /// Runs the shift-and-stack search on GPU and returns NMS-clustered candidates.
    pub fn search(
        &self,
        frames: &[PsiPhiFrame],
        reflex_shifts: &[(f64, f64)],
        grid: VelocityGrid,
        opt: StackOptions,
    ) -> Result<Vec<Candidate>> {
        let best = self.best_map(frames, reflex_shifts, grid, opt)?;
        Ok(stack::cluster_best_map(&best, frames[0].nx, frames[0].ny, grid, opt))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next_u64(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn u01(&mut self) -> f64 {
            ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }
        fn gauss(&mut self) -> f64 {
            let u1 = self.u01().max(1e-12);
            let u2 = self.u01();
            (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
        }
    }

    fn make_synthetic_stack(nx: usize, ny: usize, n_epochs: usize, seed: u64) -> (Vec<PsiPhiFrame>, Vec<(f64, f64)>) {
        let mut rng = Rng(seed);
        let mut frames = Vec::with_capacity(n_epochs);
        let mut shifts = Vec::with_capacity(n_epochs);
        for k in 0..n_epochs {
            let t = 2461000.0 + k as f64 * 0.5;
            let dt = t - 2461000.0;
            let rx = 0.4 * (dt * 0.2).sin();
            let ry = -0.3 * (1.0 - (dt * 0.2).cos());
            shifts.push((rx, ry));

            let mut diff = vec![0.0f32; nx * ny];
            let mut sigma = vec![1.0f32; nx * ny];
            for y in 0..ny {
                for x in 0..nx {
                    let i = y * nx + x;
                    sigma[i] = (0.8 + 0.4 * rng.u01()) as f32;
                    diff[i] = (rng.gauss() * sigma[i] as f64) as f32;
                }
            }
            // Inject a faint moving source.
            let sx = 6.0 + 0.35 * dt + rx;
            let sy = 8.0 + 0.15 * dt + ry;
            for y in 0..ny {
                for x in 0..nx {
                    let r2 = (x as f64 - sx).powi(2) + (y as f64 - sy).powi(2);
                    diff[y * nx + x] += (2.2 * (-0.5 * r2 / 1.44).exp()) as f32;
                }
            }
            // Inject bright cosmic rays and masked pixels.
            if k == 4 {
                diff[8 * nx + 7] += 30.0;
            }
            if k == 9 {
                diff[10 * nx + 11] += 25.0;
            }
            if k == 12 {
                sigma[5 * nx + 5] = 0.0;
                diff[5 * nx + 5] = f32::NAN;
            }
            if k == 15 {
                diff[8 * nx + 7] -= 18.0; // negative outlier to exercise clip_sigma
            }
            frames.push(PsiPhiFrame::from_diff_sigma(&diff, &sigma, nx, ny, t, [0.0; 3]).unwrap());
        }
        (frames, shifts)
    }

    #[test]
    fn gpu_matches_cpu_with_trimming() {
        let gpu = match GpuStacker::new(GpuMode::ForceAny) {
            Ok(Some(g)) => g,
            Ok(None) | Err(_) => {
                eprintln!("skipping gpu_matches_cpu_with_trimming: no wgpu adapter available");
                return;
            }
        };
        eprintln!("gpu_matches_cpu_with_trimming adapter: {}", gpu.info());

        let (frames, shifts) = make_synthetic_stack(24, 20, 24, 2027);
        let grid = VelocityGrid {
            vx_min: -0.2,
            vx_max: 0.6,
            vx_steps: 9,
            vy_min: -0.2,
            vy_max: 0.4,
            vy_steps: 7,
        };

        for &(trim_top_k, clip_sigma, use_bilinear) in &[
            (2usize, 0.0f64, false),
            (2, 5.0, false),
            (1, 5.0, true),
            (0, 0.0, false),
        ] {
            let opt = StackOptions {
                min_snr: 4.0,
                min_epochs: 5,
                clip_sigma,
                trim_top_k,
                cluster_px: 2.0,
                cluster_vel: 0.2,
                use_bilinear,
            };
            let cpu = stack::best_map_cpu(&frames, &shifts, grid, opt).unwrap();
            let got = gpu.best_map(&frames, &shifts, grid, opt).unwrap();
            assert_eq!(cpu.len(), got.len());

            let mut max_snr_diff = 0.0f64;
            for (i, (c, g)) in cpu.iter().zip(&got).enumerate() {
                let d = (c.snr as f64 - g.snr as f64).abs();
                if d > max_snr_diff {
                    max_snr_diff = d;
                }
                assert!(
                    d < 1e-3,
                    "cfg=({trim_top_k},{clip_sigma},{use_bilinear}) pix={i}: snr cpu={} gpu={} diff={d}",
                    c.snr, g.snr
                );
                assert_eq!(
                    (c.vx_idx, c.vy_idx, c.n_epochs),
                    (g.vx_idx, g.vy_idx, g.n_epochs),
                    "cfg=({trim_top_k},{clip_sigma},{use_bilinear}) pix={i}: velocity/epoch mismatch cpu={c:?} gpu={g:?}"
                );
            }
            eprintln!(
                "parity cfg=(trim={trim_top_k}, clip={clip_sigma}, bilinear={use_bilinear}): max |snr_cpu - snr_gpu| = {max_snr_diff:.3e}"
            );
        }
    }

    #[test]
    fn gpu_mode_off_and_auto_skip_software() {
        assert!(GpuStacker::new(GpuMode::Off).unwrap().is_none());
        if let Some(g) = GpuStacker::new(GpuMode::Auto).unwrap() {
            assert!(!g.info().is_software, "Auto mode must never pick a software adapter");
        }
    }
}
