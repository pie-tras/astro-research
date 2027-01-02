use anyhow::Result;
use clap::{Parser, Subcommand};
use shiftstack::{GpuMode, PsiPhiFrame, StackOptions, VelocityGrid};
use std::time::Instant;

#[derive(Parser)]
#[command(name = "shiftstack", version, about = "GPU/CPU KBMOD-style shift-and-stack engine for faint TNO discovery")]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Print build features and selected GPU/CPU backend information.
    Info {
        #[arg(long, default_value = "auto")]
        gpu: GpuMode,
    },
    /// Run a synthetic shift-and-stack benchmark.
    Bench {
        #[arg(long, default_value_t = 64)]
        frames: usize,
        #[arg(long, default_value_t = 64)]
        size: usize,
        #[arg(long, default_value_t = 64)]
        velocities: usize,
        #[arg(long, default_value = "auto")]
        gpu: GpuMode,
    },
}

fn factor_velocity_grid(total: usize) -> VelocityGrid {
    let total = total.max(1);
    let vx_steps = (total as f64).sqrt().ceil() as usize;
    let vy_steps = total.div_ceil(vx_steps);
    VelocityGrid {
        vx_min: -1.0,
        vx_max: 1.0,
        vx_steps,
        vy_min: -1.0,
        vy_max: 1.0,
        vy_steps,
    }
}

fn backend_label(mode: GpuMode) -> Result<String> {
    #[cfg(feature = "gpu")]
    {
        if mode == GpuMode::Off {
            return Ok("cpu (rayon)".to_string());
        }
        match shiftstack::gpu::GpuStacker::new(mode)? {
            Some(g) => Ok(format!("gpu: {} [software={}]", g.info(), g.info().is_software)),
            None => Ok("cpu (rayon fallback; no hardware GPU found)".to_string()),
        }
    }
    #[cfg(not(feature = "gpu"))]
    {
        match mode {
            GpuMode::Auto | GpuMode::Off => Ok("cpu (rayon; built without gpu feature)".to_string()),
            GpuMode::On | GpuMode::ForceAny => {
                anyhow::bail!("shiftstack was built without the `gpu` feature")
            }
        }
    }
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    match cli.cmd {
        Cmd::Info { gpu } => {
            println!("shiftstack {}", env!("CARGO_PKG_VERSION"));
            println!("gpu_feature: {}", cfg!(feature = "gpu"));
            println!("backend: {}", backend_label(gpu)?);
        }
        Cmd::Bench { frames: n_frames, size, velocities, gpu } => {
            let mut frames = Vec::with_capacity(n_frames);
            let npix = size * size;
            let mut state = 0x5eed_cafe_1234_5678u64;
            let mut next_f32 = || -> f32 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((state >> 40) as f32 / (1u32 << 24) as f32) - 0.5
            };
            for k in 0..n_frames {
                let diff: Vec<f32> = (0..npix).map(|_| next_f32()).collect();
                let sigma = vec![1.0f32; npix];
                frames.push(PsiPhiFrame::from_diff_sigma(&diff, &sigma, size, size, 2461000.0 + k as f64 * 0.5, [1.0, 0.0, 0.0])?);
            }
            let shifts = vec![(0.0, 0.0); n_frames];
            let grid = factor_velocity_grid(velocities);
            let opt = StackOptions::default();

            let label = backend_label(gpu)?;
            let t_start = Instant::now();
            let cands = shiftstack::search(&frames, &shifts, grid, opt, gpu)?;
            let elapsed = t_start.elapsed();

            let actual_vels = grid.vx_steps * grid.vy_steps;
            let total_samples = npix as f64 * actual_vels as f64 * n_frames as f64;
            let msps = total_samples / elapsed.as_secs_f64() / 1e6;
            println!(
                "backend=\"{label}\" frames={n_frames} size={size}x{size} velocities={actual_vels} ({}x{}) candidates={} elapsed_ms={:.2} throughput_msamples_s={:.2}",
                grid.vx_steps,
                grid.vy_steps,
                cands.len(),
                elapsed.as_secs_f64() * 1e3,
                msps,
            );
        }
    }
    Ok(())
}
