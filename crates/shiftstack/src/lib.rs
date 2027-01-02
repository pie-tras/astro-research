//! GPU/CPU KBMOD-style shift-and-stack engine for faint trans-Neptunian object (TNO) discovery.

pub mod export;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod reflex;
pub mod stack;
pub mod vet;

use anyhow::Result;

pub use reflex::{reflex_pixel_shifts, reflex_pixel_shifts_cd, reflex_pixel_shifts_rotated};
pub use stack::{Candidate, PixelBest, PsiPhiFrame, StackOptions, VelocityGrid, best_map_cpu, search_cpu};
pub use vet::{VetOptions, VetReport, vet_candidate};

/// Controls how [`search`] selects a compute backend.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GpuMode {
    /// Use a hardware GPU if available; fall back to CPU on CPU-only hosts (skips software adapters).
    #[default]
    Auto,
    /// Require a hardware GPU; return an error if none is found.
    On,
    /// Use any adapter including software Vulkan renderers such as Mesa `llvmpipe`/`lavapipe`.
    ForceAny,
    /// Disable GPU acceleration and run on CPU via Rayon.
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
            _ => Err(format!("unknown GPU mode `{s}` (expected auto, on, force, or off)")),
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

/// Runs shift-and-stack discovery dispatching to the GPU (`wgpu`) or Rayon CPU backend per `mode`.
pub fn search(
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    grid: VelocityGrid,
    opt: StackOptions,
    mode: GpuMode,
) -> Result<Vec<Candidate>> {
    #[cfg(feature = "gpu")]
    {
        if mode != GpuMode::Off
            && let Some(stacker) = gpu::GpuStacker::new(mode)?
        {
            return stacker.search(frames, reflex_shifts, grid, opt);
        }
        search_cpu(frames, reflex_shifts, grid, opt)
    }
    #[cfg(not(feature = "gpu"))]
    {
        match mode {
            GpuMode::Auto | GpuMode::Off => search_cpu(frames, reflex_shifts, grid, opt),
            GpuMode::On | GpuMode::ForceAny => {
                anyhow::bail!("shiftstack was built without the `gpu` feature")
            }
        }
    }
}
