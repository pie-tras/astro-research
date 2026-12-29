# Phased Improvement Roadmap

> Corrected on 29 December 2026 after the [review of the audit](../audit.md#review-of-this-audit-29-december-2026). Many items of phase 1 are done; the review lists them.

This roadmap translates the [December 2026 codebase audit](../audit.md) into concrete, independently mergeable engineering packages aimed at turning `astro-research` into a Roman Space Telescope–scale multi-phenomenon photometry suite (exoplanets, free-floating planets / microlensing, TNOs / KBOs, and general time-series variability).

## Phases at a Glance

| Phase | Document | Goal | Target Horizon |
| --- | --- | --- | --- |
| **Phase 1** | [phase-1-foundation.md](phase-1-foundation.md) | Fix verified correctness/soundness bugs, add CI + offline tests, package Python wheels with GIL release & Arrow interchange, deduplicate workspace | 1–2 weeks |
| **Phase 2** | [phase-2-roman-scale.md](phase-2-roman-scale.md) | Remove Roman-season RAM and scratch-disk walls, add forced ePSF photometry, scale `photdata` to HATS/partitioned stores, generalize `survey` for Roman + cloud | 3–5 weeks |
| **Phase 3** | [phase-3-science-engines.md](phase-3-science-engines.md) | Deliver high-speed science engines for exoplanets (detrending first, then dense BLS/FFA + TLS), FFPs/microlensing (extending PR #11/#12), TNOs (CUDA-first `f32` / optional `wgpu` GPU shift-and-stack + curved linking + L1 occultations), and multi-band variability | Ongoing (parallel tracks) |

## Dependency Flow & Open PR Coordination

Two substantive PRs were open when this was written, and are merged:
- **PR #11** (`gaiaphot microlens`): adds PSPL/FSPL + flare fitting (`crates/gaiaphot/src/lens.rs`).
- **PR #12** (`correlate`, `followup`, `eventview --store`): adds orbit/track/lens linking, Hubble/JWST follow-up, and `photdata` v2 viewing in `eventview`.

So nothing below waits for them:

```mermaid
flowchart TD
  PR11["PR #11: microlens"] --> PR12["PR #12: correlate + followup + eventview --store"]
  P1_1["P1.1: gaiaphot kernel & vetting fixes"] --> P1_4["P1.4: CI & unit test suite"]
  P1_2["P1.2: diffphot correctness & soundness"] --> P1_4
  P1_3["P1.3: photdata / survey / eventview fixes"] --> P1_4
  P1_4 --> P1_5["P1.5: Python packaging, FFI safety & Arrow"]
  PR12 --> P1_6["P1.6: Workspace dedup & photcore split"]
  P1_4 --> P1_6

  P1_2 --> P2_1["P2.1: diffphot streaming f32 reference"]
  P2_1 --> P2_2["P2.2: 18-SCA Roman, joined seasons & forced ePSF"]
  P1_3 --> P2_3["P2.3: Partitioned HATS photdata v3 & coverage index"]
  P2_3 --> P2_4["P2.4: Non-Gaia multi-band matching"]
  P2_1 --> P2_5["P2.5: Generic cloud-ready survey orchestrator"]
  P2_3 --> P2_5
  PR12 --> P2_6["P2.6: eventview v2/v3, ASDF & vetting write-back"]
  P2_3 --> P2_6

  P1_1 --> P3_1["P3.1: Exoplanets (detrending, FFA/BLS, TLS, vetting)"]
  P2_2 --> P3_1
  PR11 --> P3_2["P3.2: FFPs & Microlensing (cross-star vet, 2L1S, parallax)"]
  P2_2 --> P3_2
  P2_3 --> P3_2
  PR12 --> P3_3["P3.3: TNOs (CUDA/wgpu shift-and-stack, HelioLinC, L1 ramp)"]
  P2_2 --> P3_3
  P2_3 --> P3_3
  P1_6 --> P3_4["P3.4: Multi-band/harmonic LS & variability features"]
```

## Recommended Execution Order

1. **`P1.4` CI & offline parity tests (PR #19):** Local `./scripts/ci.sh` runner with GitHub Actions automatic triggers disabled until Actions minutes are available.
2. **`P3.4` GPU-accelerated batched Lomb–Scargle (`gaiaphot` + `survey`):** Mixed-precision `u32` fixed-point phase + `f32` inner FMA + `f64` top-K CPU refinement (`wgpu` WGSL immediately for local RTX 3080 / AMD / Metal with zero CUDA toolkit needed, plus optional CUDA backend for headless Colab). Cuts local Gaia DR4 `survey` runs by ~10x (~27 s/file -> ~2–3 s/file), letting 100% Gaia DR4 finish locally in ~15–24 hours for \$0 and saving AI Ultra GCP credits for Roman.
3. **`P2.1` Streaming reference-then-subtract (`diffphot`):** Eliminates the Roman-season RAM and scratch-disk walls and adds release LTO, `mimalloc`, and `diffphot` AVX-512/FMA dispatch for high-vCPU cloud VMs.
4. **`P3.1` Transit detrending & systematics removal:** Prioritized ahead of faster dense BLS/FFA because transit searches without detrending are not usable for science, and this immediately makes existing `gaiaphot::bls` actionable on TESS/Kepler/Roman data.
5. **`P2.5` Cloud-ready `survey` + `P2.3` partitioned `photdata`:** Adds `GcsStore` alongside `S3Store`, 30-second Spot preemption safety, compacted manifests, and prebuilt `x86_64` binaries in GCS.
6. **`P3.1` Faster dense BLS/FFA + TLS & `P3.3` CUDA-first `f32` GPU shift-and-stack:** Unlocks high-throughput batched GPU compute across both the local RTX 3080 and Google Colab L4/A100/H100.

## Hardware Strategy

- **Local workstation (Ryzen 9 5900X, 12c/24t Zen 3 AVX2+FMA, 64 GB RAM, 1.6 TB disk, RTX 3080):** Primary environment for development, local CI (`./scripts/ci.sh`), `eventview`, TESS/Kepler transit benchmarks, Roman commissioning fields, GPU-accelerated **full 100% Gaia DR4** (~15–24 hrs at ~95 MB/s for \$0 via `wgpu` on RTX 3080), and local GPU kernel prototyping (RTX 3080 shares the same 1:64 FP64:FP32 throughput ratio as Colab L4).
- **GCP Compute Engine Spot VMs + GCS (supplemented by Google AI Ultra / Developer Program Premium credits: \$40/mo on Ultra 5x or \$100/mo on Ultra 20x, valid 12 months and stacking):**
  - Prefer **`x86_64` AVX-512 Spot VMs (`c3`/`c4` Intel Sapphire/Emerald Rapids or `c3d` AMD Genoa)** over ARM (`c4a` Axion): `gaiaphot/src/simd.rs` already implements runtime AVX-512F+DQ+VL+BW+AVX2+FMA dispatch (~1.5–2x per core over AVX2), whereas `aarch64` falls back to 128-bit NEON.
  - With local RTX 3080 handling full Gaia DR4 for \$0, reserve GCP credits primarily for **`us-east4`** (Northern Virginia, next to STScI's AWS `us-east-1` public Roman bucket `stpubdata`; GCP internet ingress is free and AWS Open Data sponsors egress) for Roman test and multi-SCA `diffphot` runs with checkpoints and outputs in GCS (`europe-west4` remains available as a fast cloud burst option for Gaia DR4 re-runs at ~\$30–\$50 Spot). Full 72-day Roman GBTDS bulge seasons (~190 TB raw / ~31 TB L2 per season across 18 SCAs) still favor AWS `us-east-1` Spot EC2 or the Roman Research Nexus if network latency or scale demands in-region compute.
- **Google Colab GPUs (Google AI Ultra: 1,000 or 2,000 monthly CCUs, 90-day rollover, L4/A100/H100 + 24-hour background execution):**
  - Reserved for heavy **`f32` GPU compute** in Phase 3: TNO shift-and-stack (`P3.3`), batched dense BLS/FFA (`P3.1`), and large multi-band/multi-harmonic GPU periodograms (`P3.4`).
  - Target **CUDA-first (`cudarc`/PTX) alongside `wgpu`** (using `wgpu` for zero-setup local Vulkan/Metal/DX12 execution and `eventview`, and CUDA for headless Colab Linux containers where Vulkan ICDs are often absent).
  - Run bulk GPU grid searches in **`f32`** (using exact `u32` fixed-point phase wrapping or `f64` CPU centering + `f64` CPU top-K refinement) to avoid the 1:64 FP64 penalty on Colab **L4** (24 GB VRAM, ~3–5x fewer CCUs/hr than A100/H100) and the local RTX 3080.
  - Prebuild a single `x86_64-unknown-linux-gnu` release binary (or `maturin` wheel) locally or on a CPU Spot VM, store it in GCS, and pull it into Colab in ~2 s instead of spending GPU CCUs compiling Rust; stream checkpoints and outputs directly to GCS to survive 24-hour disconnects.

## Scientific & Engineering Definition of Done

Every work-package follows the 4-level validation discipline in [science.md](../science.md#how-we-decide-something-is-correct):

1. **Level 1 (Arithmetic):** Matches reference implementation (`astropy`, `photutils`, `scipy`, `VBBinaryLensing`, or exact analytical solution) within documented tolerance, automated in CI on synthetic fixtures.
2. **Level 2 (Recovery):** End-to-end synthetic injection-recovery (including realistic PSF, noise, and vetting) reports measured completeness before any large run.
3. **Level 3 (Known Objects):** Verified against published ground truth (TESS/Kepler planets, MOA/Gaia microlensing, JPL/MPC solar-system bodies, Gaia DR4 variable tables).
4. **Level 4 (False Alarms):** Measured false-alarm rate on null/shuffled/off-ecliptic control data before calling outputs science candidates.
