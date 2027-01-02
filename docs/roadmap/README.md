# Phased Improvement Roadmap

> **Status updated 2 January 2027** (post-PR #92; see [audit.md](../audit.md) and the canonical per-stage table in [architecture.md](../architecture.md#what-exists)). Major packages already landed: `P1.3.3` (`eventview` fixes), `P1.4` (hardened local CI), `P2.1` (streaming `diffphot`), `P2.2` (`align.rs`, `follow`/`join`, empirical forced ePSF), most of `P2.6` (`eventview` multi-band, `>20k` scale, `labels.jsonl` vetting), `P3.2` (`lens_events` vetting & `microlens` pre-filter), `P3.4` (`wgpu` LS & NUFFT speedups), and CPU `P3.1` (SIMD dense BLS + FFA).

This roadmap translates the [codebase audit](../audit.md) into concrete, independently mergeable engineering packages aimed at turning `astro-research` into a Roman Space Telescope–scale multi-phenomenon photometry suite (exoplanets, free-floating planets / microlensing, TNOs / KBOs, and general time-series variability).

## Phases at a Glance

| Phase | Document | Goal | Status |
| --- | --- | --- | --- |
| **Phase 1** | [phase-1-foundation.md](phase-1-foundation.md) | Fix verified correctness/soundness bugs, add CI + offline tests, package Python wheels with GIL release & Arrow interchange, deduplicate workspace | ~75% done |
| **Phase 2** | [phase-2-roman-scale.md](phase-2-roman-scale.md) | Remove Roman-season RAM and scratch-disk walls, add forced ePSF photometry, scale `photdata` to HATS/partitioned stores, generalize `survey` for Roman + cloud, scale `eventview` | ~60% done |
| **Phase 3** | [phase-3-science-engines.md](phase-3-science-engines.md) | Deliver high-speed science engines for exoplanets (detrending first, then dense BLS/FFA + TLS), FFPs/microlensing, TNOs (CUDA-first `f32` / optional `wgpu` GPU shift-and-stack + curved linking + L1 occultations), and multi-band variability | ~50% done (parallel tracks) |

## Dependency Flow

*(PR #11 `gaiaphot microlens` and PR #12 `correlate`/`followup`/`eventview --store` are long merged and kept in the diagram only as historical roots.)*

```mermaid
flowchart TD
  PR11["gaiaphot::lens"] --> PR12["correlate + followup + eventview --store"]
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

**What to do next, with dates, is in [plans.md](../plans.md#what-comes-next):** finish the Gaia run, complete the Roman bulge preparation, then follow the first bulge season from 12 February 2027. That puts `P2.2` (crowded fields) and `P3.2` (lensing) ahead of `P3.1` (transits).

1. **`P1.4` CI & offline parity tests (PRs #19, #87) — Done locally:** See [usage.md](../usage.md#check-and-time-it). *(Open: repository `LICENSE` file; re-enable GH Actions triggers when minutes renew.)*
2. **`P2.1` Streaming reference-then-subtract (`diffphot`) — Merged (PR #29, `streaming.rs`):** Proven across 5 Roman LMC detectors (`1.62M` stars). *(Open: workspace `[profile.release]` thin-LTO tuning.)*
3. **`P2.2` Crowded-field Roman photometry & live follow — Mostly done (PRs #89, #90):** Star-measured per-image alignment (`align.rs`), live-field tracking (`follow`/`join`), and Anderson–King empirical forced ePSF (`psf.rs`, `--phot psf`) are merged and tested on program 1054 bulge images ([roman-bulge.md](../roman-bulge.md)). *(Open: native roll-drift handling, ZOGY, 18-SCA orchestration.)*
4. **`P2.6` `eventview` scale & human vetting — Mostly done (PR #91):** Multi-band TDB curves with off-scale edge arrows, `>20k` event filtering/capping, and persistent `labels.jsonl` vetting are merged. *(Open: direct ASDF / `.fits.fz` viewing, remote cutouts, async `>100k` indexing.)*
5. **`P3.2` FFPs & Microlensing — Active (PRs #65, #88, #92; PR #77 held):** Section-wide cross-star coincidence + baseline-activity vetting (`lens_events.rs`) and `microlens --only-events` brightening pre-filter are merged; binary lens search (PR #77) waits for the Gaia run to finish. *(Open: external variable-star catalogue matching, moving-object rejection, reference self-subtraction mitigation, real spacecraft parallax.)*
6. **`P3.4` GPU Lomb–Scargle & NUFFT speedups — Partial (PRs #22, #28):** `wgpu` batched LS (`ls_gpu.rs`) and shared-spread NUFFT merged. *(Open: CUDA backend, multi-harmonic/multi-band LS, `SpuriousSignal` join.)*
7. **`P3.1` Transit detrending & FFA/BLS/TLS — Next after bulge work:** CPU fused SIMD dense BLS and AVX-512/AVX2 FFA **merged (PR #28)**; Rust detrending (`P3.1.1`), GPU FFA, TLS, transit CLI, and TESS/Kepler benchmark remain open.
8. **`P2.5` Cloud-ready `survey` + `P2.3` partitioned `photdata` + `P3.3` GPU shift-and-stack — Partial:** Gaia GCP Spot orchestration ([gcp-gaia.md](../gcp-gaia.md)) and DECam orbit precovery ([precovery.md](../precovery.md)) are live; generic `SectionPipeline`, `GcsStore`/`S3Store`, HATS v3 store, and `crates/shiftstack` remain open.

## Hardware Strategy

- **Local workstation (Ryzen 9 5900X, 12c/24t Zen 3 AVX2+FMA, 64 GB RAM, 1.6 TB disk, RTX 3080):** Primary environment for development, local CI (`./scripts/ci.sh`), `eventview`, TESS/Kepler transit benchmarks, Roman commissioning fields, and local GPU kernel prototyping (RTX 3080 shares the same 1:64 FP64:FP32 throughput ratio as Colab L4).
- **GCP Compute Engine Spot VMs + GCS (Google AI Ultra / Free Trial credits: \$40/mo on Ultra 5x, \$100/mo on Ultra 20x, or \$300 trial):**
  - **Current Gaia DR4 deployment:** Rather than saturating residential broadband with 4.7 TB ingress, the full 100% Gaia DR4 run executes on a CPU-only Spot VM (`e2-highcpu-16` / `e2-highcpu-8` in `europe-north1-a`, `--gpu off`, free GCP ingress, ~\$30–\$40 total) via [scripts/gcp_gaia_run.sh](../../scripts/gcp_gaia_run.sh) ([gcp-gaia.md](../gcp-gaia.md)).
  - Prefer **`x86_64` AVX-512 Spot VMs (`c3`/`c4` Intel Sapphire/Emerald Rapids or `c3d` AMD Genoa)** over ARM (`c4a` Axion) when disk type (`pd-balanced` / `hyperdisk-balanced`) fits budget: `gaiaphot/src/simd.rs` implements runtime AVX-512F+DQ+VL+BW+AVX2+FMA dispatch (~1.5–2x per core over AVX2).
  - For Roman test and multi-SCA `diffphot` runs, **`us-east4`** sits next to STScI's AWS `us-east-1` public Roman bucket `stpubdata` (free GCP ingress, AWS Open Data egress). Full 72-day Roman GBTDS bulge seasons (~31 TB L2 per 18-SCA field; ~190 TB L2 across all 6 fields / 108 detector-fields) still favor AWS `us-east-1` Spot EC2 or the Roman Research Nexus if network latency or scale demands in-region compute.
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
