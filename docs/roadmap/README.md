# Phased Improvement Roadmap

> **Status updated 1 January 2027** after the [full-project audit](../audit.md#full-project-audit-1-january-2027-commit-54c0be7) (and earlier [29 December 2026 review](../audit.md#review-of-this-audit-29-december-2026)). Several headline items (`P1.4` local CI, `P2.1` streaming `diffphot`, `P3.4` `wgpu` LS & NUFFT speedups, and CPU `P3.1` dense BLS + FFA) have already landed.

This roadmap translates the [December 2026 codebase audit](../audit.md) into concrete, independently mergeable engineering packages aimed at turning `astro-research` into a Roman Space Telescope–scale multi-phenomenon photometry suite (exoplanets, free-floating planets / microlensing, TNOs / KBOs, and general time-series variability).

## Phases at a Glance

| Phase | Document | Goal | Status |
| --- | --- | --- | --- |
| **Phase 1** | [phase-1-foundation.md](phase-1-foundation.md) | Fix verified correctness/soundness bugs, add CI + offline tests, package Python wheels with GIL release & Arrow interchange, deduplicate workspace | ~65% done |
| **Phase 2** | [phase-2-roman-scale.md](phase-2-roman-scale.md) | Remove Roman-season RAM and scratch-disk walls, add forced ePSF photometry, scale `photdata` to HATS/partitioned stores, generalize `survey` for Roman + cloud | ~45% done |
| **Phase 3** | [phase-3-science-engines.md](phase-3-science-engines.md) | Deliver high-speed science engines for exoplanets (detrending first, then dense BLS/FFA + TLS), FFPs/microlensing (extending PR #11/#12), TNOs (CUDA-first `f32` / optional `wgpu` GPU shift-and-stack + curved linking + L1 occultations), and multi-band variability | ~40% done (parallel tracks) |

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

**What to do next, with dates, is in [plans.md](../plans.md#what-comes-next):** finish the Gaia run, rehearse on Roman's public bulge images, then follow the first bulge season from 12 February 2027. That puts `P2.2` (crowded fields) and `P3.2` (lensing) ahead of `P3.1` (transits). The list below orders the engineering packages and says what has landed.

1. **`P1.4` CI & offline parity tests (PR #19, hardened) — Done locally:** Local `./scripts/ci.sh` runs Clippy, Rust tests, doc/findings links, GCP runner shell tests, all offline Python parity & unit suites (including `ztf_validate.py --synthetic`, `test_bright_stars.py`, and `test_quiet_dips.py`), and isolates fresh PyO3 builds from stale `python/*.so` files via `PYTHONSAFEPATH=1`. GitHub Actions automatic triggers remain disabled until Actions minutes renew. *(Open: repository `LICENSE` file.)*
2. **`P3.4` GPU-accelerated batched Lomb–Scargle (`gaiaphot` + `survey`) — Merged in PR #22 (`ls_gpu.rs`):** Mixed-precision `u32` fixed-point phase + `f32` inner FMA + `f64` top-K CPU refinement (`wgpu` WGSL). Shared-spread NUFFT and scratch reuse merged in PR #28.
3. **`P2.1` Streaming reference-then-subtract (`diffphot`) — Merged in PR #29 (`streaming.rs`):** Eliminated the Roman-season RAM and scratch-disk walls and proved out across 5 Roman LMC detectors (`1.62M` stars). *(Open: workspace `[profile.release]` LTO tuning.)*
4. **`P3.1` Transit detrending & systematics removal — Next step for transits, after the bulge work:** Prioritized ahead of TLS/GP because transit searches without removing stellar variability and instrumental drifts are not usable for science, and this immediately makes the fast `gaiaphot::bls`/`ffa` kernels actionable on TESS/Kepler/Roman data.
5. **`P2.5` Cloud-ready `survey` + `P2.3` partitioned `photdata` — Partial (Gaia GCP Spot runner live):** Production GCP Spot VM orchestration, progress page, and Cloud Workflows auto-restart landed in PRs #51, #58, #69, #70, #72 ([gcp-gaia.md](../gcp-gaia.md)). *(Open: generic `SectionPipeline`, `GcsStore`/`S3Store` lease queue, and HATS v3 store.)*
6. **`P3.1` Faster dense BLS/FFA + TLS & `P3.3` CUDA-first `f32` GPU shift-and-stack — Partial:** CPU fused SIMD dense BLS and AVX-512/AVX2 Fast Folding Algorithm **merged in PR #28**; GPU FFA, TLS, and the `crates/shiftstack` GPU TNO engine remain open.

## Hardware Strategy

- **Local workstation (Ryzen 9 5900X, 12c/24t Zen 3 AVX2+FMA, 64 GB RAM, 1.6 TB disk, RTX 3080):** Primary environment for development, local CI (`./scripts/ci.sh`), `eventview`, TESS/Kepler transit benchmarks, Roman commissioning fields, and local GPU kernel prototyping (RTX 3080 shares the same 1:64 FP64:FP32 throughput ratio as Colab L4).
- **GCP Compute Engine Spot VMs + GCS (Google AI Ultra / Free Trial credits: \$40/mo on Ultra 5x, \$100/mo on Ultra 20x, or \$300 trial):**
  - **Current Gaia DR4 deployment (updated 1 Jan 2027):** Rather than saturating residential broadband with 4.7 TB ingress, the full 100% Gaia DR4 run executes on a CPU-only Spot VM (`e2-highcpu-16` / `e2-highcpu-8` in `europe-north1-a`, `--gpu off`, free GCP ingress, ~\$30–\$40 total) via [scripts/gcp_gaia_run.sh](../../scripts/gcp_gaia_run.sh) ([gcp-gaia.md](../gcp-gaia.md)).
  - Prefer **`x86_64` AVX-512 Spot VMs (`c3`/`c4` Intel Sapphire/Emerald Rapids or `c3d` AMD Genoa)** over ARM (`c4a` Axion) when disk type (`pd-balanced` / `hyperdisk-balanced`) fits budget: `gaiaphot/src/simd.rs` implements runtime AVX-512F+DQ+VL+BW+AVX2+FMA dispatch (~1.5–2x per core over AVX2).
  - For Roman test and multi-SCA `diffphot` runs, **`us-east4`** sits next to STScI's AWS `us-east-1` public Roman bucket `stpubdata` (free GCP ingress, AWS Open Data egress). Full 72-day Roman GBTDS bulge seasons (~190 TB raw / ~31 TB L2 per season across 18 SCAs) still favor AWS `us-east-1` Spot EC2 or the Roman Research Nexus if network latency or scale demands in-region compute.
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
