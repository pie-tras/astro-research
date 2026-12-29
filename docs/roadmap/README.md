# Phased Improvement Roadmap

> Corrected on 29 December 2026 after the [review of the audit](../audit.md#review-of-this-audit-29-december-2026). Many items of phase 1 are done; the review lists them.

This roadmap translates the [December 2026 codebase audit](../audit.md) into concrete, independently mergeable engineering packages aimed at turning `astro-research` into a Roman Space Telescope–scale multi-phenomenon photometry suite (exoplanets, free-floating planets / microlensing, TNOs / KBOs, and general time-series variability).

## Phases at a Glance

| Phase | Document | Goal | Target Horizon |
| --- | --- | --- | --- |
| **Phase 1** | [phase-1-foundation.md](phase-1-foundation.md) | Fix verified correctness/soundness bugs, add CI + offline tests, package Python wheels with GIL release & Arrow interchange, deduplicate workspace | 1–2 weeks |
| **Phase 2** | [phase-2-roman-scale.md](phase-2-roman-scale.md) | Remove Roman-season RAM and scratch-disk walls, add forced ePSF photometry, scale `photdata` to HATS/partitioned stores, generalize `survey` for Roman + cloud | 3–5 weeks |
| **Phase 3** | [phase-3-science-engines.md](phase-3-science-engines.md) | Deliver high-speed science engines for exoplanets (dense BLS/FFA + detrending + TLS), FFPs/microlensing (extending PR #11/#12), TNOs (`wgpu` GPU shift-and-stack + curved linking + L1 occultations), and multi-band variability | Ongoing (parallel tracks) |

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

  P1_1 --> P3_1["P3.1: Exoplanets (FFA/BLS, detrending, TLS, vetting)"]
  P2_2 --> P3_1
  PR11 --> P3_2["P3.2: FFPs & Microlensing (cross-star vet, 2L1S, parallax)"]
  P2_2 --> P3_2
  P2_3 --> P3_2
  PR12 --> P3_3["P3.3: TNOs (wgpu shift-and-stack, HelioLinC, L1 ramp)"]
  P2_2 --> P3_3
  P2_3 --> P3_3
  P1_6 --> P3_4["P3.4: Multi-band/harmonic LS & variability features"]
```

## Hardware Strategy

- **Local workstation (Ryzen 9 5900X, 12 cores, 64 GB RAM, 1.6 TB disk, RTX 3080):** Ideal for all Phase 1 work, full Gaia DR4 runs, TESS/Kepler transit benchmarks, Roman commissioning fields, and **GPU prototyping via `wgpu` compute shaders** (shift-and-stack TNO search, batched dense BLS/FFA, and batched pixel fits).
- **Cloud (`us-east-1` next to MAST/STScI Roman buckets):** Required once Phase 2 unlocks full 72-day Roman GBTDS seasons (~190 TB raw / ~31 TB L2 per season across 18 SCAs), using `survey`'s pluggable object-store backend and interruptible spot workers.

## Scientific & Engineering Definition of Done

Every work-package follows the 4-level validation discipline in [science.md](../science.md#how-we-decide-something-is-correct):

1. **Level 1 (Arithmetic):** Matches reference implementation (`astropy`, `photutils`, `scipy`, `VBBinaryLensing`, or exact analytical solution) within documented tolerance, automated in CI on synthetic fixtures.
2. **Level 2 (Recovery):** End-to-end synthetic injection-recovery (including realistic PSF, noise, and vetting) reports measured completeness before any large run.
3. **Level 3 (Known Objects):** Verified against published ground truth (TESS/Kepler planets, MOA/Gaia microlensing, JPL/MPC solar-system bodies, Gaia DR4 variable tables).
4. **Level 4 (False Alarms):** Measured false-alarm rate on null/shuffled/off-ecliptic control data before calling outputs science candidates.
