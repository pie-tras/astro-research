# Phase 3: High-Speed Multi-Phenomenon Science Engines

**Goal:** Deliver specialized, benchmarked Rust (+ CUDA-first / optional `wgpu` GPU for local RTX 3080 & Google Colab L4/A100/H100) discovery and vetting engines covering the target Roman Space Telescope photometric phenomena: **exoplanets**, **free-floating planets (FFPs) / microlensing**, **trans-Neptunian objects (TNOs / KBOs)**, and **general multi-band stellar variability**.

Each engine builds on Phase 1's clean core kernels and Phase 2's Roman-scale streaming photometry/store, and is gated by Levels 1–4 validation ([science.md](../science.md#how-we-decide-something-is-correct)).

---

## P3.1 — Exoplanet Transit Discovery & Vetting Engine

### 1. Fast Rust Detrending & Systematics Removal (Priority First)
This lands **ahead of** faster dense BLS/FFA because transit and event searches without removing stellar variability and instrumental drifts are not usable for science (`docs/science.md:83-84`), and it immediately makes existing `gaiaphot::bls` actionable on TESS, Kepler, and Roman commissioning light curves:
- **Single-star detrending (Wōtan-style):** Sliding biweight (`Tukey's biweight`), Savitzky–Golay, median/trimmed-mean, and penalized B-spline detrenders with iterative outlier/transit masking (vectorized in Rust, >50x faster than Python `wotan`).
- **Ensemble cotrending (Roman/TESS systematics):** Fast SVD/PCA **Cotrending Basis Vectors (CBVs)** and **SysRem** (Tamuz+ 2005) per Roman SCA/exposure block to remove shared thermal, focus, zodiacal, and pointing systematics before transit search.
- **1D Gaussian Process (Celerite-style):** Exact $O(N)$ semi-separable SHO / Matérn-3/2 GP solver for active/spotted host stars where sliding filters distort multi-hour transits.

### 2. 15–50x Faster Dense Transit Search (BLS Overhaul + Fast Folding Algorithm)

> **Status (2 Jan 2027): CPU kernels merged in PR #28 (`crates/gaiaphot/src/bls.rs`, `src/ffa.rs`).** Fused single-pass SIMD dense BLS and CPU AVX-512/AVX2 Fast Folding Algorithm (`>50×` `astropy`) are live. Rust detrending (`P3.1.1`), GPU FFA, TLS, transit CLI, and TESS/Kepler planet recovery benchmark remain open.

Before PR #28, `gaiaphot::bls` was 18x faster than `astropy` on sparse Gaia curves, but only **1.0x `astropy` on 1 core** on dense 5,000-epoch Roman-like light curves (~152 ms/star -> ~1,400 core-hours for 33M bulge stars at only 5,000 periods, and real Roman 72-day seasons need 30k–100k trial periods).

- **Fused dense BLS kernel (arbitrary cadences) *(merged in PR #28)*:**
  1. Skip `s.bits` bitset maintenance when `t.len() > n_bins / 6` (dense mode is guaranteed).
  2. Replace astropy-exact division fallback (`near()` checks in `index_body`) with direct reciprocal multiplication when `!astropy_compat`, and use SoA `bins_y` + `bins_iv` for the initial scan.
  3. Center weighted observations so $\sum w_i y_i = 0$ (as in `ls.rs`). Then for any window with sums `(y_in, w_in)` and total weight `W`, the exact two-level transit statistic simplifies to:
     $$\text{SNR}^2 = \frac{W}{w_{\text{in}} (W - w_{\text{in}})} \, y_{\text{in}}^2 \quad (\text{for } y_{\text{in}} < 0)$$
     reducing each bin evaluation from **5 `f64` divisions + `sqrt` + 3 memory passes** (`differences`, `objective`, `.position`) to a **single fused SIMD pass** with 1 reciprocal multiply/division and zero `sqrt`s.
  4. Re-balance Rayon parallel scheduling (`with_min_len` / work-weighted chunking) and reuse workspace buffers across stars.
- **Fast Folding Algorithm (FFA) for regular cadences (Roman 12.1 min, TESS 2/10/30 min, Kepler 30 min):**
  - **CPU AVX2/AVX-512 FFA *(merged in PR #28, `crates/gaiaphot/src/ffa.rs`)*:** Staelin (1969) / Morello+ (2020 `riptide`) / Panahi & Zucker (2021) Fast Folding Algorithm in Rust folding a regularly sampled `N`-point time series over all `O(N)` base periods in $O(N \log N)$ instead of $O(N \cdot N_P)$ (`>50×` faster than `astropy` BLS on Roman/TESS curves while preserving phase coherence over 72-day baselines).
  - **GPU batched FFA *(open)*:** **CUDA-first (`cudarc`/PTX, optional `wgpu`) `f32` batched GPU kernels** runnable on both the local **RTX 3080** and **Google Colab L4/A100/H100**: center timestamps and weighted fluxes in `f64` on CPU, execute the batched period/duration scan in **`f32`** on GPU (both Colab L4 and RTX 3080 have 1:64 FP64:FP32 throughput, so `f32` delivers 20–60x higher throughput and stretches monthly Colab CCUs), and refine top-K candidates in exact `f64` on CPU.
- **CLI & Period Grid *(open)*:**
  - Expose `gaiaphot transit` / `astro transit` CLI (accepting `photdata` `measurements` or TESS/Kepler FITS/Parquet), including an automatic physically-motivated period/duration grid (`autoperiod` scaled by stellar density / baseline).

### 3. Limb-Darkened Transit Least Squares (TLS) & Automated Vetting
- **TLS refinement (Hippke & Heller 2019):** On top-K BLS/FFA candidates, refine with quadratic limb-darkened Mandel–Agol transit templates (precomputed lookup table over `(b, u1, u2)` for fast SIMD evaluation), boosting small-planet SNR by ~10–15% and distinguishing U-shaped planets from V-shaped grazing eclipsing binaries.
- **Red-noise-aware significance:** Compute Pont+ (2006) binned red-noise factor $\sigma_r$ and detrended periodogram **Signal Detection Efficiency (SDE)** rather than white-noise SNR alone.
- **Automated transit vetting battery:**
  1. **Odd vs. even transit depth test** (catches equal-depth eclipsing binaries at half period).
  2. **Secondary eclipse / phase-curve check** at phase 0.5 (and eccentric phases).
  3. **Ingress/egress shape (`T_14 / T_23`) & V-vs-U likelihood ratio**.
  4. **In-transit vs. out-of-transit centroid shift** (using forced ePSF centroids from `P2.2`, catching crowded background eclipsing binaries—the #1 false positive in Roman GBTDS!).
  5. **Iterative multi-planet masking** (mask confirmed transit, re-search residuals for multi-planet systems).
- **Level 2/3 Validation Benchmark:** Run an automated recovery suite against real **TESS / Kepler** public light curves containing confirmed planets (Earth-sized to Hot Jupiters) and false positives, measuring recall, precision, and core-hours.

---

## P3.2 — Free-Floating Planets (FFPs) & Microlensing Engine (Extending PR #11 & PR #12)

> **Status (2 Jan 2027):** Real-image `--inject` attenuation calibration, 7,200-event Paczyński recovery, and the 7-mode Roman brightening artifact guide merged in **PR #65** ([roman-lmc-wfi06-wfi08-brightenings.md](../roman-lmc-wfi06-wfi08-brightenings.md)). Section-wide cross-star coincidence, localized neighbor correlation, and out-of-event GLS/multi-season baseline-activity vetting landed in **PR #88** (`crates/gaiaphot/src/lens_events.rs`). **PR #92** added the `--only-events` brightening pre-filter and chunked (~1 GB) single-band reads to `gaiaphot microlens` ([microlensing.md](../microlensing.md#stars-that-are-not-fitted)). The binary lens search (`gaiaphot::anomalous_lens`, **PR #77**) is on hold until the GCP Gaia DR4 run ends; then Roman's bulge is its first target. Reference self-subtraction mitigation, multi-scale weak-FFP matched filtering, chunked reads in `lens-events`, and real spacecraft parallax remain open.

PR #11 (`crates/gaiaphot/src/lens.rs`) provides a fast Rust PSPL/FSPL + flare fitter (70 ms/star on 4,761 points vs 18.2 s in `MulensModel`, recovering MOA `t_E` to `7e-6` median error and both known FFP candidates). PR #12 adds `correlate lenses` for two-site mass/distance on simulations. To make this Roman-ready, close the exact failure modes identified in PR #11, PR #12, and the audit:

1. **Cross-star simultaneous-brightening & slow-variable vetting — Implemented in PR #88 (`lens_events.rs` `save` / `save_with`):**
   - On MOA-II light curves (`docs/microlensing.md`), **308 of 812 `j` artifact objects passed single-star classification as `lens` (304 peaking in the same month)** and **6 of 196 slow-variable `v` objects passed** (with 51 `unclear`).
   - Added a section-wide multi-scale **ensemble coincidence filter** (`COINCIDENT_PEAK`: exact Bonferroni-adjusted Poisson tail over empirical observation density across `±0.01 d` to `±15 d`) plus **spatially localized cross-star correlation** (`CORRELATED_NEIGHBOR`: `3"`–`3'` ring template-matched SNR, Pearson correlation, and ensemble median shift, excluding `< 3"` crowded PSF wings).
   - Added an **out-of-event residual baseline-activity check** (`PERIODIC_BASELINE` via GLS power/FAP/amplitude ratio and `ACTIVE_BASELINE` via multi-season/chronological block median drift and robust lag-1 correlated scatter) so genuine long-`t_E` Paczyński wings and underquoted white-noise errors survive while LPVs, Miras, and CVs are rejected (`vet_status = "reject"`, `vet_reasons`, and `params["vet"]`).
2. **Prevent reference self-subtraction in `diffphot`:**
   - Multi-day/multi-week microlensing events can be partially absorbed by `phase::Fit` (`diffphot/src/phase.rs`). Build references using **out-of-event / rolling-window or multi-season baselines** (from `P2.1`) and verify flux recovery on injected short (2-hour Earth-mass FFP) through long (50-day stellar) FSPL events.
3. **Fast weak-FFP pre-screening on 12.1-min Roman cadence:**
   - **Brightening pre-filter & chunked single-band reads — Implemented in PR #92 (`gaiaphot microlens --only-events` & `lens-events`):** Skips stars without a clear brightening stretch or with `>= 3` comparable excursions (cutting constant bulge stars from `30 ms` to `2.7 ms/star` on 4 cores with `0/585` MOA `lens` loss) and streams `microlens` inputs in ~1 GB chunks for single-band files.
   - **Still open:** Extend chunked reads to `lens-events` (which still loads a whole section at once), and add a **time-scale-aware multi-width symmetric matched filter** (logarithmic timescale bank from `t_E = 0.02 d` to `100 d` via FFT cross-correlation or multi-scale prefix sums) for weak short FFP bumps (e.g., 10–20 consecutive `2–3 sigma` points on a 12.1-min cadence).
4. **Multi-band, Binary-Lens (`2L1S`) & Parallax Extensions:**
   - **Joint multi-band PSPL/FSPL fitting (`F146` + `F087`/`F213`):** Fit shared `(t_0, t_E, u_0, rho)` with per-band `(F_{S,b}, F_{B,b})` to enforce microlensing **achromaticity** (strongly rejecting blue-peaked stellar flares and chromatic variables) and measure source color/angular radius $\theta_*$ directly (crucial for turning $\rho = \theta_*/\theta_E$ into lens mass!).
   - **Binary-lens (`2L1S`) / planetary anomaly detector:** Compute residuals from the best PSPL/FSPL fit, scan for short caustic-crossing/planetary spikes, and integrate a fast Rust binary-lens magnification evaluator (contour integration / `VBBinaryLensing`-style algorithm) for bound wide-orbit exoplanets.
   - **Microlensing parallax ($\pi_E$):** Add annual orbital parallax to `lens.rs` and connect PR #12's `correlate lenses` to real Gaia/Roman/Euclid/ground spacecraft ephemerides (`Exposures.obs_x/y/z` populated in `P2.3`).
   - **Astrometric microlensing:** Leverage sub-mas forced ePSF centroids (`P2.2`) to measure centroid deflection $\delta\theta(t)$ for isolated black holes and bright-lens mass constraints.

---

## P3.3 — TNOs, KBOs & Outer Solar System Engine (Extending PR #12)

> **Status (2 Jan 2027):** Catalogue-first wide-field Roman L4 linking (`python/roman_movers.py`, `232` XMM-LSS movers, [slow-movers.md](../slow-movers.md)) and multi-season DECam shift-and-stack orbit precovery (`python/precovery.py`, `decam_relay.py`, `RXL0182` 12.4-yr orbit posted, `RXL0158` 13.3-yr orbit posted, [precovery.md](../precovery.md)) are live. Dedicated GPU L2 shift-and-stack (`crates/shiftstack`) and Roman L1 ramp occultations remain open.

PR #12 demonstrates 4 slow-mover detections in Roman program 1083 (~14 hr baseline) and shows that blind occultation dip linking at 42 AU is nearly ruled out on single-epoch exposures while known-track stacking works down to ~50 km. Real Roman TNO discovery at 40–100+ AU requires going below single-frame detection limits and handling curved multi-day/multi-season trajectories:

1. **GPU (CUDA-first / optional `wgpu`) Shift-and-Stack Engine (KBMOD-style) for Faint TNOs:**
   - **Why:** Single-frame 5.5-sigma detection misses the bulk of Roman's TNO population (25–28 mag at 40–150 AU). Stacking 50–200 Roman difference images along trial velocity trajectories pushes sensitivity **1.5–2.5 mag fainter** (unlocking orders of magnitude more KBOs, Sednoids, and Planet-9-region objects).
   - **Design:** Build a dedicated crate (`crates/shiftstack`) behind a small `GpuBackend` trait — **CUDA-first (`cudarc`/PTX)** with an optional `wgpu` fallback (keeping `wgpu` for `eventview`'s GUI). Headless Vulkan ICDs are often missing or finicky inside Google Colab Linux containers, whereas NVIDIA CUDA (`libcuda.so`/`nvcc`) is always preinstalled on both **Google Colab (L4/A100/H100)** and the local **RTX 3080**:
     1. Ingest a stack of sky-registered difference images `(psi = D / sigma^2, phi = 1 / sigma^2)` (ZOGY/matched-filter `psi`/`phi` maps) in `f32` tiles (`512 x 512` or `1024 x 1024`).
     2. Compute sky-to-pixel centering and Roman's L2 barycentric reflex trajectory (`obs_x/y/z`) in `f64` on CPU so multi-day tracks do not smear, then evaluate the 2D heliocentric velocity grid `(v_x, v_y)` (parameterized by distance `d` and inclination/ecliptic motion) in **`f32`** on GPU — delivering 20–60x higher throughput than `f64` on 1:64 FP64 architectures like Colab **L4** (24 GB VRAM, optimal CCU-per-search efficiency) and the local **RTX 3080**, while scaling cleanly to A100/H100.
     3. Accumulate $\sum \psi_k / \sqrt{\sum \phi_k}$ in `f32` with **sigma-clipped / trimmed coaddition** on GPU to reject single-frame cosmic rays and unmasked star residuals without CPU round-trips.
     4. Cluster surviving velocity-position peaks, perform `f64` astrometric refinement and CPU/GPU ePSF postage-stamp vetting (checking split-half temporal consistency: first-half stack SNR vs second-half stack SNR + PSF correlation), and write candidates into `photdata` `Events` + `Detections`.
     5. **Colab & GCS execution:** Pull a prebuilt `x86_64-unknown-linux-gnu` release binary (or `maturin` wheel) from GCS in ~2 s instead of burning 3–5 minutes of GPU CCUs compiling Rust, and stream completed tile checkpoints and candidate tables directly back to GCS so 24-hour Colab background sessions resume cleanly across disconnects.
2. **Curved Orbit Linking & Precision Moving-Object Astrometry:**
   - Replace `diffphot/src/events.rs`'s linear pixel-space `Track` (`O(reach^2)` blowup, breaks past ~1–2 days due to L2 reflex curvature) with **barycentric/heliocentric tracklet linking** (extending PR #12's `correlate orbits` with HelioLinC / THOR-style heliocentric transformation over `P2.3`'s time-indexed `Detections` spanning all 18 Roman SCAs and multi-week seasons).
   - **Measure real per-epoch astrometric centroids + covariances:** Fit ePSF centroids on each epoch's difference stamp and store measured `(ra, dec, ra_err, dec_err)` in `event_epochs.parquet` / `Detections` (instead of writing linear-track predictions as `pipeline.rs` currently does).
   - Integrate **Minor Planet Center (MPC) + JPL Horizons** known-body cross-matching automatically into vetting, and write standard ADES astrometry export for MPC submission.
3. **Trailed-Source Photometry (Fast NEAs & Main-Belt Asteroids):**
   - Add pill-shaped / trailed-PSF apertures and streak-aware detection (raising/replacing `groups`'s 400-px cap and `star_like`'s roundness cut for fast movers) so fast asteroids do not lose flux outside circular apertures.
4. **Sub-Second TNO Stellar Occultations (Roman L1 Ramps & Gaia Per-CCD):**
   - **Roman L1 non-destructive read-by-read photometry:** Roman WFI reads out H4RG-10 detectors every ~3.04 s *during* each exposure (Level 1 ramp resultants). Add an L1 ASDF reader extracting per-read difference fluxes for bright stars (`AB < 17`) to search for 1–3 s TNO stellar occultations, paired with **Fresnel diffraction light-curve templates** (accounting for stellar angular size and bandpass) and multi-pixel PSF consistency checks.
   - **Gaia DR4 `ccd-events`:** Integrate `python/pixel_check.py`'s raw `EpochImageGoldenSample` verification and unreliable-CCD exclusion (`AF2`, `AF3`, `AF9`) directly into Rust `gaiaphot ccd-events` if Gaia occultation follow-up continues.

---

## P3.4 — General Time-Series, Multi-Band Variability & NUFFT Speedups

> **Status (2 Jan 2027):** `wgpu` batched GPU Lomb–Scargle (`crates/gaiaphot/src/ls_gpu.rs`, `--gpu auto`) **merged in PR #22**; shared Kaiser–Bessel `(wy, w)` NUFFT spreading and `Prepared`/`fine_table` scratch reuse **merged in PR #28**. CUDA backend, parallelized single-star NUFFT spreading, flux-space/multi-harmonic/multi-band LS, `SpuriousSignal` join, and variability summary features remain open.

1. **GPU & CPU Lomb–Scargle / NUFFT Optimizations (`ls.rs`, `ls_gpu.rs`, `nufft.rs`, `lightcurve.rs`):**
   - **Batched GPU Lomb–Scargle (`ls_gpu.rs`) *(`wgpu` WGSL merged in PR #22; optional CUDA backend for Colab open)*:** Computes exact `u32` fixed-point coarse phase increments on CPU in `f64` (zero `f32` phase-wrap error over 5.5-year+ baselines), runs the `FINE = 4` rotation/accumulation inner loop and top-4 peak reduction in `f32` on GPU, and refines the top-4 peaks + low-frequency bins (`k < 16`) in exact `f64` on CPU so `Peak { freq, power, fap }` matches `astropy` identically. Overlaps `events::find` and dense high-epoch (`n > 256`) NUFFT stars on CPU while the GPU processes the bulk.
   - Per-thread `Prepared` and `fine_table` scratch buffer reuse in `lightcurve::summarize` *(merged in PR #28)*.
   - Shared single Kaiser–Bessel spreading pass for `(wy, w)` at frequency `f` *(merged in PR #28)*; parallelizing spreading across Rayon threads for single dense Roman curves (`power_par` currently caps at 3 threads) remains open.
   - Add **flux-space periodograms** (avoiding inverse-variance magnitude bias on faint/deep-eclipsing stars).
2. **Multi-Harmonic & Multi-Band Periodograms:**
   - Implement **multi-harmonic GLS (`nterms = 2..5`)** for non-sinusoidal periodic variables (eclipsing binaries, RR Lyrae, Cepheids, pulsating white dwarfs).
   - Implement **multi-band Lomb–Scargle** (VanderPlas & Ivezić 2015, shared base model + per-band offsets) to jointly search Gaia `G/BP/RP`, Roman `F146/F087/F213`, and ZTF/Rubin bands.
   - Compute the **spectral window function** and automatically flag cadence aliases (1-day solar/sidereal, Gaia 6-hour spin, Roman orbital/dither harmonics), and integrate Gaia DR4's `SpuriousSignal` table into `survey` / `gaiaphot`.
3. **Standard Variability Feature Extraction:**
   - Add fast single-pass feature metrics to `lightcurve::Summary` (Stetson `J`/`K`/`L`, Von Neumann ratio $\eta$, IQR, MAD, skewness, kurtosis, excess variance, and color-slope) to enable automated classification across billions of light curves.
