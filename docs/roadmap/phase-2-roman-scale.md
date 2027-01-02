# Phase 2: Roman-Scale Image Photometry, Streaming Storage & Cloud Orchestration

**Goal:** Remove every architectural bottleneck that prevents `diffphot`, `photdata`, `survey`, and `eventview` from running across full 72-day Roman Space Telescope seasons (~8,400 exposures x 18 SCAs = ~151,000 images / ~31 TB L2 per field, ~190 TB L2 across all 6 GBTDS fields, ~300k–500k bulge stars per SCA, ~1.4 TB/day overall).

---

## P2.1 — Streaming Reference-Then-Subtract Engine in `diffphot`

> **Status (2 Jan 2027): Mostly done — merged in PR #29 (`crates/diffphot/src/streaming.rs`).** `diffphot build-ref` and `diffphot subtract` (unbounded catalog, tiled phase polynomial, bounded RAM batches, slow-mover refit, and `PERPLANE` moving cutouts) are live and proven across 5 Roman LMC detectors (`1.62M` stars), and `mimalloc` is enabled as the global allocator in `crates/diffphot/src/main.rs`. Still open from this package: root `[profile.release]` thin-LTO tuning, workspace-wide allocator adoption, and SIMD vectorization of the remaining `phase`/`resample`/`linalg` hot loops.

### Problem Being Solved
Before streaming mode, `diffphot run` wrote `842 GB` of `f16` scratch per SCA per 8,400-image season, swept 4,088 rows across all `3N` files (severe page-cache thrashing), buffered `161 GB` of light curves in RAM (`pipeline.rs`), materialized a single `~100 GB` Arrow `RecordBatch` for `flux.parquet` (`output.rs`), and wrote multi-GB full-track bounding-box cutouts for fast movers.

### Architecture & Implementation Plan
1. **Two-stage Roman pipeline (`build-ref` -> `subtract`):**
   - **Stage A — Reference Model (`diffphot build-ref`):** Select a representative subset of `K` exposures (e.g., `K = 80–200`, stratified across dither phases `(fx, fy)` and time to avoid absorbing transient/microlensing events). Fit the per-pixel dither-phase polynomial (in `f32`, tiled in `256 x 256` or `512 x 512` tiles so each tile's `K` slices fit comfortably in L3 cache / RAM without 4,088-pass random disk I/O). Persist the reference model (`coef` cube `[n_terms, ny, nx]`, `reference.fits`, `ref_sigma`, per-pixel `excess` scatter, `residue`, and reference star catalog) to disk/object storage.
   - **Stage B — Streaming Subtraction (`diffphot subtract`):** Process each of the remaining 8,400+ exposures **independently in streaming batches** of `B` frames (e.g., `B = num_threads`, bounded ~4–8 GB RAM):
     1. Read ASDF (directly from local disk, GCS, or S3 HTTP range request).
     2. Register astrometry, subtract sky background, evaluate the pre-built reference model at the frame's dither phase, and compute `diff` and `sigma` in `f32`.
     3. Run matched-filter detection (`snr_map` + `groups` + `star_like` + dipole score) and stream single-frame detections into `detections.parquet`.
     4. Run forced photometry (aperture + ePSF from `P2.2`) on all catalog stars and stream epoch rows into a partitioned `measurements` Parquet writer (flushing row groups every 131,072 rows instead of holding all epochs in RAM).
     5. Keep only compact per-event stamp cutouts (`31 x 31` or `41 x 41` centered on the event/track position *for that epoch*) instead of retaining full frames or full-track bounding boxes.
2. **Epoch-centered moving-object cutouts:**
   - Extend `cutouts/<event_id>.fits` (or `photdata` cutout format) to store per-plane `(X0_k, Y0_k)` offsets in a small table/header so a fast mover crossing 2,000 px needs only `41 x 41 x N` (~5 MB) instead of `2000 x 2000 x N` (>10 GB).
3. **Remove silent catalog caps & add explicit reporting:**
   - Remove the hardcoded defaults `max_stars = 50_000` and `max_events = 500` (replace with optional explicit limits, unbounded by default in streaming mode) and log exact counts of detected, measured, masked, and dropped sources into Parquet metadata and run manifests.
4. **Vectorize remaining hot loops & tune for 32–64+ vCPU AVX-512 Spot VMs:**
   - Wire `FMA` + runtime `dispatch!` (AVX-512 / AVX2+FMA) properly into `phase::predict_body`, `resample::sample_body`, and `linalg::{cholesky, solve_factored, dot}` so `x86_64` AVX-512 Spot VMs (`c3`/`c3d`/`c4`) see full vector throughput alongside `gaiaphot/src/simd.rs`.
   - Batch `phase::Fit::pixel` across 8/16 adjacent pixels in SoA layout for SIMD utilization; parallelize `without_movers`, `events::stationary`, and `detect::groups`.
   - Add workspace `[profile.release]` tuning (`lto = "thin"`, `codegen-units = 1`) and extend `mimalloc` (already active in `crates/diffphot/src/main.rs`) workspace-wide to reduce cross-thread allocator contention on 32–64+ vCPU VMs.
   - Target `--work` at ephemeral Local NVMe SSD on cloud VMs whenever scratch storage is needed (until `P2.1` streaming eliminates full-stack scratch completely).

**Acceptance criteria (`P2.1`):**
- Processing 1,000+ synthetic Roman 4088x4088 exposures uses `< 8 GB` peak RSS and matches the full-stack reference residuals to `< 1e-4` on synthetic stationary/transient injections.
- Benchmarks confirm linear scaling in exposure count `N` with zero page-cache thrashing.

---

## P2.2 — Joined Seasons, Multi-SCA & Crowded-Field Roman Photometry

> **Status (2 Jan 2027):** Commissioning data showed **intra-visit smooth roll drift** (`0.233°` / `8–11 px` over 6.9 h on Nov 17), causing `diffphot build-ref` to reject `107/108` exposures. A working Python degree-5 GWCS forced-aperture scanner (`python/roman_wfi06_wfi08/scan_nov17_direct.py`, `< 0.0034 px`) bridges rolling visits today. **PR #89** added per-exposure 6-parameter affine star-offset alignment (`crates/diffphot/src/align.rs`) and the incremental `diffphot follow` / `diffphot join` runner (`crates/diffphot/src/follow.rs`), and **PR #90** implemented spatially varying Anderson–King empirical ePSF construction and crowded-field simultaneous forced ePSF photometry (`crates/diffphot/src/psf.rs`, `--phot psf` in `build-ref`/`subtract`, Level-1 `photutils.psf` parity in `diffphot_validate.py`). Roll-tolerant local patches, ZOGY proper image subtraction, and 18-SCA orchestration remain open.

### Problem Being Solved
- `roman_stack` rejects any frame with `spread > 0.1 px` (`pipeline.rs:201`)—just ~10 arcsec of roll. The bulge survey keeps one orientation within a season and turns by 180 deg between spring and autumn, so this blocks joining seasons, not a season. Real frames of one season must still be checked for small roll errors.
- Circular aperture photometry drops ~20% of Roman measurements touching a single masked pixel (4% of stars lost completely) and suffers severe neighbor blending in crowded Galactic Bulge fields (300k–500k stars/SCA).
- Single-SCA, single-filter runs do not combine the 18 WFI detectors (`WFI01`–`WFI18`) or multi-band exposures (`F146`, `F087`, `F213`, `F062`).

### Architecture & Implementation Plan
1. **Per-exposure astrometric & photometric registration:**
   - **Per-exposure 6-parameter affine alignment — Implemented (`crates/diffphot/src/align.rs`, PR #89):** Measures star offsets against the reference catalog to absorb pointing/roll residuals; still open: direct absolute registration against Gaia DR4 (or a deep Roman F146 master catalog) with optional low-order SIP/polynomial terms.
   - Apply the spatially varying Pixel Area Map (computed from the WCS) and sky-background subtraction (zodiacal light drifts substantially across a 72-day season) *before* reference construction.
2. **Subtraction across orientations (only for joining seasons and for other programs):**
   - **Mode 1 — Roll-angle-binned dither-phase references (fast, zero-resampling):** Use one reference per orientation, so one per season for the bulge survey (for programs that do roll: short ~1–3 day blocks where intra-bin rotation across the SCA is `< 0.05 px`, or fit local 512x512 patches where roll shear across a patch is 8x smaller than across the full 4088x4088 SCA!). Over a 512x512 patch, `0.05 px` allows ~8x larger roll tolerance, dramatically extending single-reference validity while keeping unresampled undersampled PSF fidelity.
   - **Mode 2 — Forward ePSF / ZOGY proper image subtraction (roll-invariant, cross-season):**
     - **Done (`crates/diffphot/src/psf.rs`):** Empirical undersampled PSF (**ePSF**, Anderson & King 2000) built from isolated bright stars on a spatially varying `gx x gy` bilinear grid with 4x oversampled C1 Catmull-Rom evaluation and exact analytical derivatives, persisted alongside `build-ref` (`epsf.json` + `epsf.f32`).
     - **Open:** **ZOGY proper image subtraction** (Zackay, Ofek & Gal-Yam 2016) for ground-based (ZTF/Rubin) and well-sampled/resampled cross-season coadds producing uncorrelated white-noise difference images and exact propagated variance maps without Bramich kernel deconvolution ringing.
3. **Crowded-field forced ePSF photometry — Implemented (`crates/diffphot/src/psf.rs`, `--phot psf` in `streaming.rs`):**
   - Alongside circular aperture photometry, added simultaneous **forced ePSF fitting** (`PhotMode::{Aperture, Psf}`, `--phot psf` in `diffphot build-ref` and `diffphot subtract`) at fixed catalog coordinates:
     - Masked / cosmic-ray / bad pixels receive inverse-variance weight `w = 0`, recovering unbiased flux and exact covariance-inflated uncertainties whenever `>= 35%` of the PSF flux lands on valid pixels (`< 2%` masked-epoch dropout vs `~20%` for circular apertures).
     - Overlapping bulge stars (within `group_radius`, default `~3.5 * FWHM`) are grouped into connected clusters (splitting percolating clusters via overlapping spatial bisection) and solved by simultaneous inverse-variance linear least squares for all neighbor fluxes (plus optional joint sky pedestal or cluster annulus background).
     - Computes optional deblended PSF-fit `(dx, dy)` centroid shifts and Fisher uncertainties via damped Gauss-Newton refinement using exact Catmull-Rom derivatives.
4. **18-SCA focal plane & multi-filter orchestration:**
   - Replace single-detector `diffphot run` assumptions with a field/visit manifest covering `WFI01`–`WFI18` and all filters (`F146`, `F087`, `F213`, `F062`), automatically aligning cross-filter detections onto a shared sky catalog (eliminating the manual filter alignment noted in PR #12).
   - Integrate dipole residual rejection (currently standalone `python/diffphot_residuals.py`) directly into `diffphot`'s Rust vetting pass with measured completeness curves on realistic ePSF + Poisson-noise synthetic injections (replacing noiseless Gaussian `inject()`).

**Acceptance criteria (`P2.2`):**
- **Done:** Forced ePSF photometry validated at Level 1 against `photutils.psf.PSFPhotometry` (`python/diffphot_validate.py --synthetic`) and Level 2 crowded-bulge + masked-pixel synthetic injections (`crates/diffphot/src/psf.rs`, `streaming.rs`: `<= 2%` dropout vs `>= 15%` aperture, unbiased deblended flux with unit-pull error calibration down to SNR 5). On 35 real bulge images dropout fell from 13.5% to 0.4% ([results](../roman-bulge.md#fitting-the-shape-of-the-stars)).
- **Open:** Multi-roll synthetic Roman series (0 to 30 deg rotation) subtracts cleanly with scatter within 1.1x photon+read noise.

---

## P2.3 — Scalable Partitioned `photdata` Store (HATS-Compatible Format v3)

### Problem Being Solved
`photdata::Store` scans flat `<table>/<dataset>/<section>.parquet` directories on every read, lacks object-store (S3/GCS) support, ignores Parquet Page Indexes and range predicates, stores `Float64` fluxes in billion-row `Measurements`, loads all `Exposures` into RAM in `coverage`, uses 63-bit FNV-1a IDs with ~35% birthday collision risk at 2.8B rows, and lacks moving-object `detection_id` / time indexing / 6x6 orbit covariance.

### Architecture & Implementation Plan
1. **Hierarchical spatial/temporal partitioning & catalog index (`store.rs`):**
   - Adopt **HATS-compatible HEALPix partitioning** (dynamic order `k` keeping ~1M–5M rows per partition, plus a single `_index.parquet` partition manifest recording each file's `(healpix_order, pixel, time_min, time_max, source_id_min, source_id_max, row_count, byte_size, blake3)`).
   - Enable `Store::read` to prune files via `_index.parquet` (spatial cone/MOC, time range `[t0, t1]`, or `source_id` set) *before* touching individual Parquet footers, and wire **Parquet Page Index (`ColumnIndex`/`OffsetIndex`) pruning** into `photdata` (reusing the proven logic from `gaiaphot::remote`).
   - Abstract `photdata::Store` over a pluggable storage backend (`Local` + `GCS` + `S3`/HTTP range via `object_store` or `ureq`), and stream writes directly to Parquet row groups rather than buffering full files in `Vec<u8>`.
2. **Schema refinements (`schema.rs`, `id.rs`, `docs/photometry-format.md`):**
   - Add `Float32` storage option (or default in format v3) for `Measurements.{flux, flux_err}` (cutting multi-billion-row storage and memory bandwidth ~2x while preserving `Float64` `time` and `ra`/`dec`).
   - Upgrade deterministic identifiers from 63-bit FNV-1a to **128-bit truncated BLAKE3 / xxHash128** (stored as `FixedSizeBinary(16)` or `(i64, i64)` / composite `(dataset_id: u16, native_id: i64)`), eliminating billion-row collision risk and sub-mas/sub-ms jitter instability.
   - Upgrade moving-object support in `Detections` and `Links`:
     - Add `detection_id` (unique foreign key referenced by `LinkMembers`), make `snr` nullable (preserving masked forced-photometry upper limits), and add a time-partitioned / `(time_bin, healpix29)` secondary layout or sorted clustering for fast TNO tracklet queries.
     - Add `orbit_cov` (21-element packed upper-triangular 6x6 covariance `List<Float64>`), `arc_days`, `rms_mas`, and `abs_mag_h` to `Links`.
   - Populate `Exposures.{obs_x, obs_y, obs_z}` for Roman exposures and any post-January-2025 Gaia/ground passes (built-in `correlate::observer` / `observers.csv` already covers Gaia and 6 ground surveys from July 2014 to January 2025), enabling `correlate lenses` on real Roman + Gaia/ground pairs.
3. **Indexed `coverage` queries (`coverage.rs`):**
   - Replace full-RAM loading of all `Exposures` with a 2-level query: prune exposure files using `_index.parquet` MOC/time bounds -> scan only matching files -> test `in_cells` + `inside`.

**Acceptance criteria (`P2.3`):**
- Cone query or single-star light-curve fetch across a 10,000-file synthetic store touches `<= 4` files and completes in `< 50 ms`.
- `photdata check` validates schema, finiteness, sort order, checksums, and cross-table foreign keys.

---

## P2.4 — Non-Gaia Multi-Band & Crowded-Field Star Matching

### Problem Being Solved
~90–99% of Roman sources (down to AB ~ 27–28) are fainter than Gaia's `G ~ 21` limit, so Gaia cannot be the sole anchor in `photdata::matching`. Additionally, the current matcher ignores flux/color consistency, assumes uniform crowding across the field, uses one global rigid offset, and duplicates `anchor` rows across multiple `objects/all/*.parquet` files.

### Architecture & Implementation Plan
1. **Survey-agnostic anchors (`matching.rs`):** Allow any deep master catalog (e.g., `roman_gbtds` `F146`, or Rubin coadd) to act as the anchor catalog, with Gaia DR4 matched onto it where available (providing absolute ICRS frame + proper motions/parallaxes for bright stars) and other Roman filters (`F087`, `F213`, `F062`) / JWST / HST matched directly to the Roman anchor for faint stars.
2. **Improved astrometric & statistical model:**
   - Propagate anchors with proper motion **and parallax** (where known) plus propagated positional covariance (`ra_err^2 + (pm_ra_err * dt)^2`).
   - Replace global rigid `frame_offset` with a smooth spatially varying astrometric transform (low-order polynomial or per-SCA/per-patch affine) so multi-detector catalogs align accurately.
   - Compute **spatially local background crowding density** (per HEALPix cell or k-nearest-neighbor density) instead of one field-wide constant.
   - Add an optional **color/magnitude likelihood prior** (`P(m_1 - m_2 | match)` learned empirically from unambiguous tight pairs `< 0.05"`), dramatically cutting false matches in crowded Galactic Bulge fields.
   - Re-solve contested clusters jointly (or iterate 1-to-1 assignment posteriors) and scale `opt.blend` from each instrument's actual PSF FWHM rather than hardcoding Gaia's `0.6"`.
3. **Unified `objects` & `Store::object_light_curves(object_id)` API:**
   - Deduplicate `relation = "anchor"` rows when merging matches across datasets (`gaia_dr4` + `roman_f146` + `roman_f087` + `ztf` -> one `object_id` with non-duplicated members) and add a first-class multi-telescope light-curve loader returning all bands on a shared TDB axis.

---

## P2.5 — Cloud-Ready Generic `survey` Orchestrator

> **Status (2 Jan 2027): Gaia GCP Spot orchestration live; generic Rust `SectionPipeline` open.** `scripts/gcp_gaia_run.sh`, private GCS progress page (`scripts/gcp_progress.py`), and Cloud Workflows preemption auto-restart (`scripts/gcp_auto_restart.yaml`) landed in PRs #51, #58, #69, #70 and #72 ([gcp-gaia.md](../gcp-gaia.md)).

### Problem Being Solved
`crates/survey` is currently tightly coupled to Gaia DR4 light-curve files on local disk with static modulo `--part k/N` sharding and `O(5N)` startup stat calls.

### Architecture & Implementation Plan
1. **Decouple pipeline logic via a `SectionPipeline` trait:**
   - Generalize `survey` so a "section" can be:
     - `GaiaDr4Epochs` (existing streaming Gaia pipeline, plus PR #11's `microlens` stage and Gaia `SpuriousSignal` filtering),
     - `RomanScaSeason` (running `diffphot` Phase 2 streaming reference + subtraction + forced ePSF + `photdata` export for one field/SCA/filter/season), or
     - `PostProcess` (cross-section matching, transit search, or correlation).
2. **Object-store backends (`store.rs`):**
   - Implement **`GcsStore`** (primary backend for AI Ultra GCP Spot VMs and Google Colab binary/checkpoint sync, using resumable uploads and `ifGenerationMatch=0` for atomic lease creation) alongside **`S3Store`** (multipart upload, conditional PUT / `If-None-Match` for lock/lease safety, and direct in-region reading from `s3://stpubdata/roman/...` in `us-east-1`), both with exponential backoff + jitter.
3. **Dynamic lease-based work queue, Spot preemption & compacted manifest:**
   - Replace static `--part k/N` (which severely load-imbalances dense Galactic Bulge vs sparse halo sections) with lease files (`leases/<section>.json` with worker ID + expiry heartbeat, atomically claimed via GCS `ifGenerationMatch=0`, S3 `If-None-Match`, or local `O_CREAT | O_EXCL`). Interruptible Spot VMs can join/leave freely without manual repartitioning.
   - **Clean 30-second Spot preemption exit:** `survey/src/main.rs` already traps `SIGTERM` via `ctrlc` (with `termination` enabled), matching GCP Compute Engine Spot's 30-second preemption notice. Add short HTTP connect/read timeouts and periodic `stop`-flag checks inside `gaiaphot/src/remote.rs` range reads so a stalled remote fetch never causes GCP to `SIGKILL` a worker before it flushes the active section and releases its lease.
   - Maintain a compacted `manifest.parquet` / summary checkpoint alongside per-section deltas so startup, Spot restarts, and `survey status` do not issue tens or hundreds of thousands of `HEAD` requests on GCS/S3.
4. **Atomic section commits & end-to-end provenance:**
   - Commit a section's multi-table outputs under a deterministic generation/checksum recorded in the manifest; downstream readers (`photdata`) consult committed manifest entries so crashes during `--redo` never expose half-written sections.
5. **Prebuilt `x86_64` binaries & regional Spot placement:**
   - Upload prebuilt `x86_64-unknown-linux-gnu` release binaries (and Python wheels for Colab) to GCS (`gs://<bucket>/bin/`), keeping runtime SIMD dispatch (`AVX-512` / `AVX2` / scalar) enabled rather than `-C target-cpu=native`, so GCP Spot VMs (`c3`/`c3d`/`c4`) and Colab GPUs start in seconds instead of spending 3–5 minutes compiling Rust on every boot or GPU session.
   - Prefer `x86_64` AVX-512 Spot instances (`c3`/`c3d`/`c4`) in `us-east4` (next to AWS `us-east-1`, free GCP ingress) for Roman test and multi-SCA runs and `europe-west4` for cloud Gaia DR4 bursts/re-runs (active full Gaia DR4 runs on a Spot VM in `europe-north1-a` via [gcp-gaia.md](../gcp-gaia.md)); reserve AWS `us-east-1` Spot EC2 / Roman Research Nexus for full 190 TB/season bulge ingestion.

---

## P2.6 — `eventview` Scale, Roman ASDF & Interactive Vetting

> **Status (2 Jan 2027): Mostly done — merged in PR #91.** Interactive human vetting persistence (`labels.jsonl`, `crates/eventview/src/labels.rs`, keys `1`–`6`, `0`, `Ctrl+Z`, `U`), multi-band overlaid light curves on a shared TDB axis (`stored.rs`), `>20k`-event table filtering and loading caps (`--limit` / `--include-rejected`), and off-scale plot edge arrows are live. Direct Roman `.asdf` / `.fits.fz` / scaled FITS viewing, remote range-fetched cutouts, and async `>100k` table indexing remain open.

Building on PR #12's `eventview --store DIR` (`stored.rs` + `link_view.rs`):
- **First-class `photdata` v2/v3 inspection *(done in PR #91)*:** Browse image-less light curves (Gaia DR4, TESS, Kepler, Roman `measurements` without cutouts) smoothly alongside cutout-backed `diffphot` events, showing multi-band overlaid light curves on a shared TDB axis (`F146` + `F087` + `Gaia G/BP/RP`).
- **Format & remote support *(open)*:** Reuse the unified FITS + Roman ASDF reader (from `P1.6`) so `eventview` can directly inspect Roman L2 `.asdf` frames, tile-compressed `.fits.fz`, and scaled integer FITS, plus lazy HTTP/GCS/S3 range-fetched cutouts for cloud-resident Roman runs.
- **Interactive vetting workflow *(done in PR #91)*:** Keyboard-driven human labels (`real`, `artifact`, `variable`, `flare`, `lens`, `mover`, free-text note) saved to an append-only `labels.jsonl` sidecar (`--labels PATH`) so visual inspection directly trains and audits automated vetting thresholds.
- **Pagination & async indexing *(partially done)*:** `--limit` and `--include-rejected` (PR #91) cap and pre-filter `>20k`-event stores; streaming/async indexing for `>100k` event tables with server-side/DuckDB-like filter predicates remains open.
