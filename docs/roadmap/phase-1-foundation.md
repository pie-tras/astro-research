# Phase 1: Correctness, Safety, CI, Packaging & Workspace Cleanup

**Goal:** Eliminate every verified correctness/soundness bug from the [December 2026 audit](../audit.md), establish automated CI + offline regression tests, turn the Python bindings into safe installable packages, and untangle cross-crate duplication before scaling to full Roman seasons.

**Done with the audit's review and follow-up PRs (updated 1 January 2027):** the phase-zero fix (as `Config::wrap`, off by default), the AVX2 guard, clamped
Lomb-Scargle power, `--band` self-vetting, TPV export, the opposite-sky guard, difference-plane mapping, hot pixels,
slow variables, diagonal dithers, the ZTF download, the ephemeris check, `relative` curves without a sources table, the
Gaia epoch test, the debug viewer test, **PR #28** (`Local::put` unique `(pid, seq)` temp staging), `vet()` on synthetic dips in `survey`, **PR #52** (clustered-eclipse dither-step fix in `diffphot/src/phase.rs`), **PR #53** (bright-star same-row readout filter), **PR #55** (missed-dither event retention), `./setup-python`, and `py.detach` in `photdata.read_ztf`.

**Resolved from the [1 Jan 2027 audit](../audit.md#full-project-audit-1-january-2027-commit-54c0be7):** `scripts/ci.sh` now sets `PYTHONSAFEPATH=1` (`-P`) and asserts PyO3 imports come from `$TMP_PY` so stale `python/*.so` files cannot shadow fresh builds, checks links across `findings/**/*.md`, and runs `scripts/test_gcp_gaia_run.sh`, `ztf_validate.py --synthetic`, all offline Python unit suites, and new fixture tests for `bright_stars.py` and `quiet_dips.py`.

**Recommended execution order:** `P1.1`, `P1.2`, and `P1.3` can proceed in parallel as focused bug-fix PRs; `P1.4` locks them in with CI; `P1.5` hardens and packages Python bindings; `P1.6` performs structural refactoring (PRs #11 and #12 have landed).

---

## P1.1 — `gaiaphot` Kernel, Vetting & Remote Reader Fixes

### 1. Box Least Squares (`crates/gaiaphot/src/bls.rs`)
- **Fix phase-wrap blind spot (`bls.rs:155-176`):** Compute `max_dur = (dmax / self.bin).round() as usize`, set `n_bins = first_pad + max_dur + shift`, and pad `1..=max_dur` (wrapping modulo `first_pad` if `max_dur > first_pad`) instead of `1..=os`. Gate exact legacy astropy bug parity behind a `Config::astropy_compat: bool` flag (default `false` for science, `true` in Level-1 parity tests).
- **Fix `Objective::LogLikelihood` formula (`bls.rs:134, 248`):** Add true two-level log-likelihood `0.5 * (iv * iv_out / sum[1]) * depth * depth` when `!astropy_compat`, eliminating duration bias toward long boxes.
- **Allow sign selection & harden validation (`bls.rs:136, 285-301`):**
  - Reject empty `durations`, `NaN`/non-positive values in `durations` or `periods` (replace `f64::min`/`max` folds with explicit `.all(|x| x.is_finite() && x > 0.0)`).
  - Lower `n_bins` cap from `1e9` (16 GB/thread OOM!) to a configurable budget (default `10_000_000`, ~160 MB/thread) with a clear error message.
  - Document flux-dip convention clearly and add an optional `allow_brightenings: bool` / `sign` enum for inverted/magnitude inputs.

### 2. Runtime SIMD Dispatch & Math (`crates/gaiaphot/src/simd.rs`)
- **Fix soundness guard (`simd.rs:23-28`):** Add `&& is_x86_feature_detected!("avx2")` to the `avx512` runtime branch so every feature in `#[target_feature(enable = "...")]` is explicitly verified.
- **Guard `exp_small` domain (`simd.rs:111-125`):** Either make `exp_small` `pub(crate)` with `debug_assert!(x.abs() < 700.0)` or clamp `x.clamp(-700.0, 700.0)` so public callers cannot wrap exponent bits into `-inf`/`NaN`.
- **Add `FMA = true` & `dispatch!` unit tests (`simd.rs:127-158`):** Test both `FMA = false`, `FMA = true`, and dispatched functions on x86_64/aarch64.

### 3. Lomb–Scargle & NUFFT (`crates/gaiaphot/src/ls.rs`, `src/nufft.rs`)
- **Clamp power & guard singularities (`ls.rs:86-91, 230-254`):**
  - In `gls()`, guard `yy <= 0.0` and `denom = ccv * ssv - csv * csv <= 1e-30 * ccv * ssv` -> return `0.0` (or `f64::NAN`), preventing `+inf` peaks at regular-cadence Nyquist aliases (such as Roman's 12.1-min grid).
  - In `fap_baluev()`, clamp `z = z.clamp(0.0, 1.0)` (preventing `NaN` from NUFFT `1.0 + 1e-12` rounding) and return `f64::NAN` when `t.len() <= 3` or `var <= 0.0`.
- **Fix `n == 0` and input validation (`ls.rs:24-32, 57-70, 195-220`, `nufft.rs:106-111`):**
  - Add `if grid.n == 0 { return Vec::new(); }` to `power_par` and early return in `Nufft::run`.
  - In `Grid::auto()`, reject non-finite or non-positive `samples_per_peak` / `fmax` / `hi - lo`.
  - In `Prepared::new()`, validate `dy > 0.0 && dy.is_finite()` (or return `Result`) and use `rem_euclid` fallback in `turns()` when `|f * t| >= 1e14`.

### 4. One-Time Events & Vetting (`crates/gaiaphot/src/events.rs`, `src/vet.rs`, `src/main.rs`)
- **Fix `events.rs` numerical & span bugs (`events.rs:114-158`):**
  - Anchor prefix sums to the group's **median** (already computed or $O(n)$ select) rather than `flux[s.index[0]]`, eliminating `outside_chi2` catastrophic cancellation from leading outliers.
  - Store `height` as raw flux difference (or only divide by `level` when `level > 0.0`, returning `NaN` fractional height on zero-baseline difference curves instead of flipping sign or returning `±Inf`).
  - Record both `n_points: usize` (usable points `b - a`) and `span: usize` (`s.index[b - 1] + 1 - start`), and optionally break runs when a NaN gap exceeds a configurable `max_gap` so `max_width = 2` cannot bridge months of missing data.
  - Return `f64::NAN` for `outside_chi2` when `outside < 2`.
  - Add an option to iteratively mask accepted peaks before re-scoring or suppress adjacent opposite-sign echo boxes caused by a strong peak entering neighboring `side` windows.
- **Fix `gaiaphot events --band` self-vetting (`main.rs:244, 295, 313-319`):**
  - Only load `bp`/`rp` auxiliary vetting columns when `--band g`; for `--band bp` or `--band rp`, either vet against the *other* two bands or skip self-color confirmation.
- **Fix `vet.rs` edge cases (`vet.rs:80, 133, 199, 202-207, 442`):**
  - Enforce `e[i] > 0.0 && e[i].is_finite()` consistently in `usual`, `excursion`, and `outliers`.
  - Represent missing `n_ccd` with `Option<i32>` or `-1` sentinel rather than `0`, so a null `g_n_obs` inside a NaN-bridged span cannot silently disable `FEW_CCDS`.
  - Exclude events of the same star from `others` in `excess()` (`vet.rs:249-257`).
  - Skip `MOMENTS` (`2s`/`10s`) when >50% of distinct stars share identical exposure timestamps (pointed imaging surveys like Roman/ZTF).

### 5. `clip.rs`, `mag.rs`, `lightcurve.rs`, `ccd.rs`, `remote.rs`, `catalog.rs`
- **`clip.rs:49-55`:** Return `NaN` stats for `sigma <= 0.0 || !sigma.is_finite()`; if an iteration clips all remaining points (`na >= nb`), return `n = 0` and `NaN` stats (matching `astropy`).
- **`mag.rs:33-52`:** Use `f > 0.0 && f.is_finite() && e >= 0.0 && e.is_finite()` instead of `f >= f64::MIN_POSITIVE`; assert equal slice lengths in `flux_to_mag_par`.
- **`lightcurve.rs:62-92`:** Return `f64::NAN` (not `+inf`) for `mean_mag_err` when `n == 0`; validate `offsets` monotonicity/bounds.
- **`ccd.rs:12, 31-40, 80-97` & `catalog.rs:247-257`:** Drop unused `transit_acq_flags` from `ccd::COLUMNS`; check `list.values().null_count()` in `fixed()`; filter `err > 0.0 && err.is_finite()` when accumulating `Star.flux`; stitch stars across Parquet row-group boundaries in `dr4_ccd_events` instead of searching each row group independently.
- **`remote.rs` & `catalog.rs`:**
  - In `remote::select` (`remote.rs:246-248`), check `bounds.is_null_page(p)` before dropping a page missing min/max stats (otherwise keep conservatively).
  - Accept HTTP 200 on range requests for small files; add jitter + `Retry-After` + HTTP 408 + short-read retries; route `get()`/`get_range()` through the rate limiter and reject `rate <= 0.0`; replace linear `overlap()` scan with `partition_point` binary search.
  - In `catalog::in_cone` (`catalog.rs:207-221`), check Arrow null bitmaps before reading `ra`/`dec` and handle `Float32`/`Float64` gracefully; ignore trailing blank lines in `dr4_files`/`dr3_files`; allow `source_id == 0`; allow empty query output files in `main.rs:157`.

**Acceptance criteria (`P1.1`):**
- New Rust unit tests in `bls.rs`, `clip.rs`, `mag.rs`, `lightcurve.rs`, `ls.rs`, `simd.rs`, `events.rs`, `vet.rs`, `ccd.rs`, and `remote.rs` covering every bug above (including phase-0-wrapping transits of duration `5 * d_min`, Nyquist-alias light curves, zero-baseline difference curves, `--band bp`, and row-group-spanning stars).
- `python/validate.py` continues to pass Level-1 parity against `astropy` (with `astropy_compat = true` for BLS).

---

## P1.2 — `diffphot` Correctness, Soundness & Roman Calibration Fixes

### 1. Memory Safety & Numerical Precision (`crates/diffphot/src/pipeline.rs`)
- **Eliminate `MAP_PRIVATE` + `MAP_SHARED` aliasing (`pipeline.rs:208-222, 255-264`):** Do not open `e.planes.diff` inside `load()`. Write all `.diff` files via `MmapMut::map_mut`, flush and drop `maps`, and *only then* open read-only `Plane` mappings for `diff`.
- **Replace `f16` scratch with configurable `f32` (default) or scaled `f16` (`pipeline.rs:71-103`):** Low priority: rounding is at most 488 ppm of a pixel and averages out over an aperture, and `f32` doubles a scratch size that is already the limit. Measure the gain on a bright star first, then offer `f32`, with `--compact-scratch` opt-in for disk-constrained experiments until Phase 2's streaming mode replaces full-stack scratch entirely.
- **RAII scratch directory cleanup (`main.rs:163, 183`):** Wrap `/tmp/diffphot-<pid>` in a `TempDir` drop guard + Ctrl-C cleanup hook so aborted runs do not leak tens of GB of temp files.

### 2. WCS, Astrometry & Time (`wcs.rs`, `asdf.rs`, `time.rs`, `fits.rs`)
- **Export TPV distortion in `Tan::cards` (`wcs.rs:113-143`):** Emit `RA---TPV` / `DEC--TPV` and non-zero `PV1_*`/`PV2_*` cards when `self.distortion` is `Distortion::Tpv`.
- **Guard antipodal projection (`wcs.rs:41-46, 223-241`):** Have `project()` return `Option<(f64, f64)>` returning `None` when `d <= 1e-12`; propagate `None` in `to_pixel()` and check `det.abs() > 1e-30` before dividing.
- **Fix `asdf.rs` reader limits (`asdf.rs:131-183, 230-336`):**
  - Add `zlib` decompression (via `flate2`), check `head >= 48` and checked arithmetic on block spans, map `datatype` byte width accurately (`uint8`/`int16`/`uint16`/`float16`/`float32`/`uint32`/`float64`), support non-square `Poly2` and general `domain`/`window` affine remapping, validate `Tf::eval` vector lengths (returning `Result` instead of indexing panic), and replace `Vec<f64>` per-node allocations with a stack-allocated small buffer (`[f64; 4]` + len).
  - In `frame::roman_wcs` (`frame.rs:90-96`), read dynamically up to `MAGIC` (`\xd3BLK`) rather than truncating at 1 MiB.
- **Fix `time.rs` (`time.rs:9-74`):** Replace hardcoded `TT_UTC = 69.184` with an IERS leap-second table (accurate back to 1972 and trivially extensible); validate ISO-8601 calendar bounds and `+00:00` suffixes; compute per-source barycentric time (using source `(ra, dec)` rather than field center alone) when exporting `sources`/`event_epochs`/`detections`.

### 3. Roman L2 Calibration, DQ Masking & Detection (`frame.rs`, `pipeline.rs`, `kernel.rs`, `phase.rs`, `fetch.rs`, `output.rs`)
- **Complete Roman L2 ingestion (`frame.rs:34-87`):**
  - Check `meta.ephemeris.ephemeris_reference_frame` (done: files say `ICRS/BCRS`, and anything else is refused).
  - Expand `ROMAN_BAD` to cover `NONLINEAR`, `UNRELIABLE_SLOPE`, `UNRELIABLE_ERROR`, `AD_FLOOR`, `DROPOUT`, `OUTLIER`, `NO_FLAT_FIELD`, `NO_SAT_CHECK`, `NO_GAIN_VALUE` and `REFERENCE_PIXEL` (configurable via bitmask preset). First count how many pixels each flag marks, since a common one would throw away good data.
  - Support both `float16` and `float32` for `roman.err`; check `(nx, ny)` equality; require `data.is_finite()` and zero out `sigma` at masked pixels so `Inf` cannot poison `phase::Fit` floor.
  - Compute the pixel area at each star from the WCS (files hold no `roman.area`) and scale its absolute flux; relative changes do not need it; verify `roman.data` unit metadata.
- **Fix `star_like`, `keep_star_shaped`, and revive slow-variable detection (`pipeline.rs:548-566, 711-780, 792, 888-897, 1018-1046`):**
  - Make `star_like` sky-subtracted when run on Roman `reference.data`, and scale the peak-concentration limit (`top < c * sum`) from `s.fwhm` for the blue filters, if a test on real `F062` to `F106` stars shows losses (in `F146` nearly all real stars stay below 0.5).
  - In `keep_star_shaped`, shift the Gaussian template center by per-epoch `(x + offset.0, y + offset.1)` and track per-pixel valid weight sums when subtracting the constant component.
  - Keep autocorrelation-discovered slow variables (`z > 8.0`) by using a separate `EventOrigin::{SingleEpoch, SlowVariable, Moving}` tag that uses `|z| > 0.5` weighting in `keep_star_shaped` and bypasses the single-epoch `5.5 sigma` `min_detections` filter.
- **Fix `phase::Fit`, `kernel::fit`, `typical_pointing`, `fetch::ztf` & `position_id`:**
  - `phase.rs`: Recompute the Gram matrix directly from `good` epochs whenever `kept < n / 2` (avoiding catastrophic downdate cancellation); use covariance eigenvalues (not marginal `min(var_x, var_y)`) in `auto_degree` so diagonal dithers choose degree 1 instead of failing Cholesky.
  - `kernel.rs`: Accumulate stamp `gram`/`rhs` in `f64` (or compute residual norm directly instead of `yy - 2 r^T k + k^T G k`), add small ridge regularization (`lambda * I`) for stability, require `stamps.len() >= max(3 * terms, 2 * m / 5)`, guard `scale > 0.0`, and propagate reference variance `sum(k^2) * sigma_ref^2`.
  - `pipeline.rs`: Read actual `(nx, ny)` in `typical_pointing` and pick the median RA/Dec (not `corners[0]`) as tangent origin; reject `NaN`-noise frames in `find()`; guard `ep.scale > 0.0`; filter finite sigmas in `without_movers`; fix ZTF `f.sigma` resampling (bilinear/nearest variance propagation instead of Lanczos-3 ringing) and ZTF `-Inf` masking.
  - `fetch.rs`: Use `field / 1000` in ZTF URL (`/{:03}/field{:06}`), skip/default nullable IRSA rows, and validate date string length.
  - `output.rs` & `pipeline.rs`: Use `.round()` (and `rem_euclid` wrap-to-0 clamp) in `position_id`, and assign stable deterministic `source_id`s from the deduplicated star table so `events.source_id` always points to the exact matched star.

**Acceptance criteria (`P1.2`):**
- Unit tests in `pipeline.rs` (synthetic mini-stack end-to-end test covering Roman dither phase, slow variables, moving objects, and off-chip tracks), `wcs.rs` (TPV round-trip export + antipodal `to_pixel == None`), `asdf.rs` (`zlib`, non-square `Poly2`, bounds errors), `frame.rs`, `time.rs` (pre-2017 leap seconds), `fetch.rs` (ZTF field 1500 URL formatting), and `kernel.rs`.

---

## P1.3 — `photdata`, `survey` & `eventview` Reliability Fixes

### 1. `crates/photdata`
- **Fallible sky & NUNIQ validation (`sky.rs`, `gaia.rs`):** Add `try_healpix29(ra, dec) -> Result<i64>` rejecting `NaN`/`Inf`/`|dec| > 90.0` (clamping `±90 + eps` only if explicitly requested, wrapping `360.0 -> 0.0`), validate `n >= 4` and `order <= 29` in `from_nuniq`/`in_cells`, guard `d <= 0.0` in `sky::offset`, and validate non-negative `source_id` in `gaia::cell_position`.
- **Null-safe list columns & stricter schema checks (`column.rs`, `schema.rs`):** Respect inner list validity bitmaps in `f64_rows`/`i64_rows`, filter/reject non-finite values in `f64_lists` and `Table::check`, add deterministic tie-breaker sort keys (e.g., `(healpix29, time, exposure_id)`), and add semantic range checks (`dec in [-90, 90]`, `snr >= 0`, `time_start <= time_peak <= time_end`).
- **Fix `Store::read`, `Store::write` & `Store::light_curves` (`store.rs`, `gaia.rs`):**
  - Sort/dedup `only` IDs internally inside `Store::read`; handle nullable key columns (checking `is_valid(i)`) without crashing; project out the key column if the caller didn't request it.
  - Add `sync_all()` on file + parent directory and unique `{pid}.{tid}.{seq}` temp filenames in `Store::write`; validate `dataset` with `valid_name` in `Store::files`.
  - Decouple `Store::light_curves(..., relative = true)` from 1:1 `sources/` section filenames by looking up `ref_flux` across all `sources/<dataset>/*.parquet` files filtered by `(source_id, band)`, and emit `G`, `BP`, and `RP` rows in `gaia::sources`.
- **Fix `time.rs`, `gaia.rs` & `diffphot.rs`:**
  - Fix the off-by-1-day `gaia_epoch` test (`2191.5`, tight tolerance `1e-9`); filter `Infinity` in `gaia::measurements` and `depth` calculations; cast `transit_proc_flags` via `u16` (preventing negative sign-extension); retain stationary detection fluxes and make `Detections.snr` nullable (so masked forced-photometry moving epochs are preserved); write `bands/<dataset>/all.parquet` once instead of duplicating per section.
- **Fix `matching.rs` multi-epoch propagation:** Propagate anchors to the catalog's epoch bounds (inflating search radius by `|pm| * half_epoch_span`) and re-check exact post-propagation separation `<= opt.radius` before ring binning; avoid `1M`-strip allocation for narrow-declination catalogs; validate `radius.is_finite() && radius > 0.0`.

### 2. `crates/survey`
- **Fix concurrent `--part` races & locking (`store.rs`, `main.rs`):**
  - Use unique temp names `.{name}.{pid}.{tid}.part` in `Local::put`.
  - Acquire a shared lock on `.lock-manifest` for `init`/`refresh`, write `bands/gaia_dr4/all.parquet` under a lock (or only if absent), and store active partition specs `(part, parts)` inside a lock metadata file to reject overlapping runs (e.g., `1/2` vs `1/4`).
- **Fix flag bitmask corruption & validation (`steps.rs`, `tables.rs`, `config.rs`, `status.rs`):**
  - Optional: read `g_n_obs` and `transit_acq_flags` as integers. Both are int32 in DR4, so the present route through `f64` is exact.
  - Actually make `FILTER` columns optional in `RemoteParquet::open` (check schema before projecting).
  - Explicitly sort `ids` before `dedup()`/`binary_search()` in `tables::measurements` and handle empty sections cleanly.
  - Guard `level == 0.0` in `tables::events`, label Vega vs AB explicitly in `stars` metadata, reject `NaN`/`Inf` in `Config::parse` and `--min-free-gb`, and guard zero denominators in `status.rs`.
- **Improve reliability (`run.rs`, `steps.rs`):**
  - Run `vet()` on synthetic dips in `fakes()`, so that broken vetting rules show at once (`survey status` already warns when too few events pass).
  - Write section files under a section-versioned staging prefix or verify manifest-before-cleanup during `--redo`, and add a checksum (BLAKE3/CRC32) to `manifest/<section>.json` alongside byte size.
  - Configure shorter HTTP read/connect timeouts with retry loop checking `stop: &AtomicBool` so Ctrl-C exits within seconds instead of waiting up to 600 s.

### 3. `crates/eventview`
- **Fix mapped-file VMA leak (`image.rs`, `frames.rs`):** Track an explicit mapped-slot cap (e.g., `MAX_MAPPED_SLOTS = 64`) or estimate mapped footprint in `Frames::begin` and evict LRU `Pixels::Mapped` and `Slot::Failed` entries; allow retrying failed loads when re-selecting an event.
- **Fix rendering, FITS & UI bugs (`gpu.rs`, `shader.wgsl`, `fits.rs`, `run.rs`, `panels.rs`, `app.rs`):**
  - Guard `panel_w <= 0 || panel_h <= 0` in `gpu.rs:130` and `abs(limits.y - limits.x) < 1e-30` in `shader.wgsl:52`; reuse persistent uniform buffers instead of recreating per repaint.
  - In `fits.rs:76-99`, detect CD matrix via any of `CD1_1|CD1_2|CD2_1|CD2_2`, check `XTENSION == "IMAGE"` on named HDUs, and guard `plane` multiplication overflow.
  - Sort `Runs::epochs` by `mjd`, fall back to cutout `REF` HDU / cutouts if full `frames/` are absent, guard `NaN` in `Fit::Event`/`follow`/`compass`, and add a "Reset stretch" button for `shared_limits`.
- **Fix flaky debug test (`tests/window.rs:17-68`):** Make `Synthetic::with_size(nx, ny)` configurable so `keys_table_and_whole_frame` uses a 1024x1024 (or 512x512) frame in debug tests (still testing multi-tile mipmaps deterministically in <2 s) while keeping 4088x4088 for `--demo` and `examples/timing.rs`.

**Acceptance criteria (`P1.3`):**
- `cargo test --workspace` passes 100% cleanly in both debug and release builds, including new tests for concurrent `--part` writes, `Store::read` nullable/unsorted keys, `photdata::sky` invalid inputs, and `eventview` LRU eviction of mapped frames.

---

## P1.4 — Automated CI & Offline Regression Suite *(implemented locally; GH Actions triggers disabled for now)*

- Added `scripts/ci.sh` as the single local/CI entry point running:
  1. `cargo clippy --workspace --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord`
  2. `cargo test --workspace` (supports `--release` for fast `eventview` window tests; uses Mesa `lavapipe` headlessly on Linux)
  3. Relative Markdown link verification across `README.md`, `docs/**/*.md`, and `findings/**/*.md`, plus the GCP Spot runner shell suite (`scripts/test_gcp_gaia_run.sh`)
  4. Offline Python parity & unit checks (`validate.py --synthetic`, `photdata_validate.py --synthetic`, `diffphot_validate.py --synthetic`, `ztf_validate.py --synthetic`, `lens_validate.py --fast`, `visuals/test_visuals.py`, `scripts/test_gcp_auto_restart.py`, post-run `test_bright_stars.py`/`test_quiet_dips.py`, and all offline `python/test_*.py` suites with `python/requirements-ci.txt` and `PYTHONSAFEPATH=1` guarding against stale `python/*.so` files, requiring zero ESA/MAST/IRSA network downloads).
- Added `.github/workflows/ci.yml` invoking `./scripts/ci.sh`, with **`push` and `pull_request` triggers commented out for now** (`workflow_dispatch` only) while GitHub Actions minutes are exhausted. Run `./scripts/ci.sh` locally until minutes renew, then uncomment those triggers.
- Cleaned up existing workspace Clippy warnings across all 10 crates.
- Remaining in `P1.4`: add a repository `LICENSE` file (MIT / Apache-2.0).

---

## P1.5 — Python Packaging, FFI Safety & Zero-Copy Arrow Interchange

- **Eliminate all FFI panics:** Validate every shape, finiteness, range, and positivity precondition in `crates/{diffphot,gaiaphot,photdata}-py/src/lib.rs`, converting errors to `PyValueError` instead of panicking.
- **Release the Python GIL & fix thread-pool churn:** Wrap every Rayon/heavy computation in `py.detach(|| ...)` so Python threads stay responsive; replace per-call `ThreadPoolBuilder::new().build()` in `diffphot-py` and `gaiaphot-py` with either a global pool or a cached single-thread fast path (`parallel = false` runs directly on the calling thread!).
- **Modern packaging:** Add `pyproject.toml` (`maturin` build backend, `abi3` wheels) and `.pyi` type stubs so `pip install -e .` replaces manual `cp target/release/lib*.so python/*.so`.
- **Zero-copy Arrow bridge:** Add `pyo3-arrow` / `arro3` support in `photdata-py` and `gaiaphot-py` so `pyarrow.Table` / `polars.DataFrame` / `astropy.table` batches pass to Rust without copying every column through NumPy; also expose `photdata::{Store, matching::matched, coverage}` and `gaiaphot::{ls::Grid, ls::fap_baluev, vet::Limits}` to Python.
- Fix the minor script bugs in `python/{bench,common,vet_check,pixel_check,diffphot_bench,diffphot_recovery,diffphot_residuals,photdata_validate}.py` (macOS `sched_getaffinity`, post-Rayon `fork` deadlock hazard, cold-vs-warm benchmark bias, empty-table crashes).

---

## P1.6 — Workspace Deduplication & Crate Refactoring (After PRs #11 & #12)

- **Root `Cargo.toml`:** Add `[workspace.dependencies]` (unifying `arrow`, `parquet` features, `clap`, `rayon`, `anyhow`, `cdshealpix`, `memmap2`) and `[profile.release]` (`lto = "thin"`, `codegen-units = 1`, optional `mimalloc` workspace-wide). Gate `clap` behind an optional `cli` feature so library/PyO3 consumers do not compile CLI dependencies.
- **Fix `crates/survey/build.rs:17`:** Restrict `cargo:rerun-if-changed` to `.git/HEAD` and the current ref (or `crates/survey/src`) so edits to unrelated crates do not recompile `survey`.
- **Extract telescope-agnostic core crates:**
  - `crates/astro-core` (or `photcore`): `simd`, `bls`, `ls`, `nufft`, `events`, `clip`, `mag`, `sky` (Vincenty, gnomonic, HEALPix), `time` (leap-second table, TCB/TDB/BJD), `fits` (unified mmap + multi-HDU + scaled/compressed reader/writer), and shared `parquet` ZSTD-3 helpers + deterministic PRNG + `median`.
  - Keep `crates/gaiaphot` focused on Gaia DR3/DR4 remote access, CCD search, and Gaia-specific vetting (re-exporting core kernels for backwards compatibility).
- **Split `crates/diffphot/src/pipeline.rs` (1,221 LOC):** Break into `scratch.rs`, `inject.rs`, `roman_pipe.rs`, `ground_pipe.rs`, `phot.rs` (forced photometry + `Floor` + differential throughput), `vet.rs` (`star_like` + `keep_star_shaped` + dipole residual filter), and `export.rs` (Parquet/FITS/cutouts).
