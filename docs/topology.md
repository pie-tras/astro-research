# Repository topology

A Cargo workspace of Rust crates, plus Python scripts that compare them with astropy. Python is only
needed for checking and benchmarks.

## Contents

| Path | What it is |
| --- | --- |
| `crates/gaiaphot` | Library and command-line tool: Gaia downloads and light curve kernels |
| `crates/gaiaphot-py` | Python bindings to `gaiaphot`, used by the scripts in `python/` |
| `crates/diffphot` | Library and command-line tool: Roman and ZTF downloads, difference images, photometry, events |
| `crates/diffphot-py` | Python bindings to `diffphot`, for checking |
| `crates/photdata` | Library and command-line tool: the [tables shared by all telescopes](photometry-format.md), converters, coverage and star matching |
| `crates/correlate` | Library and command-line tool: [links events](correlation.md) that one object caused |
| `crates/followup` | Library and command-line tool: [Hubble and JWST measurements](followup.md) from the archive's catalogues |
| `crates/photdata-py` | Python bindings to `photdata`, for checking |
| `crates/survey` | Run manager: takes all of Gaia DR4 through every step, and can stop and restart. See [run-manager.md](run-manager.md) |
| `crates/changes` | Searches all of Gaia DR4 for [changing eclipses, vanished stars and lasting changes](changes.md), apart from `survey` |
| `crates/eventview` | Desktop viewer (wgpu, egui) for events, photometry rings, multi-band curves and human vetting labels |
| `survey`, `setup-python`, `python/requirements.txt`, `python/requirements-ci.txt` | Top-level `./survey` wrapper; `.venv` setup and full / CI dependency lists |
| `scripts/` | Local/CI runner (`ci.sh`), GCP Spot Gaia DR4 runner (`gcp_gaia_run.sh`, `gcp_progress.py`, `gcp_auto_restart.yaml`, `share_gaia.sh`), and their tests (`test_gcp_gaia_run.sh`, `test_gcp_auto_restart.py`) |
| `python/validate.py`, `bench.py`, `common.py` | Compares every `gaiaphot` kernel with astropy and times them; `common.py` holds shared inputs/helpers for both |
| `python/lens_validate.py`, `lens_known.py`, `lens_bench.py`, `diffphot_lenses.py` | Check, benchmark and run the [microlensing fit](microlensing.md) |
| `python/ztf_validate.py`, `ztf_stars.py`, `ztf_dips.py` | Checks and times the ZTF reader; fetches single stars; tests whether Gaia dips repeat in [ZTF](ztf.md) |
| `python/photdata_validate.py` | Compares `photdata` with astropy and times both |
| `python/collapse_reach.py`, `collapse_pilot.py`, `collapse_signals.py`, `collapse_scalar.py`, `research_collapse_transfer_toy.py` and tests | Estimate [gravitational-wave reach](naked-singularities.md) and test LIGO / toy collapse-transfer checks |
| `python/collapse_bursts.py`, `collapse_glitches.py` and `test_collapse_bursts.py` | Compare [LIGO's unexplained bursts](collapse-bursts.md) and known glitches with collapse shapes and ordinary events |
| `python/quiet_dips.py`, `quiet_dips_check.py`, `bright_stars.py`, `event_lists.py` and tests | Gaia run post-processing for [quiet dips](rare-events.md#3-shallow-or-short-dips) and bright-star lists |
| `python/vet_check.py`, `pixel_check.py`, `diffphot_residuals.py` | Tests of the [event filter](event-filter.md) and difference-image residuals |
| `python/roman_movers.py`, `roman_completeness.py`, `precovery.py`, `decam_relay.py`, `test_precovery.py` | Wide-field Roman [slow-mover linking](slow-movers.md) and multi-year DECam [orbit precovery](precovery.md) |
| `python/two_telescopes.py`, `observers.py`, `rome_tables.py` | Two-site [microlensing parallax](two-telescopes.md) and observatory ephemeris tables |
| `python/vim_calibrate.py`, `research_archive_*.py`, `research_geometry_gates.py`, `research_seeded_periods.py`, `research_vast_*.py`, `research_moment_closure.py` and tests | Bounded cross-survey ([V1a–V5](cross-survey-hypotheses.md)) and radio ([R0a–R1b](radio-telescope-opportunities.md)) pilot scripts |
| `python/visuals/` | Makes [every picture of a finding](visuals.md) from one JSON spec |
| `python/diffphot_validate.py`, `diffphot_bench.py`, `diffphot_recovery.py` | Parity checks, benchmarks, and artificial-star recovery for `diffphot` |
| `python/diffphot_real_stars.py` | Makes stars brighter with the light of real Roman stars and checks how much of it is measured |
| `python/roman_wfi06_wfi08/` | Direct Nov 17 L2 GWCS scanner, synthetic FFP recovery & attenuation benchmark, brightening diagnostics, joint two-visit EB period fitter, and third-visit measurements ([report](roman-lmc-wfi06-wfi08-brightenings.md)) |

### `gaiaphot`

| Module | Role |
| --- | --- |
| `remote.rs` | Reads chosen columns and pages of a remote Parquet file with HTTP range requests; retries |
| `catalog.rs` | Finds the Gaia files for a cone or a list of `source_id`s, and filters the rows |
| `lightcurve.rs` | Runs the kernels over many light curves in parallel |
| `mag.rs`, `clip.rs` | Flux to magnitude; sigma clipping |
| `ls.rs`, `nufft.rs`, `ls_gpu.rs` | Lomb-Scargle by direct sums, non-uniform FFT, or batched `wgpu` compute shader (`ls.wgsl`, feature `gpu`) |
| `bls.rs`, `ffa.rs` | Box least squares and Fast Folding Algorithm (regular/gapped cadences). Reachable from Rust and Python, not from the CLI |
| `events.rs`, `ccd.rs`, `vet.rs` | One-time dips/brightenings, Gaia per-CCD search, and the filter for false events |
| `lens.rs`, `lens_events.rs` | Fits microlensing vs flares, vets section-wide/neighbor/baseline artifacts, and writes lens events to the common store |
| `simd.rs` | Vectorised sine, exponential and logarithm |

### `diffphot`

| Module | Role |
| --- | --- |
| `fetch.rs` | Downloads Roman images from the public bucket and ZTF images from IRSA |
| `asdf.rs`, `fits.rs`, `frame.rs`, `wcs.rs`, `time.rs` | Reading images, sky positions and barycentric times |
| `align.rs`, `phase.rs` | Per-exposure 6-parameter affine star-offset alignment; Roman dither-phase reference model |
| `kernel.rs`, `resample.rs`, `linalg.rs` | ZTF: align the images and match their blur |
| `detect.rs`, `events.rs` | Find changes, group them and link moving objects |
| `aperture.rs`, `psf.rs`, `clip.rs` | Circular aperture photometry and spatially varying Anderson–King empirical ePSF / crowded forced fitting |
| `pipeline.rs`, `streaming.rs`, `follow.rs`, `output.rs` | Full-stack `run`, two-stage streaming `build-ref`/`subtract`, incremental `follow`/`join`, and output writers |

### `photdata`

| Module | Role |
| --- | --- |
| `schema.rs`, `store.rs`, `column.rs` | The tables, their checks, and reading and writing files |
| `id.rs`, `time.rs`, `sky.rs` | Identifiers, time scales, HEALPix cells and outlines |
| `gaia.rs`, `diffphot.rs` | Converters. Gaia's works on batches, so that files can be streamed |
| `ztf.rs` | Converter for [ZTF's light curve files](ztf.md) |
| `matching.rs` | The same star in two catalogues |
| `coverage.rs` | Which exposures looked at a place |

### `correlate`

| Module | Role |
| --- | --- |
| `orbit.rs` | Orbits, light time and positions on the sky |
| `observer.rs`, `observers.csv` | Built-in observatory barycentric position table (Gaia, ROME, UKIRT, OGLE, MOA, KMTNet, ZTF, 2014–2025) |
| `link.rs`, `track.rs`, `lens.rs` | Unknown orbits; dips along a known track; one lens from two places |
| `tables.rs` | Reads events, writes `links` and `link_members` |
| `sim.rs`, `rng.rs` | Simulated Roman seasons for tests, examples and the viewer's demo |

### `followup`

| Module | Role |
| --- | --- |
| `bucket.rs`, `ecsv.rs` | Lists the public bucket; reads the archive's text tables |
| `hubble.rs` | Index of visits; joins the catalogues of visits into light curves |
| `jwst.rs` | Light curves of time series |

### `survey`

| Module | Role |
| --- | --- |
| `run.rs`, `steps.rs` | Section-by-section Gaia DR4 pipeline (`lightcurves`, `events`, `vet`, synthetic injection self-checks) |
| `config.rs`, `default.toml`, `machine.rs` | Run configuration, hardware sizing and download probes |
| `manifest.rs`, `store.rs`, `tables.rs` | Section manifests, local atomic staging, and common-store table writers |
| `combine.rs`, `export.rs`, `progress.rs`, `status.rs`, `words.rs` | Multi-share merging, export bundles, progress/status reporting and human-readable run checks |

### `changes`

| Module | Role |
| --- | --- |
| `run.rs`, `tables.rs` | Streams Gaia DR4 sections (`eclipses`, `vanished`, `levels`) into compact result tables |
| `eclipses.rs`, `vanished.rs`, `levels.rs`, `check.rs` | Stopped-eclipse, vanished-star, and lasting-level-change detectors plus injection self-checks |

### `eventview`

| Module | Role |
| --- | --- |
| `model.rs` | The `EventSource` trait. A new file format only has to implement this |
| `run.rs`, `fits.rs` | `EventSource` for `diffphot` run directories; FITS reading |
| `synthetic.rs` | `EventSource` for the simulated events of `--demo` |
| `links.rs`, `link_view.rs`, `stored.rs`, `link_demo.rs` | Common-store browsing, multi-band TDB curves, and linked events (live and demo) |
| `labels.rs` | Append-only `labels.jsonl` human vetting verdicts and notes |
| `app.rs`, `panels.rs`, `curve.rs`, `view.rs`, `theme.rs` | Window, image panels, graph and table |
| `frames.rs`, `gpu.rs`, `image.rs`, `shader.wgsl` | Tiled image loading and drawing |

## How data moves between the parts

```mermaid
flowchart LR
  gaia[Gaia DR4 bulk Parquet] -->|cone, epochs| gp[gaiaphot]
  gaia -->|streaming sections| sv[survey]
  gaia -->|streaming sections| ch[changes]
  img[Roman and ZTF images] -->|fetch, run, subtract, follow| dp[diffphot]
  dp -->|flux.parquet| gp
  dp -->|run directory| ev[eventview]
  gp -->|import-gaia / lens-events| ct[Common tables, photdata]
  sv -->|events, measurements, stars| ct
  dp -->|import-diffphot| ct
  ct -->|measurements| gp
  hj[Hubble and JWST catalogues] -->|followup| ct
  ct --> co[correlate] --> ct
  ct -->|events, curves, links| ev
  gp --> sum[Summary / events tables, Parquet or CSV]
```

* `diffphot`, `survey`, and `changes` all depend on `gaiaphot` (for downloads and/or kernels). `gaiaphot` (`lens-events`), `survey`, `followup`, `correlate`, and `eventview` depend on `photdata`; `eventview` also uses `correlate` for linked-event orbits. For `diffphot` runs, `eventview` reads files on disk, refusing any run whose `format_version` is not `1`.
* `gaiaphot lens-events` and `survey` write directly into the `photdata` common store, which `eventview --store` and `correlate` read. Standalone `gaiaphot` CLI outputs (`lightcurves`, `events`, `microlens`, `ccd-events`) and `changes` outputs write their own Parquet/CSV tables for scripts and downstream analysis.
* Git ignores `data/`, `target/`, `.venv/` and `python/*.so`. Keep downloads in `data/`.
* Local CI runs via `scripts/ci.sh` (Clippy, all workspace tests, relative link checks across `README.md`, `docs/**/*.md` and `findings/**/*.md`, GCP runner shell tests, and offline Python parity + unit suites). `.github/workflows/ci.yml` runs the same script but currently has automatic `push`/`pull_request` triggers disabled while GitHub Actions minutes are exhausted (manual `workflow_dispatch` only). The repository has no licence file yet.
