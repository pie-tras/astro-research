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
| `crates/eventview` | Desktop viewer (wgpu, egui) for events, photometry rings and light curves |
| `setup-python`, `python/requirements.txt` | Make the `.venv` that every script here runs in |
| `python/validate.py` | Compares every kernel with astropy; exits non-zero on a mismatch |
| `python/bench.py` | Times every kernel against astropy |
| `python/lens_validate.py`, `lens_known.py`, `lens_bench.py` | Check and time the [microlensing fit](microlensing.md) |
| `python/ztf_validate.py`, `python/ztf_stars.py`, `python/ztf_dips.py` | Checks and times the ZTF reader; fetches single stars; tests whether Gaia dips repeat in [ZTF](ztf.md) |
| `python/photdata_validate.py` | Compares `photdata` with astropy and times both |
| `python/collapse_reach.py`, `collapse_pilot.py`, `collapse_signals.py`, `collapse_scalar.py` and their tests | Estimate [how far gravitational waves from a collapse](naked-singularities.md) could be seen; test a search for them in LIGO data |
| `python/collapse_bursts.py`, `collapse_glitches.py` and their test | Compare [LIGO's unexplained bursts](collapse-bursts.md), and its known glitches, with the collapse shapes and ordinary events |
| `python/quiet_dips.py`, `quiet_dips_check.py` | Find [single dips of quiet stars](rare-events.md#3-shallow-or-short-dips) in the results of a run, and test that |
| `python/vet_check.py`, `pixel_check.py`, `diffphot_residuals.py` | Tests of the [event filter](event-filter.md) |
| `python/precovery.py`, `decam_relay.py`, `test_precovery.py` | Find a mover in [years of older images](precovery.md); copy those images; test both |
| `python/visuals/` | Makes [every picture of a finding](visuals.md) from one description of it |
| `python/common.py` | Inputs shared by the two scripts |
| `python/diffphot_validate.py`, `diffphot_bench.py` | The same two jobs for `diffphot` |
| `python/diffphot_recovery.py` | Adds artificial stars and counts how many come back |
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
| `bls.rs` | Box least squares. Reachable from Rust and Python, not from the command line |
| `events.rs`, `ccd.rs` | Search for one-time dips and brightenings; the same on Gaia's per-CCD fluxes |
| `events.rs`, `vet.rs` | One-time events, and the filter for false ones |
| `lens.rs` | Fits microlensing and flares, and says which describes a star better |
| `lens_events.rs` | Runs that fit on a dataset in the common store, and writes its events |
| `simd.rs` | Vectorised sine, exponential and logarithm |

### `diffphot`

| Module | Role |
| --- | --- |
| `fetch.rs` | Downloads Roman images from the public bucket and ZTF images from IRSA |
| `asdf.rs`, `fits.rs`, `frame.rs`, `wcs.rs`, `time.rs` | Reading images, sky positions and barycentric times |
| `phase.rs` | Roman reference: brightness of each pixel against the sub-pixel shift |
| `kernel.rs`, `resample.rs`, `linalg.rs` | ZTF: align the images and match their blur |
| `detect.rs`, `events.rs` | Find changes, group them and link moving objects |
| `aperture.rs`, `clip.rs` | Photometry in rings |
| `pipeline.rs`, `output.rs` | The whole run, and its files |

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
| `link.rs`, `track.rs`, `lens.rs` | Unknown orbits; dips along a known track; one lens from two places |
| `tables.rs` | Reads events, writes `links` and `link_members` |
| `sim.rs`, `rng.rs` | Simulated Roman seasons for tests, examples and the viewer's demo |

### `followup`

| Module | Role |
| --- | --- |
| `bucket.rs`, `ecsv.rs` | Lists the public bucket; reads the archive's text tables |
| `hubble.rs` | Index of visits; joins the catalogues of visits into light curves |
| `jwst.rs` | Light curves of time series |

### `eventview`

| Module | Role |
| --- | --- |
| `model.rs` | The `EventSource` trait. A new file format only has to implement this |
| `run.rs`, `fits.rs` | `EventSource` for `diffphot` run directories; FITS reading |
| `synthetic.rs` | `EventSource` for the simulated events of `--demo` |
| `links.rs`, `link_view.rs`, `stored.rs`, `link_demo.rs` | Linked events: the model, the page, reading a store, simulated links |
| `app.rs`, `panels.rs`, `curve.rs`, `view.rs`, `theme.rs` | Window, image panels, graph and table |
| `frames.rs`, `gpu.rs`, `image.rs`, `shader.wgsl` | Tiled image loading and drawing |

## How data moves between the parts

```mermaid
flowchart LR
  gaia[Gaia DR4 bulk Parquet] -->|cone, epochs| gp[gaiaphot]
  img[Roman and ZTF images] -->|fetch, run| dp[diffphot]
  dp -->|flux.parquet| gp
  dp -->|run directory| ev[eventview]
  gp -->|import-gaia| ct[Common tables, photdata]
  dp -->|import-diffphot| ct
  ct -->|measurements| gp
  hj[Hubble and JWST catalogues] -->|followup| ct
  ct --> co[correlate] --> ct
  ct -->|links| ev
  gp --> sum[Summary table, Parquet or CSV]
```

* `diffphot` uses `gaiaphot` for downloads. `gaiaphot` uses `photdata` to save lens events. `eventview` uses `photdata` and `correlate` for linked events. For runs it reads files, so the format is the contract
  between them. It refuses a run whose `format_version` is not `1`.
* `gaiaphot` results do not reach the viewer yet. Its searches write tables that nothing else reads.
* Git ignores `data/`, `target/`, `.venv/` and `python/*.so`. Keep downloads in `data/`.
* Local CI runs via `scripts/ci.sh` (Clippy, all workspace tests, doc link checks and offline Python/astropy parity). `.github/workflows/ci.yml` runs the same script but currently has automatic `push`/`pull_request` triggers disabled while GitHub Actions minutes are exhausted (manual `workflow_dispatch` only). The repository has no licence file yet.
