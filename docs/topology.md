# Repository topology

A Cargo workspace of Rust crates, plus Python scripts that compare them with astropy. Python is only
needed for checking and benchmarks.

## On main

| Path | What it is |
| --- | --- |
| `crates/gaiaphot` | Library and command-line tool: Gaia downloads and light curve kernels |
| `crates/gaiaphot-py` | Python bindings to `gaiaphot`, used by the scripts in `python/` |
| `crates/eventview` | Desktop viewer (wgpu, egui) for events, photometry rings and light curves |
| `python/validate.py` | Compares every kernel with astropy; exits non-zero on a mismatch |
| `python/bench.py` | Times every kernel against astropy |
| `python/vet_check.py`, `pixel_check.py`, `diffphot_residuals.py` | Tests of the [event filter](event-filter.md) |
| `python/common.py` | Inputs shared by the two scripts |

### `gaiaphot`

| Module | Role |
| --- | --- |
| `remote.rs` | Reads chosen columns and pages of a remote Parquet file with HTTP range requests; retries |
| `catalog.rs` | Finds the Gaia files for a cone or a list of `source_id`s, and filters the rows |
| `lightcurve.rs` | Runs the kernels over many light curves in parallel |
| `mag.rs`, `clip.rs` | Flux to magnitude; sigma clipping |
| `ls.rs`, `nufft.rs` | Lomb-Scargle by direct sums or a non-uniform FFT |
| `bls.rs` | Box least squares. Reachable from Rust and Python, not from the command line |
| `events.rs`, `vet.rs` | One-time events, and the filter for false ones |
| `simd.rs` | Vectorised sine, exponential and logarithm |

### `eventview`

| Module | Role |
| --- | --- |
| `model.rs` | The `EventSource` trait. A new file format only has to implement this |
| `run.rs`, `fits.rs` | `EventSource` for `diffphot` run directories; FITS reading |
| `synthetic.rs` | `EventSource` for the simulated events of `--demo` |
| `app.rs`, `panels.rs`, `curve.rs`, `view.rs`, `theme.rs` | Window, image panels, graph and table |
| `frames.rs`, `gpu.rs`, `image.rs`, `shader.wgsl` | Tiled image loading and drawing |

## In review

| Work | Adds |
| --- | --- |
| [PR 3](https://github.com/pie-tras/astro-research/pull/3) | `eventview`: one brightness scale for reference and science images |
| [PR 4](https://github.com/pie-tras/astro-research/pull/4) | `gaiaphot`: `events.rs` and `ccd.rs`, a search for one-time dips and brightenings |
| [PR 5](https://github.com/pie-tras/astro-research/pull/5) | `crates/diffphot` and `crates/diffphot-py`: Roman and ZTF difference images; `docs/diffphot-format.md`, the run format |

## How data moves between the parts

```mermaid
flowchart LR
  gaia[Gaia DR4 bulk Parquet] -->|cone, epochs| gp[gaiaphot]
  img[Roman and ZTF images] -->|fetch, run| dp[diffphot, in review]
  dp -->|flux.parquet| gp
  dp -->|run directory| ev[eventview]
  gp --> sum[Summary table, Parquet or CSV]
```

* `eventview` does not depend on the other crates. It reads files, so the format is the contract
  between them. It refuses a run whose `format_version` is not `1`.
* `gaiaphot` results do not reach the viewer yet. Its searches write tables that nothing else reads.
* Git ignores `data/`, `target/`, `.venv/` and `python/*.so`. Keep downloads in `data/`.
* The repository has no continuous integration and no licence file.
