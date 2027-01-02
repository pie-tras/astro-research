# Usage

Needs a recent stable Rust toolchain (edition 2024). 
```sh
cargo build --release
alias gaiaphot=target/release/gaiaphot
mkdir -p data
```

## 1. Get stars and light curves

```sh
gaiaphot cone --ra 56.75 --dec 24.12 --radius 0.5 --gmax 16 --out data/stars.parquet
gaiaphot epochs --ids-from data/stars.parquet --out data/epochs.parquet
```

This example downloads 734 stars in 2.5 s and their 35,904 transits in 3.5 s, 48 MB in all.

* The output extension picks the format: `.parquet` or `.csv`.
* `--columns` replaces the default columns. `cone --release dr3` reads the older catalogue.
* `epochs --source-id 1,2,3` takes single stars. DR3 identifiers do not work for DR4 light curves.
* Both commands hold the whole result in memory. Use them for fields, not for the full sky.

For a large region it is quicker to download whole files, listed in
`https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/_data_file_sizes.txt`.
`gaiaphot lightcurves` reads them as they are.

## 2. Search the light curves

```sh
gaiaphot lightcurves data/epochs.parquet --out data/summary.csv
```

| Option | Default | Meaning |
| --- | --- | --- |
| `--band` | `g` | `g`, `bp` or `rp` |
| `--fmax` | 10 | Highest frequency tried, cycles per day. `0` skips the period search |
| `--samples-per-peak` | 5 | Fineness of the frequency grid |
| `--zero-point` | Gaia DR4 | Magnitude zero point. `0` for relative fluxes |
| `--gpu` | `auto` | When built with `--features gpu` (enabled by default in `survey`): `auto`, `on`, or `off` |

One row per source comes out:

| Column | Meaning |
| --- | --- |
| `n`, `n_clipped` | Usable points, and those left after clipping |
| `mean_mag`, `mean_mag_error` | Weighted mean |
| `clipped_mean`, `clipped_median`, `clipped_std` | After 3-sigma clipping |
| `chi2_red` | Scatter relative to the errors. Far above 1 suggests variability |
| `best_frequency`, `best_period` | Strongest Lomb-Scargle peak, cycles per day and days |
| `ls_power`, `ls_fap` | Its power, and its false-alarm probability for one star |

`--fmax 0` is the quick first look: 184,000 light curves take under a second, against 55 s with the
period search. Read [science.md](science.md#period-search) before trusting `ls_fap`.

### Your own light curves

`lightcurves` accepts any Parquet file with `source_id`, `g_obs_time` (days), `g_flux` and
`g_flux_error`, where the rows of one source are next to each other. Fluxes must be positive.

### Transit search

Box least squares (`gaiaphot::bls`, Python `gaiaphot.box_least_squares`) handles arbitrary cadences, and the
Fast Folding Algorithm (`gaiaphot::ffa`, Python `gaiaphot.fast_fold`) searches regularly sampled (possibly
gapped) light curves such as Roman and TESS much faster. `python/validate.py` shows a `box_least_squares` call (`gaiaphot::ffa` is covered by Rust unit tests and was used in the Roman LMC blind period searches in [roman-lmc-search.md](roman-lmc-search.md)). Neither has a CLI
command yet.

## 3. View events

```sh
cargo run --release -p eventview -- --demo                   # simulated events
cargo run --release -p eventview -- path/to/run              # one or more run directories
cargo run --release -p eventview -- --store path/to/store    # common photometry tables (all bands & events)
cargo run --release -p eventview -- --store path/to/store --include-rejected --limit 50000 --labels verdicts.jsonl
```

Human vetting verdicts are assigned with `1`–`6` (`real`, `artifact`, `variable`, `flare`, `lens`, `mover`), cleared with `0`, undone with `Ctrl+Z`, and navigated with `U` (next unlabeled). Verdicts and notes append immediately to `labels.jsonl` in the store or each run directory (or `--labels PATH`). Other keys and controls are in the [main README](../README.md#viewing-events).

## 4. Images and one-time events

```sh
alias diffphot=target/release/diffphot
alias eventview=target/release/eventview

diffphot fetch-roman --program 1018 --prefix r0101802001001 --every 5 --out data/lmc
diffphot run --dataset "Roman LMC" --out data/runs/lmc data/lmc/*.asdf
gaiaphot lightcurves data/runs/lmc/flux.parquet --zero-point 0 --fmax 12 --out data/lmc.csv
eventview data/runs/lmc

gaiaphot events data/epochs.parquet --gap 4000 --side 6 --out data/events.csv
```

The first command downloads 130 images, 14 GB. Add `--limit 24` for a small trial. Options, ZTF and the
per-CCD search (`gaiaphot ccd-events`) are in the [main README](../README.md#difference-images); for ZTF DR24 light-curve downloads (`gaiaphot ztf`) see [ztf.md](ztf.md), and for whole-Gaia stopped eclipses, vanished stars and level shifts (`changes`) see [changes.md](changes.md).

`diffphot run` measures at most 50,000 stars and saves at most 500 stationary events by default. Raise
`--max-stars` and `--max-events` for crowded fields.

To follow one Roman field while its images appear, run this again and again, for example every hour:

```sh
diffphot follow --program 1054 --detector wfi05 --near 268.036,-29.701 --ref-images 35 --out data/follow/wfi05
diffphot join data/follow/wfi05                            # one set of light curves of everything so far
gaiaphot microlens data/follow/wfi05/flux.parquet --only-events --out lenses.parquet
```

It builds the reference from the first `--ref-images` images that point the same way, then measures new ones in batches and deletes them. Only the
images of one batch are on disk, 5 GB with the default of 50, and at first those of the reference, 13 GB for 120. It can be
stopped at any time. `--near` is the middle of the detector; when no image is near, the command names the closest field. Each
`batches/` directory is a run that `eventview` opens. Events are searched for in each batch alone, so a slow one has to be found
in the joined light curves. Do not run two at once on the same `--out`.

For long Roman seasons (hundreds to thousands of exposures), use the two-stage streaming pipeline instead of
`diffphot run` to avoid full-stack scratch disk and keep memory bounded:

```sh
diffphot build-ref --out data/models/lmc-wfi01-f146 --max-ref-images 200 data/lmc/*.asdf
diffphot subtract --ref-model data/models/lmc-wfi01-f146 --dataset "Roman LMC" --out data/runs/lmc data/lmc/*.asdf
```

`build-ref` fits the dither-phase polynomial from a stratified subset of exposures (covering dither phase and time)
and persists the coefficient cube and star catalogue (unbounded by default). `subtract` streams all exposures in
bounded parallel batches (`--batch-size`) with zero full-frame scratch, refits pixels crossed by detected moving
objects without those exposures before forced photometry and cutouts, and writes the same
[format version 1](diffphot-format.md) run directory (`--out` must differ from `--ref-model`). Both commands keep
temporary scratch inside `--out` by default (override with `--work`), and `subtract` saves at most 500 stationary
events by default (pass `--max-events 0` for unlimited; moving objects are always kept).

In crowded fields, add `--phot psf` to both commands. It fits the shape of a star, which `build-ref` measures, to each star and its
neighbors together instead of summing a circle. That keeps nearly all measurements with bad pixels and separates close stars,
[at about 3 times the run time](roman-bulge.md#fitting-the-shape-of-the-stars). Use the same mode in both, because the fluxes of isolated stars
are about 6% higher than in a circle. The light curves of events, and `diffphot follow`, still use circles.

## Common tables

`photdata` turns each telescope's output into the [tables shared by all](photometry-format.md), in the directory given by
`--store` (default `data/store`). A section is a name you choose for the piece of data. Importing it again replaces it.

```sh
alias photdata=target/release/photdata
gaiaphot cone --ra 80.42 --dec -69.46 --radius 0.1 --out data/lmc-gaia.parquet --columns \
  source_id,ra,dec,ref_epoch,ra_error,dec_error,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,phot_g_mean_flux,phot_g_mean_flux_error
photdata import-gaia --section lmc --sources data/lmc-gaia.parquet     # and --epochs for light curves
photdata import-diffphot data/runs/lmc --dataset roman_1018 --section wfi01-f146
photdata match --dataset roman_1018                       # the same stars in Gaia and Roman
photdata import-ztf data/ztf/*.parquet                    # ZTF light curves, see ztf.md
photdata coverage --ra 80.42 --dec -69.46                 # every exposure that looked there
photdata check                                            # all files follow the layout
gaiaphot lightcurves data/store/measurements/roman_1018/wfi01-f146.parquet --band F146 --out data/lmc.csv
gaiaphot lens-events --store data/store --dataset roman_1018 --bands F146  # fit & vet lenses into events/
```

`gaiaphot lightcurves` and `gaiaphot events` read `measurements` files directly. Magnitudes are then AB.
`gaiaphot lens-events` fits and vets every star in a store dataset and writes `events/` rows for `correlate lenses` and `eventview --store` ([microlensing.md](microlensing.md#events-in-the-common-store)).
For runs made before 29 December 2026, `coverage` uses cells around the measured stars, because the image outlines were not saved.

## Link events

See [correlation.md](correlation.md).

## Hubble and JWST follow-up

See [followup.md](followup.md).

## Check and time it

Run the full local CI suite (Clippy, all workspace tests, doc/findings link check, GCP runner shell tests, and offline Python parity + unit suites when `.venv` is set up):

```sh
./scripts/ci.sh                 # Rust + shell tests + offline Python suites if .venv is installed
./scripts/ci.sh --release       # faster Rust test run (recommended for eventview window tests)
./scripts/ci.sh --rust-only     # Clippy + workspace tests + doc/findings links + shell tests
```

> **Note on GitHub Actions:** `.github/workflows/ci.yml` runs the exact same `./scripts/ci.sh` checks, but automatic `push`/`pull_request` triggers are currently disabled because GitHub Actions minutes are exhausted (only manual `workflow_dispatch` is enabled). Run `./scripts/ci.sh` locally until minutes renew, then uncomment `push` and `pull_request` in `.github/workflows/ci.yml`.

To set up the Python validation environment and run full or real-data checks and benchmarks:

```sh
./setup-python && . .venv/bin/activate   # packages, and the Rust libraries the scripts import
./scripts/ci.sh --python-only   # builds PyO3 libs and runs offline parity (gaiaphot, photdata, diffphot, ztf, lens) and unit suites

# Real-data validation and benchmarks (requires downloaded Gaia / Roman / ZTF files)
python python/validate.py data/stars.parquet --epochs data/epochs.parquet    # about a minute
python python/bench.py --catalog data/stars.parquet --epochs data/epochs.parquet
```
