# astro-research

Fast science tools in Rust for high-volume survey data.

* `gaiaphot` downloads chosen Gaia sources and light curves and runs photometry on them. Every
  kernel is checked against astropy.
* `eventview` shows detected events: the images around each one, the photometry rings that were used
  and the light curve. See [Viewing events](#viewing-events).

## Where the data comes from

Gaia DR4 was released on 2 December 2026. It has 2.0 billion sources in `gaia_source`, and G, BP
and RP light curves for its sources in general rather than only for known variables (122 billion
transits, 7 TB).
`gaiaphot` reads the bulk parquet files directly with HTTP range requests, fetching only the pages
that hold the requested stars. It does not use the archive's query service, so it has no job queue.

| Data | Location |
| --- | --- |
| DR4 sources | `https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSource` |
| DR4 light curves | `https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry` |
| DR3 sources | `https://stpubdata.s3.amazonaws.com/gaia/gaia_dr3/public/hats/gaia` |

DR4 `source_id`s are not DR3 `source_id`s. Match the releases with ESA's `dr3_neighbourhood` table.

## Use

```sh
cargo build --release
alias gaiaphot=target/release/gaiaphot

# Stars within half a degree of the Pleiades, brighter than G = 16
gaiaphot cone --ra 56.75 --dec 24.12 --radius 0.5 --gmax 16 --out stars.parquet

# Their light curves, or those of single stars with --source-id 1,2,3
gaiaphot epochs --ids-from stars.parquet --out epochs.parquet

# Clipped magnitudes, variability and best period of each
gaiaphot lightcurves epochs.parquet --out summary.csv

# Dips and brightenings that happen once
gaiaphot events epochs.parquet --gap 4000 --side 6 --out events.csv
```

`cone` takes `--release dr3` for the older catalogue, and `--columns` for any other columns. Times
are barycentric TCB days since JD 2455197.5, as in the archive.

## Viewing events

```sh
cargo run --release -p eventview -- path/to/run      # or several runs, such as one per filter
cargo run --release -p eventview -- --demo           # simulated events, no files needed
```

A run is a directory written by the difference imaging tool, in its format version 1: Parquet tables
of events and light curves, a reference frame, and image cubes around each event. `--demo` uses
4088 x 4088 frames, the size of a Roman detector. To read another format, implement `EventSource` in
`crates/eventview/src/model.rs`.

* The graph shows flux relative to the reference, or the difference flux if the event has none.
* The reference, science and difference images share one view. Drag to pan and scroll to zoom.
* The rings are drawn at the position and radii recorded for that epoch.
* Click a point of the light curve, or a row of its table, to see the images of that epoch.
* Masked pixels are striped. The brightness range stays fixed while stepping through the epochs of
  an event in one filter.

| Key | Action |
| --- | --- |
| Left, Right | Previous or next epoch |
| Up, Down | Previous or next event |
| Space | Play |
| E, F | Fit the event or the whole frame |
| R | Show or hide the rings |

Frames are mapped from disk and drawn in tiles, so only the visible part is read.
`cargo run --release -p eventview --example timing` measures that on your machine. The window
tests need a Vulkan, Metal or DirectX driver; Mesa's software driver is enough.

## Photometry kernels

| Kernel | Same result as |
| --- | --- |
| Flux to Vega magnitude, with error | `astropy.units` magnitudes |
| Sigma-clipped mean, median, standard deviation | `astropy.stats.sigma_clipped_stats` |
| Lomb-Scargle period search and false-alarm probability | `astropy.timeseries.LombScargle` |
| Box least squares transit search | `astropy.timeseries.BoxLeastSquares` |
| One-time dips and brightenings | `astropy.timeseries.BoxLeastSquares`, one box at a time |

Gaia publishes fluxes, not images, so there is no aperture or PSF photometry here yet.

## One-time events

`gaiaphot events` compares every run of 1 to `--max-width` consecutive points with the points around
it, and reports those at least `--threshold` errors away. It assumes no period, so it can find
an object passing in front of a star once, or a short microlensing event. Errors are scaled up to
the scatter a star really shows. The shape is a box, so it says where an event is, not what it is.

`gaiaphot ccd-events` runs the same search on Gaia DR4's per-CCD fluxes, nine 4.4 s exposures per
transit, for all stars brighter than G = 16 in the HEALPix pixels given:

```sh
gaiaphot ccd-events --pixels 1200,1201 --out events.parquet --stars searched.parquet
```

### Pilot on Gaia DR4 per-CCD fluxes

Distant asteroids should leave more one-CCD dips near the ecliptic than far from it. They do not
stand out from glitches (`--max-width 2`, then events of one CCD with `outside_chi2` below 2.5):

| Region | Fluxes searched | Dips | Rate | Brightenings |
| --- | --- | --- | --- | --- |
| Within about 3 degrees of the ecliptic | 120 million | 155,686 | 1.3e-3 | 1.6e-3 |
| More than 30 degrees from it | 210 million | 279,062 | 1.3e-3 | 1.6e-3 |

Real dips are expected in about one flux per billion, so these fluxes alone cannot show them.
The raw samples (`EpochImageGoldenSample`) show why. In 2.8 million fluxes there were 732 dips deeper
than 10%, and in 723 of them the star's own light had not dropped to match. The ones inspected were
cosmic rays that raised the background estimate, so too much was subtracted.

Recovery of fake events put into one CCD of real transits:

| G | 2% dip | 3% dip | 5% dip | 10% dip |
| --- | --- | --- | --- | --- |
| 13 to 14 | 87% | 98% | 99% | 100% |
| 14 to 15 | 18% | 81% | 99% | 100% |
| 15 to 16 | 1% | 13% | 87% | 100% |

## Correctness

`python/validate.py` gives identical arrays to both libraries, for 28,763 DR4 sources, simulated
light curves and real DR4 light curves. Largest differences found:

| Quantity | Largest difference |
| --- | --- |
| Magnitudes against `astropy.units` | 6e-15 mag |
| Magnitudes against those Gaia publishes | 1e-6 mag (float32 rounding) |
| Clipped statistics | 1e-14 mag |
| Lomb-Scargle power (0 to 1), against astropy's exact method | 4e-10 |
| Lomb-Scargle best frequency | none |
| Box least squares, all seven outputs | none, bit for bit |
| One-time events: position, length | none |
| One-time events: signal-to-noise, height | 1.4e-13, relative |

Two things about astropy 8.0.3's `BoxLeastSquares(method="fast")` came up:

* It drops observations that fall in the last, partly filled phase bin, so it can miss a transit
  there. `gaiaphot` reproduces this by default to stay comparable; set `keep_last_bin` to keep them.
* Where no box fits, its outputs other than `power` are uninitialised memory. `gaiaphot` gives NaN.

## Speed

`python/bench.py`, on 4 cores of a 2.3 GHz Xeon with astropy 8.0.3 and numpy 2.6.0. Times are the
best of several runs on identical arrays; the astropy pipeline rows are a single pass.

| Task | astropy call | astropy | gaiaphot, 1 core | gaiaphot, 4 cores |
| --- | --- | --- | --- | --- |
| flux to magnitude + error, 2M sources | units: Quantity.to(u.mag(...)) | 13.6 ms | 4.8 ms (2.8x) | 2.1 ms (6.6x) |
| flux to magnitude + error, 2M sources | plain numpy, no astropy | 5.9 ms | 4.8 ms (1.2x) | 2.1 ms (2.9x) |
| sigma-clipped stats, 20k light curves x 60 | sigma_clipped_stats(axis=1) | 59.9 ms | 21.3 ms (2.8x) | 5.3 ms (11x) |
| Lomb-Scargle, 60 epochs x 99k frequencies | LombScargle, fast (default) | 250.4 ms | 3.2 ms (79x) | 1.0 ms (263x) |
| Lomb-Scargle, 60 epochs x 99k frequencies | LombScargle, fast, algorithm='fasper' | 39.1 ms | 3.2 ms (12x) | 1.0 ms (41x) |
| Lomb-Scargle, 300 epochs x 99k frequencies | LombScargle, fast (default) | 259.9 ms | 4.7 ms (56x) | 1.7 ms (155x) |
| Lomb-Scargle, 300 epochs x 99k frequencies | LombScargle, fast, algorithm='fasper' | 47.5 ms | 4.7 ms (10x) | 1.7 ms (28x) |
| Lomb-Scargle, 1000 epochs x 99k frequencies | LombScargle, fast (default) | 250.1 ms | 4.9 ms (51x) | 1.8 ms (138x) |
| Lomb-Scargle, 1000 epochs x 99k frequencies | LombScargle, fast, algorithm='fasper' | 46.8 ms | 4.9 ms (9.5x) | 1.8 ms (26x) |
| Lomb-Scargle, 5000 epochs x 99k frequencies | LombScargle, fast (default) | 288.0 ms | 6.5 ms (44x) | 2.4 ms (119x) |
| Lomb-Scargle, 5000 epochs x 99k frequencies | LombScargle, fast, algorithm='fasper' | 48.1 ms | 6.5 ms (7.4x) | 2.4 ms (20x) |
| BLS, 60 epochs x 5k periods (sparse, Gaia-like) | BoxLeastSquares, fast (default) | 49.1 ms | 13.7 ms (3.6x) | 2.7 ms (18x) |
| BLS, 5000 epochs x 5k periods (dense, Roman-like) | BoxLeastSquares, fast (default) | 158.5 ms | 152.3 ms (1.0x) | 40.2 ms (3.9x) |
| one-time events, 400 light curves x 1000 | BoxLeastSquares, one long period | 35.4 ms | 15.4 ms (2.3x) | 4.4 ms (8.0x) |
| full summary of 200 light curves (synthetic) | astropy in 4 processes | 16.8 s | – | 155.2 ms (108x) |
| full summary of 200 light curves (Gaia DR4) | astropy in 4 processes | 14.3 s | – | 132.8 ms (108x) |

`fasper` is astropy's faster, less accurate option; its default is the more accurate one. The full
summary uses the default, so against `fasper` its gain would be several times smaller.

The gain depends on the job. It is largest for period searches, which dominate the cost of a light
curve survey. A plain flux conversion is about as fast as bare numpy on one core, and a dense transit
search on one core only matches astropy, whose own kernel is already C.

## Checking it yourself

```sh
python -m venv .venv && . .venv/bin/activate && pip install astropy scipy pyarrow
cargo build --release && cp target/release/libgaiaphot.so python/gaiaphot.so
python python/validate.py stars.parquet --epochs epochs.parquet
python python/bench.py --catalog stars.parquet --epochs epochs.parquet
```

On macOS the library is `libgaiaphot.dylib`; copy it to the same `python/gaiaphot.so`.
