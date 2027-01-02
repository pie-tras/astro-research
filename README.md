# astro-research

Fast science tools in Rust for high-volume survey data.

* `gaiaphot` downloads chosen Gaia sources and light curves and runs photometry on them. Every
  kernel is checked against astropy.
* `diffphot` subtracts repeated images from the Roman Space Telescope or ZTF, finds what changed and
  measures light curves that `gaiaphot` can read. See [Difference images](#difference-images).
* `photdata` holds the tables shared by all telescopes, converts Gaia, [ZTF](docs/ztf.md) and `diffphot` output to them, and finds the
  same star in both. See [Common tables](#common-tables-and-star-matching).
* `correlate` links events that one object caused: slow movers, dips along an orbit, and one lens seen from two
  places. See [Linking events](docs/correlation.md).
* `followup` looks up what Hubble and JWST measured at a place or an event. See
  [Hubble and JWST follow-up](docs/followup.md).
* `eventview` shows detected events: the images around each one, the photometry rings that were used
  and the light curve. See [Viewing events](#viewing-events).
* `survey` runs Gaia DR4 section-by-section with checkpoints, self-checks and Spot VM resume. See [docs/run-manager.md](docs/run-manager.md).
* `changes` searches all of Gaia DR4 for vanished stars, stopped eclipses and lasting level changes. See [docs/changes.md](docs/changes.md).

**What we found:** [the findings, with images and maps](https://pie-tras.github.io/astro-research/findings/visuals/), and [every candidate, ranked](findings/README.md).

**To help compute:** `./survey test` sets everything up and searches 1% of the Gaia sky. See
[docs/run-manager.md](docs/run-manager.md).

**To use the Python scripts:** `./setup-python` once, then `. .venv/bin/activate`.

Layout, usage, architecture, plans and methods are described in [docs/](docs/README.md).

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

# Microlensing or a stellar flare?
gaiaphot microlens epochs.parquet --only-events --out lenses.csv
```

`cone` takes `--release dr3` for the older catalogue, and `--columns` for any other columns. Times
are barycentric TCB days since JD 2455197.5, as in the archive.

## Viewing events

```sh
cargo run --release -p eventview -- path/to/run              # or several runs, such as one per filter
cargo run --release -p eventview -- --store path/to/store    # common photometry tables (multi-band curves & links)
cargo run --release -p eventview -- --demo                   # simulated events, no files needed
```

A run is a directory written by `diffphot run`, in its [format](docs/diffphot-format.md) version 1: Parquet tables
of events and light curves, a reference frame, and image cubes around each event. `--demo` uses
4088 x 4088 frames, the size of a Roman detector. To read another format, implement `EventSource` in
`crates/eventview/src/model.rs`.

* The graph shows flux relative to the reference, or the difference flux if the event has none (with per-band relative overlay and clickable band toggles for multi-band stores).
* An arrow at the top or bottom edge of the graph is a point outside its scale, in the color of its band. Point at it for the value, or click it.
* The reference, science and difference images share one view. Drag to pan and scroll to zoom.
* The rings are drawn at the position and radii recorded for that epoch.
* Click a point of the light curve, or a row of its table, to see the images of that epoch.
* Masked pixels are striped. The brightness range stays fixed while stepping through the epochs of
  an event in one filter.
* Human vetting verdicts and notes append immediately to `labels.jsonl` in the store or each run directory (override with `--labels PATH`).

| Key | Action |
| --- | --- |
| Left, Right | Previous or next epoch |
| Up, Down | Previous or next event |
| Space | Play |
| E, F | Fit the event or the whole frame |
| R | Show or hide the rings |
| 1–6 | Label event (`real`, `artifact`, `variable`, `flare`, `lens`, `mover`) |
| 0 | Clear label |
| Ctrl+Z | Undo last label change |
| U | Jump to next unlabeled event |

Frames are mapped from disk and drawn in tiles, so only the visible part is read.
`cargo run --release -p eventview --example timing` measures that on your machine. The window
tests need a Vulkan, Metal or DirectX driver; Mesa's software driver is enough.

## Difference images

```sh
alias diffphot=target/release/diffphot

# Roman: 130 images of the Large Magellanic Cloud in 21 hours, 14 GB
diffphot fetch-roman --program 1018 --prefix r0101802001001 --every 5 --out lmc
diffphot run --dataset "Roman LMC" --out runs/lmc lmc/*.asdf

# ZTF: eight years around the tidal disruption event AT2019qiz
diffphot fetch-ztf --ra 71.6578 --dec -10.2264 --out ztf
diffphot run --dataset "ZTF AT2019qiz" --reference ztf/*_refimg.fits \
    --region 71.6578,-10.2264,1000 --out runs/ztf ztf/*sciimg.fits

# Light curve statistics and periods of all stars, then the events in the viewer
gaiaphot lightcurves runs/lmc/flux.parquet --zero-point 0 --fmax 12 --out summary.csv
eventview runs/lmc
```

`--moving 3,300` also looks for objects moving at 3 to 300 pixels per hour. For long Roman seasons or live fields, see [docs/usage.md](docs/usage.md#4-images-and-one-time-events) for two-stage streaming (`diffphot build-ref` / `subtract`, including `--phot psf` empirical ePSF photometry for crowded fields), incremental `diffphot follow` / `join`, and additional `gaiaphot` subcommands (`lens-events`, `ztf`, `ccd-events`). The output layout is described in [docs/diffphot-format.md](docs/diffphot-format.md).

### Images used

| Data | What it offers | Location |
| --- | --- | --- |
| Roman program 1018, F146 | Large Magellanic Cloud, 795 exposures of 66 s in under two weeks | `https://stpubdata.s3.amazonaws.com/roman/public/1018/L2/` |
| Roman program 1083, F146 | Ecliptic field, 294 s exposures, for moving objects | `https://stpubdata.s3.amazonaws.com/roman/public/1083/L2/` |
| ZTF field 354, r band | 146 images from August 2018 to November 2026 | IRSA's ZTF image service |

These are calibrated level 2 images, 4088 x 4088 pixels for Roman, not the processed colour pictures.
The Roman images are commissioning data and no Roman field has been repeated for longer than about two
weeks, so Roman cannot test long-term photometry yet. ZTF does that part.

### Method

* **Roman.** Images are shifted by whole pixels and never resampled, because Roman's pixels undersample
  its stars. Each pixel's brightness is fitted as a polynomial in the sub-pixel dither offset, with
  outliers clipped, and that fit is the reference. This needs many images at one roll angle. For crowded
  fields, `build-ref` and `subtract` accept `--phot psf` to build an empirical Anderson–King ePSF and fit
  crowded clusters simultaneously, ignoring masked pixels instead of dropping apertures.
* **ZTF.** Images are resampled with a Lanczos-3 kernel and the reference is blurred to match each one
  with an 11 x 11 kernel that varies over the field (Alard and Lupton 1998, Bramich 2008).
* **Events.** A matched filter finds changes in every image. They are grouped by position, or linked
  along straight tracks, and need the shape of a star. Every event then gets forced photometry in every
  image.
* **Errors** include photon noise and a floor taken from the scatter of stars of similar brightness.
  Brightness changes common to all stars in an image are divided out.

### Correctness

`python/diffphot_validate.py` compares each step with an independent implementation on the same arrays (including forced ePSF photometry against `photutils.psf.PSFPhotometry`).

| Step | Compared with | Largest difference |
| --- | --- | --- |
| Reading Roman images and errors | asdf | none |
| Roman and ZTF sky positions | gwcs, astropy.wcs | 1e-10 arcsec |
| Annulus median | photutils | none |
| Aperture flux | photutils, exact overlap | 3e-12 |
| Aperture flux error | photutils | 1e-15, relative |
| Matched filter | astropy.convolution | 8e-5, relative |
| Background mesh | photutils Background2D | 1e-6 |
| Roman reference and residuals | numpy.linalg.lstsq with clipping, simulated images | 6e-5 |
| Matching kernel | numpy.linalg.lstsq | 3e-6 |
| ZTF resampling | Lanczos-3 in numpy | 0.03 of the pixel noise |
| ZTF difference image | astropy.convolution | 0.013 |
| Barycentric time, ground images | astropy.time | 0.08 s |

`python/diffphot_recovery.py` adds artificial stars that appear for part of the run and looks for them in
the saved events. The faintest measure up to 6% low.

| Roman Large Magellanic Cloud, 66 s, 400 stars (µJy) | Recovered | Median measured / true |
| --- | --- | --- |
| 0.101 to 0.26 | 8 (13%) | 0.937 |
| 0.26 to 0.669 | 58 (82%) | 0.948 |
| 0.669 to 1.72 | 62 (87%) | 0.970 |
| 1.72 to 4.43 | 64 (97%) | 0.983 |
| 4.43 to 11.4 | 61 (94%) | 0.991 |
| 11.4 to 29.3 | 62 (97%) | 0.991 |

| ZTF, 60 stars (µJy) | Recovered | Median measured / true |
| --- | --- | --- |
| 10.6 to 25.2 | 4 (29%) | 0.962 |
| 25.2 to 59.9 | 3 (100%) | 0.982 |
| 59.9 to 142 | 13 (93%) | 0.975 |
| 142 to 338 | 10 (100%) | 0.975 |
| 338 to 803 | 10 (100%) | 0.971 |
| 803 to 1910 | 9 (100%) | 0.972 |

### Speed

`python/diffphot_bench.py`, on 4 cores of a 2.3 GHz Xeon.

| Task | Compared with | time | diffphot, 1 core | diffphot, 4 cores |
| --- | --- | --- | --- | --- |
| read a Roman image, mask bad pixels | asdf, numpy | 454.0 ms | 197.6 ms (2.3x) | 82.0 ms (5.5x) |
| aperture + clipped annulus, 20k stars | photutils | 615.1 ms | 122.4 ms (5.0x) | 29.4 ms (21x) |
| background mesh, 32 px boxes | photutils Background2D | 432.2 ms | 198.4 ms (2.2x) | 64.8 ms (6.7x) |
| matched filter, 4088 x 4088 | astropy.convolution.convolve | 680.7 ms | 165.6 ms (4.1x) | 153.7 ms (4.4x) |
| matched filter, 4088 x 4088 | scipy, separable, float32 | 324.2 ms | 143.0 ms (2.3x) | 148.6 ms (2.2x) |
| dither-phase reference, 40k pixels x 130 images | numpy, batched | 1.16 s | 110.4 ms (10x) | 29.2 ms (40x) |
| fit 11 x 11 kernel on 529 stamps and subtract, 2800 x 2800 | numpy + astropy convolve_fft | 1.62 s | 541.4 ms (3.0x) | 167.1 ms (9.7x) |
| same, kernel varying over the field (degree 2) | constant kernel, as above | 1.63 s | 891.8 ms (1.8x) | 254.3 ms (6.4x) |

Subtracting 130 Roman images of 4088 x 4088, finding events and measuring 50,133 stars in each took
75 s, reading included.

### What it found

* **Large Magellanic Cloud:** 658 events, of which the strongest 300 were saved. The ones inspected look
  like pulsating stars and eclipsing binaries. Repeat measurements of a star scatter by about 0.5% for
  the brighter ones and 0.9% for the faintest fifth.
* **Ecliptic field:** 15 moving objects in 2 hours. Five match known asteroids in JPL's small-body
  identification service, 0.9 to 4 arcsec from the predicted place and with similar motion. Two move
  slowly enough to be beyond Neptune, about 43 au away if their orbits are circular. Those two are
  candidates only: two hours do not fix an orbit, and nothing here rules out an already known object.
* **ZTF:** AT2019qiz is close to zero before its outburst and peaks at about 1.5 mJy in October 2019.

### Limits

* Roman needs a run of dithered or steady exposures at one roll angle. Different angles are separate runs.
* Fast-moving objects trail outside the round aperture, so their fluxes are too low.
* With circular apertures, about 20% of Roman star measurements touch a masked pixel and have no flux in
  `flux.parquet` (4% of stars are affected in every image); `--phot psf` in `build-ref`/`subtract` cuts
  this masked-pixel dropout to ~0.4% on real bulge images ([docs/roman-bulge.md](docs/roman-bulge.md#fitting-the-shape-of-the-stars)).
* Weak ZTF events on bright stars can be subtraction residuals. Look at the images before using one.
* The brightness floor and the scatter come from the same stars, so scatter that matches the errors is
  partly by construction.

## Common tables and star matching

[docs/photometry-format.md](docs/photometry-format.md) describes the tables, and [docs/usage.md](docs/usage.md#common-tables)
the commands. `python/photdata_validate.py` compares the steps with astropy and times them, here on 84,403 Gaia sources in
the Large Magellanic Cloud and 4 cores:

| Task | Compared with | Largest difference | astropy | photdata |
| --- | --- | --- | --- | --- |
| Gaia's TCB times to TDB | astropy.time | below 1 µs | | |
| Order-29 HEALPix cell | astropy_healpix | none | 14 ms | 0.54 ms (25x) |
| Proper motion over 9.4 years | SkyCoord.apply_space_motion | 1e-10 arcsec | 89 ms | 1.5 ms (61x) |
| 216,856 pairs within 1.5 arcsec | search_around_sky | same pairs, 3e-11 arcsec | 191 ms | 12 ms (16x) |
| 1,513,715 pairs within 5 arcsec | search_around_sky | same pairs, 3e-11 arcsec | 647 ms | 29 ms (22x) |

The astropy times are its usual calls, which run on one core.

**ZTF light curves:** a file of 32,781 stars and 4.9 million points is read and converted in 0.17 s, against 2.22 s with pyarrow and astropy (13x), with the same
numbers and times within 0.013 s. [How to use it, and what a pilot of 10,000 stars found](docs/ztf.md).

**Gaia against Roman** in that field: 32,747 of the 39,326 Gaia sources in the field have a Roman match, half of them within 0.026 arcsec, in
0.2 s. About 1% are expected to be wrong. [How that was checked](docs/science.md#the-same-star-in-two-catalogues).

## Photometry kernels

| Kernel | Same result as |
| --- | --- |
| Flux to Vega magnitude, with error | `astropy.units` magnitudes |
| Sigma-clipped mean, median, standard deviation | `astropy.stats.sigma_clipped_stats` |
| Lomb-Scargle period search and false-alarm probability (CPU NUFFT and optional `wgpu` GPU `--gpu auto`) | `astropy.timeseries.LombScargle` |
| Box least squares transit search (including fused SIMD dense mode) | `astropy.timeseries.BoxLeastSquares` |
| Fast Folding Algorithm (`gaiaphot::ffa`) for regular/gapped cadences | Staelin / `riptide` box-car folding |
| One-time dips and brightenings | `astropy.timeseries.BoxLeastSquares`, one box at a time |

Gaia publishes fluxes, not images. Photometry on images is in `diffphot`, above.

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

### Which events are false

`gaiaphot events` also judges each event, in the columns `vet_status` and `vet_reasons`. On 10 Gaia files
that were not used for tuning, 0.4% of events pass, 10.8% cannot be confirmed and 88.7% are rejected. Of artificial events,
14.5% are wrongly rejected. [Event filter](docs/event-filter.md) has the rules, tests and limits.

### Microlensing

`gaiaphot microlens` fits a lens and a flare to each star and says which describes it better. Checks,
timings and known failures are in [docs/microlensing.md](docs/microlensing.md).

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
| Event filter: changes in G, BP and RP, against numpy | 6e-16 |

Three things about astropy 8.0.3's `BoxLeastSquares(method="fast")` came up:

* It drops observations that fall in the last, partly filled phase bin, so it can miss a transit
  there. `gaiaphot` reproduces this by default to stay comparable; set `keep_last_bin` to keep them.
* It copies only as many phase bins past the end of the period as the shortest duration has, so a longer transit that
  crosses phase zero is seen in part. `gaiaphot` reproduces this too; set `wrap` to search every duration at every
  phase. With 5,000 epochs the search takes 3% longer.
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
curve survey. A plain flux conversion is about as fast as bare numpy on one core. The dense BLS row above
reflects the pre-PR #28 astropy-compat path; fused SIMD dense BLS, the Fast Folding Algorithm
(`gaiaphot::ffa`, >50x `astropy` BLS on regular cadences), and optional `wgpu` GPU Lomb-Scargle
(`--gpu auto`) have since landed.

## Checking it yourself

```sh
./setup-python && . .venv/bin/activate
python python/validate.py stars.parquet --epochs epochs.parquet
python python/bench.py --catalog stars.parquet --epochs epochs.parquet

python python/diffphot_validate.py --roman ecliptic --ztf ztf
python python/diffphot_bench.py --roman ecliptic --ztf ztf
```

`./setup-python` installs every package the scripts need into `.venv` and builds the Rust libraries they import. Run it again after a `git pull`.
