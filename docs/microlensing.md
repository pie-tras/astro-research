# Microlensing or flare?

A free-floating planet brightens a star once, for hours to a day or two. So does a stellar
flare. `gaiaphot microlens` fits both and says which describes the light curve better.

```sh
gaiaphot microlens epochs.parquet --only-events --out lenses.csv
```

The input is the table that `gaiaphot epochs` and `diffphot` write, or the common `measurements`
[table](photometry-format.md). From Rust use `gaiaphot::lens::classify`,
from Python `gaiaphot.microlens`.

## Models

* **Lens, point source.** Peak time `t0`, Einstein time `te`, closest approach `u0`.
* **Lens, disc.** Adds `rho`, the star's radius over the Einstein radius. For planets the disc is often as
  large as the lens's reach, which flattens the peak. `--limb-darkening` sets how much the edge dims.
* **Flare.** The shape measured on GJ 1243 ([Davenport et al. 2014](https://arxiv.org/abs/1411.3723)), with
  a rise time of its own so that a slow riser is still a flare.

Each band has its own source flux and blended flux. The disc is a one-dimensional integral around its edge,
not a table. Single points more than 20 errors and 20 times the spread of their up to four nearest neighbours away are left out (removing glitches such as hundred-sigma Gaia BP/RP spikes).

The blended flux of a lens cannot be negative: the lensed star is at most as bright as all the light outside the
event. Difference images have no such zero, so give `--difference-flux` for them (`difference_flux=True` in Python).
A band that shows no light outside the event, less than 3 errors, is never limited.

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `lens`, `flare` | That shape is better by 10 or more in the Bayesian information criterion |
| `unclear` | The two are about equal, or the rise or the fall is missing from the data, or the lens only fits at the limits of its parameters (`u0` of 2, `rho` of 10) |
| `neither` | Neither fits, or the star varies as strongly at other times |
| `nothing` | Chi-squared improves by less than 100, or fewer than 5 points are in the event |

`lens` means that the shape is right. It does not prove a planet.

## Output

`t0`, `te`, `u0`, `rho` with errors and covariances (`cov_t0_te` and so on), in the time unit and scale of the
input. `rho` is empty when the disc does not improve the fit. The errors take the input's errors as true:
if `noise`, the chi-squared per point outside the event, is above 1, multiply them by its square root.
`preference` is the criterion difference, positive for a lens. `misfit` and `elsewhere` show why a star is
`neither`.

## Events in the common store

```sh
gaiaphot lens-events --store data/store --dataset roman_1083 --bands F146
```

This fits every star in a dataset's `measurements` and writes those called `lens` to the `events`
[table](photometry-format.md), in a file named after the section with `-microlensing` added.
[`correlate lenses`](correlation.md) reads them from there.

* `params` holds `t0`, `te`, `u0`, `cov` (rows in that order; `rho` as a fourth row when measured), `bands`, `limb_darkening`, `source_flux`, `blend_flux`, `noise`, `preference`, `misfit`, and a `vet` object recording section-wide and baseline diagnostics. Here `cov` is already multiplied by `noise` where that is above 1.
* `duration` is twice `te`. Fluxes are those of the first band given that the star has.
* Before writing, `lens-events` vets each section's candidates against four artifact checks (`crates/gaiaphot/src/lens_events.rs`): `coincident_peak` (excess candidates peaking in the same `±0.01 d`–`±15 d` window), `correlated_neighbor` (synchronous brightening in `3"`–`3'` neighbors), `periodic_baseline` (significant out-of-event Lomb-Scargle periodicity), and `active_baseline` (multi-season baseline drift or correlated out-of-event scatter). Candidates failing any check are still saved with `vet_status = "reject"` and comma-separated `vet_reasons` (so `correlate` and `eventview` skip them by default); surviving candidates keep `vet_status = "unconfirmed"` because shape and section checks alone are not independent confirmation.
* Each section is fitted and vetted on its own, so an event split between two sections is not joined.
* Without `rho`, `u0` can be off by more than its error, because a small disc looks like a slightly different `u0`.
  In a simulated pair with `u0` = 0.1 and a disc of 0.035, the parallax came out 2% too high, 6 times its error.

## Checks

| Check | Result |
| --- | --- |
| Disc magnification against direct integration, 1,500 cases | 3e-10, relative |
| Limb-darkened disc against direct integration, 60 cases | 3e-10, relative |
| Against VBMicrolensing 5.7, which reads a table | up to 2e-3, the coarseness of the table |
| Chi-squared against scipy started from the truth, 200 simulated planets | at most 0.3 higher, 0.5 without negative blend |
| Simulated planet of 0.3 Jupiter masses at 4 kpc, from the light curves of two telescopes 0.005 au apart to `correlate lenses` | mass, distance and parallax within 3 errors; mass error 5% |
| Einstein times against MOA's published point-lens fits, 446 events | median difference 7e-6; 97% within 0.1% |

### Simulated planets and flares

1,000 of each, one point every 12.1 minutes for 70 days as in Roman's bulge survey, with random noise only.
Einstein times are 0.02 to 2 days. Rows are how much the event improves chi-squared.

| Improvement | Planets called lens | Planets called unclear | Flares called flare | Flares called lens |
| --- | --- | --- | --- | --- |
| 100 to 300 | 5% | 95% | 78% | 0% |
| 300 to 1,000 | 35% | 64% | 93% | 0% |
| 1,000 to 10,000 | 96% | 4% | 94% | 0% |
| above 10,000 | 99% | 0% | 92% | 0% |

The planets' stars have no blended light, the case in which ruling out negative light helps most. Allowing it, 26%
and 87% are called lens in the middle rows.

The flares were drawn from the same template that is fitted, so real flares are the harder test.

### Real light curves

298 flares of nine nearby active stars seen by TESS:

| Sampling | lens | flare | unclear | neither | nothing |
| --- | --- | --- | --- | --- | --- |
| Every 2 minutes | 2 | 113 | 12 | 150 | 21 |
| Every 12 minutes | 4 | 24 | 18 | 22 | 230 |

Half of them are `neither` at 2 minutes because real flares have several peaks. At 12 minutes most have too
little left to judge: fewer than 5 points, or too small an improvement.

2,143 light curves of the MOA-II nine-year survey, from difference images, sorted by eye by its authors. The meaning of the letters for
rejected objects is not documented:

| MOA's label | Stars | lens | flare | unclear | neither | nothing |
| --- | --- | --- | --- | --- | --- | --- |
| Candidate events | 558 | 477 | 3 | 54 | 18 | 6 |
| Binary lenses | 71 | 9 | 5 | 1 | 55 | 1 |
| Rejected, `m` (350 of 3,676) | 350 | 8 | 6 | 18 | 276 | 42 |
| Rejected, `v` | 196 | 6 | 17 | 51 | 122 | 0 |
| Rejected, `n` | 74 | 6 | 38 | 2 | 25 | 3 |
| Rejected, `nr` | 82 | 1 | 4 | 0 | 69 | 8 |
| Rejected, `j` | 812 | 308 | 20 | 170 | 284 | 30 |

Both free-floating planet candidates in these fields, MOA-9y-5919 and MOA-9y-770, are called `lens`.

## Known failures

* **Something that brightens many stars at once.** In the single-star `microlens` fit, 304 of the 308 `j` stars called lens peak in the same month, nearly all in neighbouring parts of the camera. One star at a time they look like lensing; `gaiaphot lens-events` now rejects section-wide clusters (`coincident_peak`) and synchronous neighbors (`correlated_neighbor`), while standalone `gaiaphot microlens` still judges one star at a time.
* **Slow variable stars.** In the single-star fit, 6 of 196 `v` stars pass and 51 are `unclear`. `gaiaphot lens-events` now checks out-of-event residuals for periodicity (`periodic_baseline`) and seasonal drift / correlated scatter (`active_baseline`); events longer than a few days still benefit from multi-band colour and catalogue checks.
* **Asteroids passing a star.** In 2 to 4 hours of Roman images near the ecliptic, 1 of 21,001 light curves was called
  lens. It was an asteroid that `diffphot` had already found, 0.2 arcsec from the star. Lens events should be compared
  with the `moving` events of the same field; nothing does that yet.
* **Weak events stay unclear.** At Roman's sampling about 1,000 in chi-squared is needed for a verdict.
* **Two lenses.** Binary lenses end up as `neither`, so a planet with its star is not found here.
* **Gaia.** Of 80 events from its microlensing table, 20 are `lens` in G and 29 are `nothing`, mostly because
  Gaia has too few points during the event. Adding BP and RP lowers the 20 to 9, since they have many
  bad points. Use G alone.
* **Only one other shape is tried.** `lens` means better than a flare. A lopsided bump can fit as well: two stars called
  lens in the first 21% of the full Gaia run, 4040337930836394112 and 6736356900405606784, were like that, also without
  negative blended light. Long events with a large `rho` deserve doubt: that needs a very slow lens or a giant star.
* **Motion of the Earth** during long events is not modelled. It does not matter for planets.

## Speed

`python/lens_bench.py`, one simulated planet with 4,761 points, one core of a 2.3 GHz Xeon:

| Task | Time | Chi-squared reached |
| --- | --- | --- |
| Light curve of a disc, VBMicrolensing (C++, from a table) | 0.45 ms | |
| Light curve of a disc, gaiaphot | 0.11 ms (4.0x) | |
| Fit from one start, MulensModel with Nelder-Mead | 18.2 s | 4,973.6 |
| Fit from one start, VBMicrolensing with scipy | 57 ms | 4,967.7 |
| Whole search, both lenses and a flare, gaiaphot | 70 ms | 4,763.0 |

The other two are started once, from a guess near the truth, and stop in a wrong minimum. The whole search tries
many starts and finds the right one. On 4 cores it takes 19 ms per star.

### Stars that are not fitted

`--only-events` and `lens-events` first look at each star for a stretch that is brighter than the rest. They skip stars without
one, and stars that leave their mean as clearly at least three more times. Season-long curves of 8,390 points, 4 cores:

| Stars | Every star fitted | With the filter |
| --- | --- | --- |
| Constant, ideal noise | 30 ms per star | 0.7 ms |
| Constant, scatter of real Roman bulge stars | 30 ms | 2.7 ms |
| Same, plus a made-up slow drift of half an error | 74 ms | 56 ms |
| Real bulge stars, only 35 points each | 0.37 ms | 0.02 ms |

How many real stars drift over a season is not known, and it decides the speed.

What it loses, compared with fitting every star:

| Light curves | `lens` lost | `unclear` lost | `neither` lost |
| --- | --- | --- | --- |
| 1,381 MOA-II light curves, real events among them | 0 of 585 | 2 of 158 | 146 of 519 |
| 1,500 artificial events in season-long curves, half with a drift | 1 of 382 | 0 of 263 | 196 of 753 |
| 377,457 bulge stars, 1,369 with an artificial event, 35 points | 1 of 449 | 9 of 872 | 19 of 418 |

No binary lens in the MOA sample was lost. The stars that are left get exactly the same fit as before. The file is read in
parts, about 1 GB at a time with one band, so a season of light curves does not have to fit in memory.
`lens-events` still reads a whole section at once: fine for Gaia, too much for a whole Roman season of one detector (50 GB).

## Repeat it

```sh
./setup-python && . .venv/bin/activate       # once
python python/lens_validate.py               # about a minute
python python/lens_bench.py --slow
python python/lens_known.py tess data/tess   # 60 MB
python python/lens_known.py moa data/moa     # 2 GB, 3 minutes after the download
```
