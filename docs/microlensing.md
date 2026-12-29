# Microlensing or flare?

**In review.** A free-floating planet brightens a star once, for hours to a day or two. So does a stellar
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
not a table. Single points hundreds of errors from their neighbours are left out.

## Verdicts

| Verdict | Meaning |
| --- | --- |
| `lens`, `flare` | That shape is better by 10 or more in the Bayesian information criterion |
| `unclear` | The two are about equal, or the lens only fits at the limits of its parameters (`u0` of 2, `rho` of 10) |
| `neither` | Neither fits, or the star varies as strongly at other times |
| `nothing` | Chi-squared improves by less than 100, or fewer than 5 points are in the event |

`lens` means that the shape is right. It does not prove a planet.

## Output

`t0`, `te`, `u0`, `rho` with errors and covariances (`cov_t0_te` and so on), in the time unit and scale of the
input. `rho` is empty when the disc does not improve the fit. The errors take the input's errors as true:
if `noise`, the chi-squared per point outside the event, is above 1, multiply them by its square root.
`preference` is the criterion difference, positive for a lens. `misfit` and `elsewhere` show why a star is
`neither`.

## Checks

| Check | Result |
| --- | --- |
| Disc magnification against direct integration, 1,500 cases | 3e-10, relative |
| Limb-darkened disc against direct integration, 60 cases | 3e-10, relative |
| Against VBMicrolensing 5.7, which reads a table | up to 2e-3, the coarseness of the table |
| Chi-squared against scipy started from the truth, 200 simulated planets | at most 0.3 higher |
| Einstein times against MOA's published point-lens fits, 446 events | median difference 7e-6; 97% within 0.1% |

### Simulated planets and flares

1,000 of each, one point every 12.1 minutes for 70 days as in Roman's bulge survey, with random noise only.
Einstein times are 0.02 to 2 days. Rows are how much the event improves chi-squared.

| Improvement | Planets called lens | Planets called unclear | Flares called flare | Flares called lens |
| --- | --- | --- | --- | --- |
| 100 to 300 | 0% | 100% | 75% | 0% |
| 300 to 1,000 | 26% | 74% | 93% | 0% |
| 1,000 to 10,000 | 87% | 13% | 94% | 0% |
| above 10,000 | 99% | 0% | 92% | 0% |

The flares were drawn from the same template that is fitted, so real flares are the harder test.

### Real light curves

298 flares of nine nearby active stars seen by TESS:

| Sampling | lens | flare | unclear | neither | nothing |
| --- | --- | --- | --- | --- | --- |
| Every 2 minutes | 2 | 113 | 12 | 150 | 21 |
| Every 12 minutes | 4 | 24 | 18 | 22 | 230 |

Half of them are `neither` at 2 minutes because real flares have several peaks. At 12 minutes most have too
little left to judge: fewer than 5 points, or too small an improvement.

2,143 light curves of the MOA-II nine-year survey, sorted by eye by its authors. The meaning of the letters for
rejected objects is not documented:

| MOA's label | Stars | lens | flare | unclear | neither | nothing |
| --- | --- | --- | --- | --- | --- | --- |
| Candidate events | 558 | 485 | 3 | 46 | 18 | 6 |
| Binary lenses | 71 | 9 | 5 | 1 | 55 | 1 |
| Rejected, `m` (350 of 3,676) | 350 | 9 | 6 | 17 | 276 | 42 |
| Rejected, `v` | 196 | 47 | 17 | 10 | 122 | 0 |
| Rejected, `n` | 74 | 6 | 38 | 2 | 25 | 3 |
| Rejected, `nr` | 82 | 1 | 4 | 0 | 69 | 8 |
| Rejected, `j` | 812 | 318 | 20 | 160 | 284 | 30 |

Both free-floating planet candidates in these fields, MOA-9y-5919 and MOA-9y-770, are called `lens`.

## Known failures

* **Something that brightens many stars at once.** 304 of the 318 `j` stars called lens peak in the same
  month, nearly all in neighbouring parts of the camera. One star at a time they look like lensing. The cure is to
  ask whether other stars did the same at the same time, which this fit does not do.
* **Slow variable stars.** 47 of 196 pass. Events longer than a few days need a check for repeats and colour.
* **Weak events stay unclear.** At Roman's sampling about 1,000 in chi-squared is needed for a verdict.
* **Two lenses.** Binary lenses end up as `neither`, so a planet with its star is not found here.
* **Gaia.** Of 80 events from its microlensing table, 21 are `lens` in G and 30 are `nothing`, mostly because
  Gaia has too few points during the event. Adding BP and RP lowers the 21 to 9, since they have many
  bad points. Use G alone.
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

## Repeat it

```sh
pip install scipy VBMicrolensing MulensModel astropy
python python/lens_validate.py               # about a minute
python python/lens_bench.py --slow
python python/lens_known.py tess data/tess   # 60 MB
python python/lens_known.py moa data/moa     # 2 GB, 3 minutes after the download
```
