# Rehearsal for Roman's bulge season

On 1 January 2027 our tools ran on real Roman images of the galactic bulge, six weeks before the first season
(12 February to 24 April 2027). **They work in these crowded fields, after one repair.** `diffphot follow` now measures
new images as they appear. What is missing is a way to reject stars that vary all the time, and a test over weeks.

## The images

Program 1054 took six bulge fields. Each has 45 `F146` images per detector: 10 from 15 September and 35 from 29 September 2026, all 35 within 5.2 hours.
The two dates point 1,700 pixels apart, too far to share a reference, so only the 35 are used. That covers short events,
not a season: nothing here says how the tools behave over weeks.

Two detectors in two fields were run, `wfi05` with its middle at RA 268.04, Dec -29.70 and `wfi11` in the field next to it.
Each has about 376,000 measured stars, 1.9 for every square arcsecond.

## The repair: where each image points

The positions in the image headers are off by up to 0.1 to 0.2 pixels, differently in each corner. `diffphot` trusted them,
which left part of every star in the difference images. It now measures the offset of each image from the stars
(`align.rs`), and uses a second-degree phase model from 30 images on instead of 48. Scatter of `wfi05` stars over time:

| F146 magnitude (AB) | Before | After | Expected from the pixel errors |
| --- | --- | --- | --- |
| 19 to 20 | 1.5% | 0.9% | 0.3 to 0.4% |
| 20 to 21 | 2.0% | 1.1% | 0.6 to 0.8% |
| 21 to 22 | 3.4% | 1.6% | 1.1 to 1.6% |
| 22 to 23 | 7.2% | 3.2% | 2.4 to 3.8% |

Stars fainter than magnitude 21.5 are now about as good as the noise allows. Brighter ones keep 0.8% that we can't explain. It is not
common to all stars, does not come back when a star returns to the same pixel, and stays with a third-degree model or looser clipping.

In the LMC, whose images repeat their positions, the scatter did not change: 0.4% at magnitude 19 to 20.

## Artificial lensing events

About 1,370 real stars per detector were made brighter and fainter as a point lens would, with Einstein times of 0.3 to 4 hours and
closest approaches of 0 to 1. `python/diffphot_lenses.py` makes and checks them.

| | `wfi05` before | `wfi05` after | `wfi11` after |
| --- | --- | --- | --- |
| Found as an event by `diffphot` | 76% | 86% | 85% |
| Same, stars of magnitude 23 to 24 | 41% | 73% | 71% |
| Called `lens` by `gaiaphot microlens` | 18% | 25% | 21% |

Few are called `lens` because 5 hours are too short: the star's normal brightness is hardly seen, and the event is itself in the reference.
Of events shorter than 0.7 hours 32 to 35% are, of those longer than 1.7 hours 8 to 9%. In the season both limits go away, and the
[simulated season](microlensing.md#simulated-planets-and-flares) is the better guide.

## False alarms

Verdicts on the stars without an artificial event, in 5.2 hours:

| | `wfi05` | `wfi11` |
| --- | --- | --- |
| Stars | 377,000 | 375,000 |
| `gaiaphot microlens`: lens | 15 | 8 |
| Binary lens search (PR #77): binary lens | 6 | 9 |

All 23 light curves called `lens` were looked at. Nearly all rise and fall slowly by 3 to 25% over the whole 5 hours, as
short-period variable stars do. Two in `wfi11` are only low in the first five images, which may be an error of those images.
None was checked against a catalog, and none is a candidate. Over a season such a
star repeats hundreds of times, which the search already rejects as `neither`. So the rate should fall, but that is not measured.

`diffphot` itself saved 906 and 1,045 events. In 86% and 71% of them the images of one visit agree and the visits differ,
as for a real change. Since each visit also has its own pointing, that is an upper limit for the real ones.

## Fitting the shape of the stars

`--phot psf` in `build-ref` and `subtract` fits the measured shape of a star to each star and its neighbors together. On the same 35
images of `wfi05`, for the 377,000 stars that both methods measure:

| | Circle | Shape of the star |
| --- | --- | --- |
| Measurements lost to bad pixels, all stars of each method | 13.5% | 0.4% |
| Scatter, magnitude 19 to 20 | 0.90% | 0.87% |
| Scatter, magnitude 21 to 22 | 1.6% | 1.35% |
| Scatter, magnitude 22 to 23 | 3.2% | 2.2% |
| Time for `subtract` | 31 s | 95 s |

Each column sorts stars by its own brightness, and a fitted star is fainter when its neighbors' light is taken off, so the
rows do not hold quite the same stars. For stars with a neighbor within 2 pixels the scatter is 1.5 times larger, the price of separating them.

About 5,400 real stars were made 50% brighter for 10 images. What wrongly showed up on the nearest neighbor, as a
share of the added light (median):

| Distance to the neighbor | Circle | Shape of the star |
| --- | --- | --- |
| 1 to 2 pixels | 77% | -9% |
| 2 to 3 pixels | 38% | -8% |
| 3 to 4 pixels | 8% | -5% |

The artificial light here is a plain Gaussian, sharper than Roman's stars. The fit gives 19 to 26% too much of it and takes some
from the neighbors. [With the light of real stars](#how-well-a-rise-is-measured) neither happens.

The shape must come from good stars. At first it was built mostly from false detections beside saturated stars, and its peak came out
between 0.04 and 0.13 instead of about 0.25.

## How well a rise is measured

**The 19 to 26% came from the test, not from the fit.** When the artificial stars are made of real starlight, a star that gets
brighter is measured right within 0.5% by circles and 2% by the fit, in the median. Single stars scatter more with the fit.

The bulge has no bright star without neighbors, so the light comes from 291 stars in 25 images of the Large Magellanic Cloud, taken with
the same detector and filter two months later. It is copied pixel by pixel, moved by whole pixels only, and made fainter.
Bulge stars have 1 to 2% less of their light in the middle than these. 3,000 artificial stars of magnitude 19 to 23 went into all 35
images of `wfi05`. `diffphot` found about 1,700 and measured them in 7 of the images, once as they are and once 1.2 to 6 times brighter.

| | Circle | Shape of the star |
| --- | --- | --- |
| Added light, Gaussian, measured / true | 1.00 | 1.17 |
| Added light, real, measured / true | 0.84 | 0.89 |
| The same, on the scale of the star in the reference | 1.005 | 0.98 |
| Middle 68% of the stars | 0.99 to 1.04 | 0.87 to 1.06 |
| Middle 68%, star found within 0.2 pixels of its true place | 0.99 to 1.02 | 0.93 to 1.06 |
| Change of one star's result from image to image | 1.2% | 3.7% |
| Star itself, neighbor at 2 to 3 pixels, measured / true | 1.25 | 1.00 |
| Added light that shows up on a neighbor at 2 to 3 pixels | 33% | -1% |

"True" is the light within 6 pixels. Both methods miss a fixed part of it, in the reference as in the images, so that part cancels in
a light curve and only matters when fluxes are compared with another telescope.

* **For the shape of a light curve, circles are better:** 1.2% against 3.7% of the added light from image to image. This matters
  for small signals on a bright event, such as planets. Part of both numbers may come from the test, whose copies are up to 0.05 pixels off.
* **For telling which star rose, and how bright it is, the fit is better.** A circle counts part of a close neighbor as the star, so the
  rise looks too small, and the neighbor seems to rise too. A lensing fit can correct the first with a term for blended light.
* **The fit needs the right place.** For a star found more than 0.4 pixels off, mostly one that is merged with a neighbor, it misses 15% of the
  rise. Circles do not.

The 11% that the fit misses comes from its weights: with equal weights for all pixels it gave 1.00 in a trial. That did not lower the 3.7%
(it became 4.4%), and neither did the star shape measured in the Magellanic Cloud, a smaller fitting radius, or no background term. Leaving out stars with
bad pixels lowers it to 3.1%. The rest is unexplained.

Not tested: other detectors, events that are in the reference too, and whole light curves of events.

## What a season costs

Measured on 4 cores, and scaled by the number of images to the
[planned 8,390](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey)
of a 72-day season. One detector in one field, out of 108:

| | 35 images | A season, estimated |
| --- | --- | --- |
| Download, only the planes we need | 3.7 GB | 0.9 TB |
| `build-ref` and `subtract` | 47 s | 2 hours |
| Light curves on disk | 0.2 GB | 50 GB |
| `gaiaphot microlens`, every star | 160 s | 3.1 hours |
| Same with `--only-events`, if few stars drift | 8 s | 20 minutes |

Memory stayed below 5 GB with `run` and 3 GB with the streaming commands. Images need not be kept after they are measured.

## Before 12 February

Also done: `gaiaphot microlens --only-events` [skips stars that never brighten](microlensing.md#stars-that-are-not-fitted).

Done: **[`diffphot follow`](usage.md)** fetches the new images of one field and detector, adds them to what is there and deletes them.
On the 35 images of `wfi05`, in batches and once killed halfway, every flux came out identical to one `subtract` of all of them.
`diffphot run` solves the offsets slightly differently: typically 0.03 of the error bar.
The errors differ by up to about 10%, since each batch estimates its own.

1. **Known variables:** compare candidates with OGLE and VVV lists of variable stars, and with moving objects in the same images.
2. **The galactic center field** is more crowded, and has not been tried.

## Run it again

```sh
diffphot fetch-roman --program 1054 --detector wfi05 --prefix r0105402002001002004 --out data/bulge   # and the prefixes below
diffphot run --dataset "Roman bulge" --max-stars 500000 --max-events 100000 --out data/runs/bulge data/bulge/*.asdf
gaiaphot microlens data/runs/bulge/flux.parquet --only-events --out lenses.parquet
python python/diffphot_lenses.py make data/runs/bulge --out fakes    # then run again with --inject fakes.csv, and check
```

The test with real starlight is `python/diffphot_real_stars.py`; the commands are at its top. The donors are every 26th image of
`--program 1018 --detector wfi05 --prefix r0101802001001`, 25 in all, and the 7 measured images are numbers 3, 8, 13 and so on of the 35.

The last three digits of the prefix choose the field. For `wfi05` above they are 004, 010, 016, 022 and 028 after
`r0105402002001002` and again after `r0105402002001003`; for `wfi11`, 003, 009, 015, 021 and 027.
