# One brightening, two telescopes

A free-floating planet brightens a star for hours. Seen from two places, it peaks at slightly different times, and that gives
the planet's mass and distance. We searched Gaia DR4 and the ROME/REA survey for such a pair. **We found none, and expected
about 0.02.** Gaia looks at a star too rarely for this pair to work by itself. Work of 29 December 2026.

```sh
pip install -r python/requirements-ci.txt pandas pyarrow   # and cargo build --release
python python/two_telescopes.py plan   --work data/two    # 12 GB of downloads the first time
python python/two_telescopes.py search --work data/two
python python/two_telescopes.py lenses --work data/two
```

## Why Gaia at all

Gaia was 1.5 million km (0.01 au) from Earth. That distance suits planets. The table is for a lens 4 kpc away, a star at 8 kpc and
6 mas per year of motion:

| Planet | Lasts (Einstein time) | Shift between Earth and Gaia, share of the Einstein ring |
| --- | --- | --- |
| Earth | 2.6 h | 0.7 |
| Neptune | 11 h | 0.17 |
| Saturn | 25 h | 0.07 |
| Jupiter | 46 h | 0.04 |

Over 1 au, as with Kepler or Spitzer, the shift would be 4 to 70 rings, so only one of the two would see the planet.

It has worked once: Gaia happened to look six times in 16 hours at
[KMT-2024-BLG-0792](https://arxiv.org/abs/2601.00057), which gave 0.22 Jupiter masses. That was in May 2024, and DR4
ends in January 2020.

## How often both look

ROME/REA watched 20 bulge fields from 2017 to 2020. Its data are public, at the
[data centre in Heidelberg](https://dc.zah.uni-heidelberg.de/), with 2.7 million of its stars in Gaia (G below 20; overlaps of fields count twice).
For a moment picked at random, the share of stars with 3 or more looks nearby, in 3 of the 20 fields:

| Within | Gaia | ROME/REA | Both |
| --- | --- | --- | --- |
| 0.4 days | 0.15 to 0.24% | 26 to 30% | 0.05% |
| 1 day | 0.5% | 43 to 47% | 0.2 to 0.3% |
| 2 days | 1% | 55 to 57% | 0.4 to 0.9% |

We planted 40 planets on each of up to 1,000 stars per field, at the real times and with each star's own scatter. "Seen" means 3 points of 3 errors and
10 errors in total. The lens is 1 to 7.5 kpc away.

| Planet | Seen by Gaia | Seen by ROME/REA | Seen by both |
| --- | --- | --- | --- |
| Earth | 0.06% | 4% | 0.006% |
| Neptune | 0.4% | 18% | 0.12% |
| Saturn | 1.0% | 32% | 0.4% |
| Jupiter | 1.7% | 44% | 0.8% |
| 10 Jupiters | 5% | 61% | 4% |

* **ROME/REA's errors are assumed** by brightness here (5% at G = 18.7, at least 2%). The rest is measured.
* **Expected number: about 0.02** (0.014 to 0.03). This takes 15 to 30 lensing events per million stars and year, a round figure that we
  did not look up field by field, and the planet numbers of [Sumi et al. 2023](https://arxiv.org/abs/2303.08280), which are uncertain
  by a factor of about 2.

## The search

| Step | Left |
| --- | --- |
| Brightenings in Gaia's G band, 20 fields | 605,071 |
| One per star, up to 6 days, of an otherwise quiet star | 28,562 |
| ROME/REA has the star and looked within 6 hours | 2,046 |
| Strong enough to show there (one per star) | 1,407 |
| Would show at 4 errors in its actual light curve | 529 |
| ROME/REA excludes half of Gaia's rise | 407 |
| Rises in ROME/REA too | 28 |
| Believable | **0** |

The counts before "one per star" include stars twice where fields overlap. The
[event filter](event-filter.md) was not used to drop events: in these crowded fields it rejects over 99% of brightenings, and a second telescope is the better test.

All 28 are false, for two reasons:

* **They fall in two spells,** 6 to 8 and 16 to 17 August 2017, in which Gaia has hundreds of false brightenings. The first is at
  full moon, when ROME/REA is bad too: up to a quarter of randomly picked stars rise as well. Over all 529 windows, stars whose own Gaia event was at another time
  rise in 9% of cases, so about 50 coincidences were expected by chance (a separate check, not in the script).
* **Gaia's red and blue light did not rise.** Of the 22 that few random stars matched, G rose by 7 to 70% while BP and RP
  stayed flat or scattered. Lensing brightens all colours alike.

## The check on known events

Gaia's own table has 12 lensing events, of 12 to 152 days, that peaked while ROME/REA watched the same star. We took the shape from Gaia's table and
fitted only the time of the peak at each telescope.

| Gaia source | Einstein time | Peak, Gaia | Peak, ROME/REA |
| --- | --- | --- | --- |
| 4056538543132318336 | 18 d | 2764.2 ± 3.0 | 2764.8 ± 0.3 |
| 4056180927112835968 | 44 d | 2765.8 ± 2.4 | 2764.5 ± 2.8 |
| 4056394717634682112 | 71 d | 3341.1 ± 1.1 | 3339.3 ± 9.9 |
| 4056592213195572736 | 152 d | 3073.5 ± 1.1 | 3069.7 ± 2.3 |
| 4056386363838148864 | 47 d | 3461.9 ± 0.9 | 3453.7 ± 0.5 |

Days since JD 2455197.5. These five are clear at both telescopes; the other seven are too weak or not covered in ROME/REA. Four agree. The fifth differs by 8 days, far more than its errors, probably because Gaia's
shape for it is wrong: Gaia's looks do not pin it down. None is short enough for its mass to be measured from 0.01 au.

## Published planets

Gaia did not look during any of the six short events of 2016 to 2019 that we checked:

| Event | Einstein time | Gaia's nearest look |
| --- | --- | --- |
| OGLE-2016-BLG-1540 | 7.7 h | 38 days |
| OGLE-2016-BLG-1928 | 0.7 h | 71 days |
| OGLE-2017-BLG-0560 | 22 h | 10 days |
| KMT-2017-BLG-2820 | 6.9 h | 60 days |
| OGLE-2019-BLG-0551 | 9.1 h | 18 days |
| KMT-2019-BLG-2073 | 6.5 h | 9 days |

Nor did it during the five [Kepler candidates](https://arxiv.org/abs/2107.02746) of 2016. The nearest look was 6 days off.

## Which pairs are better

1. **Gaia with the full event lists of OGLE, KMTNet and MOA,** 2014 to 2020. They found thousands of events, over far more stars than ROME/REA.
   Checking which short ones Gaia looked at takes minutes once their sites can be reached. This is the best use of existing data.
2. **Roman with telescopes on the ground.** Roman is also about 0.01 au away, and looks at the bulge every 12 minutes for weeks instead of
   once a month. Nearly every planet that the ground sees in its fields would be covered twice. `correlate lenses` is made for this.
3. **Gaia DR5,** which will contain the years to 2025 and the one event known to have worked.
