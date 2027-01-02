# Linking events

`correlate` finds events that one object caused, and writes them to the tables `links` and `link_members` of the
[common store](photometry-format.md). `eventview --store` shows them.

```sh
alias correlate=target/release/correlate
correlate orbits --dataset roman_1083 --from detections --section slow     # unknown movers in images
correlate orbits --dataset roman_1055 --from dips --section dips           # unknown bodies crossing stars
correlate track  --dataset roman_1055 --name 2014AB --state T X Y Z VX VY VZ    # a known body crossing stars
correlate same                                                             # one star seen by several telescopes
correlate lenses                                                           # one lens seen from two places
correlate list
eventview --store data/store
eventview --demo                                                           # simulated links
```

The common options are `--store` (default `data/store`) and `--section`, the name of the file to write. For `orbits --from dips`, dips whose [vetting](event-filter.md) status is `reject`, `known`, or `unconfirmed` are left out; `same` and `lenses` skip only `reject` (so `unconfirmed` lens events from `gaiaphot lens-events` are included). False brightenings in Gaia cluster
within a day, even after vetting, so several at once are weak evidence of one cause.

## Methods

| Command | Method | Needs |
| --- | --- | --- |
| `orbits` | Assumes a distance, turns pairs of events into orbits, and grows each into a group while a new event fits. Repeats this for distances 28 to 1000 au. The same search on shuffled times counts chance groups | One field up to about 5°, one season, observer position to about 30 km for dips |
| `track` | Adds the evidence of every star the body passed, deep dip or not, with its own light taken out. 200 tracks beside it are the control | A barycentric orbit good to a few mas |
| `same` | Events of the same matched object across multiple datasets (at any times) | `photdata match` |
| `lenses` | The time shift and the change of the closest approach give the parallax. With the size of the source star, that gives mass and distance | Events from [`gaiaphot lens-events`](microlensing.md#events-in-the-common-store), and both observer positions. Built-in `observers.csv` covers `gaia`, `rome`, `ukirt`, `ogle`, `moa`, `kmtnet`, and `ztf` for July 2014 – January 2025 (ground telescopes until the end of 2035); other datasets (such as Roman) or later Gaia dates need `exposures.obs_x/y/z` |

## What works, in simulations of a Roman bulge season

The simulated field is 1.3° wide with 72 days of visits.

**Blind linking needs six clear dips.** Groups that arose by chance, one shuffled search each:

| False dips | Time, 4 cores | 4 or more | 5 or more | 6 or more |
| --- | --- | --- | --- | --- |
| 50,000 | 1.6 s | 6 | 0 | 0 |
| 200,000 | 38 s | 823 | 0 | 0 |
| 500,000 | 584 s | 18,667 | 2 | 0 |

**A body's own light fills its dip.** It falls in the same aperture as the star. With that counted, none of 20 bodies of
200 to 800 km at 42 au gave six clear dips in a season; about one was typical. Blind linking is left with rare, large and distant bodies:

| Diameter, distance | With six clear dips | Of those, found |
| --- | --- | --- |
| 1000 km, 100 au | 2 of 20 | 2 |
| 2000 km, 100 au | 7 of 20 | 6 |
| 2000 km, 300 au | 7 of 20 | 5 |
| 2000 km, 600 au | 0 of 20 | |

**Adding up a known track reaches about 50 km.** The share of bodies that beat all 40 side tracks was 20% at 30 km, 80% at 50 and
100 km, and 100% at 200 km. The median size came out as 53, 97 and 177 km for the last three. With the dips taken out, none did.
These are 5 to 8 bodies per size, so the shares are rough.

**Lenses:** mass and distance come back within 2% for 50 random lenses with nearly perfect fits. A simulated planet of 0.3 Jupiter masses seen by Gaia and from the ground also
comes back within 3 errors. No real planet was seen by two of our data sets yet: [two-telescopes.md](two-telescopes.md).

## Slow movers in real Roman images

Program 1083, detector 1, near the ecliptic, 14 hours on 30 September 2026 in three filters. `orbits --from detections` took under a
second for 15,768 detections and found four objects moving about 0.78 arcsec per hour. No group from 40 shuffled searches was as good.

| Object | RA, Dec (degrees) | Detections | Signal to noise, stacked: F146, F106, F158 | Distance from the linker, au | Distance from stacked images, au |
| --- | --- | --- | --- | --- | --- |
| A | 303.1357, -19.9568 | 102 | 93, 89, 75 | 50.1 ± 2.2 | 46 (44 to 47) |
| B | 303.1674, -19.9456 | 80 | 26, 20, 23 | 39.7 ± 2.8 | 46 (42 to 52) |
| C | 303.2207, -19.9796 | 18 | 13, 14, 13 | 76.7 ± 11.5 | 34 (30 to 38) |
| D | 303.2058, -20.0199 | 12 | 14, 10, 12 | 13.9 ± 1.3 | 33 (29 to 39) |

* **They are real.** The stack adds difference images along the predicted track. Each object shows up in all three filters, and for the faint C and D in both halves of the images.
* **Distances are rough.** A and B are around 40 to 50 au. For C and D the two methods disagree by far more than their
  errors, so their distances are unknown. Trust neither column's errors: they leave out most of the 2 to 4 mas shifts between filters.
* **Orbits are not known.** Fourteen hours do not constrain size or shape. Another night, weeks away, would.
* **They match no known object in JPL's catalogue** (small-body identification, 7 arcmin around the field). The Minor Planet Center was not checked, so they are
  candidates, not discoveries.

Filters must be aligned to each other before linking across them. That was done outside the tool, by the median shift of common stars.
