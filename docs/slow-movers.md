# Slow movers in Roman source lists

MAST publishes a source list with every Roman image. It is 3 MB against 215 MB for the image, so a whole survey field
can be searched for distant solar system bodies on one computer. `python/roman_movers.py` does that, and
`python/roman_completeness.py` measures what it misses. The commands are at the top of each file.

| Step | What it does | Program 1400, 20,778 images, 4 cores |
| --- | --- | --- |
| `list`, `fetch` | Finds the images of a program at MAST and downloads their lists | 65 GB in 13 minutes, 9 GB kept |
| `filter` | Keeps point sources that no image more than 72 minutes away shows within 0.3 arcsec | 75 s, 138 million rows to 868,000 |
| `link` | Finds groups of six or more on one orbit, invoking [`correlate`](correlation.md)'s `--example link_csv` binary | 11 s |
| `check` | Looks up each mover in every list where it should be | under a minute |
| `known` | Compares place and motion with all distant objects of JPL and the Minor Planet Center | seconds |
| `images` | Measures each mover in three images, and the same places at another time | 4 minutes |

`known` downloads both catalogues whole and compares here. No position of ours is sent anywhere.

## How it was checked

Program 1400 scanned about 12 square degrees 12 times from 23 to 28 December 2026, 18° from the ecliptic.

* **Known objects come out without being told.** 2015 TP362 and 2017 RZ137 lie 0.9 arcsec from their places in the Minor Planet
  Center's orbits. 2025 VG39 has a poor orbit; its place is 37 arcsec off and its motion agrees. 2025 WX46 is found with six sightings, the fewest
  allowed.
* **No false groups** in five searches of shuffled data, nor with the telescope's orbit mirrored.
* **Every mover is in the images.** The median signal to noise is 12 at the predicted place and 0 at the same place at another time.

Movers that match no known orbit are candidates, not discoveries. An arc of under five days fixes the distance but not the shape
of the orbit. Others have published candidates from the same images, so do not call one new before comparing.

## What it misses

Artificial stars went into 19 real images, which then went through the pipeline that makes MAST's lists (`romancal` 1.2.0; without
artificial stars it gives 10,851 sources where MAST has 10,859). 2,500 artificial bodies were then given the fate of those stars and
linked together with the real data. Share found:

| Distance, au | F146 to 26 | 26 to 26.25 | 26.25 to 26.5 | 26.5 to 26.75 | 26.75 to 27 |
| --- | --- | --- | --- | --- | --- |
| 30 to 60 | 99% | 98% | 97% | 48% | 9% |
| 60 to 120 | 100% | 100% | 95% | 44% | 18% |
| 120 to 250 | 100% | 97% | 92% | 69% | 21% |
| 250 to 1000 | 95% | 94% | 88% | 51% | 10% |

Each share of the fainter columns rests on some tens of bodies, so it is good to about 10%. The median error of the distance is 0.04 au for 30 to 60 au,
0.17 au to 120 au and 5 au beyond 250 au.

* The bodies cover the middle of the field. The edges have fewer images.
* Bodies closer than 30 au were not tested, and the search for them covers only 28 au and beyond, with some spill inwards.
* The artificial stars have exactly the pipeline's own star shape and no cosmic rays, so real bright stars may fail the cuts more often. The four known objects
  are the check there.

## Traps

* **The telescope's position in MAST is not for mid-exposure.** It is for `ephemeris_time`, in UTC, up to a minute earlier or later. Roman moves 1800 km in
  a minute, or 60 mas for a body at 40 au, ten times the position error. `list` moves it to mid-exposure with the velocity. That lowered the median
  chi-squared per degree of freedom from 1.8 to 1.4 and brought back 2025 WX46. The completeness table was measured before this fix.
* **Bright objects look bad.** They always carry the jump flag (4) and never fit the star model within its errors. Fixed limits on
  either drop everything brighter than about magnitude 24. The first full run lost all known objects that way.
* **Shuffled data does not catch everything.** That run also linked a few artefacts seen in F213 only. Shuffles found none. Checking whether each mover is
  seen wherever it should be did.
* `diffphot` cannot run on this field. It needs five images of one detector and filter within half a detector; there are usually three.
