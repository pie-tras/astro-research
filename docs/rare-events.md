# Rare events to look for in Gaia

Which rare events Gaia DR4 can still show, and how much others have searched for them. Checked on 29 December 2026 against papers, public code and
the 3,365 entries of [Skydex](https://skydex.org). DR4 is four weeks old and new lists appear daily, so check again before a run and before publishing.

Gaia returns to a star about once a month for 5.5 years. It is poor at events of hours, and good at changes that last months or that can be
folded on a known period.

## Shortlist

| | Target | Can Gaia show it? | Searched so far | Where the data is |
| --- | --- | --- | --- | --- |
| 1 | **Eclipses that stop, start or change depth.** An unseen third body tilts the orbit of a pair | Yes, for changes of half the depth or more | In TESS, for bright stars. We found no search of Gaia's own light curves | Extra pass |
| 2 | **Stars that vanish.** Gaia stops seeing a star but still sees its neighbours | Yes, to G = 19 | 12,851 stars, none found | Same extra pass |
| 3 | **Shallow or short single dips.** Rings or dust, 10 to 30% deep, 30 to 100 days | Yes, to G = 18 | Deeper and longer dips: heavily. These: little | Tables of the full run |
| 4 | **The same star magnified twice, months or years apart.** A planet far from its star, or a wide pair | Only long events | Rarely, and not in Gaia as far as we found | Extra pass, better with Roman |

The extra pass reads times and G fluxes only: about 1.4 TB, 5 to 6 hours at 74 MB/s. It is a separate program, so the full run and its `run.toml` stay as they are.

### 1. Eclipses that change

* **Why:** each case points to a hidden third body. Single cases are published ([G3430](https://arxiv.org/abs/2611.41608)), and a TESS search lists 74 pairs.
* **Test:** 60 + 8 random files hold 5,247 stars of Gaia's eclipsing binary table; 4,038 have enough visits in eclipse. We compared the depth in the first and second half
  of the mission. None of the 4,038 was flagged. When we removed the eclipses from the second half, 79 to 94% were found; when we halved them, 48 to 64%.
* **Real cases:** of the 74 TESS pairs, 68 are in Gaia's table, 18 have enough visits, and 1 is flagged (Gaia DR4 5879312016358491776, 57% deeper in the second half). Most of the others have short eclipses that Gaia seldom hits, or may have changed after Gaia's data ends.
* **Expect:** about 1.8 million pairs can be tested. Finding none in 4,038 means under about 1,400 in the sky at 95% confidence. The true number may be far smaller.
* **Watch for:** a wrong or drifting period looks like a shallower eclipse. Confirm with ZTF or TESS.

### 2. Stars that vanish

* **Why:** a star that collapses without a supernova, or is hidden by dust. A star that fades below Gaia's limit has no further measurements, so a search for dips can miss it.
* **Test:** 1.05 million stars brighter than G = 19 in 60 files. Stars are normally seen in 96% of the passes in which their neighbours are seen. 39 stopped or started more than 200 days
  before the end or after the start. For 31 of them another entry within the same 51 arcsec begins or ends at that time, so these are probably one star with two numbers. **8 are left**, about 4,500 in the whole sky.
* **Expect:** nearly all of those will be faults of the catalogue. Compare positions, then images from Pan-STARRS, ZTF or DECam. Finding nothing would still give a limit far
  stronger than the [largest search we found](https://skydex.org/orthogon-ch4-gaia-euclid-vanishing-limits).
* **Related:** fading and staying faint. The event filter passes only 11 to 18% of such stars, so test for it in the same pass. Four are already listed on Skydex.

### 3. Shallow or short dips

* **Searched:** an [all-sky search to G = 19](https://github.com/Frostbyrne/gaia-dr4-fading-stars) lists 76 new long dips. It needs a depth of 0.3 mag and does not aim at dips under
  100 days. Another list has [46,337 stars with sudden changes](https://zenodo.org/records/25637048); its limits are not stated on its page, so compare with it first.
* **Test:** fake dips through our search and filter. "Kept" means passed or unconfirmed.

| Fake dip | Kept, G < 16 | G 16 to 18 | G 18 to 19 |
| --- | --- | --- | --- |
| 30%, 30 days | 95% | 92% | 88% |
| 30%, 100 days | 91% | 93% | 91% |
| 30%, 300 days | 86% | 86% | 78% |
| 30%, 700 days | 78% | 69% | 52% |
| 10%, 100 days | 88% | 86% | 74% |

* **Expect:** in 8 files, 15 stars' dips brighter than G = 18 pass, last over 5 days and are not eclipsing binaries. Most are ordinary variables. The deepest,
  Gaia DR4 4285850974514866688 at 25%, turned out to vary all the time. **So also require a quiet star**, with `clipped_std` in the `stars` table.
* This can start on the finished 1% test.

### 4. The same star magnified twice

* **Why:** a short event looks like a free-floating planet. If the same star brightens again years before or after, the planet has a host star. It is the item closest to our goal.
* **Test:** the event filter rejects 68 to 75% of stars given two 40-day brightenings, as `busy_star`. The rejected events are in the tables, but not the light curves. Without a lens fit the list is
  far too long: 243 stars brighter than G = 18 in 8 files brightened more than once.
* **Gaia misses the short event itself** (see [two-telescopes.md](two-telescopes.md)). Use it only to look for the host's event.

## Better with Roman

| Target | Why |
| --- | --- |
| Free-floating planets and planets on wide orbits (item 4) | A look every 12 minutes for weeks catches events of hours |
| Ringed planets | The shape of the edges shows the rings. Gaia gets one or two points |
| Self-lensing pairs | Flashes last hours and brighten a star by about 0.1% for a white dwarf |

## Left out

| Idea | Reason |
| --- | --- |
| Deep dips over 100 days | Several teams have published lists, including [a four-month eclipse](https://arxiv.org/abs/2612.21476) |
| Self-lensing pairs in Gaia | Too short for its visits. [TESS found two](https://arxiv.org/abs/2612.16695) among 14,344 Gaia pairs, and a search of 8,441 more found none |
| Eclipsing or dimming white dwarfs, dark companions | All-sky DR4 searches are published |
| One dark cloud dimming several stars in turn | At 100 parsecs and 20 km/s it moves 0.2 arcsec in 5.5 years, less than the distance between stars |
| One object passing in front of many stars | [Gaia's false dips are over 1,000 times more common](event-filter.md#per-ccd-dips) |

## Limits of this check

* The tests use 8 files with all bands, and 60 more with G only, of 33,470. Fake events were added to real light curves; they change all colours alike.
* "Not found" means our searches did not find it. We read several papers and pages as summaries only.
* The test scripts are in the project files under `rare-events/`, not in this repository. They are pilots, not tools.
