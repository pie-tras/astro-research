# Known distant objects that Roman saw again

Four cataloged objects that the search found without being told. Where Roman's images put them agrees with their published orbits, which tests both the search and these pictures.

* [The interactive page](https://pie-tras.github.io/astro-research/findings/visuals/roman-xmm-lss-known/), with maps that turn and zoom
* [All findings](https://pie-tras.github.io/astro-research/findings/visuals/) and [how we search](https://pie-tras.github.io/astro-research/findings/visuals/methods.html), explained without jargon

## In the images

![Blinking images of every object](all-blink.webp)

Three visits of each object, first plain and then with a circle at the predicted place. The stars and galaxies stay put.

## Where it is

![Constellation, field and, if the distance is known, the solar system](where.webp)

| Object | Distance from the Sun (au) | RA, Dec (degrees) | Moved (arcsec) | Note |
| --- | --- | --- | --- | --- |
| 2015 TP362 | 40.8, from its orbit | 36.42585, -3.93400 | 158 |  |
| 2017 RZ137 | 38.8, from its orbit | 36.85014, -3.26387 | 164 |  |
| 2025 VG39 | 39.7, from its orbit | 36.07862, -3.88163 | 196 |  |
| 2025 WX46 | 45.8, from its orbit | 37.38359, -4.27687 | 63 |  |

Distances with an error come from a few days of images. The error is three times the formal one, see [visuals.md](../../../docs/visuals.md).

## Each object

<details><summary>2015 TP362</summary>

![2015 TP362, blink](blink-2015-TP362.webp)

![2015 TP362, track](track-2015-TP362.webp)

</details>

<details><summary>2017 RZ137</summary>

![2017 RZ137, blink](blink-2017-RZ137.webp)

![2017 RZ137, track](track-2017-RZ137.webp)

</details>

<details><summary>2025 VG39</summary>

![2025 VG39, blink](blink-2025-VG39.webp)

![2025 VG39, track](track-2025-VG39.webp)

</details>

<details><summary>2025 WX46</summary>

![2025 WX46, blink](blink-2025-WX46.webp)

![2025 WX46, track](track-2025-WX46.webp)

</details>

## What this probably is

Icy bodies beyond Neptune, left over from the time when the planets formed. Their orbits are published, so this is not in question.

* **All four are on stretched orbits:** None circles the Sun at a steady distance. Each comes in to between 36 and 38 au, a little outside the orbit of Neptune, and then goes far out again: 2017 RZ137 to 56 au, 2015 TP362 to 108 au. 2025 WX46 may go out to about 350 au, but its orbit rests on only 49 days.
* **How they may have got there:** Many bodies on such orbits were probably thrown there by the gravity of Neptune, long ago.

| Other explanation | How likely | Why |
| --- | --- | --- |
| Other bodies that happen to be there | Very unlikely | Place and motion both agree with the predictions. For 2025 VG39 and 2025 WX46 the published orbits are still rough, so the test is weaker. |

**What would settle it**

* **Better orbits for the two found in 2025.** Roman's positions could help with that. They have not been sent to the Minor Planet Center, which keeps the official orbits.
* **Brightness over hours.** A body that is not round gets brighter and fainter as it turns, which gives its shape and the length of its day.

Sources: [The Kuiper Belt (NASA)](https://science.nasa.gov/solar-system/kuiper-belt/facts/), [Orbits from JPL](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html).

## How the known objects were found again

![Data sources, steps and what was left after each](flow.webp)

| Step | Tool | Left | How it works |
| --- | --- | --- | --- |
| Pick the survey field | `roman_movers.py list` | 20,778 images | [Telescope data that anyone can download](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#data) |
| Read the source list of every image | `roman_movers.py fetch` | 138 million measured sources | [Lists instead of pictures](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#source-lists) |
| Drop everything that stays put | `roman_movers.py filter` | 868,328 sources seen once | [Whatever stays put goes](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#moving) |
| Link sightings that fit one orbit | `roman_movers.py link, crates/correlate` | 232 slow movers | [Joining the dots](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#linking), [Near things seem to move faster](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#distance), [Shuffled data, to see what luck can do](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#chance) |
| Compare with known orbits | `roman_movers.py known` | 4 known objects, found without being told | [Finding known objects without being told](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#known) |

## Updates to this page

* January 2, 2027: Added telescope and observation details, showing where Roman was during program 1400 and linking to the Roman and orbit catalog pages.
* January 1, 2027: A graph beside the map now shows how far off the distance could be in each year, for the two orbits whose error is known. For 2025 VG39 and 2025 WX46 the catalog gives none.
* January 1, 2027: The maps now show each object exactly where its published orbit puts it. Our own distances, from a few days of images, differ by 0.35 au or less and are given beside it.
* December 30, 2026: Added what they are, the other explanations, and what would settle it.
* December 29, 2026: First version, with four known objects and their published orbits.

Made by `python python/visuals python/visuals/specs/roman-xmm-lss-known.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
