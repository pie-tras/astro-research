# Known distant objects that Roman saw again

Four catalogued objects that the search found without being told. Where Roman's images put them agrees with their published orbits, which tests both the search and these pictures.

* [The interactive page](https://pie-tras.github.io/astro-research/findings/visuals/roman-xmm-lss-known/), with maps that turn and zoom
* [All findings](https://pie-tras.github.io/astro-research/findings/visuals/) and [how we search](https://pie-tras.github.io/astro-research/findings/visuals/methods.html), explained without jargon

## In the images

![Blinking images of every object](all-blink.webp)

Three visits of each object, first plain and then with a circle at the predicted place. The stars and galaxies stay put.

## Where it is

![Constellation, field and, if the distance is known, the solar system](where.webp)

| Object | Distance from the Sun (au) | RA, Dec (degrees) | Moved (arcsec) | Note |
| --- | --- | --- | --- | --- |
| 2015 TP362 | 40.8 ± 0.05 | 36.42585, -3.93400 | 158 |  |
| 2017 RZ137 | 38.8 ± 0.07 | 36.85014, -3.26387 | 164 |  |
| 2025 VG39 | 39.8 ± 0.04 | 36.07862, -3.88163 | 196 |  |
| 2025 WX46 | 46.1 ± 0.5 | 37.38359, -4.27687 | 63 |  |

Distance errors are formal.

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

## How the known objects were found again

![Data sources, steps and what was left after each](flow.webp)

| Step | Tool | Left | How it works |
| --- | --- | --- | --- |
| Pick the survey field | `roman_movers.py list` | 20,778 images | [Telescope data that anyone can download](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#data) |
| Read the source list of every image | `roman_movers.py fetch` | 138 million measured sources | [Lists instead of pictures](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#source-lists) |
| Drop everything that stays put | `roman_movers.py filter` | 868,328 sources seen once | [Whatever stays put goes](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#moving) |
| Link sightings that fit one orbit | `roman_movers.py link, crates/correlate` | 232 slow movers | [Joining the dots](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#linking), [Near things seem to move faster](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#distance), [Shuffled data, to see what luck can do](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#chance) |
| Compare with known orbits | `roman_movers.py known` | 4 known objects, found without being told | [Finding known objects without being told](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#known) |

Made by `python python/visuals python/visuals/specs/roman-xmm-lss-known.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
