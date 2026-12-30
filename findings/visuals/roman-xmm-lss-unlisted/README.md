# Slow movers in Roman's XMM-LSS field that no list had

11 faint bodies that creep across the sky as things beyond Neptune do. None was in the lists we checked on 29 December 2026. Nine also show in images the search did not use, and we posted those on Skydex that day. They are candidates: a few days of images fix the distance, but not the orbit.

* [The nine on Skydex](https://skydex.org/roman-xmm-lss-nine-distant)
* [The interactive page](https://pie-tras.github.io/astro-research/findings/visuals/roman-xmm-lss-unlisted/), with maps that turn and zoom
* [All findings](https://pie-tras.github.io/astro-research/findings/visuals/) and [how we search](https://pie-tras.github.io/astro-research/findings/visuals/methods.html), explained without jargon

## In the images

![Blinking images of every object](all-blink.webp)

Three visits of each object, first plain and then with a circle at the predicted place. The stars and galaxies stay put.

## Where it is

![Constellation, field and, if the distance is known, the solar system](where.webp)

| Object | Distance from the Sun (au) | RA, Dec (degrees) | Moved (arcsec) | Note |
| --- | --- | --- | --- | --- |
| RXL0181 | 39.0 ± 0.1 | 36.63430, -6.51765 | 166 | Posted on Skydex |
| RXL0182 | 39.7 ± 0.08 | 35.78384, -6.46442 | 165 | Posted on Skydex |
| RXL0200 | 42.8 ± 0.2 | 36.21308, -6.48754 | 148 | Posted on Skydex |
| RXL0201 | 41.0 ± 0.2 | 35.34761, -5.94469 | 172 | Posted on Skydex |
| RXL0204 | 38.9 ± 0.7 | 33.84042, -5.75656 | 80 | Posted on Skydex |
| RXL0217 | 53.5 ± 0.4 | 35.00551, -3.19640 | 133 | Posted on Skydex |
| RXL0224 | 26.8 ± 0.6 | 34.08769, -6.06444 | 191 | Posted on Skydex |
| RXL0226 | 69.2 ± 0.8 | 35.76644, -3.46178 | 108 | Posted on Skydex |
| RXL0230 | 49.7 ± 0.4 | 36.27692, -5.54345 | 150 | Posted on Skydex |
| RXL0158 | 56.2 ± 2.0 | 33.93109, -5.57946 | 55 | Undecided: its only unused images are in the shallow F213 filter |
| RXL0214 | 58.0 ± 0.3 | 35.24054, -3.20525 | 142 | Undecided: bright stars spoil most of its unused images |

Distance errors are formal.

## Each object

<details><summary>RXL0181</summary>

![RXL0181, blink](blink-RXL0181.webp)

![RXL0181, track](track-RXL0181.webp)

</details>

<details><summary>RXL0182</summary>

![RXL0182, blink](blink-RXL0182.webp)

![RXL0182, track](track-RXL0182.webp)

</details>

<details><summary>RXL0200</summary>

![RXL0200, blink](blink-RXL0200.webp)

![RXL0200, track](track-RXL0200.webp)

</details>

<details><summary>RXL0201</summary>

![RXL0201, blink](blink-RXL0201.webp)

![RXL0201, track](track-RXL0201.webp)

</details>

<details><summary>RXL0204</summary>

![RXL0204, blink](blink-RXL0204.webp)

![RXL0204, track](track-RXL0204.webp)

</details>

<details><summary>RXL0217</summary>

![RXL0217, blink](blink-RXL0217.webp)

![RXL0217, track](track-RXL0217.webp)

</details>

<details><summary>RXL0224</summary>

![RXL0224, blink](blink-RXL0224.webp)

![RXL0224, track](track-RXL0224.webp)

</details>

<details><summary>RXL0226</summary>

![RXL0226, blink](blink-RXL0226.webp)

![RXL0226, track](track-RXL0226.webp)

</details>

<details><summary>RXL0230</summary>

![RXL0230, blink](blink-RXL0230.webp)

![RXL0230, track](track-RXL0230.webp)

</details>

<details><summary>RXL0158</summary>

![RXL0158, blink](blink-RXL0158.webp)

![RXL0158, track](track-RXL0158.webp)

</details>

<details><summary>RXL0214</summary>

![RXL0214, blink](blink-RXL0214.webp)

![RXL0214, track](track-RXL0214.webp)

</details>

## How the unlisted slow movers were found

![Data sources, steps and what was left after each](flow.webp)

| Step | Tool | Left | How it works |
| --- | --- | --- | --- |
| Pick the survey field | `roman_movers.py list` | 20,778 images | [Telescope data that anyone can download](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#data) |
| Read the source list of every image | `roman_movers.py fetch` | 138 million measured sources | [Lists instead of pictures](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#source-lists) |
| Drop everything that stays put | `roman_movers.py filter` | 868,328 sources seen once | [Whatever stays put goes](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#moving) |
| Link sightings that fit one orbit | `roman_movers.py link, crates/correlate` | 232 slow movers | [Joining the dots](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#linking), [Near things seem to move faster](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#distance), [Shuffled data, to see what luck can do](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#chance) |
| Compare with known orbits | `roman_movers.py known` | 228 match no known orbit | [Finding known objects without being told](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#known) |
| Compare with what others published |  | 11 are in no list | [Did somebody else find it first?](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#published) |
| Test on images the search did not use |  | 9 pass, as candidates without orbits | [Pictures the search never saw](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#unused), [A candidate is not a discovery](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#candidates) |

Made by `python python/visuals python/visuals/specs/roman-xmm-lss-unlisted.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
