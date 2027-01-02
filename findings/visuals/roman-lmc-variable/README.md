# A variable star in the Large Magellanic Cloud

The event with the highest signal to noise in 130 Roman images of one crowded field. It is a known star, not a discovery: OGLE lists it as OGLE-LMC-ECL-13722, two stars that eclipse each other every 3.8 days. The images span 21 hours, so they show part of one orbit.

* [The interactive page](https://pie-tras.github.io/astro-research/findings/visuals/roman-lmc-variable/), with maps that turn and zoom
* [All findings](https://pie-tras.github.io/astro-research/findings/visuals/) and [how we search](https://pie-tras.github.io/astro-research/findings/visuals/methods.html), explained without jargon

## Where it is

![Constellation, field and, if the distance is known, the solar system](where.webp)

| Object | RA, Dec (degrees) | Note |
| --- | --- | --- |
| LMC-160930382053599 | 80.46520, -69.46401 |  |

## Each object

<details open><summary>LMC-160930382053599</summary>

![LMC-160930382053599, blink](blink-LMC-160930382053599.webp)

![LMC-160930382053599, curve](curve-LMC-160930382053599.webp)

</details>

## What this probably is

Two stars that eclipse each other. This one is not a guess: OGLE, a survey that watched these stars for years, lists it as an eclipsing pair with an orbit of 3.8 days.

* **What our images show:** The star is steady for most of the 21 hours and then loses almost half its light. That is one star moving in front of the other.

| Other explanation | How likely | Why |
| --- | --- | --- |
| A planet passing in front | Ruled out | Even a planet like Jupiter blocks only about 1% of the light of a star like the Sun. |
| A pulsating star, or dust | Ruled out | OGLE saw the dips return on time, orbit after orbit. Dust does not keep such time, and a pulsating star does not stay steady between dips. |

**What would settle it**

* **Nothing, to know what it is.** We use it to test the search: a search that misses this star would be broken.
* **A full orbit in infrared light.** Together with OGLE's visible light, it would show how hot each of the two stars is.

Sources: [OGLE's list of eclipsing pairs in this galaxy](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/).

## How this variable star was found

![Data sources, steps and what was left after each](flow.webp)

| Step | Tool | Left | How it works |
| --- | --- | --- | --- |
| Download the calibrated images | `diffphot (fetch)` | 130 images | [Telescope data that anyone can download](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#data) |
| Subtract a reference | `diffphot (pipeline)` | 50,133 stars measured in the reference | [Subtracting one picture from another](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#difference) |
| Find what changed | `diffphot (events)` | 300 events | [Following the brightness](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#light-curves) |
| Take the strongest |  | 1 star, on this page | [Did somebody else find it first?](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#published) |

## Updates to this page

* January 2, 2027: Added telescope and observation details, showing where Roman was during program 1018 and linking to the Roman and OGLE pages.
* December 30, 2026: Added what it is, the other explanations, and what would settle it.
* December 29, 2026: Found the star in OGLE's lists. It is a known pair of stars, not a discovery.
* December 29, 2026: First version.

Made by `python python/visuals python/visuals/specs/roman-lmc-variable.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
