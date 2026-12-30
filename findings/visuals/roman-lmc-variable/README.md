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

## How this variable star was found

![Data sources, steps and what was left after each](flow.webp)

| Step | Tool | Left | How it works |
| --- | --- | --- | --- |
| Download the calibrated images | `diffphot (fetch)` | 130 images | [Telescope data that anyone can download](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#data) |
| Subtract a reference | `diffphot (pipeline)` | 50,133 stars measured in the reference | [Subtracting one picture from another](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#difference) |
| Find what changed | `diffphot (events)` | 300 events | [Following the brightness](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#light-curves) |
| Take the strongest |  | 1 star, on this page | [Did somebody else find it first?](https://pie-tras.github.io/astro-research/findings/visuals/methods.html#published) |

Made by `python python/visuals python/visuals/specs/roman-lmc-variable.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
