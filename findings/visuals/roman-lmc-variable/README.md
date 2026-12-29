# A variable star in the Large Magellanic Cloud

The event with the highest signal to noise in 130 Roman images of one crowded field. We rate it fair, and it is also in another person's list of candidates that its author did not vet. It has not been compared with the main variable star catalogues, OGLE and VMC.

* `index.html` in this folder has maps that turn and zoom. GitHub shows only its code, so clone or download `findings/visuals/` and open it from disk.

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

| Step | Tool | Left |
| --- | --- | --- |
| Download the calibrated images | `diffphot (fetch)` | 130 images |
| Subtract a reference | `diffphot (pipeline)` | 50,133 stars measured in the reference |
| Find what changed | `diffphot (events)` | 300 events |
| Take the strongest |  | 1 star, on this page |

Made by `python python/visuals python/visuals/specs/roman-lmc-variable.json --repo findings/visuals`, see [visuals.md](../../../docs/visuals.md). Do not edit by hand.
