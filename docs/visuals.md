# Pictures of a finding

One command makes every picture of a finding from one description of it: animations of the real images, where it is in the sky and in the solar system,
how it was found, and one page with all of that.

```sh
./setup-python && . .venv/bin/activate    # once. Also ffmpeg, for the MP4 files
python python/visuals python/visuals/specs/roman-xmm-lss-unlisted.json --data /mnt/project-files --out visuals-out
```

The first run fetches the images from MAST, about 82 MB for each exposure that shows an object, and keeps only the pieces it needs. For 11 objects in 148
exposures that took two minutes. Later runs take about one minute. `--only where flow` makes some of the pictures; the steps are `blink`, `where`, `flow` and `page`.

## What comes out

| File | What it shows |
| --- | --- |
| `index.html` | Everything together, with maps to turn and zoom. Opens from disk |
| `blink-NAME.gif` | Three visits with the sky held still, plain and then circled, and the three together. For a star: the image, its difference and the light curve in step |
| `track-NAME.gif` | Every visit along the path, a close-up that follows the object, and the median so far |
| `all-blink.gif` | The blinks of all objects side by side |
| `where.png`, `.svg` | The constellation, the survey field, and the solar system in three dimensions |
| `solar-system.gif` | The solar system turning once |
| `flow.png`, `.svg` | Where the data came from, what ran, and what was left after each step |
| `curve-NAME.png`, `.svg` | The light curve of a star |
| `skydex/` | What Skydex accepts: WebP under 150 KB. Clean stills, north up and east left, with `cutouts.json` holding their labels, width and crosshair places |

Each animation is also an MP4 when `ffmpeg` is there. Skydex takes neither GIF nor video, but it cycles through a list of stills. Its page draws its own solar system from
`viewer_data.dots`. Nothing here posts anything.

## Pages in the repository

`--repo findings/visuals` also writes `findings/visuals/<id>/`, beside the Skydex entries:

* `README.md`, which GitHub shows with its moving pictures.
* `index.html`, the page with maps to turn. It uses the shared scripts and stylesheet (`page.js`, `sky.js`, `site.css`, `observatory.js`, `glossary.js`) from the folder above, and also opens from a clone.

It then rewrites `findings/visuals/index.html`, which lists every finding that has a folder there, and `methods.html`, which explains the methods. GitHub Pages serves the `main` branch, so a merge puts them all at
[pie-tras.github.io/astro-research/findings/visuals](https://pie-tras.github.io/astro-research/findings/visuals/) a minute or two later. Pages serves the whole repository, not only this folder.

The animations there are WebP, about a tenth the size of the GIFs: 8 MB for 11 objects, 3 MB for four. Git keeps every version, so commit them when a finding changes and not after every run.
The folder of the finding is replaced each time. Do not edit it by hand.

The list of findings has a map of the whole sky, and can be filtered by topic, telescope and status, searched by object name, and sorted. The choices come from the findings' own data, so a new topic or telescope needs no change there. A link such as `roman-xmm-lss-unlisted/index.html#RXL0182` opens a page at that object.

Everything on the site is in US spelling, which the tests check.

### Changing the look of every page

The pages are made from templates in `python/visuals/`: `page.html`, `page.js` and `observatory.js` for a finding, `index.html` for the list, `methods.html`, and the files that every page shares (`site.css`, `favicon.svg`, `glossary.js`). `glossary.js` itself is made from `glossary.json` and `glossary_src.js`, so edit those. After changing one of them, or a finding's top-level text, make every page again:

```sh
python python/visuals/rebuild.py      # no data and no download needed
```

It keeps each finding's pictures, map geometry and per-object notes as they are in its `finding.js`, and makes the rest again. The tests fail if a finding page or shared file was left out of date, because a page left behind can break when `page.js` changes.

## The methods page

[How we search](https://pie-tras.github.io/astro-research/findings/visuals/methods.html) explains each method to people who know no astronomy. Its text is
`python/visuals/methods.html`; edit it there and not in `findings/`. `methods.py` adds the menu, the drawings, the chart of distances (from `findings/input/`) and, under
each section, the findings that used it.

A step of a finding names the sections it used in `methods`, by their anchors, such as `["linking", "chance"]`. The page of the finding and its README then link there. A
name without a section stops the run and fails the tests. For a new method, add a section first. The numbers in the text are typed by hand, so check them when a search is repeated.

The simulations on that page are in `methods_demos.js`. Each is labeled as a simulation, as real data, or as a scale for reference.

## The glossary

`python/visuals/glossary.json` holds every term: `id`, `term`, `category`, `short`, `detail`, and optional `aliases`, `acronyms` and `method` (a section of the methods page). `methods.py` makes `glossary.html` and `glossary.js` from it.
On every page, the first use of a term in running text opens its explanation. So leave out aliases that also have an everyday meaning, such as "filter".

## Telescopes & data pages

[Telescopes & data](https://pie-tras.github.io/astro-research/findings/visuals/sources/index.html) documents each observatory, ground survey, and public catalog behind our findings, starting with NASA's Nancy Grace Roman Space Telescope (`sources/roman.html`).

* Each data source lives in `python/visuals/sources/<id>.json` (`id`, `name`, `short_name`, `kind`, `operator`, `location`, `mirror_m`, `instrument`, `detectors`, `pixel_scale_arcsec`, `fov_deg2`, `filters`, `orbit_note`, `pointing_limits`, `archive`, `official_links`, `summary`, `how_we_use_it`, and cited `facts`).
* `python/visuals/sources.py` builds `findings/visuals/sources/index.html`, one `findings/visuals/sources/<id>.html` per registry file, and copies `sources_vis.js`. The list of findings using each source — as well as Roman's detector and filter highlights — is computed automatically from each finding's `observations`.
* On every finding page, `observatory.js` reads `window.FINDING.observations` and fills `<section id="observed">` with where the telescope was in its orbit on those dates, its allowed Sun-angle viewing zone, and links to every telescope and catalog page used. Without `observations`, the section stays hidden.

## Describing a finding

A JSON file. Paths are looked up beside it first, then under `--data`, then in the repository.

| Field | Meaning |
| --- | --- |
| `id`, `title`, `summary`, `field` | Name of the output folder, heading, opening lines, and the label on the sky map |
| `topic` | What kind of thing was found, for the list of findings: `distant-bodies` or `variable-stars` so far. A new kind gets a new word |
| `links` | Optional list of `text` and `url`, such as the Skydex entry |
| `observations` | Required by the tests. List of telescope observations and catalog checks behind the finding: `telescope` (matching `python/visuals/sources/<id>.json`), `role` (`search`, `check`, `older-images`, or `comparison`), `what`, and optional `program`, `start`, `end` (UTC ISO), `filters`, `detectors`, `exposures`, `pointing` (`[ra, dec]`), `note`, and `source` (repo file path). Omit unknown fields |
| `objects`, `lead` | `id`, `name` and an optional `note` of each object, and which one the page opens with |
| `source.kind` | `movers`, from `roman_movers.py`: give `exposures`, `places`, `movers`, `sightings` and `skip_bands`. `diffphot`, for a star that changed: give `run`, a [run directory](diffphot-format.md), and `frames`, the most images in each animation (60 by default). `periodic`, for stars that repeat over several nights: give `stars` (with `source_id, ra_deg, dec_deg, period_d`), `photometry` (with `source_id, visit, t_bary, rel_flux_pct`), `exposures` of one night, `frames`, and `visits` with the label of each night. If the stars lie on several detectors, `detector` names the column of `stars` that says which (`wfi13`). `columns` maps other column names to these, such as `{"day": "t_bary"}`. If each visit is measured against its own average, `level` names two columns, the period and the number of waves to fit, and the visits are then moved to one level. It fetches 82 MB for each frame and detector |
| `orbits` | A CSV with `name, a, e, i, om, w, ma, epoch, a_error`, or null. Leave `a_error` empty for a rough orbit. `closest_au`, `farthest_au` and `years` are optional: what the page says of the orbit, if a better value than the one from `a` and `e` is known, such as one about the barycenter |
| `orbit_errors` | A JSON file with `at` (a, e and ma), `epoch_mjd` and their `covariance` (au, degrees) for each body, its `source`, and the years with `images` (or the `span` of them), or null. A body in `orbits` that it leaves out gets no graph |
| `log` | Updates to the finding, each with `when` (UTC, such as `2026-12-31T04:19`) and `text`. **Add a line whenever a finding changes.** The page shows them, and the list of findings sorts by the newest. The tests require it |
| `meaning` | What the finding probably is, for people who know no astronomy. `probably` is the opening. `groups`, `others` and `next` are lists of `what` and `why`: the parts of the finding, the other explanations (each with a `verdict`, such as "Unlikely"), and what would settle it. `sources` has `text` and `url`. The tests require it for every finding |
| `flow_title`, `flow` | The steps, in order: `step`, `text`, `tool`, `from`, `count`, `unit`, `out` for what was set aside, and `methods` for the [sections](#the-methods-page) that explain it |

A `count` can be `{"rows": "movers.csv", "where": "known_as.isna()"}`. It is then counted from the table, so that the chart follows the data. A plain number is not checked by anything.

Seven descriptions are in `python/visuals/specs/`: the unlisted slow movers, the four known ones that the search found again (with orbits), the 19, the 18, the 42 and the 40 variable stars on Skydex, and one known variable star.

## Orbits

An orbit is drawn only if `orbits` gives one. An arc of a few days fixes the distance and hardly anything else, so the `axis_au` and `e` that the linker writes are never drawn. Without an
orbit the map shows the line of sight, and the distance with a bar for its error.

A body with an orbit is drawn where the orbit puts it on the day of the images, and its distance is the one from the orbit. The distance from the images alone stands beside it on the page.

The error of a distance without an orbit is given as three times the formal one. Seven bodies show why: their distances from a few days of Roman images can be compared with an orbit from more data.

| Body | Images alone (au) | Formal error | Orbit (au) | Off by, in formal errors |
| --- | --- | --- | --- | --- |
| 2015 TP362 | 40.80 | 0.05 | 40.81 | 0.1 |
| 2017 RZ137 | 38.81 | 0.07 | 38.77 | 0.6 |
| 2025 WX46 | 46.13 | 0.48 | 45.78 | 0.7 |
| RXL0158 | 56.20 | 1.97 | 52.12 | 2.1 |
| RXL0182 | 39.74 | 0.08 | 39.91 | 2.2 |
| 2025 VG39 | 39.80 | 0.04 | 39.70 | 2.4 |
| RXL0204 | 38.91 | 0.68 | 37.15 | 2.6 |

The formal errors are about 1.8 times too small (root mean square). Three of them cover all seven, but seven bodies are few.

The error of an orbit is far too small for the maps. So when a body with a known error is chosen, a graph beside the map shows how far off its distance from the Sun could be in each year from 1980 to 2060, three times the formal
error again. It is smallest in the years with images and grows away from them. The axis is fitted to each body.

| Orbit | Distance error, December 2026 (au) | In 2060 (au) | Where the error comes from |
| --- | --- | --- | --- |
| RXL0158 | 0.005 | 0.060 | 5,000 orbits that fit, from `precovery.py` |
| RXL0182 | 0.003 | 0.025 | The same |
| RXL0204 | 0.001 | 0.003 | Recomputed from the 25 positions in Devanshi Singh's follow-up, which has no covariance. It repeats the errors published there |
| 2015 TP362 | 0.004 | 0.012 | JPL's covariance |
| 2017 RZ137 | 0.019 | 0.078 | JPL's covariance |
| 2025 VG39, 2025 WX46 | not known | not known | JPL gives no error |

For RXL0182 the axis and the closest distance are about three times less certain here than in the Skydex follow-up, which came from an earlier fit of the same images. The errors of RXL0158 and RXL0182 come from motion around the barycenter
alone, without the pull of the planets, which could add more.

On the page, "Whole orbit" fills the view with the orbit of the chosen body, marks its closest and farthest points, and lets time run along it. Only the Sun pulls on the bodies there, so it shows the shape
of the motion and not a prediction.

## How it was checked

* The planets agree with astropy's to within 1% of their distance from the Sun.
* The four known objects are drawn on their orbits from JPL. The distances that our search measured miss those by 0.01, 0.04, 0.10 and 0.35 au. The last is 2025 WX46, whose distance has an
  error of 0.48 au and whose orbit JPL gives without errors.
* The signal to noise behind the choice of frames is 0.94 times that of an independent measurement in 67 exposures, with a correlation of 0.996.
* `python python/visuals/test_visuals.py` checks the geometry without a download, and is part of `scripts/ci.sh`.

## Traps

* **Exposures of one visit are averaged only when the best one is too faint** (below 7 times the noise). Averaging on the object doubles the stars.
* **Frames with a neighbor's glare on a repeating star are left out**, so its animation can be shorter. The rule is a change larger than the star's own light. It drops 8 of 20 frames of J052223.55-692257.7 and 4 of
  J052230.62-692424.8, and none of the other 98 stars of the three periodic pages.
* **The circle is the predicted place**, not a measured one.
* Clumps in the gray dots are where surveys have looked, not where more bodies are.
* A moving event of a `diffphot` run is refused. It has to be described as a mover.
* The stars and constellation lines come from [d3-celestial](https://github.com/ofrohn/d3-celestial) (BSD 3-Clause, license beside the file).
