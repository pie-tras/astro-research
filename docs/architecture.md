# Architecture

## Target

```mermaid
flowchart TD
  subgraph inputs[1. Inputs]
    cat[Light curves: Gaia, later TESS, Kepler, Hubble variables]
    img[Images: Roman, ZTF, Hubble, JWST]
  end
  img --> cal[2. Image photometry: align, subtract, measure]
  cat --> common
  cal --> common[3. Common photometry tables]
  common --> det[4. Event detection and vetting]
  det --> view[Event viewer]
  common --> id[5. Object identity across datasets]
  det --> corr[6. Multi-event correlation]
  id --> corr
  corr --> multi[Multi-event viewer]
  run[Run manager: sections, checkpoints, provenance] -.-> cal & common & det
```

This is the proposed chain, datasets to common photometry to events to correlation, with three
additions: image photometry as its own stage, object identity, and a run manager.

## What exists

| Stage | Status | Today | To reach the target |
| --- | --- | --- | --- |
| Gaia input | Exists | Cones, lists, and full-sky HTTP-range streaming (DR3 and DR4) | Join `SpuriousSignal` table |
| Roman input | Exists | Level 2 images from the public bucket, streaming per detector and filter (5 of 18 LMC SCAs searched; 2 bulge SCAs rehearsed with `diffphot follow`, PR #89) | Galactic Center crowding, multi-roll and multi-season joining |
| ZTF input | Exists | Images around one position; bulk DR24 Parquet light-curve reader (`photdata import-ztf`, `ztf_stars.py`) | Scale beyond the 10k-star pilot and dip cross-checks |
| Hubble, JWST input | Exists | `followup`: [catalogues and light curves](followup.md) of the archive | Images, where the catalogues are not enough |
| Image photometry | Exists | `diffphot` including streaming `build-ref` / `subtract` (`streaming.rs`, PR #29), `align.rs` + `follow` (PR #89), Rust empirical ePSF `--phot psf` (PR #90), and dither fixes (PR #52, #55) | Native roll-drift handling and multi-season joining |
| Common photometry | Exists | `photdata`: [shared tables](photometry-format.md), with converters for Gaia DR4, [ZTF light curves](ztf.md) and `diffphot` | HATS v3 partitioning, object-store backend |
| Detection: periodic | Exists | CPU + `wgpu` GPU Lomb–Scargle (`ls_gpu.rs`), SIMD dense BLS and Fast Folding Algorithm (`ffa.rs`, PR #28) | Rust detrending, TLS, transit CLI, events as output |
| Detection: one-time | Exists | Box-shaped dips and brightenings, false-event + bright-star streak filter (PR #53), microlensing and flare fits, `lens_events` vetting (PR #88), and `--only-events` prefilter (PR #92) | Joining events across sections; binary lens search (PR #77, on hold until the Gaia run ends) |
| Detection: in images | Exists | New, variable and moving sources; unbounded star catalog in streaming mode | Linking over more than one run; GPU shift-and-stack |
| Event viewer | Exists | `diffphot` runs, `photdata` v2 stores (light curves without images), `PERPLANE` cutouts, linked/simulated events, multi-band overlays, `>20k` event scale/pagination, and persistent `labels.jsonl` vetting (PR #91) | ASDF direct viewing |
| Object identity | Exists | `photdata match`: Gaia to one other dataset, one filter at a time | Joining the same star from overlapping detectors and filters |
| Correlation and its viewer | Exists | `correlate` + `eventview` link view ([correlation.md](correlation.md)); 232 XMM-LSS movers ([slow-movers.md](slow-movers.md)); multi-season DECam shift-and-stack precovery (`python/precovery.py`, [precovery.md](precovery.md)) | Multi-season curved linking in Rust; real Roman+ground lens pairs; Gaia's position |
| Run manager | Exists | `survey`: all Gaia DR4 light curves, in sections, with stop/restart ([run-manager.md](run-manager.md)); GCP Spot VM runner, progress page, and auto-restart ([gcp-gaia.md](gcp-gaia.md)) | Other datasets, native cloud object store |

## What the outline was missing

In order of how much trouble each would cause if left late.

1. **Vetting.** At full scale false events are the main product. The Gaia per-CCD pilot found dips in
   about 1.3 of every 1,000 fluxes, a million times the expected real rate. Every detector needs
   rejection rules, known-object checks and a measured false-alarm rate. Faster code produces false
   events faster.
2. **Limits that quietly cut a large run short.** Legacy `diffphot run` measures at most 50,000 stars and saves
   at most 500 stationary events per run by default (streaming `build-ref`/`subtract` is unbounded since PR #29). One Roman detector in the bulge holds about 376,000
   stars ([measured](roman-bulge.md)). `gaiaphot` collects its results in memory. A run
   must report what it dropped.
3. **Images are not light curves.** Gaia delivers measured fluxes. Roman, Hubble and JWST deliver
   images, so they need alignment, subtraction and measurement first. That is most of the work and
   nearly all of the bytes.
4. **Object identity.** Nothing says that a Gaia star and a Roman star are the same. Correlation
   needs a match that moves Gaia positions to the other epoch with proper motion, and copes with several Roman
   stars inside one Gaia source.
5. **Coverage and non-detections.** "Not seen" only means something if we know the place was observed,
   when, and how deep. Correlation and any rate estimate need this. It cannot be rebuilt from an event list.
6. **Moving objects have no fixed source.** A TNO is a different place in each image. It needs a table
   of single detections that is kept, not only the events that one run managed to link.
7. **Comparable fluxes and times.** Relative flux loses the absolute brightness, filters differ
   between telescopes, and Gaia times are TCB while `diffphot` writes TDB, 20 to 25 s apart.
   Matching one event from two places also needs each observer's position.
8. **Completeness.** Recovery of fake events exists for single steps. A full run needs fakes that
   travel through the whole chain, or a null result cannot be interpreted.
9. **Provenance.** Roman data will be reprocessed. Each output needs the input file versions, code
   version and settings, so that only stale sections are redone.
10. **Datasets not on the list.** TESS, Kepler and K2 are in the same public bucket as Roman, Hubble
    and JWST. They have thousands of known planets, which makes them the best test of the
    transit search. Rubin is in the project goal: its alerts are public, but
    [Data Preview 2](https://dp2.lsst.io/index.html) needs a data-rights account, and
    [Data Release 1](https://rubinobservatory.org/for-scientists/resources/early-science) is
    expected between July and November 2028.
11. **Automatic checks.** `scripts/ci.sh` runs Clippy, Rust tests, link checks, shell tests, and offline Python parity/unit suites locally (PR #87); GitHub Actions auto-triggers remain paused while minutes are exhausted.

## Common photometry

`diffphot`'s run format, version 1, is the starting point, because the viewer already reads it.
Version 2 is settled in [photometry-format.md](photometry-format.md). In short:

| Table | One row per | Main columns |
| --- | --- | --- |
| `exposures` | Exposure and detector | Dataset, instrument, filter, times, footprint, depth, observer position, input file and version |
| `sources` | Star or galaxy in one dataset | Dataset, native identifier, position and its epoch, proper motion, reference flux |
| `measurements` | Source and exposure | Time (TDB), flux and error in µJy, relative flux, flags |
| `detections` | Detection in one image | Position, time, flux, shape. Includes those not linked to anything |
| `events` | Event | Detector used, kind, time range, significance, vetting result, source if there is one |
| `objects` | Physical object | Links to `sources` in every dataset, with match probability |
| `links` | Group of events | Hypothesis tested, member events, score, expected false groups |

Rules:

* Keep the native flux next to the converted one. Converting between filters depends on the star's colour.
* Identifiers include the dataset. `diffphot` event identifiers come from rounded sky positions, so
  the same place in two runs shares one identifier.
* Gaia is not copied into `measurements` in full. A reader presents Gaia's files in this shape while
  streaming, and only stars with an event are saved.

## Code layout

| Crate | Content |
| --- | --- |
| `photdata` | Schema, times, readers and writers shared by all crates |
| `gaiaphot` | Split over time: Gaia access stays, the kernels move to a crate without "gaia" in its name |
| `diffphot` | Image photometry, one reader per telescope |
| `correlate` | Event linking. Object matching is in `photdata` |
| `followup` | Hubble and JWST measurements of places and events found elsewhere |
| `survey` | Run manager |
| `changes` | Standalone secular-variability pass (changing eclipses, vanished stars, lasting steps) across Gaia DR4 and common v2 stores ([changes.md](changes.md)) |
| `eventview` | Same `EventSource` trait, plus linked events |

The split can wait until a second dataset needs it. The schema cannot, since every later stage reads it.

## Correlation

"Multi-event correlation" covers different problems that share little beyond the tables:

| Question | Events linked | Verdict so far |
| --- | --- | --- |
| Do two surveys see the same star vary? | Same object, any time | Straightforward once objects are matched |
| How far and how massive is a lens? | One brightening seen from two places | Works for free-floating planets; done once with Gaia and ground data |
| Is this one TNO crossing many stars? | Dips along a track | Blind linking needs six clear dips. The body's own light fills them, so almost nothing at 42 au qualifies |
| Is this known TNO dimming stars? | Dips at predicted places | Works in simulation from about 50 km |
| Is this one moving object? | Image detections on several nights | Works: 232 XMM-LSS movers and 3 solved DECam orbits ([slow-movers.md](slow-movers.md), [precovery.md](precovery.md)) |

A free-floating planet will not cross a second star in our data, so events at different stars should
not be linked to look for one. Numbers and limits are in [correlation.md](correlation.md).

Correlation runs over the whole event list, not section by section, because tracks cross borders. It is
affordable only if vetting has already cut the list down.

The viewer shows linked light curves, a sky map of the linked events and the predicted track. It
holds the full event list in memory, which suits thousands of events, not billions.

## Hubble and JWST are different

They point at chosen targets instead of repeating a survey, so few fields have enough visits for a
light curve. Visits differ in roll angle, filter and exposure time.

`followup` covers the start of both, from the archive's catalogues of single visits and its light curves. See [followup.md](followup.md).

* **Hubble:** another source is the [Hubble Catalog of Variables](https://archive.stsci.edu/hlsp/hcv), which
  has light curves of 3.7 million sources and 84,428 variable candidates.
* **JWST:** start from its time-series observations of transiting planets, or use it to look at an
  event found elsewhere. A blind search has little to work on.

Both are better as follow-up of Gaia and Roman events than as search surveys.
