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

*Canonical current-state summary (last checked 2 January 2027, post-PR #92).*

| Stage | Status | Today | To reach the target |
| --- | --- | --- | --- |
| Gaia input | Exists | Cones, lists, and full-sky HTTP-range streaming (DR3 and DR4) | Join `SpuriousSignal` table |
| Roman input | Exists | Level 2 images from the public bucket, streaming per detector and filter (`5/18` LMC SCAs searched; program 1054 crowded bulge rehearsal on `wfi05`/`wfi11` in [roman-bulge.md](roman-bulge.md)) | Multi-week bulge seasons (from 12 Feb 2027), multi-roll and multi-season joining |
| ZTF input | Exists | Images around one position; bulk DR24 Parquet light-curve reader (`photdata import-ztf`, `ztf_stars.py`) | Scale beyond the 10k-star pilot and dip cross-checks |
| Hubble, JWST input | Exists | `followup`: [catalogues and light curves](followup.md) of the archive | Images, where the catalogues are not enough |
| Image photometry | Exists | `diffphot`: streaming `build-ref`/`subtract` (`streaming.rs`), star-measured per-image alignment and live-field tracking (`align.rs`, `follow.rs`, `join`), spatially varying Anderson–King empirical ePSF + crowded-field forced photometry (`psf.rs`, `--phot psf`), and dither fixes (PRs #52, #55, #89, #90) | Native roll-drift handling (currently Python prototype for rolling visits), joining `zogy.rs` (library only) to the pipeline, and 18-SCA orchestration |
| Common photometry | Exists | `photdata`: [shared tables](photometry-format.md), with converters for Gaia DR4, [ZTF light curves](ztf.md), `diffphot`, and `followup` | HATS v3 partitioning, object-store backend |
| Detection: periodic | Exists | CPU + `wgpu` GPU Lomb–Scargle (`ls_gpu.rs`), SIMD dense BLS and Fast Folding Algorithm (`ffa.rs`, PR #28) | Joining `detrend.rs` ([detrending.md](detrending.md), library only) to a transit CLI, TLS, events as output |
| Detection: one-time | Exists | Box-shaped dips and brightenings, false-event + bright-star streak filter (PR #53), microlensing/flare fits with brightening pre-filter (`lens.rs`, PR #92), and section-wide coincidence + baseline-activity vetting (`lens_events.rs`, PR #88) | Joining events across sections; binary lens search (PR #77, on hold until the Gaia run ends) |
| Detection: in images | Exists | New, variable and moving sources; unbounded star catalog in streaming mode | Linking over more than one run; GPU shift-and-stack |
| Event viewer | Exists | `diffphot` runs, `photdata` v2 stores (light curves without images), `PERPLANE` cutouts, multi-band overlaid curves on TDB with off-scale edge arrows, `>20,000` event filtering/capping (`--limit`, `--include-rejected`), persistent human vetting (`labels.jsonl`), linked events, and simulated events (PR #91) | Direct ASDF / compressed FITS viewing, remote range-fetched cutouts, async `>100k` indexing |
| Object identity | Exists | `photdata match`: Gaia to one other dataset, one filter at a time | Non-Gaia anchors; joining overlapping detectors and filters |
| Correlation and its viewer | Exists | `correlate` + `eventview` link view ([correlation.md](correlation.md)); 232 XMM-LSS movers ([slow-movers.md](slow-movers.md)); multi-season DECam shift-and-stack precovery (`python/precovery.py`, `RXL0182` & `RXL0158` orbits, [precovery.md](precovery.md)) | Multi-season curved linking in Rust; real Roman+ground lens pairs; post-Jan-2025 spacecraft ephemerides |
| Run manager | Exists | `survey`: all Gaia DR4 light curves, in sections, with stop/restart ([run-manager.md](run-manager.md)); GCP Spot VM runner, progress page, and auto-restart ([gcp-gaia.md](gcp-gaia.md)) | Other datasets (`SectionPipeline`), native cloud object store |

## Design requirements (and what still needs work)

Originally listed when the pipeline was a rough outline; items marked *solved* are now built, and the rest remain active design goals (see [roadmap/README.md](roadmap/README.md)).

1. **Vetting (active).** At full scale false events are the main product. The Gaia per-CCD pilot found dips in
   about 1.3 of every 1,000 fluxes, a million times the expected real rate. Every detector needs
   rejection rules, known-object checks and a measured false-alarm rate (`vet.rs`, `lens_events.rs`, and `eventview` `labels.jsonl` cover the first layers; [`bulge_vet.py`](bulge-vetting.md) compares Roman bulge candidates with variable-star catalogues and movers, not yet run on real candidates).
2. **Limits that quietly cut a large run short (mostly solved).** Legacy `diffphot run` caps at 50,000 stars and 500 stationary events by default, whereas streaming `diffphot build-ref` / `subtract` is unbounded and measures ~376,000 stars per Roman bulge detector ([roman-bulge.md](roman-bulge.md)) while recording `stars_detected`/`stars_measured`/`stars_dropped` in Parquet metadata. Single-band `gaiaphot microlens` now streams in bounded chunks; multi-band/general `gaiaphot` paths still hold section results in memory.
3. **Images are not light curves (solved for single-roll runs).** Gaia delivers measured fluxes; Roman, Hubble and JWST deliver images. `diffphot` handles alignment, subtraction, and forced aperture/ePSF measurement, which dominates byte volume and compute.
4. **Object identity (partial).** `photdata match` moves Gaia positions to the other epoch with proper motion and handles blends, but still anchors on Gaia one filter at a time; faint Roman stars (`AB ~ 21–28`) need non-Gaia multi-band anchors (`P2.4`).
5. **Coverage and non-detections (solved in schema; scaling open).** `photdata` stores `exposures` footprints and depth (`coverage.rs`), so "not seen" can be checked against actual observations; `photdata index` ([photdata-index.md](photdata-index.md)) skips files by place and star, not yet measured at full Roman scale.
6. **Moving objects have no fixed source (solved in schema).** Single-image detections are persisted in `detections` separately from linked `events` and `links`.
7. **Comparable fluxes and times (partial).** `photdata` stores native fluxes alongside µJy and converts Gaia TCB to TDB (20 to 25 s apart). Two-site lens parallax still needs post-January-2025 Gaia/Roman ephemerides (`obs_x/y/z`).
8. **Completeness (partial).** Synthetic injection-recovery exists for `diffphot`, `survey`, `microlens`, `precovery`, and Roman LMC/bulge runs; end-to-end multi-stage completeness for full bulge seasons remains to be measured.
9. **Provenance (partial).** `survey` manifests and `photdata` sidecar metadata record input versions, code version, and settings; automatic stale-section re-runs for reprocessed Roman releases remain open (`P2.5`).
10. **Datasets not on the list (planned).** TESS, Kepler and K2 are in the same public bucket as Roman, Hubble
    and JWST and provide thousands of known planets for transit benchmarks. Rubin alerts are public, while
    [Data Preview 2](https://dp2.lsst.io/index.html) needs a data-rights account and
    [Data Release 1](https://rubinobservatory.org/for-scientists/resources/early-science) is
    expected between July and November 2028.
11. **Automatic checks (solved locally).** [`scripts/ci.sh`](../scripts/ci.sh) runs Clippy, Rust tests, doc/findings link checks, shell tests, and all offline Python parity/unit suites (see [usage.md](usage.md#check-and-time-it)). `.github/workflows/ci.yml` runs the same script manually (`push`/`pull_request` triggers paused while Actions minutes are exhausted).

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
| Is this one moving object? | Image detections on several nights | Works: 232 slow movers in Roman XMM-LSS ([slow-movers.md](slow-movers.md)), with multi-year DECam orbits for `RXL0182`, `RXL0204`, and `RXL0158` ([precovery.md](precovery.md)) |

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
