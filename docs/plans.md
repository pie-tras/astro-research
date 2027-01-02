# Plans

## Can we run through all of the data?

For Gaia DR4, yes: weeks on one small machine, or a day or two on a large one. For Roman, yes for the compute,
provided it runs next to the data. "Measured" means timed or listed on 29 December 2026; the rest is
scaled from that.

> **Status update (2 January 2027):** Several bottlenecks in the 29 December 2026 baseline below are now resolved — streaming `diffphot build-ref` / `subtract` (PR #29, proven across 5 Roman LMC SCAs / `1.62M` stars), Roman bulge alignment/live-follow (`align.rs`, `follow.rs`, PR #89), crowded-field empirical ePSF photometry (`psf.rs`, `--phot psf`, PR #90), CPU SIMD dense BLS + Fast Folding Algorithm + shared-spread NUFFT (PR #28), `wgpu` GPU Lomb–Scargle `--gpu auto` (PR #22), `lens_events` cross-star/baseline vetting (PR #88), faster `microlens --only-events` pre-filtering (PR #92), `eventview` multi-band/vetting/`>20k` scale (PR #91), catalogue-first Roman XMM-LSS TNO linking (`232` movers, [slow-movers.md](slow-movers.md)), and multi-season DECam orbit precovery ([precovery.md](precovery.md)). Full-sky Gaia DR4 runs on a GCP Spot CPU VM ([gcp-gaia.md](gcp-gaia.md)) to avoid residential 4.7 TB data caps. Historical 29 December benchmark numbers below are kept for reference.

### Gaia DR4 light curves

| Quantity | Value | Basis |
| --- | --- | --- |
| Size | 7.07 TB in 33,470 files | Measured, ESA's file list |
| Needed for a G-band search | About 1.5 TB | Column sizes in 4 files, 19 to 25% |
| Download, one connection | 20 MB/s: 4 days for everything, 1 day for the G columns | Measured on 4 files |
| Statistics only (`--fmax 0`) | 0.25 s per file: under 3 hours | Measured on 2 files, 4 cores |
| Statistics and period search | 54 s per file: 21 days on 4 cores, or about 2,000 core-hours | Measured on 2 files |
| The same with astropy | About 6 years on 4 cores; about 1 year with its faster mode | From the 108x benchmark |
| Transit search, 5,000 periods | About 11,000 core-hours | 13.7 ms per star, 2.8 billion stars |
| Output, one row per star | About 0.4 TB | Measured on 2 files |

These are early figures for the G band alone. The run manager also reads BP and RP and saves more, so its
[measured needs](run-manager.md#what-it-needs) replace them for planning: 4.7 TB to download and about 630 GB of results.

So the period search fits in about 32 hours on 64 cores. At a listed
[$0.18 per hour for 4 virtual cores](https://aws-pricing.com/us-east-1.html), renting that is
around $90, before storage. The figures rest on two of 33,470 files.

**Running the cheap step first helps less than hoped.** Keeping only stars with `chi2_red` above 2 kept at
least 99% of the strongest periodic signals (false-alarm probability below 1e-6), but still left 31% and 71%
of the points in the two files. That saves a factor of 1.4 to 3. A better cut needs error bars
corrected by brightness and region.

### Roman

| Quantity | Value | Basis |
| --- | --- | --- |
| All data | About [1.4 TB per day](https://www.stsci.edu/contents/newsletters/2026-volume-43-issue-01/roman-delivering-data-that-unlocks-discovery) | STScI |
| One level 2 image, one detector | 207 MB | Measured, public bucket |
| Large Magellanic Cloud series | 15,570 images, 3.2 TB | Measured, program 1018 |
| One 70-day bulge season (6 fields × 18 SCAs) | About 900,000 L2 images, ~190 TB (~31 TB / ~151k images per 18-SCA field) | ~1.7 square degrees every 12.1 minutes |
| Subtract and measure one season (early 50k-star estimate) | About 600 core-hours | 130 images in 75 s on 4 cores (`diffphot`); see [roman-bulge.md](roman-bulge.md#what-a-season-costs) for measured 376k-star bulge timings |
| Download one season at 20 MB/s | Over 100 days | Compute must go to the data |
| Transit search, stars to magnitude 21 (pre-PR #28 BLS) | About 1,400 core-hours per 5,000 periods | 152 ms per star, about 33 million stars (CPU FFA / SIMD BLS now >50x faster on regular cadences) |

* The early compute row above assumed 50,000 stars per detector. Real bulge detectors measure ~376,000 stars
  each ([roman-bulge.md](roman-bulge.md)).
* One detector over a full season is about 8,400 images. `diffphot` originally needed 6 bytes of scratch per pixel and image,
  or 840 GB. **Done (PR #29):** `diffphot build-ref` and `diffphot subtract` (`streaming.rs`) build the reference once and stream images with bounded RAM.
* The transit search on dense light curves was where we only matched astropy on one core. **CPU done (PR #28):** fused SIMD dense `bls` and AVX-512/AVX2 Fast Folding Algorithm (`ffa.rs`) are merged; Rust [detrending](detrending.md) exists as a library; GPU FFA remains open.
* Science operations [start on 1 January 2027](https://roman-docs.stsci.edu/roman-news-hub/roman-data-access-faq).
  Until the first bulge season, the commissioning series are the test data: the LMC (`5` of `18` detectors searched) and six bulge fields of program 1054 (rehearsed on `wfi05`/`wfi11` in [roman-bulge.md](roman-bulge.md)).

### Hubble and JWST

Both archives are in the same public bucket. We did not total them: a one-minute listing covered only
a small part of each, 5.6 TB and 8.8 TB. Size is not the limit there, since few fields have many visits.

## How a long run should work

Mostly as proposed, sections of data through each step in long sessions, with one change. Take each
section **through all steps before starting the next**, instead of the whole dataset
through one step at a time. The raw data then never has to be stored, and a mistake shows up in the
first hour. Only object matching and correlation wait for all sections.

1. **Section.** One Gaia file, or one Roman field, detector, filter and season. Small enough to redo.
2. **Manifest.** A table with one row per section: input version, code version, settings, state,
   counts, time taken and error.
3. **Work.** Stream the needed columns, search, vet, and write events plus one summary row per star.
4. **Finish.** Write to a temporary name, rename, then mark the section done. A stopped run loses at most the
   sections in progress, and running the same command again continues it.
5. **Check as it goes.** Put fake events into a small share of stars in every section. Stop if recovery,
   event rate or error rate leaves its expected range.
6. **Merge.** Match objects and correlate events over all sections.

Work up in steps: one file, then about 1% of the sky spread over crowded, sparse, ecliptic and polar
regions, then everything. Decide the thresholds on the 1% and do not change them for the full run.

### Where to run

**Updated 2 January 2027:** Long runs originally planned to start on Alex's own computer; in practice, the **full 100% Gaia DR4 run moved to a GCP Spot CPU VM** (`europe-north1-a`, `--gpu off`, free GCP ingress, ~\$30–\$40 under AI Ultra credits) via [scripts/gcp_gaia_run.sh](../scripts/gcp_gaia_run.sh) ([gcp-gaia.md](gcp-gaia.md)) to avoid residential 4.7 TB data caps.

* **Gaia comes first.** It is the full dataset that fits on one Spot VM (`~630 GB` of results with PR #53; earlier `0.4 TB` was G-band only). Roman stays at commissioning fields until bulge data arrives.
* **Stream, do not store.** The columns used are about 4.7 TB to download, but only the sections in progress
  need disk space. Results take about 630 GB (see [run-manager.md](run-manager.md#what-it-needs)).
* **Local workstation.** 12 cores (Ryzen 9 5900X), 64 GB of memory and 1.6 TB of free disk, plus RTX 3080 (supported by `gaiaphot::ls_gpu` `--gpu auto`, PR #22) for development, CI, and Roman commissioning tests.
* **Survive interruptions.** Both local and Spot VM runs resume automatically by section, with atomic `.part`+`rename` writes and manifests.
* **Keep the way to the cloud open.** A section depends only on its manifest row, and all file access goes
  through one interface that can later point to a bucket. Moving then means starting the same program on
  several machines.


| Place | Gaia | Roman | Notes |
| --- | --- | --- | --- |
| Own computer | Good (local dev / re-runs, RTX 3080 supported via `--gpu auto`) | Test fields only | Free, but limited by home broadband / 4.7 TB data cap |
| GCP Spot VM (`europe-north1-a` / `us-east4`) | **Active:** full DR4 CPU run (`~$30–$40`) | Commissioning / multi-SCA tests | Free GCP ingress; AI Ultra / Free Trial credits ([gcp-gaia.md](gcp-gaia.md)) |
| Rented cloud machine in `us-east-1` | Good | Best for full bulge seasons (public bucket in-region) | Paid. Interruptible machines suit restartable sections |
| University or shared cluster | Good | Depends on its connection | Needs job scripts |
| Roman Research Nexus | No | Worth asking about | STScI's own platform next to the data; limits not checked |
| Hosted coding session | 1% pilot at most | Test fields only | 4 cores and temporary disk |

## What comes next

Agreed on 1 January 2027 (updated 2 January 2027). Two dates set the order: the end of the Gaia run and the start of Roman's first bulge season.

* **The first bulge season is planned for 12 February to 24 April 2027** ([STScI, subject to change](https://roman-docs.stsci.edu/roman-community-defined-surveys/roman-observations-in-the-first-two-years-of-science-operations)). Images are planned to be [public within 48 hours](https://conference.ipac.caltech.edu/roman2026/files/McEnery_Roman_overview.pdf).
* **Bulge images to practice on are public now:** program 1054 (`roman/public/1054/L2` in the `stpubdata` bucket) took six bulge fields on 15 and 29 September 2026, with 45 `F146` images per detector in each (counted for `wfi05`). That is too few to find events, but enough to test crowded fields.

| | Work | When |
| --- | --- | --- |
| 1 | Let the [Gaia run](gcp-gaia.md) finish. Change nothing in `survey` | To about 10 January; its time limit ends on 18 January |
| 2 | **Roman bulge rehearsal: [first results](roman-bulge.md).** `diffphot` (with `align.rs`, `follow`/`join`, and `--phot psf`), `lens_events` vetting (PR #88), and faster `microlens --only-events` (PR #92) hold up in crowded fields. [`bulge_vet.py`](bulge-vetting.md) compares candidates with OGLE/VVV variables and movers. Still to do: run it on the rehearsal, and a multi-week test | Now to 12 February |
| 3 | After Gaia: export, bright-star step, rank the events. Then the [`changes`](changes.md) pass: eclipses that stop, stars that vanish | Mid-January |
| 4 | Merge PR #77 (binary lenses) when the Gaia run has ended and step 2 gives a believable false-alarm rate. Use it on Roman first | Before 12 February |
| 5 | Follow Roman's first bulge season as its images appear, starting with a few detectors | From 12 February |
| 6 | Small repairs: unused tests into `scripts/ci.sh`, stale libraries in `python/`, post-run helper tests (`bright_stars.py`, `quiet_dips.py`) | **Done (PR #87)** |
| 7 | Transit detrending, then a benchmark on TESS or Kepler planets. In the LMC, `wfi05` and `wfi09` at most, since others have searched all 18 detectors | Later |
| - | LIGO and gravitational collapse: [parked](naked-singularities.md#steps-and-when-to-stop) | When someone publishes a signal shape |

Why Roman's bulge comes before transits: short lensing events and lenses made of two bodies are what this project is after, and the bulge is where they are. Many teams already search for transits.

A full 6-field season is about 190 TB (~31 TB per 18-SCA field), so it will not be searched whole. One detector in one field takes an estimated 0.9 TB of downloads and ~5.1 hours on 4 cores fitting every star — or **~2.3 hours** (`2 h` `build-ref` + circular-aperture `subtract`, ~3× slower with `--phot psf`, plus `20 min` lens search if few stars drift) with `microlens --only-events` ([measured on 35 images](roman-bulge.md#what-a-season-costs)).

### Proposed follow-on investigations (2 January 2027)

Ranked external updates and original follow-on checks surveyed after `dff31fc`.
These are proposals from a review. None of them is decided yet.

| Priority | Investigation | Status |
| ---: | --- | --- |
| 1 | Field 6 Galactic Center rehearsal (`P1054`, `--phot psf` + `align` + `--only-events`) + OGLE/VIRAC2/`#6503`/`roman-1054-bulge-ir-variables-wfi02-05` variable-star rejection ahead of 12 Feb GBTDS | Proposed |
| 2 | Chromatic ePSF (`P1` color term) + `DATA + DUMO` + `romancal` issue 2635 weight-mask guard to reduce the `0.8%` bright-star floor | Proposed |
| 3 | Independent audit of Rubin & Szapudi's 8 `arXiv:2612.34368` LMC PBH candidates (incl. `WFI06 47526` = `slow-events.csv #36` Program 1006 3rd visit) + full-`WFI01` `--phot psf` blended-EB sweep calibrated on Skydex `#6556` | Proposed |
| 4 | `precovery.py joint` two-season DECam orbits for Bolin+ (`arXiv:2612.51135`) `91–100 au` candidates (`RM000437`, `RM000477`, `RM000546`) & `R1400-E2` | Proposed |
| 5 | Full-sky PR #77 `anomalous_lens` + `lens_events` rescreen vs `arXiv:2612.04044` (1,360 DR4 events) & `arXiv:2612.06217` dark lenses | Proposed, after the full Gaia run ends (~10 Jan) |
| 6 | Fresh Dec 31 Roman P1098 audit (`#6614` distant-mover excess & `#6186` 8 stare-field shallow dips) | Proposed |
| 7 | Gaia DR4 `changes` + HST/JWST `followup` + epoch-image nuclear-offset triage extending `arXiv:2612.51160` (`AT 2019ppm`) | Proposed, after the full Gaia run ends (~10 Jan) |
| 8 | Real-data multi-observer parallax benchmark (K2 C9) + `followup` archival check on `roman-j174700`/`j175114` | Proposed |
| — | LIGO / vacuum collapse / naked singularities (no observable templates in `dexes-org/skydex` or arXiv; O4c/GWTC-6.0 is CBC-only) | **PARK** |

## Where everything stands

For the canonical per-stage status of every crate and pipeline, see [architecture.md](architecture.md#what-exists). For engineering work-package progress across Phases 1–3, see [roadmap/README.md](roadmap/README.md).

## Open questions

* **Is there Rubin data-rights access?** Without it, only alerts and published orbits are usable.
* **How do the tools behave over weeks?** The bulge rehearsal covers 5 hours. Stars that vary all the time, and the cost of a whole season, are only estimated.
