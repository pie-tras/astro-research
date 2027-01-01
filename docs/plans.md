# Plans

## Can we run through all of the data?

For Gaia DR4, yes: weeks on one small machine, or a day or two on a large one. For Roman, yes for the compute,
provided it runs next to the data. "Measured" means timed or listed on 29 December 2026; the rest is
scaled from that.

> **Status update (1 January 2027):** Several bottlenecks described in the 29 December 2026 baseline below are now resolved — streaming `diffphot build-ref` / `subtract` (PR #29, proven across 5 Roman LMC SCAs / `1.62M` stars), CPU SIMD dense BLS + Fast Folding Algorithm + shared-spread NUFFT (PR #28), `wgpu` GPU Lomb–Scargle `--gpu auto` (PR #22), catalogue-first Roman XMM-LSS TNO linking (`232` movers, [slow-movers.md](slow-movers.md)), and multi-season DECam orbit precovery ([precovery.md](precovery.md)). Full-sky Gaia DR4 moved from home broadband to a GCP Spot CPU VM ([gcp-gaia.md](gcp-gaia.md)) to avoid residential 4.7 TB data caps. Historical benchmark numbers below are kept for reference.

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
| One 70-day bulge season | About 900,000 images, 190 TB | 1.7 square degrees every 12.1 minutes |
| Subtract and measure one season | About 600 core-hours | 130 images in 75 s on 4 cores (`diffphot`) |
| Download one season at 20 MB/s | Over 100 days | Compute must go to the data |
| Transit search, stars to magnitude 21 | About 1,400 core-hours per 5,000 periods | 152 ms per star, about 33 million stars |

* The compute estimate assumes that time grows only with the number of images, at 50,000 stars each.
  Bulge fields have several times more. It also ignores waiting for storage.
* One detector over a full season is about 8,400 images. `diffphot` originally needed 6 bytes of scratch per pixel and image,
  or 840 GB. **Done (PR #29):** `diffphot build-ref` and `diffphot subtract` (`streaming.rs`) build the reference once and stream images with bounded RAM.
* The transit search on dense light curves was where we only matched astropy on one core. **CPU done (PR #28):** fused SIMD dense `bls` and AVX-512/AVX2 Fast Folding Algorithm (`ffa.rs`) are merged; Rust detrending and GPU FFA remain open.
* Science operations [start on 1 January 2027](https://roman-docs.stsci.edu/roman-news-hub/roman-data-access-faq).
  Until bulge data arrives, the commissioning series are the test data (5 of 18 LMC SCAs searched so far).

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

**Updated 1 January 2027:** Long runs originally planned to start on Alex's own computer; in practice, the **full 100% Gaia DR4 run moved to a GCP Spot CPU VM** (`europe-north1-a`, `--gpu off`, free GCP ingress, ~$30–$40 under AI Ultra credits) via [scripts/gcp_gaia_run.sh](../scripts/gcp_gaia_run.sh) ([gcp-gaia.md](gcp-gaia.md)) to avoid residential 4.7 TB data caps.

* **Gaia comes first.** It is the full dataset that fits on one Spot VM (`~630 GB` of results with PR #53; earlier `0.4 TB` was G-band only). Roman stays at commissioning fields until bulge data arrives.
* **Stream, do not store.** The columns used are about 4.7 TB to download, but only the sections in progress
  need disk space. Results take about 630 GB (see [run-manager.md](run-manager.md#what-it-needs)).
* **Local workstation.** 12 cores (Ryzen 9 5900X), 64 GB of memory and 1.6 TB of free disk, plus RTX 3080 (now supported by `gaiaphot::ls_gpu` `--gpu auto`, PR #22) for development, CI, and Roman commissioning tests.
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

## Order of work

Each step is useful by itself.

1. **Automatic checks — Done locally (PR #19):** `./scripts/ci.sh` runs Clippy, Rust tests, doc links, and offline parity checks; GH Actions automatic triggers are paused on quota.
2. **Gaia events in the viewer — Partial:** `eventview --store` opens linked events (`PR #12`); plain image-less `survey` curves still lack a viewer adapter.
3. **A 1% Gaia run — Done:** `335` files searched by both `survey` and `changes` ([rare-events.md](rare-events.md), [changes.md](changes.md)), and northern dips cross-checked against ZTF DR24 ([ztf.md](ztf.md)).
4. **Full Gaia run — Active (Spot GCP):** Running on GCP Spot VM via [gcp-gaia.md](gcp-gaia.md); offline `anomalous_lens` post-run screen is ready in open PR #77.
5. **TESS or Kepler light curves — Partial:** Fast CPU dense BLS + FFA kernels landed (`PR #28`); Rust detrending and TESS/Kepler planet recovery benchmark remain open.
6. **Roman at scale — In progress (`5 / 18` LMC SCAs done):** Streaming references and unbounded star catalogs landed (`PR #29`); `1.62M` LMC stars searched across `WFI01`/`WFI13`/`WFI04`/`WFI06`/`WFI08` (`116` Skydex variables posted). Remaining `13` LMC SCAs and Rust ePSF/roll-drift handling open.
7. **Object matching, then correlation — Built & active:** Real TNOs recovered (`232` XMM-LSS movers, [slow-movers.md](slow-movers.md)) and multi-year DECam orbits solved (`RXL0182`, `RXL0204`, plus `RXL0158` in open PR #79; [precovery.md](precovery.md)). Gaia+ground FFP parallax yielded an honest null (`~0.02` expected).
8. **Hubble and JWST — Built & applied ([followup.md](followup.md)):** Validated against `44/44` M15 RR Lyrae, `61` JWST transits, and legacy Roman LMC leads. Next: Rubin alert precovery adapter.

## Open questions

* **How fast is the home connection?** The full Gaia run needs about 6 MB/s on average to finish in 8 days, and 4.7 TB may exceed a data cap.
* **Which target leads?** Gaia first favours variable stars and a proof of scale. Free-floating planets
  and TNOs need Roman, so they favour moving steps 6 and 7, and the cloud, up.
* **Is there Rubin data-rights access?** Without it, only alerts and published orbits are usable.
