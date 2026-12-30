# Plans

## Can we run through all of the data?

For Gaia DR4, yes: weeks on one small machine, or a day or two on a large one. For Roman, yes for the compute,
provided it runs next to the data. "Measured" means timed or listed on 29 December 2026; the rest is
scaled from that.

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
* One detector over a full season is about 8,400 images. `diffphot` needs 6 bytes of scratch per pixel and image,
  or 840 GB. It needs a mode that builds the reference once and then adds images.
* The transit search on dense light curves is where we only match astropy on one core. For Roman
  planets, this is the kernel to speed up, not Lomb-Scargle.
* Science operations [start on 1 January 2027](https://roman-docs.stsci.edu/roman-news-hub/roman-data-access-faq).
  Until bulge data arrives, the commissioning series are the test data.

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

**Decided:** long runs start on Alex's own computer, and may move to cloud machines later. What follows from that:

* **Gaia comes first.** It is the full dataset that fits a home machine. Roman stays at test fields until the cloud step.
* **Stream, do not store.** The columns used are about 4.7 TB to download, but only the sections in progress
  need disk space. Results take about 0.4 TB at one row per star, or far less if quiet stars are only counted.
* **The computer is strong enough.** 12 cores (Ryzen 9 5900X), 64 GB of memory and 1.6 TB of free disk. Scaled by cores from
  the measured 24 days on 4, the full run with periods takes roughly 8 days. The 1% sample will replace this estimate. Its RTX 3080 is not used yet.
* **Survive interruptions.** The computer will sleep, restart and be used for other things. The run
  manager must resume by itself, and take limits on cores, disk and download speed.
* **Keep the way to the cloud open.** A section must depend only on its manifest row, and all file access must go
  through one interface that can later point to a bucket. Moving then means starting the same program on
  several machines.


| Place | Gaia | Roman | Notes |
| --- | --- | --- | --- |
| Own computer | Good: weeks at 4 cores, days at 16 or more | Test fields only | Free, but limited by the home connection |
| Rented cloud machine in `us-east-1` | Good | Best: the public bucket is in that region | Paid. Interruptible machines are cheaper and suit restartable sections |
| University or shared cluster | Good | Depends on its connection | Needs job scripts |
| Roman Research Nexus | No | Worth asking about | STScI's own platform next to the data; limits not checked |
| Hosted coding session | 1% pilot at most | Test fields only | 4 cores and temporary disk |

## Order of work

Each step is useful by itself.

1. **Automatic checks** on every pull request: Rust tests and `validate.py` on a small saved sample.
2. **Gaia events in the viewer:** the common tables exist, and `eventview` should open them.
3. **A 1% Gaia run,** on Alex's computer. The [run manager](run-manager.md) is built. Compare with Gaia's own variable star tables, which include
   transits and microlensing, and filter with its `SpuriousSignal` table (180 GB).
4. **Full Gaia run,** if the 1% gives a believable false-alarm rate.
5. **TESS or Kepler light curves,** to show that the transit search recovers known planets, and a faster
   dense transit search.
6. **Roman at scale:** growing references, all detectors, no silent limits. This is when cloud machines in `us-east-1` are needed.
7. **Object matching, then correlation.** Built ([correlation.md](correlation.md)). Next: one real brightening seen from
   two places, real TNOs at predicted positions, and a second night for the four slow movers.
8. **Hubble and JWST** as follow-up of events: built ([followup.md](followup.md)). Next: run it on vetted events, and Rubin alerts for slow movers.

## Open questions

* **How fast is the home connection?** The full Gaia run needs about 6 MB/s on average to finish in 8 days, and 4.7 TB may exceed a data cap.
* **Which target leads?** Gaia first favours variable stars and a proof of scale. Free-floating planets
  and TNOs need Roman, so they favour moving steps 6 and 7, and the cloud, up.
* **Is there Rubin data-rights access?** Without it, only alerts and published orbits are usable.
