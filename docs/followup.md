# Hubble and JWST follow-up

`followup` answers two questions about a place or an event found elsewhere: did Hubble or JWST look there, and what did they measure?
It reads the archive's own catalogues and light curves in the public bucket, not images, and writes the
[common tables](photometry-format.md).

```sh
alias followup=target/release/followup
followup index-hubble                                                   # once: where and when every visit looked
followup events --dataset gaia_dr4                                      # which events lie where Hubble or JWST looked
followup hubble --ra 5.6604 --dec -72.0678 --radius 60 --section tuc    # light curves of the stars there
followup jwst --program 1366                                            # JWST's light curves of one program, or of all
```

The results are datasets `hst` and `jwst`, so `photdata coverage`, `gaiaphot lightcurves` and `gaiaphot events` read them as usual.

| Step | Size | Time |
| --- | --- | --- |
| `index-hubble` | 113,138 catalogues of ACS and WFC3, 14 MB saved | 9 min |
| `hubble`, 47 Tucanae, 1 arcmin, two filters | 161 visits, 573,326 measurements | 8 s |
| `jwst`, all programs | 577 stars and filters, 4.4 million measurements | 23 s |

## Hubble

The archive makes a star catalogue for every visit and filter. `hubble` joins those of one place: it takes out the shift of each visit
and its overall brightness offset, both measured from the stars, and keeps stars seen in at least three visits (`--least`).

**Check against known variables.** Gaia lists 44 RR Lyrae stars in the core of the cluster M15 that 43 visits in F275W cover. All 44 are found, half within
0.04 arcsec of Gaia's place. A blind period search on the Hubble points gives Gaia's period within 0.5% for 41 of them, typically within 0.02%.
Two of the other three pulsate in two modes, and Hubble picked the other mode.

**Use on events.** Of 300 events that `diffphot` found in Roman's Large Magellanic Cloud field, 246 lie where Hubble looked.

* **One point per visit.** Exposures within a visit are combined by the archive, so changes over hours are lost.
* **Scatter is 1.4 to 1.9%** for bright steady stars in 47 Tucanae, against catalogue errors of 0.05 to 0.3%. The extra scatter is measured
  in each filter and added to the errors.
* **Brightness** is within a small circle, without the light outside it. Do not compare it with other telescopes directly.
* **Doubtful detections** (HAP flag bits 2, 4, 16, 32, 64, 128: saturated, hot pixel, near a saturated star or edge, bleeding, or cosmic ray; `hubble.rs:183-184,385`) are flagged 16. In 47 Tucanae, stars brighter than magnitude 19 are unreliable in long exposures.
* **At least five common stars** are needed to line up a visit. A lone star in an empty field fails; try a larger `--radius`.
* **Fast stars are lost.** Detections more than 0.08 arcsec apart count as two stars.
* **Outlines are circles** the size of the whole detector around the pointing. "Looked there" can be wrong near the edge, and when only
  part of the detector was read.
* A star that a visit did not detect leaves no row.

This replaces the Hubble Catalog of Variables that was planned: its host is blocked in the hosted session, and these catalogues include newer visits.

## JWST

Light curves of time series, mostly transiting planets. Spectra are summed over wavelength by the archive, so their flux only compares with
itself. Those come without errors; `jwst` measures them from the scatter between neighbouring points.

**Check against known planets.** For 61 planets with depths in the NASA Exoplanet Archive, the depth was measured at the predicted time,
as the drop against a straight line through the points before and after:

| Instrument | Light curves | Found over known depth: median (middle 68%) |
| --- | --- | --- |
| NIRISS, order 1 | 28 | 0.98 (0.89 to 1.07) |
| NIRISS, order 2 | 28 | 0.96 (0.79 to 1.15) |
| NIRSpec G395H, detector 2 | 33 | 0.96 (0.85 to 1.06) |
| NIRSpec PRISM | 22 | 0.91 (0.48 to 1.04) |
| MIRI | 17 | 0.92 (-0.22 to 1.00) |
| NIRSpec G395, detector 1 | 6 | useless, 7 to 77 |

* The depth differs a little with wavelength, so a ratio near 1 is what to expect, not exactly 1.
* **Do not trust NIRSpec G395 on detector 1.** The archive's sum there is around zero. Curves at or below zero are left out, but some slip through.
* PRISM curves of bright stars are saturated in part and come out too shallow.
* 147 files are left out, because the archive gives only instrument counts, no positive sum, or a missing pointing header (`jwst.rs:125-129`). Program scanning covers prefixes `jw00`–`jw19` (`00000–19999`; `jwst.rs:112`).
* Image catalogues of JWST are not used, because they carry no time.
