# V1a — Fixed VIM calibration: offline harness and real-data gate

**2026-12-30 · status: reproduces 24 of 24 published fixed-VIM solutions on real DR4 files (section 3); the other gates in section 4 are open**

This implements the first, calibration-only stage of [cross-survey-hypotheses.md](cross-survey-hypotheses.md). It is not a novel astrometric model or a detector approved for a discovery run. Baseline main: `89c7365550d47793b4930728a813eca50cc4d9e7`. No Rust, shared schemas, active Gaia survey, candidate rankings or existing run outputs changed.

## 1. What runs now

[python/vim_calibrate.py](../python/vim_calibrate.py) accepts a frozen, per-source manifest and local Gaia DR4 epoch-astrometry, epoch-photometry and (for published VIMF references) NSS epoch-flag files. The script joins exact source/transit IDs, constructs the native along-scan design, compares nested least-squares models, and writes JSON diagnostics. It has no network access path and cannot initiate a survey.

The DR4 [epoch-astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) gives AL local-plane coordinates in mas, scan angle in degrees, individual CCD times in ns TCB since J2010.0, and the barycentric correction and AL parallax factor per transit. East and north projections are sin(PA) and cos(PA), with time in Julian years from J2017.5. We use the published VIMF regressor g = F_ref/F_i − 1, with F_ref the mean G flux of the visits used (section 3 explains why not `ref_flux_g`). D is in the NSS convention: reference photocentre minus variable component, not the binary separation; no sky-coordinate or position-error ellipse discovery claim is emitted.

The model variants are:

| Variant | Columns / diagnostics |
| --- | --- |
| Five-parameter | Position, parallax, proper motion |
| Constant colour | Five-parameter plus minus colour_factor_al |
| Harmonic/colour null | Above plus third scan-angle harmonics and event-modulated colour factor |
| Fixed VIM | Five-parameter plus g times east and north projections |
| Joint VIM | Harmonic/colour null plus g times east and north projections |

The constant and event colour coefficients are free nuisance parameters. The latter uses a frozen event indicator if specified in the manifest; otherwise a simple flux deviation heuristic (greater than both 3 formal flux errors and 2% of reference). It is not a calibrated epoch wavenumber measurement. For chromatic controls specify event IDs from an independent photometric selection before AL fitting. Test the model against a measured BP/RP or effective-wavenumber proxy later if available. No XP retrieval or modelling in V1a.

Each transit contributes one row, formed by averaging valid CCD observations **and the corresponding design columns**, not treating CCDs as independent measurements. SM is omitted. For published VIMF controls use NSS `al_used` and `al_ccd_used` (`g_used` is false in every VIMF row seen so far); for isolated controls use `used_by_agis_al`. Reject mixed tangent points, duplicate IDs and nonfinite coordinates/weights. The within-transit weighting uses centroid uncertainties; conservatively the visit uncertainty is the weighted RMS CCD uncertainty, without a sqrt(N_CCD) precision gain. Single-star AGIS excess noise is not added in these alternative fits (it may absorb VIM); this is not a reproduction of AGIS or NSS internal covariance/weighting. A future reference-parity check must account for the actual NSS binning, reweighting, epoch exclusions, and colour recipe.

SVD checks rank and conditioning. Require at least three affected transits with adequate scan directions. Fit residual variance for covariance and nominal nested F-test diagnostics; p-values are not calibrated false alarm probabilities. Scan-sector holdouts compare held-out residual improvements and offset stability; they are not independent telescope verification. A second-harmonic flux R² diagnostic is not a rejection threshold.

Output contains reference and verification descriptions, spurious-signal check status as supplied, retained transit IDs, skipped counts, parameter estimates, D covariance, difference from published NSS D, and abstentions. It does **not** decide that a source is physically offset, that calibration passed, or that a candidate is new. Comparison of reference uncertainties and empirical transit-level null calibration remain required.

## 2. Offline validation performed

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s python -p test_vim_calibrate.py -v
```

Eight tests pass (NumPy; one also needs Astropy and is skipped without it; no network). These exercise native-column-shaped synthetic inputs, FITS files laid out like the real ones, visits without a position, the mean-flux reference, exact integer IDs, excluded NSS transit and invalid SM, joint fit with constant/event colour and scan harmonics, covariance, null case, single-event abstention, duplicate rejection and a complete JSON manifest/output round trip. The synthetic fixture deliberately sets AGIS usage false to verify that the NSS selection is used for published controls.

| Synthetic case | Injected D east/north (mas) | Fixed VIM (mas) | Joint VIM (mas) | Joint nominal p |
| --- | --- | --- | --- | --- |
| Offset + nuisance | (30, −20) | (29.19, −23.13) | (29.13, −20.44) | 1.13e−41 |
| Isolated chromatic + nuisance | (0, 0) | (−0.81, −3.13) | (−0.87, −0.44) | 0.738 |
| One affected visit | — | abstains | abstains | — |

These values come from one fixed synthetic seed, not an estimate of population-level completeness, precision or false alarm rate. The simulated profile is linear, not a Gaia LSF model. The more extensive toy in [research_moment_closure.py](../python/research_moment_closure.py) remains separate. No full workspace tests run.

## 3. Real data

### Results, 30 December 2026

`gea.esac.esa.int` answers without an account. It is often busy (503), so repeat a request after a pause. All 108 files together are 6 MB.

**Published stars.** 24 of the 2,841 VIMF solutions, drawn at random, fitted with this script:

| | Fixed VIM | Joint VIM |
| --- | --- | --- |
| Median distance from the published D | 0.009 mas | 0.026 mas |
| Largest distance | 0.035 mas | 0.233 mas |
| Largest distance in units of the fitted error | 0.2 | 1.2 |
| Nominal p < 0.001 | 24 of 24 | 24 of 24 |

The published offsets have a median length of 0.71 mas. These fits use the same measurements as Gaia's, so they check the arithmetic and the conventions. They are not independent evidence.

**Stars that change colour.** 18 RR Lyrae stars brighter than G = 13 without a published VIM solution: none has p < 0.001. The lowest is 0.04 for fixed VIM and 0.007 for joint VIM, which abstains for two of them.
No separate check shows that these stars are single. They vary all the time, so short events remain untested, and 18 stars cannot show a low false-alarm rate.

**The reference flux is the mean, not `ref_flux_g`.** With `ref_flux_g` the offsets came out shorter than published in 22 of the 24 stars, by a median of 3.5%. That column holds the median flux: the two agree within 2% in all 24.
The model description defines the reference as the mean flux, and with the mean of the visits used the difference is gone (median length ratio 1.001). Leave `ref_flux_g` out of the manifest to use the mean.

**What real files look like**, and what the first version of the script got wrong:

* `source_id`, `ra0` and `dec0` are in the FITS header (`SOURCEID`, `RA0`, `DEC0`), not in columns.
* `g_used` is false in every VIMF row of all 24 stars. Requiring it rejected every visit.
* Visits without any position have an empty `obs_time_bary_corr`. They are now skipped and counted; before, one of them stopped the whole star.
* The flags file also holds rows of other solution types, such as `EclipsingBinary`.

<details><summary>Offsets of the 24 stars, east and north in mas</summary>

| Source | Visits | Published | Fixed VIM | Error |
| --- | ---: | --- | --- | --- |
| 2691472458976611072 | 59 | -0.11, 0.37 | -0.10, 0.37 | 0.10, 0.08 |
| 2034173962568626688 | 102 | 0.61, 0.09 | 0.61, 0.10 | 0.04, 0.15 |
| 931892557590355456 | 62 | 0.08, 0.05 | 0.08, 0.05 | 0.02, 0.02 |
| 3116976685762484352 | 74 | 2.58, -2.46 | 2.57, -2.44 | 0.23, 0.17 |
| 5254848888495439488 | 70 | -0.76, 0.38 | -0.78, 0.37 | 0.14, 0.12 |
| 5861539888401093760 | 84 | -0.39, -0.11 | -0.39, -0.11 | 0.06, 0.08 |
| 5322035611623086720 | 82 | -0.38, -0.49 | -0.37, -0.50 | 0.10, 0.12 |
| 2172314301349876352 | 85 | 0.32, -3.05 | 0.33, -3.06 | 0.19, 0.18 |
| 2014632582894430848 | 85 | 0.49, -0.96 | 0.49, -0.96 | 0.16, 0.16 |
| 5343654381062565760 | 101 | -1.90, 1.43 | -1.89, 1.42 | 0.14, 0.17 |
| 2931554430685311360 | 74 | -0.11, 0.43 | -0.11, 0.43 | 0.11, 0.09 |
| 3458760841626220288 | 67 | 2.87, 0.77 | 2.88, 0.76 | 0.30, 0.19 |
| 2058027214466067584 | 103 | 0.62, 0.22 | 0.62, 0.23 | 0.08, 0.10 |
| 6428080984160554496 | 159 | -0.28, 0.96 | -0.28, 0.96 | 0.05, 0.07 |
| 3110317188652579968 | 88 | 0.14, -0.58 | 0.12, -0.57 | 0.17, 0.08 |
| 4154596288630785280 | 77 | -2.02, -0.36 | -1.98, -0.35 | 0.20, 0.11 |
| 5822349926679128064 | 181 | -1.36, -0.44 | -1.36, -0.44 | 0.03, 0.06 |
| 3330052835113788928 | 75 | -0.36, -0.91 | -0.34, -0.94 | 0.22, 0.12 |
| 869947794764793088 | 76 | 2.85, 6.70 | 2.86, 6.71 | 0.27, 0.15 |
| 6093829037002333952 | 96 | -0.14, 0.02 | -0.14, 0.02 | 0.02, 0.02 |
| 2615786098609654272 | 49 | -0.01, 0.14 | -0.02, 0.14 | 0.06, 0.03 |
| 5353476971265849856 | 90 | -0.40, -0.10 | -0.40, -0.10 | 0.05, 0.06 |
| 5844047757858149632 | 86 | 0.21, -0.31 | 0.20, -0.32 | 0.09, 0.09 |
| 5309322645870166528 | 89 | -0.35, 0.68 | -0.36, 0.68 | 0.07, 0.07 |

</details>

RR Lyrae used: 2875539776437822592, 6767877356142698752, 6799791677570515200, 3616737091755407744, 1241216347062454144, 2482454920579126400, 6616811807170380928, 5489248167437670272, 4231038052126859136, 4702297875480363648, 2817589255885467520, 3160394544516695296, 5271549714159069568, 4631934555845355136, 6189279973568784384, 599099323058438016, 3587566361077304704, 3506252597119038720.

### Procedure

On an archive-connected machine, select approximately 20 published VIMF targets and 10–20 independently established isolated chromatic variables; total at most 40. Keep the calibration sample and control definitions frozen, with independent verification routes and reference catalogue/release, before fitting. Absence of an NSS solution is not proof of isolation. No fabricated source IDs are supplied.

A small starting ADQL query for reference candidates (inspect and freeze a useful subset, rather than treating the first rows as representative):

```sql
SELECT TOP 40 source_id, solution_type, ref_flux_g, vim_d_ra, vim_d_dec,
       vim_d_ra_error, vim_d_dec_error, significance, parallax, pmra, pmdec
FROM gaiadr4.nss_vim_fl
WHERE solution_type = 'VIMF'
ORDER BY source_id
```

Ask `https://gea.esac.esa.int/data-server/data` with `ID=Gaia DR4 <source_id>`, `RELEASE=Gaia DR4`, `DATA_STRUCTURE=DATAMODEL_STANDARD` (`INDIVIDUAL` is retired) and `FORMAT=fits`.

For each chosen source obtain the DR4 native Gaia-model DataLink products EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, plus EPOCH_FLAGS_NSS for published controls. Use native tables with one row per source/transit and the ten-element CCD arrays; do not use a transformed IVOA photometry format or flatten away CCD indices. See [Gaia DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html), [Astroquery Gaia](https://docs.astropy.org/projects/astroquery/en/stable/gaia/gaia.html) and [NSS epoch flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_epoch_flags.html). The web UI can download these too. Check current known issues for NSS flags and epoch photometry (in particular Gaia DR4's **118,920 duplicate pairs within `0.12"`** and **~3.54M NSS rows missing parallax/proper motion**). Filter flags to the VIMF solution; if multiple versions of the same source/transit remain, stop rather than choosing arbitrarily.

Download sequentially and stop at the cumulative 1 GB transfer budget (including failed/repeated requests). The offline script separately checks total existing input file sizes against 1 GB; that is not a network budget or decompression limit. It checks CPU time between sources; for a strict run cap use an external process CPU limit, e.g. on Linux `ulimit -t 600`, with a single BLAS thread. No paid resources. Record queries, product checksums, failures, retrieval date, actual bytes, and reference source ID and catalogue version in the experiment directory (not Git). Check the DR4 spurious-signal table independently and record a match, no match, or unchecked with provenance; this harness does not make that query.

### Manifest format

Use relative filenames under a separate directory, e.g. `data/v1a/`. This **schematic example** uses placeholders; replace all values with actual recorded IDs, measurements and file paths. String identifiers preserve precision; reference D values are numerical mas.

```json
[
  {
    "source_id": "<actual DR4 source ID>",
    "role": "published_vimf",
    "verification": "Published DR4 nss_vim_fl VIMF reference; named independent imaging route if available",
    "astrometry": "source_astrometry.fits",
    "photometry": "source_photometry.fits",
    "flags": "source_nss_flags.fits",
    "reference": {"D_mas": [0.0, 0.0], "D_error_mas": [0.0, 0.0]},
    "event_transit_ids": [],
    "spurious_signal": "unchecked"
  }
]
```

The numerical values are placeholders, not a usable reference. `ref_flux_g` is optional and replaces the mean flux. Isolated control entries have role `isolated_chromatic` and independently chosen event transit IDs; omit flags and reference unless applicable. The verification description should name the published control/observation, its spatial resolution and what it tests. Preserve the manifest and acquisition provenance separately from generated results.

With real products in place install NumPy and Astropy in a local research environment (the reader uses Astropy and was tested on DataLink FITS files, not on VOTable), then:

```sh
OPENBLAS_NUM_THREADS=1 python python/vim_calibrate.py data/v1a/manifest.json data/v1a/results.json
```

JSON fixture tables with native column names and arrays are also supported for offline tests. Missing or invalid input produces a per-source error where possible; inspect all records, including abstentions.

## 4. Remaining real-data gate (before any below-cut search)

- Done for 24 stars (section 3): reproduce known VIMF solutions and inspect differences before expanding to the frozen 40-source cap. Match reference flux, time and offset convention, actual NSS weights and selections; compare the fitted D vector with published covariance and report unresolved discrepancies. Shared Gaia observations are an arithmetic/reference check, not independent validation.
- Validate on isolated chromatic controls, scan/phase-group empirical nulls preserving time/scan dependence, and real-residual injections. The current nominal F statistic and scan holdouts do not provide those empirical calibrations.
- Evaluate whether offsets are stable to colour model and scan-angle holds, and whether the spatial-resolution/contrast gate can actually verify each source. No quantitative position outside a validated small-separation LSF regime; no reliable wide-blend direction without forward modelling.
- Report all errors, missing products, abstentions and reference disagreement, including control false flags. Pre-register tolerances using development controls; require reference agreement within justified combined uncertainty and no confident spurious offsets on isolated holdouts before proposing a new candidate selection. A small clean sample does not establish all-sky purity.
- V1b epoch XP, a blind search of sources below Gaia publication cuts, full-survey joins and production integration remain out of scope until the gates above pass. If reproduction fails, narrow or stop V1a rather than tuning thresholds on the holdout.

## References

Gaia DR4 [fixed VIM model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html), [nss_vim_fl schema](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_vim_fl.html), [epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html), [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), [AL fitting guidance](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html), [cuPeriod DR4 astrometry reader notes](https://cuperiod.readthedocs.io/en/latest/_modules/cuperiod/surveys/gaia_astrometry.html). These specify conventions, not validation of this implementation.
