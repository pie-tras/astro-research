# V1a — Fixed VIM calibration: offline harness and real-data gate

**Initial implementation · 2026-12-29 · status: synthetic checks passed; real calibration NOT run**

This implements the first, calibration-only stage of [cross-survey-hypotheses.md](cross-survey-hypotheses.md). It is not a novel astrometric model or a detector approved for a discovery run. Baseline main: `89c7365550d47793b4930728a813eca50cc4d9e7`. No Rust, shared schemas, active Gaia survey, candidate rankings or existing run outputs changed.

## 1. What runs now

[python/vim_calibrate.py](../python/vim_calibrate.py) accepts a frozen, per-source manifest and local Gaia DR4 epoch-astrometry, epoch-photometry and (for published VIMF references) NSS epoch-flag files. The script joins exact source/transit IDs, constructs the native along-scan design, compares nested least-squares models, and writes JSON diagnostics. It has no network access path and cannot initiate a survey.

The DR4 [epoch-astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) gives AL local-plane coordinates in mas, scan angle in degrees, individual CCD times in ns TCB since J2010.0, and the barycentric correction and AL parallax factor per transit. East and north projections are sin(PA) and cos(PA), with time in Julian years from J2017.5. We use the published VIMF regressor g = F_ref/F_i − 1, with F_ref = ref_flux_g for published solutions. D is in the NSS convention: reference photocentre minus variable component, not the binary separation; no sky-coordinate or position-error ellipse discovery claim is emitted.

The model variants are:

| Variant | Columns / diagnostics |
| --- | --- |
| Five-parameter | Position, parallax, proper motion |
| Constant colour | Five-parameter plus minus colour_factor_al |
| Harmonic/colour null | Above plus third scan-angle harmonics and event-modulated colour factor |
| Fixed VIM | Five-parameter plus g times east and north projections |
| Joint VIM | Harmonic/colour null plus g times east and north projections |

The constant and event colour coefficients are free nuisance parameters. The latter uses a frozen event indicator if specified in the manifest; otherwise a simple flux deviation heuristic (greater than both 3 formal flux errors and 2% of reference). It is not a calibrated epoch wavenumber measurement. For chromatic controls specify event IDs from an independent photometric selection before AL fitting. Test the model against a measured BP/RP or effective-wavenumber proxy later if available. No XP retrieval or modelling in V1a.

Each transit contributes one row, formed by averaging valid CCD observations **and the corresponding design columns**, not treating CCDs as independent measurements. SM is omitted. For published VIMF controls use NSS `al_used`, `g_used`, and `al_ccd_used`; for isolated controls use `used_by_agis_al`. Reject mixed tangent points, duplicate IDs and nonfinite coordinates/weights. The within-transit weighting uses centroid uncertainties; conservatively the visit uncertainty is the weighted RMS CCD uncertainty, without a sqrt(N_CCD) precision gain. Single-star AGIS excess noise is not added in these alternative fits (it may absorb VIM); this is not a reproduction of AGIS or NSS internal covariance/weighting. A future reference-parity check must account for the actual NSS binning, reweighting, epoch exclusions, and colour recipe.

SVD checks rank and conditioning. Require at least three affected transits with adequate scan directions. Fit residual variance for covariance and nominal nested F-test diagnostics; p-values are not calibrated false alarm probabilities. Scan-sector holdouts compare held-out residual improvements and offset stability; they are not independent telescope verification. A second-harmonic flux R² diagnostic is not a rejection threshold.

Output contains reference and verification descriptions, spurious-signal check status as supplied, retained transit IDs, skipped counts, parameter estimates, D covariance, difference from published NSS D, and abstentions. It does **not** decide that a source is physically offset, that calibration passed, or that a candidate is new. Comparison of reference uncertainties and empirical transit-level null calibration remain required.

## 2. Offline validation performed

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s python -p test_vim_calibrate.py -v
```

Local run: five tests passed in 0.147 seconds (NumPy; no network). These exercise native-column-shaped synthetic inputs, exact integer IDs, excluded NSS transit and invalid SM, joint fit with constant/event colour and scan harmonics, covariance, null case, single-event abstention, duplicate rejection and a complete JSON manifest/output round trip. The synthetic fixture deliberately sets AGIS usage false to verify that the NSS selection is used for published controls.

| Synthetic case | Injected D east/north (mas) | Fixed VIM (mas) | Joint VIM (mas) | Joint nominal p |
| --- | --- | --- | --- | --- |
| Offset + nuisance | (30, −20) | (29.19, −23.13) | (29.13, −20.44) | 1.13e−41 |
| Isolated chromatic + nuisance | (0, 0) | (−0.81, −3.13) | (−0.87, −0.44) | 0.738 |
| One affected visit | — | abstains | abstains | — |

These values come from one fixed synthetic seed, not an estimate of population-level completeness, precision or false alarm rate. The simulated profile is linear, not a Gaia LSF model. The more extensive toy in [research_moment_closure.py](../python/research_moment_closure.py) remains separate. No full workspace tests run.

## 3. Archive access blocker and bounded real-data procedure

The local execution environment could not resolve `gea.esac.esa.int` (curl exit 6); Astropy and Astroquery were not installed. Public documentation was available separately, but the data endpoint and actual native VOTable/FITS decoding could not be exercised. **Zero real targets downloaded, zero reference solutions reproduced.** Do not mark the V1a science gate passed.

On an archive-connected machine, select approximately 20 published VIMF targets and 10–20 independently established isolated chromatic variables; total at most 40. Keep the calibration sample and control definitions frozen, with independent verification routes and reference catalogue/release, before fitting. Absence of an NSS solution is not proof of isolation. No fabricated source IDs are supplied.

A small starting ADQL query for reference candidates (inspect and freeze a useful subset, rather than treating the first rows as representative):

```sql
SELECT TOP 40 source_id, solution_type, ref_flux_g, vim_d_ra, vim_d_dec,
       vim_d_ra_error, vim_d_dec_error, significance, parallax, pmra, pmdec
FROM gaiadr4.nss_vim_fl
WHERE solution_type = 'VIMF'
ORDER BY source_id
```

For each chosen source obtain the DR4 native Gaia-model DataLink products EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, plus EPOCH_FLAGS_NSS for published controls. Use native tables with one row per source/transit and the ten-element CCD arrays; do not use a transformed IVOA photometry format or flatten away CCD indices. See [Gaia DataLink](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html), [Astroquery Gaia](https://docs.astropy.org/projects/astroquery/en/stable/gaia/gaia.html) and [NSS epoch flags](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_epoch_flags.html). The web UI can download these too. Check current known issues for NSS flags and epoch photometry. Filter flags to the VIMF solution; if multiple versions of the same source/transit remain, stop rather than choosing arbitrarily.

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
    "ref_flux_g": 1.0,
    "reference": {"D_mas": [0.0, 0.0], "D_error_mas": [0.0, 0.0]},
    "event_transit_ids": [],
    "spurious_signal": "unchecked"
  }
]
```

The numerical values are placeholders, not a usable reference. Isolated control entries have role `isolated_chromatic`, independently chosen reference G flux and event transit IDs; omit flags and reference unless applicable. The verification description should name the published control/observation, its spatial resolution and what it tests. Preserve the manifest and acquisition provenance separately from generated results.

With real products in place install NumPy and Astropy in a local research environment (native reader uses Astropy Table.read; not yet verified on an actual DR4 file), then:

```sh
OPENBLAS_NUM_THREADS=1 python python/vim_calibrate.py data/v1a/manifest.json data/v1a/results.json
```

JSON fixture tables with native column names and arrays are also supported for offline tests. Missing or invalid input produces a per-source error where possible; inspect all records, including abstentions.

## 4. Remaining real-data gate (before any below-cut search)

- First reproduce a few known VIMF solutions and inspect differences before expanding to the frozen 40-source cap. Match reference flux, time and offset convention, actual NSS weights and selections; compare the fitted D vector with published covariance and report unresolved discrepancies. Shared Gaia observations are an arithmetic/reference check, not independent validation.
- Validate on isolated chromatic controls, scan/phase-group empirical nulls preserving time/scan dependence, and real-residual injections. The current nominal F statistic and scan holdouts do not provide those empirical calibrations.
- Evaluate whether offsets are stable to colour model and scan-angle holds, and whether the spatial-resolution/contrast gate can actually verify each source. No quantitative position outside a validated small-separation LSF regime; no reliable wide-blend direction without forward modelling.
- Report all errors, missing products, abstentions and reference disagreement, including control false flags. Pre-register tolerances using development controls; require reference agreement within justified combined uncertainty and no confident spurious offsets on isolated holdouts before proposing a new candidate selection. A small clean sample does not establish all-sky purity.
- V1b epoch XP, a blind search of sources below Gaia publication cuts, full-survey joins and production integration are outside this PR. If reproduction fails, narrow or stop V1a rather than tuning thresholds on the holdout.

## References

Gaia DR4 [fixed VIM model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html), [nss_vim_fl schema](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_vim_fl.html), [epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html), [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html), [AL fitting guidance](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html), [cuPeriod DR4 astrometry reader notes](https://cuperiod.readthedocs.io/en/latest/_modules/cuperiod/surveys/gaia_astrometry.html). These specify conventions, not validation of this implementation.
