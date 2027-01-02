# Radio pilot results — R0a / R1a

2026-12-30 · Follow-up to [radio telescope opportunities](radio-telescope-opportunities.md) and [PR #60](https://github.com/pie-tras/astro-research/pull/60). These are bounded reproduction/access tests, not a source discovery run.

| Gate | Result | Evidence / caveat |
|---|---|---|
| R0a public catalogue | **PASS** | Live manifest, verified three-table retrieval, usable release metadata and one real source cube. |
| R0a footprint | **PARTIAL** | Nominal image-centre/size coverage and known stellar detections; true pixel masks/local noise only tested in one source cube. |
| R0a corrected I / arbitrary-coordinate SODA | **PARTIAL / BLOCKED** | Corrected released source cube works; corrected full-image collection metadata exists. No authenticated OPAL session, so no CASDA arbitrary-coordinate I, RMS or blank-sky FITS retrieved. |
| R0a Stokes V | **METADATA ONLY** | Raw AS207/VAST archive lists released V images in matched observations; no verified V cutouts, correction parity, local leakage or calibrated V/I. |
| R1a catalogue arithmetic | **PASS** | 50/50 sources and all 200 peak/integrated V and η comparisons match release values and independent reference. |
| R1a published-label recovery | **PASS (conditional)** | 30/30 published positives pass the original two-statistic cut; 20/20 *catalogue-selected* stable controls do not. No independent classification or false-alert estimate. |
| R1a forced fit | **PASS, one-source scope** | Real corrected 11-plane FITS, all nine forced epochs present, all nine within 0.242× released measurement error (zero-offset fit); outer-annulus comparison also within 1×. Not a population calibration. |
| R1a gain diagnostics | **PASS as diagnostic** | 236 separately selected bright compact calibrators; 270 paired observation/image peak and integrated ratios; one-sided peak deficits, six of seven integrated ratios near unity; smearing diagnostic, no fitted correction applied. |
| R1b-cat / R1b-forced | **STOPPED (R1b-cat) / BLOCKED (R1b-forced)** | `R1b-cat` stopped at the optical timing/power gate (`0` eligible bright-state targets across 29 frozen SRSC stars; PR #63, [radio-r1b-cat-feasibility.md](radio-r1b-cat-feasibility.md)). `R1b-forced` remains blocked on authenticated arbitrary-coordinate cutout preflight, real local masks/noise, and other §4 gates. |

## Archive proof (R0a)

The DAP collection metadata for [73391](https://doi.org/10.25919/nh9d-t846) is public version 1, CC BY 4.0, 548,116 files (548,113 source cubes + three tables). The [72199](https://doi.org/10.25919/7597-df49) record is version 1, domain CASDA, AS207 post-processed images/catalogues; the DAP record shows zero directly hosted files, so it is not itself a FITS download route. Its astrometric and flux corrections are performed per observation relative to RACS-low2. The source cutout FITS headers independently record astrometric correction, flux scaling/offset history, restoring beam and a cropped observation, so these are not simply raw AS207 cutouts.

Live probes (HTTP status refers to the final response; exact redirects were not logged individually):

| Path / query | Result |
|---|---|
| DAP `/dap/ws/v2/collections/csiro:73391`, `csiro:72199` | 200 JSON, 7,268 and 5,388 B. |
| DAP `/collections/73391/data` | 200 but enormous unfiltered JSON; stopped at 3 MB, no use. Avoid. |
| DAP `/dap/v3/api-docs` | 200, 298,105 B; current API discovery. |
| DAP `/collections/73391/files.json?folder=%2Flightcurves&page=1&sb=filename&size=5` | 404 (obsolete path in release example). |
| DAP `/collections/73391/files?folder=%2Flightcurves&page=1&sb=filename&size=5` | 200, 3,453 B, exactly three records with manifest sizes below. |
| CASDA SIA2 cone at RA=46.0104167°, Dec=0.7638889°, radius 0.01°, MAXREC=100 | 200 VOTable, 100 rows, overflow, largely visibility products; not a usable cutout result. |
| CASDA SIA2 additionally COLLECTION=VAST, DPTYPE=image, TIME=60108 60800, MAXREC=1000 | 200 VOTable, zero rows. Product-type filter is not sufficient evidence of absence. |
| CASDA TAP ObsCore query below | 200 VOTable, 60 rows, QUERY_STATUS=OK, actual per-SBID product metadata. |
| CADC VLASS and MIGHTEE release pages | 200 HTML only; catalogue/coverage access remains unverified. |
| EMU VizieR `asu-tsv?-source=J/MNRAS/506/3540&-out.max=3` | 404 HTML; no table. |

12 initiated R0a archive requests (including unsuccessful routes), ~3.64 MB response bodies excluding redirects and the R1a table transfer. The image CSV is shared with R1a rather than downloaded twice. Request cap tracked at logical-query level; exact redirect transaction count not measured, so cannot certify the hard cap including redirects retrospectively. No authentication retries or large-image retrieval. Computation on image records was bundled with the original R1a script (combined 12.4 CPU s for original run). Review follow-up reissued the same bounded TAP query and one seven-SBID quality query (see gain check). For future northern-sky/EMU R0a work, the reviewer recommends VizieR TAP at `https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync` (or astroquery.vizier) and CADC TAP at `https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync`; these alternative catalogue routes have not yet been tested. Earlier browsing for paper/API documentation is not classified as archive data retrieval.

### AS207 product metadata

TAP endpoint: `https://casda.csiro.au/casda_vo_tools/tap/sync` with `REQUEST=doQuery` and `LANG=ADQL`:

```sql
SELECT TOP 500 obs_id,obs_collection,dataproduct_subtype,pol_states,
       obs_release_date,quality_level,filename,t_min,t_max,access_estsize,
       obs_publisher_did
FROM ivoa.obscore
WHERE obs_collection='VAST'
  AND dataproduct_subtype IN ('cont.restored.t0','cont.noise.t0')
  AND t_min BETWEEN 60108 AND 60800
  AND 1=CONTAINS(POINT('ICRS',46.0104167,0.7638889),s_region)
```

Returned 12 SBIDs, each with restored I, Q, U, V and I noise map. Of these, 10 match released DR1 image-table SBIDs (51243, 52347, 54412, 61778, 63248, 64991, 66963, 69692, 71290, 73073); four GOOD, six UNCERTAIN. Two additional returned SBIDs (56021, 59686) are REJECTED and absent from DR1. The source cube also contains SBID 50523, not returned by this query; do not infer why or treat the query as the complete epoch inventory. These are raw ASKAP `image.[iquv]...restored.conv.fits`/noise filenames, several hundred MB each (e.g. SB51243 estimated 732,752 kB for restored I/V), not matched corrected DR1 FITS. No V-noise, leakage, polarization calibration, or correction equivalence established. The published I table is not polarimetry. The archive's [CASDA guide](https://research.csiro.au/casda/casda-user-guide/) describes authenticated access; do not initiate a login on behalf of the user or download full images as a workaround. Verify a real corrected I/RMS stamp and never-detected blank, with FITS/WCS/units/quality and actual bytes, before R1b-forced. V may be revisited only if calibratable and under the later budget.

### Nominal footprint screen

2,945 image records, 276 named fields. No image centre has |Galactic latitude| < 5° (IAU north pole 192.85948°, 27.12825°); this is not a sky-mask cut. Use great-circle separation compared to half of smaller physical axis (inscribed) and half-diagonal (circumscribed) of the nominal square. Near edges the bounds are approximate (spherical projection, orientation, real mask not applied). Counts are **image epochs**, possibly overlapping fields, not independent visits.

| Reference centre | Inside nominal inscribed bounds | Inside nominal outer bounds | Nearest image centre (deg) | Median image RMS of inner subset (mJy/beam) |
|---|---:|---:|---:|---:|
| LP 591-256 (46.0104167, 0.7638889) | 11 | 11 | 0.936 | 0.247 |
| XMM-LSS (35.5, −4.5) | 11 | 22 | 2.252 | 0.230 |
| LMC centre (80.894, −69.756) | 0 | 0 | 13.455 | — |
| Galactic centre (266.4051, −28.936175) | 0 | 0 | 22.770 | — |

Known 30 positives have actual table detections, with inner count range 0–11; zero inner count in the presence of measurements illustrates why an inscribed circle is not a usable mask. Do not use these counts to assert coverage of a given Roman/Gaia target without real WCS/local noise. The LP 591-256 source cube provides actual 11/11 epochs and finite local fit windows.

## R1a reproducibility

### Inputs and budget

| File under `lightcurves/` | Bytes | SHA256 |
|---|---:|---|
| VAST_Extragal_DR1_image_df.csv | 936444 | `70ce692b3c8d067d53e248b6265420a26880147bd7bc15327930880bd8395195` |
| VAST_Extragal_DR1_source_df.parquet | 76405315 | `fff50cd07f2a092e50b822a27e2c4de1e229876deb394508e2345ccd8ca737f4` |
| VAST_Extragal_DR1_measurement_df.parquet | 442056111 | `a3af873784b4b3d5a727d6d50890a48a5fd1bbc41ebe035106ce83d47cfb9ca6` |

Sum **519,397,870 B** exactly as manifest. Image, source and measurement downloads took 12.81, 18.25 and 32.35 s wall (concurrent). Source Parquet 548,113 records; measurement Parquet **6,449,203 rows**, one more than 6,449,202 quoted in paper, 28 stored columns; image CSV 2,945 rows. No unexplained row removal to match prose. Source and image IDs checked unique; sampled measurement image joins and source-image uniqueness checked. Catalogue metrics use all signed released measurements, including forced and release quality columns; do not add a new flux/sign/quality cut after the release filtering.

Other R1a transfer: Table 2 DOI redirected to 2,434,277 B article HTML; actual supplementary CSV 15,807 B, folders listing 7,817 B, one 5,360,540 B (5,000-record) folder manifest, one 299,520 B FITS. Total observed ~527.52 MB including all these, far below 1 GB. No raw visibilities, full tiles or whole cutout collection requested. Original scripts ran on Python with NumPy 2.3.5, pandas 2.2.3, pyarrow 25.0.1 and system CFITSIO. Original final catalogue run 8.67 s wall / 12.38 CPU s; cube run 4.53 s wall / 7.47 CPU s. Initial catalogue run 17.71 CPU s; exploratory reads/checks were not instrumented as a cumulative process ledger.

**Review follow-up (PR #61).** The original temporary cache did not survive the execution-environment reset. Re-downloaded only the same three tables, supplementary CSV and one source cube; all five SHA256 hashes match the original inputs exactly. This was a separate validation run: 519,713,197 B survey+supplement transfer plus 28,346 B of CASDA TAP responses (two logical requests, no FITS from CASDA); ~519.74 MB, below the original per-run 1 GB cap, but cumulative survey/metadata transfers across the original pilot and this rerun exceed 1 GB (~1.05 GB) because the cache was lost. No new radio sources/cubes or discovery search. Revised code uses portable Astropy 8.0.3 in place of manual CFITSIO bindings. Revised catalogue run 8.66 s wall / 12.87 CPU s, cube 5.07 s wall / 8.21 CPU s, offline tests 0.114 s inside unittest. All 50 outcome records and all 270 peak ratios are exactly unchanged. The scripts and small result snapshots are the reproducible artifacts; temporary survey files not checked into git.

### Sample and metric definitions

Use [de Ruiter et al. 2026, Table 2](https://doi.org/10.1017/pasa.2026.10171) published source IDs, not discovered from scanning high-V sources. Ten each ordered by source ID in star, pulsar, AGN classes; prespecified archive-test star candidate LP 591-256 (ID 13766065; Table 2 name ASKAP J030402.5+004551, paper naming can differ by arcsec) replaces the last star: final 9 stars, 1 star candidate, 10 pulsars, 10 AGN, 30 total. Cross-check published coordinates within 3 arcsec; largest offset 0.000171 arcsec. Initial arithmetic run used the first ten stars without LP because the rounded name differed and matched controls only to star/pulsar; final run corrects the name using ID and balances controls across the three classes. These are engineering corrections, not independent confirmatory trials. Both runs passed the arithmetic.

For 7 stars, 7 pulsars, 6 AGN (first in sample order for each class), choose one distinct catalogue stable control (exclude all published Table 2 IDs) with ≥8 epochs, no source siblings/relations, compactness 0.8–1.2, positive mean peak, V in [0,0.15], η≤2; match within 3° and flux factor ≤3, epoch difference ≤5, minimizing distance/3 + absolute log flux ratio + epoch difference/5; tie broken on source ID. All 20 matches found (max separation 1.173°, flux ratios 0.781–1.228). Controls are selected on the same radio summary statistics being tested: **not independent negatives** and no false-positive or purity estimate follows. Known variable labels are from publication, not newly inferred astrophysical categories.

For each flux type, calculate unweighted sample modulation index V = sample standard deviation / arithmetic mean and η = inverse-variance-weighted constant-model reduced χ² with N−1 degrees of freedom. Independent implementation uses Python math.fsum and explicit residuals; NumPy uses float64 weighted mean and sample variance. Compare both to released fields with relative tolerance 1e−6, absolute 1e−10 near zero. No error floor or gain correction applied for parity. Signed measurements are retained; invalid errors cause explicit error. Compare rounded Table 2 peak η/V to ±0.00501 plus published N_T/N_f.

| Group | n | All four metrics match release and independent | Published rounded η/V and counts | Peak V > 0.47 AND η > 17.6 |
|---|---:|---:|---:|---:|
| Stars / star candidate | 10 | 10 | 10 | 10 |
| Pulsars | 10 | 10 | 10 | 10 |
| AGN | 10 | 10 | 10 | 10 |
| Catalogue-stable controls | 20 | 20 | n/a | 0 |

200/200 comparisons match. Maximum relative catalogue difference 1.50e−12. 50/50 N and forced counts match; 115 forced rows and six negative peak rows across the sample. 30/30 published rounded statistics and counts match. This demonstrates correct arithmetic and released variability, not a blind sensitivity estimate; source class cannot be inferred from V/η alone.

### Residual gain and smearing check

Exclude all positives, controls and published Table 2 IDs. Select eight nearest bright compact comparison candidates within 2.5° of each positive using n≥8, no forced measurements, min SNR≥20, compactness 0.8–1.2, no siblings/relations, nearest-neighbour distance ≥1 arcmin. No selection on η/V. 236 unique comparators. Within a field require at least five observations with finite positive peak **and** integrated flux per comparator; compute each flux / median other epochs (leave one out), separately for peak and integrated flux on the **same** rows, then per-image median ≥5 calibrators. Also store the median of the per-calibrator peak-ratio/integrated-ratio (not the ratio of the two medians). 270/270 distinct science-sample images have estimates (5–16 comparators, median 8); every original peak observation ratio and count is unchanged.

| Statistic | Peak ratio | Integrated ratio |
|---|---:|---:|
| Median absolute deviation from unity | 0.775% | 0.798% |
| 90th percentile absolute deviation | 2.66% | 2.54% |
| Maximum absolute deviation | 21.59% | 8.64% |
| Ratio < 0.95 | 7 | 1 |
| Ratio > 1.05 | 0 | 0 |
| Ratio < 0.90 | 3 | 0 |

The reviewer identified the one-sided tail in the original peak ratios. We checked all seven against integrated flux and nominal restoring beam metadata (FWHM axes in arcsec, BPA in deg, nominal beam area proportional to BMAJ×BMIN relative to the median over all released observations of that same field), and made one bounded raw Stokes I metadata query:

```sql
SELECT TOP 100 obs_id,obs_collection,dataproduct_subtype,pol_states,
       quality_level,filename,obs_publisher_did,obs_release_date
FROM ivoa.obscore
WHERE obs_collection='VAST' AND dataproduct_subtype='cont.restored.t0'
  AND pol_states='/I/'
  AND obs_id IN ('ASKAP-51147','ASKAP-51257','ASKAP-51137',
                 'ASKAP-52566','ASKAP-52550','ASKAP-52551','ASKAP-63338')
```

The response was 5,868 B, QUERY_STATUS=OK, exactly seven matching raw observation/field filenames. Quality is **raw CASDA quality**, not DR1 corrected-image QA.

| Image ID / SBID | n | Peak | Integrated | Paired peak/int | BMAJ×BMIN (arcsec); BPA | Beam area / field median | Raw I quality |
|---|---:|---:|---:|---:|---|---:|---|
| 7477 / 51147 | 8 | 0.935 | 0.995 | 0.944 | 14.5×13.4; −75.7 | 1.008 | GOOD |
| 7558 / 51257 | 12 | 0.934 | 0.967 | 0.964 | 15.3×11.2; 79.4 | 1.041 | UNCERTAIN |
| 7712 / 51137 | 11 | 0.934 | 1.030 | 0.914 | 15.4×12.2; 84.0 | 1.030 | UNCERTAIN |
| 7806 / 52566 | 16 | 0.899 | 0.978 | 0.931 | 14.9×12.2; 85.1 | 1.036 | UNCERTAIN |
| 7994 / 52550 | 5 | 0.784 | 0.993 | 0.798 | 14.0×11.3; 77.0 | 0.907 | UNCERTAIN |
| 7999 / 52551 | 7 | 0.821 | 1.004 | 0.782 | 13.7×11.4; 77.2 | 0.904 | UNCERTAIN |
| 8772 / 63338 | 8 | 0.941 | 0.914 | 1.004 | 15.3×11.2; 82.5 | 1.042 | GOOD |

Six of seven have integrated ratios within 5% of unity; all three >10% peak deficits preserve integrated flux to within 2.2% (and all three have UNCERTAIN raw flag). This supports **peak-specific PSF/phase-decoherence smearing as a plausible explanation**, not a common multiplicative gain loss. The two largest deficits have narrower nominal restoring areas than their field medians, but the third does not. Restoring-beam header dimensions are not measurements of the effective source PSF. Image 8772 depresses both flux types, so a common flux-scale error or another effect remains plausible there. Five of seven raw products are UNCERTAIN; no inference about enrichment without flag coverage for the other 263 images. Intrinsic source variation, field reference-median noise, source fitting errors, small/correlated calibrator samples and field overlaps remain alternatives. These tests are descriptive, not causal proof. Do not fit a single gain term to the peak tail or blindly discard UNCERTAIN observations. For R1b, keep the paired diagnostics, model common gain and peak-specific smearing separately if validated by independent data, inspect source shapes or PSF-calibrating images for flagged epochs, and freeze calibration/quality policy on development data. No new gain correction applied; DR1 already corrects observation-wide amplitude.

### Independent forced beam fits

Downloaded exactly one 299,520 B multi-extension compressed FITS for LP 591-256 (ID 13766065) via public DAP. SHA256 `418e25f95b1776bcbb43574c0bb2eca015078ecd752c82fbb9920f3424487ba6`. 12 HDUs (empty primary + 11 corrected 120×120 Stokes I images, Jy/beam), complete SBID join to measured epochs, nine forced and two Selavy detections. No missing forced planes. Portable Astropy FITS decompression, explicit unrotated SIN WCS using each measured position, elliptical restoring beam (header BMAJ/BMIN/BPA), signed fixed-beam amplitude in radius twice major FWHM, unweighted least squares. Compare three predeclared review treatments on the same images: original freely fitted constant pedestal, **zero-offset** primary estimator (review recommendation), and the median of an outer 2.5–5 major FWHM annulus subtracted before a fixed-beam fit. Neither zero nor annulus exactly reproduces the release's large-scale meanMap background; review identified the mismatch.

Use **released peak error alone** as the comparison scale for all three modes because both estimates share the same underlying image noise; adding two correlated errors in quadrature is overly forgiving, and even the direct normalized difference is not an independent significance. Fit analogous blank locations on a grid separated by three beam FWHM (excluding central source) with the same zero-offset estimator; 1.4826×MAD of their amplitudes is an additional descriptive noise diagnostic, not an independently measured source-free uncertainty or denominator to inflate the release error. No second flux correction.

| Background treatment | Forced RMS residual (mJy) | Largest abs residual (mJy) | Max abs residual / release error | n ≤ 1 release error |
|---|---:|---:|---:|---:|
| Original free pedestal | 0.10977 | 0.29224 | 1.182 | 8/9 |
| Zero offset (primary) | **0.03302** | **0.05429** | **0.242** | **9/9** |
| Outer annulus median | 0.04234 | 0.07514 | 0.369 | 9/9 |

Reproduced the review diagnostic: across nine forced epochs, free-pedestal offset versus residual has Pearson r=−0.97054, slope −1.83474; simply adding the pedestal back reduces RMS to 0.05757 mJy (diagnostic only, not the fitted zero-background amplitude). The small fitting aperture's Gaussian and constant terms are not orthogonal; correlated image noise and a free local background can trade off against the amplitude. At SB73073 the original residual −0.292 mJy (1.182× release error) was hidden by the original combined-noise denominator (0.849); the zero-offset residual is now −0.031 mJy (0.124×). All nine forced epochs are within 0.242× release error and 0.183× the zero-offset blank MAD. The original near-zero forced sign reversal SB66963 (−0.0148 released versus +0.0488 mJy free pedestal) disappears with the zero-offset fit (−0.0551 mJy). These results support zero-offset parity **for these stamps**; a different background may be required for arbitrary positions, nebulosity, neighbours, or other fields. The same sample motivated the review, so this is a corrected validation on one source, not independent confirmation. Keep the background-treatment diagnostics and validate on additional preselected sources and real blanks before generalization.

The two Selavy (nonforced) detected epochs compare only fixed-beam peak to a free-source fit: zero-offset differences are 2.031× and 0.715× the published peak errors, respectively; do **not** treat those as forced-fit failures or claim Selavy shape/integrated parity. Not a full pixel-covariance model, never-detected arbitrary-coordinate test, or validation of all source types. Public source cubes do include nondetection/forced epochs **for catalogue-selected sources**, a useful route independent of CASDA authentication.

## Re-run

From repository root, use a local cache outside git. Set `VAST_DIR` to its path. Use the bounded folder-specific API, not the full listing; the public metadata and author tooling are [here](https://github.com/IrisdeRuiter/VAST_Extragalactic_DR1). Do not store presigned URLs or credentials. Exact stable inputs:

```bash
mkdir -p "$VAST_DIR"
base=https://data.csiro.au/dap/ws/v2/collections
curl -fLsS --max-time 30 --max-filesize 1000000 \
  "$base/73391/files?folder=%2Flightcurves&page=1&sb=filename&size=5"
for file in VAST_Extragal_DR1_image_df.csv VAST_Extragal_DR1_source_df.parquet VAST_Extragal_DR1_measurement_df.parquet; do
  # Use an exact size cap from the manifest (in decimal bytes).
  case "$file" in
    *image*) cap=936444 ;;
    *source*) cap=76405315 ;;
    *measurement*) cap=442056111 ;;
  esac
  curl -fLsS --max-time 180 --max-filesize "$cap" \
    "$base/csiro:73391/downloadfile?fileName=%2Flightcurves%2F$file" \
    -o "$VAST_DIR/$file" || exit 1
done
curl -fLsS --max-time 30 --max-filesize 1000000 \
  'https://static.cambridge.org/content/id/urn%3Acambridge.org%3Aid%3Aarticle%3AS1323358026101714/resource/name/S1323358026101714sup001.csv' \
  -o "$VAST_DIR/table2.csv"
curl -fLsS --max-time 30 --max-filesize 299520 \
  "$base/csiro:73391/downloadfile?fileName=%2Fcutouts%2F13735948_13886843%2F13766065_VAST_Extragal_DR1_compressed_multi_extension.fits" \
  -o "$VAST_DIR/13766065.fits"
# Verify byte counts and SHA256 against this document / result JSON before use.
# Optional: save the footprint TAP query response as "$VAST_DIR/casda-tap.xml"
# and the seven-SBID gain-quality TAP response as "$VAST_DIR/casda-gain-tap.xml".
python python/research_vast_r1a.py --data-dir "$VAST_DIR" --output /tmp/vast-r1a.json
python python/research_vast_cube.py --data-dir "$VAST_DIR" --output /tmp/vast-cube.json
# Offline unit tests (use python/requirements-ci.txt dependencies):
python -m unittest discover -s python -p test_research_vast.py -v
```

See [catalogue result JSON](radio-r1a-results.json), [cube result JSON](radio-r1a-cube-results.json). The source cube path was located using the DAP `folders` endpoint and the single matching `/files?folder=%2Fcutouts%2F13735948_13886843&page=1&sb=filename&size=5000` request. No whole-release cube index. Rerunning with supplied data is offline; deterministic selection and arithmetic, no new discovery candidates. Seven offline tests passed: spherical separation/wrap, independent signed/weighted variability and invalid inputs, SIN WCS parity against Astropy, rotated elliptical signed beam fits and background options, separated blank-grid MAD, and real synthetic Rice-compressed FITS parsing.

## Decision

- R0a established a viable high-level radio catalogue and a small real corrected image product; CASDA cutout auth and polarization calibration are still explicit blockers for the forced optical-selected branch.
- R1a establishes catalogue parity and one-source fixed-beam feasibility. The follow-up detection-selected `R1b-cat` feasibility test subsequently **stopped** at the bright-state optical timing gate (`0` eligible targets across 29 frozen nearby SRSC stars; see [radio-r1b-cat-feasibility.md](radio-r1b-cat-feasibility.md), PR #63). Do not launch or claim an association; do not treat selected stable controls as an independent false-alert distribution.
- R0b waits for eligible Gaia leads; R1b-forced, R2, R3 remain gated as in the merged plan. In particular broad LMC searches are not supported by this footprint screen.

Data credit: CSIRO/ASKAP/VAST collaboration, de Ruiter et al. 2026, [paper](https://doi.org/10.1017/pasa.2026.10171), [light curves and cutouts](https://doi.org/10.25919/nh9d-t846), [AS207 corrected products](https://doi.org/10.25919/7597-df49). CC BY 4.0 catalogue/cutout release. The committed result files are small derived diagnostics, not redistributed survey files or the whole supplement.

