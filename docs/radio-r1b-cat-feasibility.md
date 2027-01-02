# R1b-cat — optical-conditioned VAST feasibility

2026-12-30 · Follow-up to [radio opportunities](radio-telescope-opportunities.md), [R0a/R1a](radio-r0a-r1a-pilots.md) and merged [PR #61](https://github.com/pie-tras/astro-research/pull/61). This is the approved bounded feasibility work, **not a radio anomaly search or scientific gain test**.

| Gate | Decision |
|---|---|
| Independently motivated radio-detected stellar cohort | **PASS for preflight** — 29 nearby historical radio stars with unique positional DR1 matches and ≥8 released visits. Six already examined in R1a; exclude their sources/fields from holdout. |
| Actual contemporary optical data access | **PASS, very limited coverage** — ZTF public light curves and five SPOC-family TESS FITS products retrieved, four with actual good optical cadence during radio exposures. |
| Timing design (≥10 eligible targets, ≥2 independent on and ≥2 off observations or nondegenerate continuous template) | **FAIL for this cohort and bright-state design** — zero eligible; four contemporaneous quiescent/relative-baseline epochs total, on different stars. |
| Independent verified radio positives and matched radio-null controls | **NOT ESTABLISHED** — no independent coupling/negative labels; no qualified target/control analysis sample. Do not use R1a's selection-based stable controls as independent negatives. |
| Synthetic arithmetic/recovery | **PASS arithmetic; calibration characterization only** — 30 seeds × 800 simulations, independent GLS parity, conventional synthetic beam parity, eleven offline tests. Matched evaluated-support false-flag differences vary substantially by seed; real calibration not established. |
| Real held-out scientific gain | **STOP, not tested** — no radio flux read for R1b-cat; no timing/label/power gate. |
| R1b-forced / R2 / R3 | **NOT STARTED** — no change to existing gates. |

## Cohort frozen before optical outcome analysis

Use [Driessen et al. 2024, Sydney Radio Star Catalogue](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/sydney-radio-star-catalogue-properties-of-radio-stars-at-megahertz-to-gigahertz-frequencies/735C8456420743ACAF2A1C8EFE73954D), [catalogue download](https://radiostars.org/data/) (VizieR J/other/PASA/41.84). The live download on this date has 865 stars and 3,570 measurement records (not the older publication's original 839/3,405). Parse only historical measurement identifiers/date and stellar astrometry from its fixed-width ReadMe. Require at least one radio observation before 2023-06-01 (pre-VAST-DR1); parallax ≥10 mas, positive uncertainty, parallax S/N ≥5; Gaia DR2/DR3 astrometric reference epoch J2015.5/J2016, finite proper motions and unambiguous SRSC radio_multiple=0. Historical detections motivate genuine radio-star status, not independent labels that emission is coupled to optical activity. The catalogue is updated retrospectively, and current release membership can depend on later information; a prior observation date is not proof of prospectively frozen membership.

Propagate positions linearly to 2024.5 with Gaia pmRA including cos(dec). Match in three dimensions on the unit sphere within 2.5 arcsec, the matching radius used by de Ruiter et al. in DR1; require unique VAST counterpart (and unique stellar association to that DR1 source), ≥8 released measurements, no brightness/η/V/SNR/forced cuts. This is a coarse counterpart screen, not individual-epoch astrometric verification, and can miss high-proper-motion sources, unresolved binaries, or close associations. Exclude ambiguous matches rather than choose by radio flux. Stable source positions from DR1 are detection-selected; not an optical-selected incidence sample.

Only DR1 columns `source,wavg_ra,wavg_dec,n_measurements` from source Parquet, `source,image_id` from measurement Parquet, and image ID/name/date/JD/duration/SBID from the image CSV are decoded. Hash input files for reproduction. No new radio images, radio fluxes, errors, SNR, forced labels, variability summaries, or candidate ranking examined. The previous R1a result is used only for its inspected source IDs. The full R1a sample's image fields are also identified through the same metadata join to keep previously examined fields out of prospective holdout.

| Step | Count |
|---|---:|
| Current SRSC | 865 |
| With pre-DR1 radio observation date | 772 |
| Nearby, astrometry-quality, unique SRSC association | 311 |
| No positional VAST match | 282 |
| One positional VAST match | 29 |
| Distinct source IDs with ≥8 epochs | 29 |
| Released VAST image epochs | 329 |
| Already examined R1a stellar sources | 6 |
| Inside prespecified ZTF northern screen (dec > −28°) | 18 |

All 29 stars selected before new optical curve analysis; no R1a variability labels used to select them. Frozen manifest in [radio-r1b-cat-catalogue.json](radio-r1b-cat-catalogue.json) records SRSC, Gaia designation, DR1 source ID, distance proxy, proper motion, separation, image/field/SBID, integration start/end in MJD UTC and in barycentric JD TDB. MJD derived from image JD and duration; barycentric correction computed with Astropy at geocenter (ASKAP and TESS observatory travel-time differences subsecond compared with 120–200 s TESS cadence). Use real radio integration windows, not merely day overlap. The [PR #63 review](https://github.com/pie-tras/astro-research/pull/63#issuecomment-8215793498) independently confirmed DATE-OBS is the exposure start (see also the [VAST DR1 paper](https://arxiv.org/abs/2602.22739)); no midpoint reinterpretation is needed. This intentionally excludes unrelated historical and future optical epochs.

Field-connected components across all 29 sources (including multi-field sources) yield 27 independent-by-field **groups**; not a claim of statistically independent measurements. Assign any group intersecting the 25 fields examined in R1a to development; remaining group partition by SHA256 of sorted field names (even = development). 18 prospective development and 11 prospective holdout stars. The original optical-fetch cohort was frozen without partitions; strengthened the split to include all R1a fields during offline review (metadata only, before any new radio flux examination); exact source list/epochs unchanged. No heldout source or field shared with development. Nothing is called a heldout *radio positive or null*. Timing gate failure prevents constructing an eligible matched target/control set. A prospective control would be radio-detected with ≥4 independent classified off-state visits and no on-state visits, matched on field, distance, optical brightness/crowding and visit/noise availability without examining DR1 variability; even that would not establish a true radio-null label. Zero such provisional quiet controls were found under this TESS design.

## Actual optical archive proof

ZTF [IRSA light-curve API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html), `https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves`, request `POS=CIRCLE <ra_mid> <dec_mid> 0.0013888889`, `TIME=60108 60809`, `BAD_CATFLAGS_MASK=65535`, `FORMAT=csv` (public default release; exact release identifier not captured in response). Use UTC MJD, not HJD for radio timestamps; compare per-point optical position to proper-motion-propagated star within 1.5 arcsec, finite mag/error and catflags=0; deduplicate expid. No merging photometry across bands/objects, only count timing potential; not a validated optical period or state model. No assumption of a flare continuing across sparse sampling; count nearest good timestamps inside integration, within one hour, within one day separately. Header-only response is zero points, not necessarily missing star.

MAST [documented CAOM position-filtered service](https://mast.stsci.edu/api/v0/_services.html) and [API tutorial](https://mast.stsci.edu/api/v0/MastApiTutorial.html): `Mast.Caom.Filtered.Position`, TESS/HLSP observations, timeseries, t_min 60075–60809, one page capped at 100 rows. The original fixed 5 arcsec cone centered at 2024.5 and 2.5 arcsec midpoint association missed nearby high-proper-motion stars because CAOM coordinates need not be propagated to the observation epoch; recovered products include effectively J2000 positions. The [review](https://github.com/pie-tras/astro-research/pull/63#issuecomment-8215793498) identified this selection bug. Corrected query radius = 5 arcsec plus the maximum angular displacement from 2024.5 at J2000, J2015.5, J2016, 2023, 2026 (5.804–22.709 arcsec); 16/29 frozen stars have >2.5 arcsec displacement between J2000 and 2024.5 using their recorded astrometry (max 17.709 arcsec). Query the same 29 stars, with no change to optical thresholds or radio cohort. At the metadata stage count any returned timeseries product with sector interval overlapping a radio exposure (±0.02 d conservative buffer, time-system differences), a deliberately generous upper bound.

For standard SPOC or TESS-SPOC products ending `_lc.fits`, require the minimum spherical separation to the propagated Gaia position at J2000, J2015.5, J2016 or observation midpoint to be ≤2.5 arcsec; record the winning epoch and distance. Require a unique normalized numeric TIC across matching rows, not merely the best positional match; reject multiple TICs and a TIC reused by multiple selected stars, and require the actual FITS TICID to equal the catalogue TIC. This is a positional association plus product identity integrity check, **not** an independently verified Gaia–TIC cross-identification or proof against blends. Future scientific use should independently verify cross-IDs and astrometry. Prefer SPOC then shorter cadence then obsid; one per sector. Download whole light curves only for sectors overlapping a released visit. No cutouts or pixel files. Other HLSP products (QLP, TARS, etc.) not fitted: even granting their metadata windows no returned star has four overlapping images.

| Optical data path | Original | Corrected |
|---|---|---|
| MAST completed | 28/29, one timeout (00254); 62 rows across 16 stars | 29/29, 68 rows across 16 stars |
| Any TESS/HLSP sector overlaps (upper bound) | 5 stars, 1 image each | 5 stars, 1 image each; none ≥4 |
| Standard position-matched SPOC-family products, any sector | 8 stars | 15 stars, 14 unique TIC; ambiguous 00192 rejected |
| Selected actual SPOC-family light curves with metadata overlap | 2 FITS | 5 FITS, 8,256,960 B, all pass file-level checks |
| Good contemporaneous optical coverage ≥80% | 2 images | 4 images, all off/relative-baseline |
| ZTF 18 initiated | 18 valid CSVs; 7 nonempty, 740 matched observations | unchanged derived results reused |
| ZTF inside actual VAST integration | 0 (also 0 within 1 h, 23 within 1 day) | unchanged; no inference of contemporaneous flare |

Seven additional position-matched SPOC stars: 00032, 00054, 00085, 00251, 00286, 00287, 00340. In particular, 00054, 00251 and 00286 have J2000 separations 0.007, 0.282 and 0.003 arcsec versus midpoint separations 7.800, 4.147 and 5.027 arcsec, respectively. The corrected overlap count matches the review's metadata finding; actual FITS coverage is narrower. The review rerun reuses the original derived ZTF point counts/timing results and provenance rather than downloading ZTF again.

### Optical state and exposure calculation

Before the full curve retrieval, freeze a single bright-state design (not an eclipse or a rotation-phase model): per-sector median of positive finite `PDCSAP_FLUX` with QUALITY=0 and positive errors; require ≥100 good points, TIC match, `CROWDSAP ≥0.8`, TDB times and valid cadence. Reconstruct BJD using FITS TIME+BJDREFI+BJDREFF; cadence windows centered on timestamp, clipped at adjacent midpoints to avoid double-counting; QUALITY=0 cadences only. Good coverage is fraction of RF integration accounted for by these optical windows. Treat invalid cadences and gaps as missing.

Using per-sector robust fractional scatter (1.4826×MAD), on means fractional positive flux excess ≥max(2%, 5× per-point fractional error, 3× scatter); off means |fractional excess| ≤min(2%, max(1%, 2× per-point error, scatter)), excluding on. These are descriptive sustained bright/off-baseline labels, not universal stellar flare classifications or optical/radio causality; a high duty cycle/activity or detrending could bias median baseline. For each radio integration require ≥80% classified optical cadence coverage; let g be bright fraction of classified time, on if g≥0.8, off if g≤0.2, mixed otherwise. Do not fill unclassified intervals or infer timing from ZTF points outside integration. Require at least two distinct visits separated by ≥1 day in each of on and off categories as simple preliminary gate; alternative predeclared continuous-template gate not attempted for these data. No optical threshold or time lag tuned using radio outcomes.

| SRSC / DR1 ID | TIC / sector | Product | Radio image ID | Good coverage | g / state |
|---|---|---|---|---:|---|
| 00054 / 13497959 | 282501711 / 87 | SPOC 120 s, 15,589 good points, crowding 0.9898 | 9469 | 0% | unknown (development) |
| 00251 / 14830692 | 155991217 / 69 | SPOC 120 s, 14,812 good points, crowding 0.9999 | 7746 | 100% | 0 / off (development) |
| 00286 / 15141969 | 387313600 / 67 | TESS-SPOC 200 s, 8,318 good points, crowding 0.9859 | 7684 | 99.998% | 0 / off (development) |
| 00338 / 13542541 | 353053003 / 82 | TESS-SPOC 200 s, 10,292 good points, crowding 0.9865 | 8873 | 99.999% | 0 / off (holdout group) |
| 00352 / 14888823 | 389423271 / 67 | SPOC 120 s, 13,862 good points, crowding 0.9983 | 7689 | 99.997% | 0 / off (development group) |

Four genuinely simultaneous baseline optical states, **no on states, no qualified source**, and none has a reliable repeated effect design. For 00054 seven nominal cadences intersect the integration, all with QUALITY=4096; the unchanged QUALITY=0 criterion rejects them rather than interpreting the gap as an off state. The five metadata-overlapping stars could not reach four visits even with the most favorable unverified product interpretation. No R1b optical state classification uses DR1 fluxes.

### Stable-orbit alternative

Gaia DR3 has an eclipsing binary table with reference time (BJD TCB minus 2455197.5) and frequency/error ([data model](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_variability_tables/ssec_dm_vari_eclipsing_binary.html)); an exact-ID ADQL screen for the 29 Gaia DR3 IDs in this frozen cohort was attempted, HTTP 503, no verified result. (Gaia DR4 launched on 2 December 2026 and supersedes DR3 for any future explicitly scoped stable-orbit follow-up, subject to the 2020→2023/2025 gap and DR4 known issues.) The longer Gaia DR4 baseline and recent independent orbital ephemerides could be more helpful than contemporaneous flare windows. Do not treat the failed query as absence of binaries, equate rotation/starspot period with stable orbital clock or assume zero reference-time covariance. Gaia DR4 and Roman observations do not overlap VAST DR1 directly. For a subsequent explicitly scoped sample, require a classified stable orbital binary, validated more recent optical period/epoch with aliases/covariance/period-change accounted for, TCB/TDB consistency, predicted 95% phase interval inside the prespecified window, and ≥2 on/≥2 off or nondegenerate exposure-integrated template before inspecting VAST fluxes. ASAS-SN/ATLAS sustained-state or updated orbital timing and other radio releases may be useful; **not queried here**, no claim that other optical archives lack coverage.

## Bounded synthetic code/recovery gate

The offline estimator accepts y, exposure-weighted g, positive-definite fixed C and optional nuisance regressors. Whiten by Cholesky and solve signed amplitude with intercept+nuisance; independently project g out of nuisance in the C⁻¹ metric using explicit covariance solves. Check amplitude/SE/T parity for full and every leave-one-out fit. Require at least two informative low and high epochs with span≥0.25, full rank/no severe collinearity; return abstention for flat/collinear sources. Use minimum absolute signed T over full and every leave-one-out fit only when all signs consistent; otherwise zero. This is not Gaussian-tail calibration. The code has no API to read real radio fluxes for the preflight.

800 seeded null/injection cases per seed = 10 fields × 8 kinds × 10 repeats (11 visits per star, fixed-order illustrative cadence). Whole fields 0–4 development; 5–9 heldout. Baseline 2–15 mJy, thermal errors 0.15–0.35 mJy, field-shared 2% residual gain jitter with time-index correlation 0.6 (simulation uses known null baseline in C, **not** an estimated real gain model), signed 0.25–1.25 mJy coupled amplitudes. Kinds: null, unrelated positive radio flare, correctly coupled, template shifted by one visit (timing misspecification rather than a fitted ephemeris), exposure dilution, signed single outlier, flat and exactly nuisance-collinear. The unrelated flare and outlier formerly had identical injection rules; the review correction makes the flare positive-only and the outlier signed. Both remain illustrative single-visit spikes, not physical flare models.

Same covariance for generalized eta (constant-model GLS reduced chi-square), radio blind maximum residual and conditioned fit; conventional V (modulation index) computed directly, optical-only template contrast is a diagnostic proxy, not real optical activity ranking. Calibrate strict thresholds using **evaluated** development noncoupled controls, with floor(0.05 × n_evaluated) flags (ties may reduce this count); abstentions never flagged and separately reported. Thus 7/150 evaluated conditioned controls (4.67%), not the original 12/150 (8%) obscured by 100 abstentions. Noncoupled flares/outliers can be real radio variability, not independent evidence of optical coupling. This is a comparison of simulated coupling labels, not a blind radio variability false-rate measurement; 40% of all controls contain injected large radio spikes. The gain covariance, timing templates and sample composition are engineered; do not claim real amplitude or power.

**Seed 6101, each method's evaluated support:**

| Method | Dev flags / evaluated (overall n=250) | Heldout controls / evaluated (overall n=250) | Heldout coupled/diluted/misaligned / evaluated (overall n=150) |
|---|---:|---:|---:|
| Optical-conditioned | 7/150 (4.67%) | 14/150 (9.33%) | 75/147 |
| Generalized η | 12/250 (4.8%) | 16/250 (6.4%) | 4/150 |
| V | 12/250 | 22/250 | 9/150 |
| Blind residual | 12/250 | 17/250 | 0/150 |
| Optical-only template contrast | 0/250 (ties) | 0/250 | 0/150 |

End-to-end conditioned rates including abstentions are 7/250 (2.8%) development, 14/250 (5.6%) heldout, and 75/150 (50%) positive recovery. Conditioned: 43/50 aligned, 26/47 evaluated diluted (26/50 overall), 6/50 shifted. Reference parity max absolute 3.2e−14; aligned normalized error RMS 1.16, 43/50 within 1.96 estimated SE, differently timed RMS 5.48, 7/50 within 1.96 SE. Correct timing can help synthetic matched-filter recovery; wrong timing can substantially degrade it.

**Common evaluated support (same controls and positives for every method, seed 6101):**

| Method | Dev /150 | Heldout controls /150 | Heldout positives /147 |
|---|---:|---:|---:|
| Optical-conditioned | 7 | 14 | 75 |
| Generalized η | 7 | 2 | 0 |
| V | 7 | 12 | 8 |
| Blind residual | 7 | 2 | 0 |
| Optical-only template contrast | 0 (ties) | 0 | 0 |

The thresholds themselves depend on the mixture. η threshold 6.751 on all mixed controls (10.589 on common evaluated support), vs 1.996 when trained only on 50 pure quiet nulls. At the quiet-calibrated operating point (2/50 dev flags), η flags 5/50 heldout quiet, 95/250 heldout mixed controls and 80/150 heldout positives rather than 4/150. Conditioned quiet-calibrated threshold 0.813 (mixed 1.394), 12/50 quiet, 35/250 mixed (35/150 evaluated), 94/150 positives (94/147 evaluated). The apparent recovery advantage against the mixed-calibrated η is strongly affected by the exaggerated injected-spike mixture; the quiet-only calibration is a sensitivity diagnostic, not a replacement adopted after looking at heldout results.

**Seed variability: 6101–6130 inclusive, 24,000 cases.** Each seed independently repeats the field split and calibrates thresholds from its development controls. Table entries are heldout false-coupling flag counts, mean ± standard error across seeds (sample SD and observed range):

| Support / method | Mean ± SE | SD | Range | Mean evaluated rate |
|---|---:|---:|---:|---:|
| Own / conditioned (150 evaluated) | 8.000 ± 0.696 | 3.815 | 1–18 | 5.333% |
| Own / η (250 evaluated) | 11.700 ± 0.875 | 4.793 | 2–21 | 4.680% |
| Common / conditioned (150 evaluated) | 8.000 ± 0.696 | 3.815 | 1–18 | 5.333% |
| Common / η (150 evaluated) | 7.033 ± 0.723 | 3.961 | 0–16 | 4.689% |

Paired common-support conditioned-minus-η counts: mean +0.967 ± 1.049 SE, SD 5.744, range −8 to +15. These simulations do not establish a structural false-coupling excess (or equivalence); seed variability is substantial. The earlier one-seed claim was not supported by matched denominators or repeated draws. Do not tune the threshold on assessment splits or claim synthetic gain satisfies the science gate. Need independent real controls and covariance model, including peak-specific smearing vs integrated flux diagnostics from R1a. Batched whitened leave-one-out solves make the seed study fast, with the primary seed checked against independent reference GLS for all full and leave-one-out fits; unit tests also compare scalar and batched fits.

Independent beam-photometry check on the same 11 mock signed flux stamps (elliptical rotated Gaussian, correlated smoothed-pixel noise; 100 independent blank-noise amplitude realizations) reuses R1a's zero-offset conventional beamfit versus a separately constructed covariance-ellipse template dot-product. 6.7e−16 mJy max pixel-fit difference. For a 0.2 mJy injected amplitude, GLS recovers 0.296 ± 0.103 mJy on this one synthetic realization; same fitted fluxes and independent weighted reference. Not a real image retrieval or imaging-covariance calibration.

Eleven fast offline unit tests passed: signed weighted fit, independent nuisance fit, collinear/flat abstention, single-visit leave-one-out rejection, exposure dilution and missing cadence, barycentric time transformation/proper-motion wrap, field grouping including prior R1a fields and visit spacing, threshold and exact McNemar power. Additional checks cover proper-motion-aware MAST matching, TIC conflicts and FITS header identity, evaluated-control calibration/empty support and batched leave-one-out parity. py_compile all four scripts + tests. No full repository CI run.

## Power and decision

Actual eligible sources n=0; actual heldout independently verified positive labels n=0; independent true radio controls n=0. There is no identifiable real paired recovery comparison or valid matched control false-alert experiment. With all 11 prospective heldout stars magically eligible and verified (not observed), q=0.30 illustrative discordance and all wins would still give exact two-sided McNemar power only 7.82%; for all 23 R1a-unseen candidates ignoring field split the optimistic bound is 73.1%. These upper bounds assume independent labels and no losses, not an estimated effect. Real covariance and clustering would need frozen empirical development estimates. No valid false-alert estimate, no recovery statistics, and no conclusions about optical/radio physics or subthreshold detections.

**Stop R1b-cat bright-state real retrieval here.** No new DR1 flux data read, no discovery candidate, no scientifically verified gain. Useful next scoped feasibility is the **stable orbital ephemeris route** via a different independent optical selection (Gaia EB/NSS + more recent optical epoch/period), which can predict state at sparse radio visits. A sustained longer-than-visit optical state may be another hypothesis if adequately sampled by ASAS-SN/ATLAS; do not relax bright-state coverage rules post hoc. Could also select earlier radio archives with better actual overlap (separate calibration and access study); no retroactive epoch selection. Reassess counts and power before another real-data experiment. R1b-forced is still blocked on authentic SODA arbitrary-position cutouts and R1b-cat feasibility; R2/R3 remain deferred. R0b waits for actual Gaia leads.

## Cost, provenance, and reproduction

Original session reused the 519,397,870 B R1a radio cache (verified input hashes in the frozen manifest); **zero new DR1 data transferred**. SRSC files `stars.dat` 270,745 B, `radio.dat` 1,088,850 B, ReadMe 15,397 B. Total 1,374,992 B. VizieR TAP metadata probe returned HTTP 503; direct SRSC download worked. One ZTF/MAST initial connection probe returned 23,883/1,958 B; actual 49-request optical batch = 47 metadata/curve requests + 2 FITS, 48 successes/one timeout, 3,412,603 B saved. Total saved science input/metadata transfer **4,813,436 B** (excluding failed-response bodies/redirect transactions; see logs, not exact wire bytes); additionally one Gaia EB query returned 503. Total initiated archive queries incl two failed TAP probes, three SRSC, two initial optical probes, actual 49 = 56; three concurrent max, no retries, 45 s timeout per batch request, 2/3/12 MB caps and ≤40 TESS product cap. Far below 1 GB per-run transfer and no large radio downloads. Original frozen catalogue 18.94 s wall / 21.11 CPU s; final strengthened split/metadata rerun 8.94 s wall / 11.02 CPU s; final optical screen 5.96 s wall / 7.85 CPU s; final synthetic 13.34 s wall / 15.21 CPU s, tests ~2 s inside unittest. Exploratory scans were not tracked by a cumulative CPU ledger, but bounded runs were comfortably within the 10 CPU min cap. Review rerun used the committed frozen catalogue and prior ZTF derived results (prior snapshot hash and byte count in the optical JSON; star IDs, field groups, partition and image/start times checked before reuse). The newly fetched 29 MAST responses and five FITS totaled **8,304,668 B** across 34 successful requests, making cumulative saved science payload **13,118,104 B**; no new SRSC, DR1 or ZTF transfer. The 30-seed synthetic rerun took 15.05 s wall / 16.74 CPU s; eleven offline tests <1 s. No raw archive files or credentials committed.

Run from repo root, with `VAST_DIR` pointing to the verified R1a cache, `OPTICAL_DIR` outside Git. Fetch current SRSC direct files (check byte counts/hashes against committed catalogue snapshot; a later live release can change results):

```bash
mkdir -p "$OPTICAL_DIR"
for f in stars.dat radio.dat ReadMe; do
  curl -fLsS --max-time 30 --max-filesize 4000000 \
    "https://radiostars.org/data/download/$f/" -o "$OPTICAL_DIR/$f" || exit 1
done
python python/research_vast_r1b_preflight.py --radio-dir "$VAST_DIR" \
  --optical-dir "$OPTICAL_DIR" --r1a-results docs/radio-r1a-results.json \
  --output "$OPTICAL_DIR/frozen-catalogue.json"
# Explicitly networked, bounded public archive requests; only if rerun permitted.
python python/research_vast_r1b_fetch.py --catalogue "$OPTICAL_DIR/frozen-catalogue.json" \
  --optical-dir "$OPTICAL_DIR"
python python/research_vast_r1b_screen.py --catalogue "$OPTICAL_DIR/frozen-catalogue.json" \
  --optical-dir "$OPTICAL_DIR" --output /tmp/r1b-optical.json
python python/research_vast_r1b_synthetic.py --output /tmp/r1b-synthetic.json
python -m unittest discover -s python -p test_research_vast_r1b.py -v
```

For the review-only MAST refresh without re-downloading catalogue/radio/ZTF data, use the committed frozen catalogue and the exact previous optical result:

```bash
git show cd4a35e23d08e1be2e8e8525a041cae6395045e0:docs/radio-r1b-cat-optical.json > /tmp/r1b-prior-optical.json
python python/research_vast_r1b_fetch.py --catalogue docs/radio-r1b-cat-catalogue.json \
  --optical-dir "$OPTICAL_DIR" --tess-only
python python/research_vast_r1b_screen.py --catalogue docs/radio-r1b-cat-catalogue.json \
  --optical-dir "$OPTICAL_DIR" --previous-optical /tmp/r1b-prior-optical.json --output /tmp/r1b-optical.json
```

Derived results: [frozen catalogue/epoch metadata](radio-r1b-cat-catalogue.json), [optical access/coverage and request log](radio-r1b-cat-optical.json), [synthetic diagnostics](radio-r1b-cat-synthetic.json). Data acknowledgement: CSIRO/ASKAP/VAST [DR1, CC BY 4.0](https://doi.org/10.25919/nh9d-t846); SRSC Driessen et al. 2024 and [radiostars.org](https://radiostars.org/); ZTF public via NASA/IPAC IRSA; TESS and SPOC/TESS-SPOC high-level science products via MAST. All identifiers are public archive science records, not new candidates; credit original survey/catalogue authors and observing teams.

