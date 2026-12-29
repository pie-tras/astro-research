# Discovery techniques beyond the current pipeline

**Research note · 2026-12-29 · proposed for review, not an implementation commitment**

Baseline: [main at 76ad7614](https://github.com/pie-tras/astro-research/tree/76ad7614a9d38da6bebdd54d0086755d8de852af). This is a targeted literature and repository survey, not a systematic literature review or a report of new astronomical detections. No new data downloads, code execution, runtime measurements or recovery experiments were performed for this note. Costs, priorities and acceptance thresholds below are proposals. References link to papers or official documentation consulted during the survey.

## 1. Executive decision

The project can already search for periodic flux variations, isolated boxes, point-source difference-image events, and moving objects, and fit several microlensing models. The largest new opportunity is to stop requiring every discovery to resemble one of those signals. Three additional observables are especially useful: **spectral morphology, multi-survey spectral energy distributions (SEDs), and persistent changes/non-detections**. A fourth opportunity is to rank unusual combinations of evidence across these observables.

Recommended next experiments, in order:

1. Gaia XP spectral outliers and compact-remnant binaries: catalogue-first, independent of Roman image-processing bottlenecks.
2. Irregular, asymmetric and persistent photometric changes: reuse the existing time-series stack and make a separate discovery channel that does not reject recurring activity by design.
3. Optical-to-infrared excess and disappearance searches: a targeted technosignature-compatible programme with astrophysical null hypotheses and quantitative completeness.
4. Context-aware anomaly ranking over existing outputs, with human review and known-object holdouts.
5. Extend proven Roman mover work below catalogue detection limits, but do not duplicate the existing shift-and-stack roadmap; prioritize an external benchmark and independent-epoch recovery.

A publishable result need not be a newly discovered object. A reproducible selection function, a well-characterized unusual population, improved recovery at a matched false-alert rate, or a defensible upper limit can be a paper even if all candidates are ultimately natural or previously known.

## 2. What exists, what is planned, and what this adds

Status is inferred from the pinned tree, selected source files, README and research documentation; it does not prove absence of an unpublished branch or private work. The open PR listing included streaming Roman subtraction and dense BLS/FFA/NUFFT improvements. Those are not new proposals here.

| Area | Existing baseline / evidence | Already in roadmap or partial | Additional research gap |
| --- | --- | --- | --- |
| Gaia | [events.rs](../crates/gaiaphot/src/events.rs): contiguous-point boxes around a local baseline; [lightcurve.rs](../crates/gaiaphot/src/lightcurve.rs): clipped statistics and LS; [vet.rs](../crates/gaiaphot/src/vet.rs): colour, recurrence, acquisition and coincidence checks | Multi-harmonic/multiband LS, variability features, detrending, TLS/FFA and aliases in [P3](roadmap/phase-3-science-engines.md) | Change points, asymmetric/complex templates, conditional outlier ranking, spectral and astrometric selections |
| Microlensing | [lens.rs](../crates/gaiaphot/src/lens.rs), [microlensing.md](microlensing.md): single/finite-source lens and flare comparison; two-observer link | Binary lens, parallax, astrometric lensing, weak-FFP matched filters | Periodic self-lensing binaries; independent astrometric/RV compact-object search; population-level rates |
| Roman/ZTF | [detect.rs](../crates/diffphot/src/detect.rs): Gaussian matched filter and signed pixel groups; dither-phase references or kernel subtraction, forced photometry | ePSF, streaming, ZOGY-like maps in shift-stack plan, trail-aware search | Non-detection-aware long-baseline searches; stationary spacetime likelihood; ZOGY comparison as a test, not a new roadmap claim |
| Solar system | [slow-movers.md](slow-movers.md): catalogue linking and predicted-position verification; [correlation.md](correlation.md): distance-grid orbit linking, known-track occultation stacking | KBMOD, THOR-style links, ADES, ramp occultations | Independent blind precovery and orbit uncertainty calibration; test alternate population/search domains rather than reannounce existing design |
| Cross-survey | [photdata schema](../crates/photdata/src/schema.rs): sources, measurements, coverage-related data, events, links; [followup](followup.md): HST/JWST archive catalogue measurements | Expanded matching, store and follow-up | WISE/2MASS/XP/NSS adapters, counterpart hypotheses, coverage-qualified limits and physical SED fitting |
| Candidate handling | [findings](../findings/README.md): reality and prior-publication status separately rated | Viewer improvements | Calibrated novelty scores and class-specific model comparison; versioned human-review feedback |

The existing findings inventory documents 554 candidates, including nine distant movers posted as candidates, two unlisted but not posted, and 148 Roman LMC variables not fully checked. The latter are not discoveries: OGLE and VMC were unavailable at the time of the repository's comparison. First close these catalogue gaps and recover the additional slow-variable candidates from the corrected pipeline (see [audit review](audit.md#real-and-fixed)). The cheapest additional science may be a better analysis of data already searched.

## 3. New or materially extended methods

### A. Gaia XP spectral anomaly detection — P1, catalogue-first

**Targets:** metal-polluted white dwarfs, unusual emission-line stars, composite binaries, carbon-rich stars and other peculiar SEDs. This is a separate discovery modality from epoch photometry.

**Precedent:** Gaia DR4 already applies self-organizing maps to XP outliers [1]. A published study used UMAP to organize a sample of 96,134 white dwarfs and identify unusual spectral groups [2]. Consequently, reproducing Gaia's outlier flag alone is not novel.

**Method:** start with a magnitude/parallax-quality-limited white-dwarf CMD sample. Retrieve XP coefficients and covariance (or calibrated spectra and their errors); normalize shape separately from absolute luminosity. Fit a local reference conditioned on colour, magnitude, extinction and S/N. Rank robust residuals in a whitened spectral space and density/nearest-neighbour scores; inspect the line-band residuals, rather than relying on a two-dimensional UMAP visualization as a statistic. Test spectral coefficients versus rebinned spectra with correlated errors accounted for. Later add epoch XP residuals if available and useful, following GaiaXPy masking guidance [3].

**Integration:** add a small Python prototype (proposed `python/xp_anomalies.py`) using GaiaXPy for reference; output Parquet with release-qualified source IDs, feature values, scores, uncertainties and provenance; join via photdata. Only port demonstrated bottlenecks to Rust. Do not coerce spectra into the existing single-band light-curve schema.

**Pilot:** 20k–100k white-dwarf candidates (proposed cap); compare with published spectral classes, Gaia OA/UCA and the Montreal White Dwarf Database; blind-hold out classes and spatial regions; inspect top 100 plus 100 stratified random controls. Validate with higher-resolution SDSS/DESI spectroscopy where available. A publishable output is an independently validated rare spectral subgroup or an improvement over Gaia's existing outlier ranking at equal review budget. Low-resolution XP spectra cannot establish narrow artificial emission lines.

### B. Dormant compact-object binaries and periodic self-lensing — P1/P2

**Targets:** unseen massive companions (white dwarfs, neutron stars, black holes), self-lensing binaries and unusual stellar remnants. Distinct from the single-event lens fit and astrometric *microlensing* on the roadmap.

Gaia BH3 illustrates astrometric discovery of a massive unseen companion [4]. Kepler's KOI-3278 illustrates periodic positive pulses from a self-lensing white dwarf [5].

- **B1 astrometric screening:** ingest available Gaia non-single-star (NSS) orbital solutions, covariance, parallax, quality flags and RV data. For a dark companion, the astrometric mass function in solar units is approximately `(a_phot/AU)^3 / (P/yr)^2 = M2^3/(M1+M2)^2`; convert angular semimajor axis using parallax. This assumes a negligible-light companion; a photocentre is not generally the primary's orbit. Propagate correlated errors and host-mass uncertainty, fit luminous-companion alternatives, and verify period/amplitude with independent RVs or astrometry. Screen scan-angle aliases, poorly constrained inclinations, triples and blended binaries. High RUWE alone is not a black-hole detection.
- **B2 self-lensing:** run a positive-pulse periodic search on Kepler/TESS, then fit a finite-source lens pulse plus possible companion eclipse, ellipsoidal modulation and Doppler beaming; integrate over exposure times. Existing BLS is a negative-box baseline; a sign-flipped implementation is an inexpensive first comparison. Periodic stellar flares, pulsations and eclipses are the main nulls. Gaia cadence will rarely resolve hour-scale pulses; Roman/TESS/Kepler are more suitable.

**Pilot:** recover BH1/BH2/BH3 and published low-mass binaries using the appropriate available data products; reproduce KOI-3278 and inject periodic pulses over real light curves. Compare to existing lens/events/BLS results. Confirm any new high-mass companion candidate with spectroscopy and a full orbital fit, not a catalogue threshold. Proposed entry points: `python/nss_candidates.py`, `python/self_lens_validate.py`, then reusable Rust kernels.

### C. Change points, ramps and asymmetric dips — P1

The current `events::find` uses a finite number of consecutive points, not elapsed-duration templates. A multi-year trend, a state transition, or a complex dimming can therefore rank poorly or be split. The existing roadmap's detrending and general features help but are not detectors for these shapes.

1. **Bayesian Blocks / penalized change points.** For independent Gaussian flux measurements, use block fitness `(sum(w*y))^2 / (2*sum(w))`, with `w = 1/sigma^2`, and an empirically calibrated penalty per block. Dynamic programming finds a piecewise-constant solution (naive O(N^2)); compare against Astropy point-measurement Bayesian Blocks [6]. Add separate ramp/persistent step tests (piecewise-linear regression or robust likelihood), explicit gap treatment and temporal-duration support. A change located inside a gap is interval-censored, not precisely timed. For long, correlated curves use a separate red-noise/null model; do not apply white-noise significance unchanged.
2. **Asymmetric negative events.** Fit fast-ingress/exponential-egress templates and their time-reversed counterparts, plus symmetric boxes, trapezoids, extinction dips and eclipses. Match over actual exposure-integrated durations; compare likelihood at matched trials and add multi-band extinction slopes. Exocomet transit searches provide direct precedent [7,8]; Boyajian's star's differential reddening provides a strong natural null for apparently unusual dimming [9]. A grey dip is not sufficient evidence of artificial occultation.
3. **Dedicated flare/outburst branch.** Fit empirical fast-rise/multi-exponential decay flare templates and repeated or compound flares [10], allowing events tagged `busy_star` rather than treating recurrence as a fatal veto. The repository's own [event-filter.md](event-filter.md) reports 47/83 recovered known flares rejected as busy stars. This branch should keep instrument/episode vetting and separately classify recurrent activity.

**Pilot:** use public Kepler/TESS benchmark curves plus the existing Roman LMC and ZTF sample; first test on 10k–50k curves with different cadences, injected steps, ramps, symmetric/asymmetric dips and flares. Run baseline and new detector on exactly the same samples. Quantify efficiency as a function of amplitude, elapsed time, observation count, duty cycle, colour and magnitude; explicitly assess loss due to detrending or reference absorption. Candidate science: unusual long-duration dimmers, changing-state binaries, exocomet-like systems, flare frequency/energy distributions, and changing-look AGN (with host/spectroscopic confirmation).

Implementation: small pure functions alongside `gaiaphot::events` with optional detector configuration in `survey`; keep detector-specific scores, fitted timescales and competing hypotheses in a sidecar table. Preserve the original baseline.

### D. Infrared waste-heat / optical–IR SED residuals — P1 pilot, P2 scale

**Technosignature-compatible target:** an object with an optical/near-IR stellar photosphere plus anomalous mid-IR emission. Project Hephaistos II used Gaia, 2MASS and WISE [11]. Subsequent work shows that unresolved dusty background galaxies can mimic these candidates [12], including analyses using epoch-propagated positions and archival image centroids [13]. The literature is a warning against equating IR excess with technology.

**Method:** match Gaia positions propagated to each catalogue epoch to 2MASS and WISE/AllWISE; use forced photometry or image inspection at W3/W4 for the shortlist. Fit a reddened stellar photosphere plus optional thermal component, integrating through actual bandpasses. Scan temperature (e.g. 100–1000 K) and fractional reradiated luminosity with physically consistent energy balance for a chosen partial-covering model; compare against debris disk, young-star, AGB, binary and background-AGN models. Retain upper limits as censored measurements and calibration covariance, not zero flux. A pure blackbody is an exploratory model, not a unique prediction of a technological structure.

**Vetting:** WISE beam/confusion and artifact flags; proper-motion-corrected centroid offsets; high-resolution optical/NIR images; known YSOs/AGNs/debris disks, variability and extinction; X-ray/radio crossmatches where relevant. A radio counterpart can be evidence of an unrelated galaxy rather than technology. Require image-level confirmation of association and preferably higher-resolution MIR follow-up before claiming any unusual physical source.

**Pilot:** 100k nearby, good-parallax stars (proposed), stratified by colour, crowding and sky location. Reproduce known IR-excess controls and the Hephaistos candidate selection, including contaminated cases, before surveying new sources. Inject thermal components into flux/error models and add artificial offsets/blends into a small image subset; estimate completeness by temperature and fractional luminosity. Compute false association rates using shifted coordinates and local source densities. If no credible candidates remain, report an upper limit: for zero detections under a specified Poisson model and negligible background, the 95% upper fraction is approximately `3 / sum(efficiency_i)`; otherwise model background and completeness uncertainties explicitly. Do not apply it to all possible technology.

**Integration:** `python/sed_search.py` and catalogue adapter first; leave photdata's temporal measurements unchanged, add source-level SED evidence and association alternatives. HST/JWST follow-up can use the existing `followup` crate; MIR imaging/spectroscopy requires additional data support. Survey a defined population not already exhausted by the reference search or improve its contamination handling to justify publication.

### E. Vanishing / appearing sources and deep long-term dimming — P2

VASCO established the historical/modern catalogue comparison approach [14]. Failed-supernova candidate N6946-BH1 illustrates the necessity of deep infrared follow-up and competing dust hypotheses [15].

**Method:** do a *bidirectional* crossmatch between historical and modern catalogues/images (POSS/Pan-STARRS/Gaia/ZTF; later Rubin where available), propagating motion and positional covariance. Start with repeated same-survey observations, then add heterogeneous epochs. A missing catalogue row is not evidence of absence: require known footprint, local limiting flux, usable image mask and forced measurement at the expected position. Use synthetic colours/bandpass corrections; test motion alternatives, blending, saturation, plate artifacts, diffraction spikes and ordinary high-amplitude variables. For a physically motivated failed-SN search, begin with luminous massive-star progenitors in nearby galaxies and compare the bolometric luminosity before/after, not just optical flux. For general disappearance candidates include faint persistent IR sources and repeat independent images.

**Pilot:** known high-proper-motion stars, large-amplitude variables and the N6946-BH1 site as positive/negative controls for appropriate components; inject disappearances into real image pairs; validate on matched random stars with similar historical brightness. Add exposure/coverage and limiting-flux queries to photdata, not synthetic zero points. A robust catalogue of long-term fading systems, or a completeness-corrected rate, would be a natural result. No disappearing star alone demonstrates technological activity.

### F. Context-aware anomaly ranking — P1, after feature extraction

LAISS uses light-curve and host information for rare transients and approximate similarity retrieval [16]; Astronomaly shows the value of expert-in-the-loop ranking [17]. These are a complement to physical searches, not a replacement.

**Method:** train simple per-population baselines (robust standardized features, isolation forest or local kNN). Combine existing LS/box/lens outputs with proposed change-point/shape features, colours, CMD position, motion, spectral residual, neighbour/host information and independent detections. Stratify by survey, magnitude, cadence, crowding, instrument and broad source class. Explicitly represent missingness and measure whether scores are really predicting observation count or bad data. Train only on development regions; hold out entire fields, sources and event families. Use anomaly rank to route candidates to experts, not as a calibrated physical probability. Add active feedback only after a frozen benchmark exists; log labels and model versions.

**Pilot:** sample 100k summaries from the Gaia pilot or use saved results where available; run Roman LMC and ZTF separately. Compare rankings to the existing score and random stratified review at a fixed budget (e.g. 100 objects per channel). Measure precision@K, recall of known rare objects, review time and contamination categories. Use TNS for extragalactic events, Gaia variable tables, OGLE/VMC for LMC, SIMBAD/VSX as appropriate; check classes and light-curve periods, not just positional matches. If all results are artifacts, improve instrument conditioning before using more complex deep models. A later real-time broker path could prioritize rare SN, TDE, nova and hostless transient candidates for rapid follow-up.

Proposed integration: `python/anomaly_rank.py` reading versioned Parquet; add score and explanation sidecars keyed to stable source/event IDs; retain separate reality, astrophysical-interest and novelty axes in findings rather than replacing `real` and `status`.

### G. Roman mover and image-discovery extensions — P1 validation, P2 implementation

This is a **roadmap overlap**, not a new shift-and-stack proposal. KBMOD [18] and THOR [19] are explicit precedents already recognized by P3. The highest-value additions are benchmark and selection design:

- For faint movers, compare existing Roman catalogue linking against KBMOD-style likelihood stacking on exactly the same blind injected trajectories (including subthreshold objects, non-circular orbits, gaps, off-detector epochs and PSF mismatch). At each exposure compute PSF matched-filter numerator `psi = sum(P*D/variance)` and weight `phi = sum(P^2/variance)`; across a trial trajectory use `sum(psi)/sqrt(sum(phi))` for independent errors. Per-pixel covariance, masks, reference noise and trail length require calibration. The ideal equal-exposure magnitude gain is `1.25 log10(N)`, not a guaranteed gain in real data. Roman 1400's sparse detector overlap prevents the existing diffphot path; use small sky-registered calibrated-image tiles with a valid independent reference or jointly model stationary sky.
- Blind precovery: freeze an orbit posterior from the search subset, query held-out epochs/instruments with uncertainty-aware predicted positions, and compare forced measurements to off-track controls. Split by time/filter only where exposures and references are genuinely independent. Verify known asteroids, orbit uncertainty coverage, selection efficiency across distance and magnitude, and completeness losses near detector edges. Add closer and eccentric populations only after calibrating their rate/curvature space. Do not infer a precise orbit from a short arc.
- Stationary weak transients: apply the same likelihood concept at fixed sky position across elapsed-duration/rise/decay templates, not only per-frame thresholded detections. Compare ZOGY [20] with current Bramich/Gaussian subtraction at matched false alarms on ZTF; its optimality assumptions (adequate sampling, registration, background-dominated noise) need explicit testing before use on undersampled Roman.
- Novelty: refresh MPC/JPL/Skydex and published source lists before external reporting; use independent astrometry where possible and export ADES only under applicable submission requirements. Recover existing unlisted candidates before announcing another sample.

Suggested experiment: select one small Roman 1083 tile and one 1400 overlap region, with known objects and faint artificial movers. Record download, scratch, VRAM, wall time and completeness before any full-field run. Reuse the planned shiftstack crate design, not a second incompatible engine.

### H. Radio narrowband technosignatures — P3, separate modality

Breakthrough Listen offers archival filterbank data and public search outputs [21]. Doppler drift searches and ML interference rejection are established [22,23]. This is genuinely outside the present optical/IR stack; there is no basis to claim current Gaia or Roman broadband fluxes detect radio transmitters.

**Method:** prototype on a small public on/off cadence subset using turboSETI or equivalent drift integration; inject signals with realistic drift, bandwidth, duty cycle and S/N (e.g. setigen). Compare signal-present and signal-absent scans including subthreshold off-source RFI, multi-beam information if available, known interference bands, frequency/clock systematics and independent re-observation. Report searched frequency coverage, drift-rate coverage and power sensitivity, not merely the number of hits. Reuse sky coordinates, candidate provenance and optical/IR context; keep time-frequency arrays in a separate data model. Only build Rust/GPU acceleration after quantifying an advantage over established tools. This is lower priority because acquisition/compute and independent RFI vetting differ substantially from the current project.

## 4. Prioritization and first executable milestones

P1 = immediate exploratory work using bounded public samples; P2 = follow after pilot; P3 = independent workstream. Effort is relative, not a schedule or measured runtime.

| ID | Experiment | Marginal science return | Effort / dependency | Proposed pilot deliverable |
| --- | --- | --- | --- | --- |
| X1 | XP spectral outliers | High; new observable | Low–medium; XP adapter, reference spectra | Frozen WD sample, ranked anomalies, spectroscopic controls |
| X2 | Change points / asymmetric dips / repeated flares | High; broad existing data reuse | Medium; cadence and red-noise validation | Detector comparison, recovery/false-alert curves, class-specific shortlist |
| X3 | Optical–IR excess | High for explicit techno-compatible science and natural disks | Medium; catalogues and images | SED fits, contamination tests, completeness surface |
| X4 | Context-aware ranking | High cross-cutting leverage | Medium; features and expert labels | Precision@100 vs existing rank and random controls |
| X5 | Roman deeper movers / precovery | High; existing strongest results | Medium–high; image I/O, roadmap | KBMOD benchmark and held-out recoveries |
| X6 | NSS/self-lensing | High for compact objects | Medium; NSS/RV and TESS/Kepler | Known binary recovery and selection function |
| X7 | Disappearance / persistent fading | High impact, lower expected yield | Medium–high; historical image calibration | Coverage-aware change catalogue |
| X8 | Radio SETI | High interest, uncertain marginal return | High; new format and validation | Small reproducible RFI-controlled pilot |

First resolve missing OGLE/VMC comparisons and retrieve the slow variables from the fixed run. Then start X1/X2/X3 on bounded samples in parallel if reviewers agree. X4 can consume the resulting features; X5 follows existing roadmap work. X6–X8 can be independent experiments if a contributor owns them. Do not delay a useful catalogue-first experiment until all Rust/streaming infrastructure is complete.

## 5. Common validation and publication gates

Extend the project's existing four-level framework in [science.md](science.md), rather than declaring success on a high score:

| Gate | Required evidence |
| --- | --- |
| 1. Arithmetic | Reference implementation agreement, deterministic synthetic edge cases, mask/NaN/units/time-system tests. |
| 2. Recovery | Inject prior to the earliest stage that could suppress a signal (images before reference/detection, photometry before detrending). Sample real noise, crowding, cadence, masks and non-detections. Report uncertainty intervals and selection function. |
| 3. Known-object / null benchmark | Freeze thresholds before independent holdout; known positives plus astrophysical confounders and real instrument artifacts. Compare to current code and established external method at equal false-alert rate or review budget. |
| 4. Novel scientific evidence | Independent epochs/instruments or appropriate physical follow-up; calibrated uncertainty; complete known-object/literature checks; report null results and candidate failures. |

### False positives at survey scale

For N = 2 billion independent trials, even a one-sided Gaussian 5-sigma threshold would give about 573 false exceedances in expectation (and a search has multiple correlated trials per source). Real tails are non-Gaussian. This example is illustrative, not a prediction of Gaia's actual candidate count. Estimate the distribution of the *maximum* statistic over each detector's whole trial grid on realistic nulls. Use block/season shuffles, offset tracks, negative/positive controls and spatial holdouts; preserve instrument correlations where possible. Calibrate by magnitude, density, cadence and exposure quality. Consider false-discovery-rate procedures only with valid p-values and dependence assumptions; otherwise use empirical error budgets. Report effective number of tests and false candidates per million sources or per searched image-area/time. A handful of clean shuffles does not establish a one-in-a-billion false-positive rate.

Proposed early pilot gates (for review): 100 reviewed top-ranked candidates and 100 random matched controls per selected channel; count all failures and unconfirmed cases; at fixed review/false-alert budget demonstrate a credible improvement over the baseline or a clearly new accessible signal regime. Include confidence intervals, not just percentages. For small rare-class samples use exact binomial or bootstrap intervals appropriate to clustering. No whole-survey launch before costs and contamination have been measured on held-out data.

### Evidence package / data model

Keep immutable search configuration, commit, catalogue release, observation IDs, exposure metadata, source and counterpart identifiers, raw/processed light curves or spectra, upper limits, masks, fitted parameters and covariance/posterior, competing hypotheses, detector and vetting scores, review history, injection seed, known-object query time/results and plots. Preserve a candidate's reasons for rejection and distinguish no coverage from nondetection. Version schemas, use photdata IDs and existing `eventview`/findings where practical; add optional sidecars for spectra, SED, feature and model-fit records before committing to new canonical tables. Data rights, catalogue terms and citation requirements must be checked before redistributing cutouts or tables.

A public candidate list or alert is not automatically a refereed discovery. Use MPC/ADES for solar-system astrometry subject to current rules, TNS where appropriate for new transients, and a manuscript with reproducible methods and suitable follow-up for stellar/technosignature-compatible anomalies. Do not label unexplained residuals extraterrestrial technology. A quantified null constraint is preferred to a speculative extraordinary claim.

## 6. Questions for reviewers

- Which science target comes first: XP rare stars, unusual dimmers, waste heat, compact companions, or fainter movers? Is a population/upper-limit paper equally desirable as individual discoveries?
- What public spectroscopy and MIR image archives are practical from the current compute environment? Can someone with OGLE/VMC access close the LMC checks?
- What is the acceptable false-alert and manual-review budget per million sources? What evidence is needed before requesting follow-up?
- Can we reserve fixed development/holdout HEALPix regions, a labelled reference set, and a separate untouched Roman epoch set? Who maintains candidate provenance?
- Is there a contributor with spectroscopy, binary-orbit or radio SETI expertise? Do we have access to independent telescope observations?
- Should experimental Python adapters remain separate until science gates pass, or should photdata immediately gain generic evidence tables? Recommend sidecars first.
- Which populations remain scientifically underexplored relative to Gaia OA, Hephaistos, VASCO, existing minor-planet searches and time-domain brokers? A literature and catalogue novelty check is required before selecting the final paper sample.

## 7. References and reproducibility entry points

Links are primary papers/official docs unless otherwise indicated. They establish precedent, not novelty or performance of our proposed code.

1. ESA, Gaia DR4 documentation, [Unsupervised Classification Analysis](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_uca.html) and [Outlier Analysis](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_oa.html).
2. *Hunting for Polluted White Dwarfs and Other Treasures with Gaia XP Spectra and Unsupervised Machine Learning* (2024), [ApJ, doi:10.3847/1538-4357/ad5d6e](https://doi.org/10.3847/1538-4357/ad5d6e).
3. GaiaXPy, [epoch spectra tutorial](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/current/epoch-spectra-tutorial.html).
4. Gaia Collaboration (2024), *Discovery of a dormant 33 solar-mass black hole in pre-release Gaia astrometry*, [arXiv:2404.10486](https://arxiv.org/abs/2404.10486).
5. Kruse & Agol (2014), *KOI-3278: a self-lensing binary star system*, [Science / PubMed](https://pubmed.ncbi.nlm.nih.gov/24744369/).
6. Scargle et al. (2013), *Studies in Astronomical Time Series Analysis VI: Bayesian Block Representations*, [arXiv:1207.5578](https://arxiv.org/abs/1207.5578); [Astropy implementation](https://github.com/astropy/astropy/blob/main/astropy/stats/bayesian_blocks.py).
7. Rappaport et al. (2018), *Likely transiting exocomets detected by Kepler*, [MNRAS 474, 1453](https://academic.oup.com/mnras/article/474/2/1453/4583467).
8. *An automated search for transiting exocomets* (2019), [MNRAS 482, 5587](https://academic.oup.com/mnras/article/482/4/5587/5173081).
9. Boyajian et al. (2018), *The first post-Kepler brightness dips of KIC 8462852*, [ApJL, doi:10.3847/2041-8213/aaa405](https://doi.org/10.3847/2041-8213/aaa405).
10. Davenport et al. (2014), *Kepler Flares II: The Temporal Morphology of White-Light Flares on GJ 1243*, [arXiv:1411.3723](https://arxiv.org/abs/1411.3723).
11. Suazo et al. (2024), *Project Hephaistos II: Dyson sphere candidates from Gaia DR3, 2MASS, and WISE*, [arXiv:2405.02927](https://arxiv.org/abs/2405.02927).
12. *Background Contamination of the Project Hephaistos Dyson Spheres Candidates* (2024), [arXiv:2405.14921](https://arxiv.org/abs/2405.14921).
13. *Archival diagnostics for potential background contaminants of Project Hephaistos Dyson Sphere candidates* (2026), [MNRAS, doi:10.1093/mnras/stag1558](https://doi.org/10.1093/mnras/stag1558).
14. *The Vanishing and Appearing Sources during a Century of Observations Project I* (2020), [AJ, doi:10.3847/1538-3881/ab570f](https://doi.org/10.3847/1538-3881/ab570f).
15. *The Search for Failed Supernovae with the Large Binocular Telescope: The Mid-infrared Counterpart to N6946-BH1* (2024), [ApJ, doi:10.3847/1538-4357/ad18d7](https://doi.org/10.3847/1538-4357/ad18d7).
16. *Anomaly Detection and Approximate Similarity Searches of Transients in Real-time Data Streams* (2024), [LAISS, arXiv:2404.01235](https://arxiv.org/abs/2404.01235); [reLAISS update](https://doi.org/10.3847/2515-5172/adef56).
17. *Astronomaly: Personalised active anomaly detection in astronomical data* (2021), [Astronomy and Computing](https://www.sciencedirect.com/science/article/pii/S2213133721000354).
18. [KBMOD documentation](https://epyc.astro.washington.edu/~kbmod/) and [implementation / cited papers](https://github.com/dirac-institute/kbmod), Whidden et al. (2019), Smotherman et al. (2021).
19. Moeyens et al. (2021), *THOR: An Algorithm for Cadence-Independent Asteroid Discovery*, [arXiv:2105.01056](https://arxiv.org/abs/2105.01056).
20. Zackay, Ofek & Gal-Yam (2016), *Proper image subtraction: optimal transient detection, photometry and hypothesis testing*, [arXiv:1601.02655](https://arxiv.org/abs/1601.02655).
21. Breakthrough Listen, [1327 Star Analysis and Public Data Release 1](https://seti.berkeley.edu/listen2019/opendata.html).
22. Ma et al. (2023), *A deep-learning search for technosignatures from 820 nearby stars*, [Nature Astronomy, doi:10.1038/s41550-022-01872-z](https://doi.org/10.1038/s41550-022-01872-z).
23. *A Novel Technosignature Search in the Breakthrough Listen Green Bank Telescope Archive* (2025), [AJ, doi:10.3847/1538-3881/adbc5e](https://doi.org/10.3847/1538-3881/adbc5e).
