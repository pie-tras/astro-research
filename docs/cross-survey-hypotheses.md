# Cross-survey predictive discovery experiments

**Plan for review · 29 December 2026 · baseline [98567ec](https://github.com/pie-tras/astro-research/tree/98567ec6878991a5c22c5b46b5dfe63ae912ef2b)**

This is a research plan, not a claim of new physics, a novel algorithm in the literature, or a discovery. It extends [discovery-techniques.md](discovery-techniques.md) rather than superseding its priorities. Literature searches covered recent Gaia DR4 documentation and papers on variability-induced motion, difference imaging, astrometric lensing, digital tracking, archival transit recovery and Bayesian observing design. The literature search is not exhaustive; related methods already exist. The original proposals are combinations and targeted experimental designs. Only a small synthetic photocentre experiment was run; no astronomical data were retrieved, no archive access was assumed, and no production code or active Gaia run was changed.

## 1. Guiding principle: discovery as a prediction

A promising new search should produce something an independent, established method can test: a sky position and uncertainty ellipse, an exposure/time window and predicted amplitude, a spectral contrast, or an orbit posterior and image locations. Fit a hypothesis to one subset; freeze its predictions; retrieve the minimum independent data needed to distinguish it from competing explanations.

The available surveys are not interchangeable. Gaia DR4 provides sparse multi-band photometry and newly released per-transit astrometry and XP spectra; Roman provides dense, high-resolution images in selected fields; ZTF provides long optical baselines; HST/JWST offer selected deeper or higher-resolution measurements. TESS, WISE, VIRAC2, etc. require additional adapters or targeted archival retrieval (see [PR #32](https://github.com/pie-tras/astro-research/pull/32)). Gaia DR4 ends in January 2020, so Roman commissioning and Gaia DR4 cannot confirm the same nonrecurring event simultaneously. Use non-overlapping surveys for persistent counterparts, recurrence, motion and predictions at new epochs, not imaginary simultaneous coverage.

Existing [photdata](photometry-format.md) provides sources, measurements, exposures, coverage and links. [correlate](correlation.md) already links overlapping events, fits lens parallax and links slow movers. In particular, [track.rs](../crates/correlate/src/track.rs) already performs orbit-conditioned occultation likelihood stacking, including positional uncertainty and off-track controls. It would be misleading to propose that as new. The gap is a general *predict, select, verify* workflow, plus additional physical observables unavailable to a scalar light curve.

### Recommended sequence

| Order | Experiment | Main hypothesis | Status |
| --- | --- | --- | --- |
| 1 | V1 — Flux–position–spectrum closure | A recurring change belongs to a specific sky component; its variable spectrum distinguishes natural alternatives | Synthetic geometry tested; real feasibility unknown |
| 2 | V2 — Disagreement-directed archive retrieval | Selecting existing observations where hypotheses differ extracts more confirmation per byte than blind retrieval | Design only; established experimental-design precedent |
| 3 | V3 — Orbit-conditioned complementary observables | Weak reflected light and shadow evidence can complement each other, with independently predicted detections | Extension of existing track and shift-stack work |
| Conditional | V4 — Multiple-source astrometric lens trail | A nearby unseen lens produces a coherent vector field along a physically constrained path | Theory has precedent; likely low event rate |
| Fallback | V5 — Sparse sufficient statistics / adaptive grids | Reuse existing validated kernels with fewer evaluations at equal sensitivity | Benchmark only |

V1 is the only immediate new algorithm experiment. V2 is a useful independent small pilot even if V1 fails; V3 should follow the existing mover roadmap. V4 stops at an analytic rate/coverage screen unless promising. No large compute commitment without review.

## 2. V1: flux–position–spectrum closure

### 2.1 Why it might work

A faint eclipsing binary next to a bright star can appear to be a strange dip in the bright star. Conversely, a truly peculiar variable may be hidden inside a blended light curve and missed by a source-position search. We can exploit the change itself to infer where the changing photons originate and what their spectrum is, rather than treating blending exclusively as a reason to reject the event.

Variability-induced motion (VIM) is established [1]; Gaia's NSS pipeline already fits VIM and scan-angle models [2]. Kepler difference-image centroid vetting and TESS Localize are established [3,4]. Gaia's epoch spectroscopy calibration paper [5] describes time-variable spectra and even an approach for transients. Thus neither photocentre inversion nor variable spectroscopy alone is novel. The potential contribution is an event-conditioned, cross-survey closure test on the *same latent variable component*, using its location and spectral contrast together to decide where and when to retrieve independent observations. Compare to Gaia NSS VIM, the scan-angle model, and ordinary image-centroid methods before claiming incremental value.

### 2.2 Derivation

Let unresolved components have fluxes F_j and tangent-plane positions r_j. Total flux F and first moment m = F c = sum(F_j r_j), where c is the centroid. If only one component at r_v changes and all light is captured with constant throughput:

```text
F(t) c(t) - F0 c0 = [F(t) - F0] r_v
c(t) - c0 = [Delta F(t)/F(t)] (r_v - c0)
```

With g_i = Delta F_i/F_i and along-scan unit vector n_i, the ideal AL displacement is g_i n_i dot (r_v - c0). Fit a joint model to AL positions:

```text
y = X beta + Z q + noise
Z_i = g_i [n_ix, n_iy]
q = r_v - c0
```

X includes position, proper motion, parallax and any justified calibration/scan-angle nuisance terms. Fit in the actual Gaia local-plane coordinate system using the official epoch-astrometry recipe, not a conversion of catalogue RA/Dec into made-up AL measurements. Project nuisance terms out in whitened coordinates, then solve the two-component weighted fit and retain covariance, conditioning and likelihood improvement. A single scan direction measures only one projection. Nearly parallel informative visits, unmeasured baseline, or degeneracy with the nuisance model produce a ridge or no usable result, not a precise two-dimensional coordinate. Flux errors, centroid/flux covariance, multiple variable components, motion of the components, clipped windows, nonlinear PSF fits and angle-dependent throughput invalidate the simple moment identity; incorporate a joint forward model or report that the approximation failed.

Use release-qualified source and transit IDs to join Gaia G photometry with epoch astrometry [6,7]. Follow the DR4 guidance on AL measurements and CCD exclusions, model within-transit covariance and use actual parallax factors/scan geometry. Do not count correlated CCDs as independent visits or treat derived AC coordinates as observations. Refit the null five-parameter/appropriate NSS model on the same samples. Query a small set of preselected recurrent dips/flares and known VIM controls, not all 129 billion transits. Use the existing event catalogue only to seed retrieval; it is a selected sample.

### 2.3 Add a variable-component spectrum

For sufficiently high-S/N events, fit a baseline spectrum h0(u) and variable component s(u) in the common mean-instrument basis; for each epoch i forward-model the actual XP instrument operator A_i:

```text
f_i = A_i [h0 + a_i s] + nuisance_i + epsilon_i
```

a_i can be inferred jointly from G photometry and XP, with an amplitude normalization convention to fix scale. Compare an achromatic multiplicative model (s proportional to the baseline of the variable component), extinction with wavelength-dependent optical depth, a hot flare/additive continuum, emission features and varying blend models. Include masks and covariance or empirically calibrated noise. DR4 epoch XP spectra are partially calibrated on a pseudo-wavelength grid, not directly interchangeable physical flux vectors; use GaiaXPy forward prediction [5,8], do not just subtract two epoch arrays. Time-varying colour may require more than one component. A repeatable residual at a fixed feature wavelength is only a follow-up target, not a laser detection.

If spatial and spectral information both support one physical component, propagate its position and uncertainty to Roman/HST/JWST or ZTF imaging, compare the resolved source's SED and expected amplitude; if it repeats, predict its event phase/time for a conventional difference-image PSF fit or aperture light curve. TESS pixel localization can serve as a second independent test where spatial resolution and overlap allow. A new observation of a static counterpart does not confirm the original transient, and Gaia XP and G/AL data share instrument systematics. For nonrecurring events without independent contemporaneous data, classify as unconfirmed unless independent physical evidence is compelling.

### 2.4 Tiny test performed (no archive data)

Reproduce with [python/research_moment_closure.py](../python/research_moment_closure.py), NumPy only. Fixed seed 2912, 1,000 trials per case; 48 randomly timed visits over five years and uniform scan angles; toy five-parameter nuisance model with a circular annual parallax factor; 0.5 mas independent centroid errors, 0.2% independent flux errors. For recurrent cases 10 visits have a 10% dip, with a 50 mas variable-component displacement in the offset case. Threshold Delta chi-square > 13.8155 is the nominal 0.001 tail for two degrees of freedom, **not** an empirically calibrated survey false alarm threshold. Require at least three affected visits and minimum projected-design singular value 0.05. The numerical core ran in approximately 0.72 s in the author's Python environment.

| Synthetic case | Eligible / 1,000 | Flagged / 1,000 | Median position error among eligible |
| --- | ---: | ---: | ---: |
| Centered variable (null displacement) | 1,000 | 1 | 2.79 mas |
| Offset variable | 1,000 | 1,000 | 2.83 mas |
| Deliberately degenerate scan-angle contamination | 1,000 | 1,000 | 49.83 mas |
| Single affected visit | 0 | 0 | — |

The toy artifact was constructed to have the same mathematical flux/centroid relationship as an offset variable. It is **not evidence** that Gaia has that exact artifact frequency or model. It demonstrates a real identifiability problem: the statistic cannot distinguish an observational contaminant that mimics its signal. The offset example is intentionally easy; its precision is not an estimate for Gaia DR4. There are no real light curves, PSFs, calibration errors, correlated noise or XP spectra in the test. The failure is more important than the ideal recovery rate.

### 2.5 Bounded real pilot (approval required)

1. Fetch 10–20 known VIM/eclipsing-blend and isolated variable controls plus up to 30 interesting recurrent candidates, ideally overlapping independently resolved images; use archived flags and scan-angle information.
2. Reproduce official single-star/NSS residuals first. Benchmark against Gaia VIM and scan-angle-only models. Test shuffled event phases within appropriate scan groups, injected flux shifts into real residuals, neighbouring sources and visit/scan-direction holdouts. Do not confuse a high Delta chi-square with a reliable offset.
3. Compare blind predicted positions with conventional difference-image centroid/PSF fits on independent epochs/instruments when recurrence or simultaneous coverage allows. Evaluate error-ellipse coverage, wrong-counterpart rate, and fraction unidentifiable. Obtain XP for at most 20 high-S/N candidates/controls; use forward calibration and repeatable held-out spectral residuals. Compare against static mean XP ranking.
4. Go/no-go: pre-register thresholds on development data. Continue only if predictions improve localization or classification at a fixed review budget relative to NSS/scan-angle and ordinary image baselines, with no systematic mislocalization on controls. If real precision/coverage is insufficient, retain a useful blend-vetting result and stop.

Pilot resource cap (proposal): <=50 sources, <=1 GB transfer, <=10 CPU minutes excluding network waits, no large images (candidate cutouts only), no GPU. Stop when a limit is hit. Record all access failures, not just successes. No change to active survey, schema, filter or config. Separate sidecars keyed by dataset/release/source/transit/event with model version, q/covariance, spectral predictions, validation status and observation IDs.

## 3. V2: select archive observations by model disagreement

The project already knows where HST/JWST looked and has a coverage abstraction. Instead of downloading every matching curve/image, choose *which* archived exposure most reduces ambiguity. Bayesian adaptive observing design and sparse-transit archival recovery have precedent [9,10]; the proposed contribution is a reusable archive-specific planner across source classes and data types, with cost measured in bytes and CPU/review burden.

Given posterior samples from discovery data and hypotheses H (eclipse aliases, flare, dust, lens, artifact, alternative orbit), obtain metadata-only observations e. Predict p(y | H,e) including measurement noise, finite integration, bandpass, coverage and possible nondetections. Rank by expected information gain:

```text
I(H; Y_e | D) = sum_h p(h|D) E_y[ log p(y|h,e,D) - log p(y|e,D) ]
utility(e) = I / (estimated transfer + CPU/review cost in agreed units)
```

For a tiny first version use two equally weighted hypotheses and Gaussian flux predictions; squared standardized separation is a cheap proxy only when predictions have comparable uncertainties. Integrate uncertain periods/orbits rather than choosing best-fit trajectories, and choose diverse epochs to avoid redundant downloads. If all predictions are uncertain, prioritize observations that genuinely discriminate or report no useful coverage. Update the posterior only after retrieving and measuring the exposure; do not treat a scheduled observation or catalogue absence as flux zero.

**Concrete initial problem:** two isolated dips in a dense survey with a long gap give candidate periods (t2-t1)/k. Generate admissible aliases from duration, stellar density prior and coverage; predict phase windows in historical Gaia/ZTF/TESS/Kepler data, including exposure integration. Choose observations that separate aliases rather than simply those closest in time. Check every observed in-transit and out-of-transit datum with the proven BLS or limb-darkened transit fit. For irregular/nonperiodic dips compare with stochastic/EB/dust models, not only periodic aliases. A second example: select images on the uncertainty ellipse where two mover orbits disagree in predicted position, and verify with ordinary forced PSF photometry and astrometry.

**Test:** simulate 100–500 sparse periodic candidates, enumerate possible aliases, create a synthetic archival exposure ledger with depths and costs, then compare selection to random, chronological and deepest-first retrieval at the same byte budget. Freeze held-out light curves. Metrics: true alias posterior coverage, confidently wrong selections, fraction correctly resolved, byte cost and ability to abstain. Replay 5–10 published monotransit/long-period cases with public curves. Use *the same* archive availability for baselines. No hours of compute; <=5 CPU minutes and <=100 MB initially. If information gain does not outperform simple heuristics, use the simpler approach. This planner is not proof of a new object.

Possible later application: optical/IR transient model disagreement. Dust reprocessing can produce delayed IR echoes [11]; jointly test an optical outburst with NEOWISE epochs, rather than assuming that optical dimming implies missing energy reappears in our line of sight. Line-of-sight extinction, anisotropic emission, dust geometry and sparse MIR sampling prevent a universal energy closure. Use known TDEs and dusty variables as controls. Grey dimming/IR excess alone cannot establish technology.

## 4. V3: complement reflected-light discovery with shadow likelihood

The existing [correlation study](correlation.md) is a valuable constraint: blind linking of six dips for 200–800 km objects at 42 au failed in the simulation; known-track stacking had useful sensitivity but small samples. Do not revive brute-force all-sky occultation orbit search. Nonlinear digital tracking [12], probabilistic precovery [13] and orbit nondetection tests [14] also exist. The proposed extension is a *cross-observable* posterior refinement and independent prediction test, not another digital tracking engine.

- Search a small Roman overlap tile using the planned shift-and-stack/streaming architecture. Fit a posterior over orbit and reflected-light amplitude (not a precise circular distance from a short arc). Record detection and non-detection likelihood with masks and expected brightness; don't treat unobserved epochs as exclusions.
- For each high-posterior trajectory, use `correlate track` to predict star crossings at actual observer positions and exposure times. Reuse its likelihood and finite exposure/own-light treatment. Average the shadow likelihood over orbit/astrometric uncertainty and physical radii, or optimize with full trial accounting. A candidate guided by reflected-light data is not an independent discovery if its shadow evidence shares pixels/reference/noise. Use disjoint images/stars or explicitly model covariance.
- A genuine moving body should predict future/held-out positive PSF detections at positions consistent with orbit, not merely a set of weak dips. Only test shadow evidence if expected crossing count, dilution and timing precision justify it; diffraction and finite source effects may matter for small bodies. Known TNOs may validate orbit/precovery even when no detectable occultation exists.
- If both signals are measurable, compare reflected brightness and radius posterior to constrain albedo under a physical phase model; selection bias, rotation, shape and distance dominate uncertainties. Treat albedo as conditional, not a standalone composition or technosignature diagnosis.

Pilot: extend existing synthetic `correlate` examples with <=100 injected trajectories, a separate image/noise subset and actual documented exposure geometry where available. Compare reflected-only posterior, current known-track shadow score, and the joint approach at equal false-alert budget; include wrong orbit/offset controls and no shadow scenarios. Do not claim improvement from reusing the same noise. Then test 3–5 known Roman movers on a limited tile or saved source lists. Proposed cap <=10 CPU minutes / <=1 GB transfer; use existing data rather than downloading full 1400. If the shadow path has no measurable gain, keep the reflected-light pipeline and test a conventional precovery/nondetection likelihood as an optimization.

## 5. V4: astrometric lens trails (high risk; no blind implementation)

A nearby moving mass can weakly deflect several background stars along its path. Mesolensing predicts sequences of events [15]; matched filters for collective astrometric motion and compact-object transient-lensing pipelines already exist [16,17]. This is not a new theoretical effect. Our possible extension is a photometric-event- or catalogue-anchored shared trajectory in `correlate`, coupled with independent image predictions and a coherent *epoch* AL-vector likelihood over multiple source stars.

For a dark point lens, centroid displacement of unresolved images relative to the unlensed source is

```text
delta_theta = theta_E * u_vec / (u^2 + 2)
theta_E^2 = kappa * M * pi_rel
kappa = 8.144 mas / solar mass
```

Here u_vec points from lens to source in units of theta_E, pi_rel is relative parallax, and the expression assumes no luminous blend. Each background star has its own proper motion, distance and nuisance astrometric fit. Forward project onto Gaia AL scan directions and include observer parallax; test a shared lens trajectory with physical mass/distance priors. In the far field delta_theta ~ theta_E^2/b, but much of a slowly varying signal can be absorbed by refitting position/proper motion/parallax. The residual template, not the raw deflection, determines detectability. Correlated attitude/calibration residuals and ordinary binaries are dangerous nulls.

Order-of-magnitude sanity check: a 10 solar-mass lens at 100 pc, distant background sources, pi_rel ~10 mas, theta_E ~28.5 mas. At a 0.5 mas *raw deflection* cut, b_max ~1.63 arcsec in the weak limit; a 0.5 arcsec/year lens moves 2.5 arcsec in five years. Swept strip alone is ~8.1 square arcsec (plus end caps), so at an illustrative 0.25 suitable sources per square arcsec the strip intersects ~2 sources. This is not an expected detection count: Gaia-quality astrometry source density, parallax, cadence, nuisance projection, relative motion and population abundance can shrink it dramatically. For a Jupiter-mass lens at the same distance theta_E ~0.28 mas; maximum centroid shift is ~0.10 mas even before systematics. A generic FFP multiblip search is implausible under the illustrative 0.5 mas noise scale.

Gate zero: use a synthetic star field and actual scan/cadence samples for a few known predicted stellar lens events [18]; project out five-parameter fits, estimate number of measurable sources for known or plausible lens tracks and expected rate under explicit population assumptions. <=1 CPU minute analytic/toy test; no blind parameter grid or all-sky download. If fewer than two usable sources per track or negligible expected yield, stop. If promising, use conventional astrometric microlensing fitting plus independent photometric microlensing or resolved lens imaging where feasible; no unsupported mass claims from a matched-filter peak. A dark lens may lack an optical counterpart, so absence is not confirmation.

## 6. V5: optimizations if novel combinations fail

- **Seeded periodic search:** candidate dips from existing event kernels generate period aliases and narrow BLS/FFA refinement windows; benchmark against full-grid searches on sparse and dense injected curves. Do not use as sole search because subthreshold individual dips never seed it. Use coverage-qualified nondetections to reject aliases. Report speed at matched recall and null rate.
- **Sparse template statistics:** for independent Gaussian data and known template, profile a linear amplitude using weighted dot products (with nuisance projection). Cache baseline sufficient statistics and batch only sources/exposures intersecting predicted time windows. Use exposure-integrated templates, retain exact f64 refinement and compare against brute-force reference. For correlated noise whiten or fit the correct covariance; no approximation without parity tests.
- **Orbit-grid cascade:** use existing catalogue links, coarse orbit posterior and uncertainty-aware image footprints to restrict costly PSF evaluations; coarse scores must not silently drop faint/curved orbits. Compare against a full fine-grid on tiny tiles and known injections. This overlaps existing KBMOD/THOR plans; implement only measured improvements.

All optimization proposals require matched recovery and false-alert rates, deterministic regression tests, CPU/transfer/memory measurements on identical arrays. Existing optimized BLS/FFA and streaming subtraction work should be used rather than rewritten.

## 7. Approval and publication gates

No production implementation in this PR. The only code is a standalone toy experiment, without network, dependencies beyond NumPy, or changes to Rust/survey config. Reviewers should choose V1 or V2 first and assign a separate experimental run directory. Suggested aggregate initial budget: <=10 CPU minutes for any one pilot, <=1 GB downloaded data, no paid resources without explicit approval. Proposed limits are not measured needs.

- Freeze known positives, physical nulls, real instrument artifacts, development and holdout observations before threshold tuning. Record where detections could have been made (and where they could not).
- Verify using established source-position fits, spectroscopy, conventional periodograms/lens/orbit models or independently observed repeats. Do not use the same pixels, processing products or fitted thresholds as independent evidence.
- Archive the prediction *before* opening holdout data: timestamp, source/coordinate, uncertainty, epoch/window, expected flux/spectrum/position, alternative hypotheses, observation IDs, model/seed/commit. Include failed predictions. Crossmatch with existing publications and catalogues.
- Use the four validation levels in [science.md](science.md). A null or a demonstration that a proposed method cannot beat systematics is an acceptable outcome; a publishable method requires a meaningful improvement at equal false-alert/review/compute budget. No candidate status change on a toy score.

Review questions: Is the combined localization + variable spectrum use case scientifically distinct from current Gaia NSS/XP work? Which real control samples have independent images? Can we obtain a reliable AL/XP forward model in <=50 targets? Should the archive selector start with period aliases or mover precovery? Does the existing Roman pipeline have independent tiles for the joint test? Who will check the literature for direct precedent before making a novelty claim?

## References

Links identify precedents and official data models; this is not a systematic literature review.

1. Makarov & Goldin, *Variability-induced motion in Kepler data* (2016), [ApJS](https://doi.org/10.3847/0067-0049/224/2/19).
2. Gaia DR4, [NSS astrometric models (VIM and scan-angle tests)](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html).
3. Twicken et al., *Kepler Data Validation I* (2018), [PASP](https://doi.org/10.1088/1538-3873/aab694); [TRANSLIENT, motion versus flux-change difference imaging](https://doi.org/10.3847/1538-3881/ad408d).
4. Higgins & Bell, *Localizing Sources of Variability in Crowded TESS Photometry*, [arXiv:2204.06020](https://arxiv.org/abs/2204.06020).
5. Gaia DR4, *BP/RP spectra calibration and catalogue*, [arXiv:2612.18888](https://arxiv.org/abs/2612.18888); [official epoch spectra processing](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/sec_cu5pho_specProcessing/cu5pho_sssec_epochSpectra.html).
6. Gaia DR4, [epoch astrometry data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and [coordinate/fitting guidance](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_astrom.html).
7. Gaia DR4, [epoch photometry model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html).
8. [GaiaXPy epoch spectra tutorial](https://gaia-dpci.github.io/GaiaXPy-website/tutorials/current/epoch-spectra-tutorial.html).
9. *Directed follow-up strategy of low-cadence photometric surveys in search of transiting exoplanets – I*, [MNRAS 415, 2513](https://academic.oup.com/mnras/article/415/3/2513/1049486).
10. *Following up TESS Single Transits with Archival Photometry and Radial Velocities*, [AJ](https://doi.org/10.3847/1538-3881/abdb30); *A Reinforcement Learning–Based Follow-up Framework*, [AJ](https://doi.org/10.3847/1538-3881/acb0c3).
11. *The WISE Detection of an Infrared Echo in Tidal Disruption Event ASASSN-14li*, [ApJL](https://doi.org/10.3847/2041-8205/828/1/L14).
12. *Survey-Wide Asteroid Discovery with a High-Performance Computing Enabled Non-Linear Digital Tracking Framework*, [arXiv:2503.08854](https://arxiv.org/abs/2503.08854); [THOR](https://doi.org/10.3847/1538-3881/ac042b).
13. *An Automated Probabilistic Asteroid Prediscovery Pipeline*, [AJ](https://doi.org/10.3847/1538-3881/ae7c73).
14. *Efficient Detection-level Linking of Trans-Neptunian Objects via a Spherical-orbit Basis*, [PSJ](https://doi.org/10.3847/PSJ/aea3f4).
15. Di Stefano, mesolensing signatures including sequences of events (2008), [bibliographic record](https://simbad.idia.unistra.fr/simbad/sim-ref?bibcode=2008ApJ...684...46D).
16. *Astrometric weak lensing with Gaia DR3 and future catalogues: searches for dark matter substructure*, [MNRAS](https://doi.org/10.1093/mnras/stae1017).
17. Chen et al., *Detecting dark compact objects in Gaia DR4: a data analysis pipeline for transient astrometric lensing searches*, [arXiv:2301.00822](https://arxiv.org/abs/2301.00822).
18. *Predicting Astrometric Microlensing Events from Gaia DR3*, [arXiv:2310.20176](https://arxiv.org/abs/2310.20176).
