# Cross-survey predictive discovery experiments

**Plan for review · 29 December 2026 · baseline [98567ec](https://github.com/pie-tras/astro-research/tree/98567ec6878991a5c22c5b46b5dfe63ae912ef2b)**

> **Update (2027-01-02):** All five initial gates (`V1a`–`V5`) have since been executed as bounded research scripts (PRs #38, #41–#43); the original 29 December 2026 proposal text below is preserved for design context:
> - **V1a (fixed VIM calibration):** Passed 24/24 real Gaia DR4 VIMF reference check + 18 RR Lyrae control check; remaining empirical null/injection gates open — see [v1a-calibration.md](v1a-calibration.md).
> - **V2 (budgeted archive selection):** Parked with real-target gate closed after synthetic fixed-period and latent-period benchmarks — see [cross-survey-gates.md](cross-survey-gates.md#v2-synthetic-budgeted-archive-selection).
> - **V3 (TNO occultation shadow rate):** Held after crossing-rate reconciliation; reflected-light precovery ([precovery.md](precovery.md)) prioritized instead — see [cross-survey-gates.md](cross-survey-gates.md#v3-tno-occultation-crossing-rate-reconciliation).
> - **V4 (astrometric lens trails):** Stopped at Gate 0 for blind searches — see [cross-survey-gates.md](cross-survey-gates.md#v4-astrometric-lens-trail-screen).
> - **V5 (event-seeded period search):** Rejected as exclusive search (loses weak dippers vs full-grid BLS/FFA) — see [cross-survey-gates.md](cross-survey-gates.md#v5-sparse-event-seeded-period-search-benchmark).

This is a research plan, not a claim of new physics, a novel algorithm in the literature, or a discovery. It extends [discovery-techniques.md](discovery-techniques.md) rather than superseding its priorities. Literature searches covered recent Gaia DR4 documentation and papers on variability-induced motion, difference imaging, astrometric lensing, digital tracking, archival transit recovery and Bayesian observing design. The literature search is not exhaustive; related methods already exist. The original proposals are combinations and targeted experimental designs. Only small synthetic photocentre experiments were run; no astronomical data were retrieved, no archive access was assumed, and no production code or active Gaia run was changed.

## 1. Guiding principle: discovery as a prediction

A promising new search should produce something an independent, established method can test: a sky position and uncertainty ellipse, an exposure/time window and predicted amplitude, a spectral contrast, or an orbit posterior and image locations. Fit a hypothesis to one subset; freeze its predictions; retrieve the minimum independent data needed to distinguish it from competing explanations.

The available surveys are not interchangeable. Gaia DR4 provides sparse multi-band photometry and newly released per-transit astrometry and XP spectra; Roman provides dense, high-resolution images in selected fields; ZTF provides long optical baselines; HST/JWST offer selected deeper or higher-resolution measurements. TESS, WISE, VIRAC2, etc. require additional adapters or targeted archival retrieval (see [dataset-opportunities.md](dataset-opportunities.md)). Gaia DR4 ends in January 2020, so Roman commissioning and Gaia DR4 cannot confirm the same nonrecurring event simultaneously. Use non-overlapping surveys for persistent counterparts, recurrence, motion and predictions at new epochs, not imaginary simultaneous coverage.

Existing [photdata](photometry-format.md) provides sources, measurements, exposures, coverage and links. [correlate](correlation.md) already links overlapping events, fits lens parallax and links slow movers. In particular, [track.rs](../crates/correlate/src/track.rs) already performs orbit-conditioned occultation likelihood stacking, including positional uncertainty and off-track controls. It would be misleading to propose that as new. The gap is a general *predict, select, verify* workflow, plus additional physical observables unavailable to a scalar light curve.

### Recommended sequence after review

The [first review](https://github.com/pie-tras/astro-research/pull/33#issuecomment-8186949224) favors V2 cutout selection first; the [second review](https://github.com/pie-tras/astro-research/pull/33#issuecomment-8187698922) points out that the current leads do not yet provide a suitable small real V2 target. Resolve this by allowing a bounded calibration-only V1a pilot first and a synthetic V2 benchmark, not a real discovery search. Neither is a substitute for the ongoing rare-event search.

| Order | Experiment | Decision |
| --- | --- | --- |
| 1 | V1a — Fixed VIM calibration / blend vetting | Reproduce Gaia published offsets and reject isolated chromatic variables; only then test excluded stars with a named verification route |
| 2 | V2 — Budgeted archival image/forced-photometry selection | Synthetic ledger only until a viable real target with informative coverage and affordable requests is identified |
| Conditional | V1b — Event-conditioned XP spectra | Separate gate after V1a; no XP forward-model implementation in initial pilot |
| Conditional | V3 — Reflected-light and shadow likelihood | Crossing-rate/dilution Gate 0; reflected-light precovery alone if shadow sensitivity is inadequate |
| Conditional | V4 — Multi-source astrometric lens trail | Analytic rate/coverage screen only |
| Fallback | V5 — Sparse sufficient statistics/adaptive grids | Benchmark against existing optimized kernels |

The proposed immediate implementation is V1a only, in a separate experiment; reviewers can also approve the synthetic V2 test independently. No whole-survey search or active Gaia run changes.

## 2. V1: flux–position–spectrum closure

### 2.1 Why it might work

A faint eclipsing binary next to a bright star can appear to be a strange dip in the bright star. Conversely, a truly peculiar variable may be hidden inside a blended light curve and missed by a source-position search. We can exploit the change itself to infer where the changing photons originate and what their spectrum is, rather than treating blending exclusively as a reason to reject the event.

Variability-induced motion (VIM) is established [1]; Gaia's NSS pipeline already fits VIM and scan-angle models [2]. Kepler difference-image centroid vetting and TESS Localize are established [3,4]. Gaia's epoch spectroscopy calibration paper [5] describes time-variable spectra and even an approach for transients. Thus neither photocentre inversion nor variable spectroscopy alone is novel. The position fit below is exactly Gaia's **fixed VIM** model up to the sign and reference-flux convention, not a new localization algorithm. Gaia's selection includes G < 15, parallax significance > 10 and flux scatter > 0.08 [2]; the toy 10% dips in 10/48 visits have fractional scatter ~0.04–0.05 and illustrate a potentially excluded population. Brief events are not intrinsically diluted by Gaia's full fit: the reference-flux convention changes the position intercept, and unaffected visits constrain nuisance parameters. The practical opportunity is to test recurrent shallow/brief variations outside Gaia's published VIM selection, not to replace NSS. Reviewer-supplied precedents vimbinary [19] and Gaia Sees Blazars Move [20] further narrow the claim. V1a is a reproduction and blend-vetting study; only V1b would investigate combined variable-component spectral evidence.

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

Gaia's fixed VIM uses F_ref/F_i − 1 = −g_i when F_ref = F0; its coefficient has the opposite sign to q under that convention. Match the published reference flux and parameter definition before comparing offsets. X includes position, proper motion, parallax, cos(3ψ), sin(3ψ), and colour terms. Model G flux versus cos(2ψ), sin(2ψ) independently as a scan-induced variability diagnostic (not a blanket veto; the scanning law can alias real variability). Include a constant colour correction and event-dependent chromaticity term c_k Δν_eff(t), with c_k = colour_factor_al in the archive convention; use the documented sign and units, fitting or propagating uncertainty in Δν_eff, not assuming it is known. If only an event indicator or BP/RP proxy is available, fit its coefficient with a sensitivity analysis. Do not claim chromaticity is calibrated without validation. The [second review](https://github.com/pie-tras/astro-research/pull/33#issuecomment-8187698922) reports c_k mostly −6 to +5 mas μm and typical 0.18 mas per-CCD errors in one sampled file; Δν_eff = 0.1 μm⁻¹ can therefore yield shifts ~0.5 mas. These are reviewer measurements, not population-wide estimates. The AGB study [21] concerns a selected sample and constant colour correction; it does not establish event chromaticity for >50% of Gaia stars. Fit in the actual Gaia local-plane coordinate system using the official epoch-astrometry recipe, not a conversion of catalogue RA/Dec into made-up AL measurements. Project nuisance terms out in whitened coordinates, then solve the two-component weighted fit and retain covariance, conditioning and likelihood improvement. A single scan direction measures only one projection. Nearly parallel informative visits, unmeasured baseline, or degeneracy with the nuisance model produce a ridge or no usable result, not a precise two-dimensional coordinate. Flux errors, centroid/flux covariance, multiple variable components, motion of the components, clipped windows, nonlinear PSF fits and angle-dependent throughput invalidate the simple moment identity; incorporate a joint forward model or report that the approximation failed.

Use release-qualified source and transit IDs to join Gaia G photometry with epoch astrometry [6,7]. Follow the DR4 guidance on AL measurements and CCD exclusions, model within-transit covariance and use actual parallax factors/scan geometry. Do not count correlated CCDs as independent visits or treat derived AC coordinates as observations. Refit the null five-parameter/appropriate NSS model on the same samples. Estimate residual variance rather than dividing by a known injected noise value; the toy nested F test assumes iid Gaussian residuals, while real fits need documented weights and transit-level covariance plus empirical nulls (block/phase shuffles preserving scan geometry, cross-validation). The photometric error issue in science.md is not evidence of underestimated AL errors. Query a small set of known VIM controls and isolated chromatic variables first, not all transits. Use the existing event catalogue only to seed retrieval; it is a selected sample.

### 2.3 V1b: variable-component spectrum (deferred until V1a passes)

For sufficiently high-S/N events, fit a baseline spectrum h0(u) and variable component s(u) in the common mean-instrument basis; for each epoch i forward-model the actual XP instrument operator A_i:

```text
f_i = A_i [h0 + a_i s] + nuisance_i + epsilon_i
```

a_i can be inferred jointly from G photometry and XP, with an amplitude normalization convention to fix scale. Compare an achromatic multiplicative model (s proportional to the baseline of the variable component), extinction with wavelength-dependent optical depth, a hot flare/additive continuum, emission features and varying blend models. Include masks and covariance or empirically calibrated noise. DR4 epoch XP spectra are partially calibrated on a pseudo-wavelength grid, not directly interchangeable physical flux vectors; use GaiaXPy forward prediction [5,8], do not just subtract two epoch arrays. Time-varying colour may require more than one component. A repeatable residual at a fixed feature wavelength is only a follow-up target, not a laser detection.

If spatial and spectral information both support one physical component, propagate its position and uncertainty to a **preidentified, resolution-appropriate** independent observation and compare its SED and expected amplitude. For a repeat, predict event phase/time for a conventional difference-image PSF fit or aperture light curve. ZTF and TESS cannot resolve tens-of-mas pairs; they can check recurrence/total flux or reject wider contaminants, not validate the fine offset. Roman pixel sampling and HST/JWST resolution similarly limit direct component separation; use resolved AO/HST/JWST observations, interferometry or an independently validated two-component PSF fit only where actual separation, contrast, wavelength, sampling and coverage support it. A new observation of a static counterpart does not confirm the original transient, and Gaia XP and G/AL data share instrument systematics. For nonrecurring events without independent contemporaneous data, classify as unconfirmed unless independent physical evidence is compelling.

### 2.4 Revised toy test (no archive data)

Reproduce with [python/research_moment_closure.py](../python/research_moment_closure.py), NumPy only. Seed 2912, 1,000 trials per case, 48 uniformly distributed scan directions and random visit times over five years; toy parallax factor, 0.5 mas independent noise (1 mas in noisy null), 0.2% independent flux noise. For recurrent cases 10 visits have a 10% dip, with q = (30,40) mas in the offset case. Compare the five-parameter baseline with additional third-harmonic scan terms and constant/event-modulated colour factors. The artifact has flux varying with the second scan harmonic and AL displacement varying with the third harmonic; the chromatic null has an event colour shift of 0.3 μm⁻¹ with illustrative colour factors. Require at least three affected visits and projected-design minimum singular value 0.05. The nested F-test estimates residual variance in both fits; nominal p < 0.001 assumes iid Gaussian errors and a fixed full-rank design, not a calibrated Gaia false-alarm probability. Run time was 1.58 s with one OpenBLAS thread.

| Synthetic case | Basic eligible / flagged | Nuisance eligible / flagged | Median nuisance offset error (mas), eligible only |
| --- | ---: | ---: | ---: |
| Centered variable | 1000 / 1 | 1000 / 0 | 3.08 |
| Offset variable | 1000 / 1000 | 1000 / 1000 | 3.23 |
| Scan-angle artifact | 1000 / 1000 | 0 / 0 | — |
| Chromatic isolated variable | 1000 / 50 | 1000 / 3 | 3.10 |
| Noisy isolated variable | 1000 / 2 | 1000 / 3 | 6.41 |
| Single affected visit | 0 / 0 | 0 / 0 | — |

The nuisance fit abstains on the modeled scan artifact because the projected regressors are nearly degenerate; it does not recover a true offset there. These are intentionally simple controls, not representative frequencies or precision for Gaia. The original exact-degeneracy construction was too pessimistic about recoverability of scan-dependent artifacts; more general contaminants may still be indistinguishable. No actual LSF, transit covariance, epoch spectra or scan law is simulated. The event colour basis is known in the toy; real event assignments and colour proxies must be tested. Neither nominal p-values nor zero flags certify survey-scale purity.

### 2.5 Resolution gate and bounded V1a pilot (approval required)

The moment identity is exact for a fully captured first moment, not a Gaia single-star LSF fit. The first review notes Gaia AL LSF FWHM ~103 mas and finite window clipping. The second reviewer reports a simplified two-profile experiment (half-bright neighbor, loses half its flux on 10/48 visits): true separations 30/50/100/200/300/500 mas gave fitted separations 20/34/52/24/18/12 mas and median direction errors 2/2/6/43/61/73 degrees, respectively. Reduced chi-square was near 1 at ≤50 mas and ~41 at 100 mas. These reviewer-reported toy measurements are not Gaia calibration and were not independently reproduced here. They illustrate both radial bias at small separations and loss of even directional information at wider separation. Do not equate q (relative to baseline photocentre) with binary separation; the flux ratio matters. Restrict quantitative position claims to a calibrated small-separation regime (initial screen ≤50 mas projected component separation; ≤~100 mas direction/blend diagnostics only if supported by controls); beyond ~0.1 arcsec do not claim reliable direction without a tested two-component LSF/window model. A small residual or a precise statistical ellipse does not remove systematic bias.

**V1a calibration only:** target about 20 published gaiadr4.nss_vim_fl sources and ~10–20 isolated chromatic variable controls (bright flares/pulsators with independent evidence of isolation; not simply absence from NSS). Include known resolved eclipsing blends, TOI false positives with AO/HST imaging or Gaia EpochImageGoldenSample where appropriate for the regime and access. Before retrieval record source ID, reference VIM convention, expected separation/contrast if known, independent verification method and whether that method can actually test direction or quantitative offset. For the calibration sample, published Gaia offsets are arithmetic reference checks, not independent discovery validation; only use resolved imaging if it has the necessary resolution/contrast, and pixel data from Gaia as an instrument check, not independent photons.

1. Reproduce official AL coordinate conversion, five-parameter residuals, published VIM regressor/weights and offsets. Compare null, fixed VIM, harmonic-only and joint colour/harmonic fits; crossmatch DR4 spurious-signal data. Use at least three affected visits with informative directions; retain rank, uncertainty, covariance, withheld-visit residuals and unidentifiable count.
2. Validate with isolated chromatic controls, phase/scan-group nulls and actual residual injections. Freeze tolerances before inspecting held-out controls: agreement with Gaia within combined uncertainty for identifiable calibration objects, no confidently nonzero offsets for isolated controls in this small sample, no systematic direction bias, all failures counted. Zero false flags in ~20 controls is only a preliminary screen, not a low all-sky false-alarm bound.
3. Stop if reproduction fails, colour factors are unavailable/ambiguous, scan geometry is inadequate, or the verification method cannot resolve the hypothesized effect. Only after passing propose a separate small sample of below-cut recurrent variables with an explicit independent test per target. Single-event localization is not in scope; most wider blends remain classification-only or unidentifiable without forward modeling.
4. V1b is a separate decision after calibration and real verification feasibility: at most 20 high-S/N spectra, forward calibration, held-out spectral residuals and comparison to static XP rankings. It is not part of V1a's pass criteria.

Cap initial V1a at 40 sources, 1 GB transfer and 10 CPU minutes excluding network waits; no GPU or full-frame downloads. Stop at any cap. No modifications to active survey or core schemas. Use separate versioned sidecars and record failed retrievals. Do not begin until plan approval.

## 3. V2: select archive observations by model disagreement

The project already knows where HST/JWST looked and has a coverage abstraction. Instead of downloading every matching curve/image, choose *which* archived exposure most reduces ambiguity. Bayesian adaptive observing design and sparse-transit archival recovery have precedent [9,10]; the proposed contribution is a reusable archive-specific planner across source classes and data types, with cost measured in bytes and CPU/review burden.

The unit of selection must be an actual paid-in-bytes/compute/quota archive request. Full extracted light curves (Gaia, ZTF, TESS, ASAS-SN) often have a small marginal transfer cost once queried, so fetch whole curves first and use them to update hypotheses. Do not pretend that individual epoch selection saves bandwidth where the archive serves one full curve. Measure actual request sizes rather than assuming a universal KB/curve. Target HST/JWST/Roman/ZTF image cutouts, wider image regions when uncertainty demands them, and rate-limited forced-photometry requests (which may bundle many epochs).

Given posterior samples from discovery data and hypotheses H (period aliases, eclipsing binary, flare, dust, lens, artifact, alternative orbit, and an explicit neither/outlier/nonperiodic hypothesis), obtain metadata-only observations e. Predict p(y | H,e), including noise, finite integration, bandpass, coverage and possible nondetections.

```text
I(H; Y_S | D) = E[log p(Y_S|H,D) - log p(Y_S|D)]
maximize over request set S subject to bytes(S) <= B, requests(S) <= K,
CPU(S) <= C, and review(S) <= R
```

For simple Gaussian predictions use a cheap standardized-separation proxy only when justified. Recompute marginal information to avoid redundant epochs. Conditional independence given H can give monotone submodular information gain; the standard greedy 1−1/e result is for a cardinality cap under those assumptions, not arbitrary multi-budget or naive byte-ratio selection. Under a byte cap compare gain-per-byte and feasible best single requests to simple baselines; no guarantee is claimed. Use a joint likelihood for correlated observations. Do not add mixed physical units or treat metadata as flux.

**Real-target gate (not yet met):** two isolated dips allow aliases (t2−t1)/k but may be unrelated or ordinary eclipsing binaries. The second review notes six two-visit dips in the 1% Gaia test are compatible with chance EB occurrences. Wait for a suitable full-run list and require actual independent useful coverage before selecting expensive image requests. For Roman short arcs, the reported median distance uncertainty ~0.3% over ~4.4 days alone implies order 90 arcsec/year position uncertainty (geometry-dependent; other orbit uncertainties may be larger). A small cutout may not cover the posterior. Require a posterior predictive footprint and useful limiting magnitude; if a wider search is needed, account for its full cost or abstain. Known published long-period transits or movers can be controls only if the same request economics and verified archive coverage apply.

**Synthetic test (approval only):** simulate 100–500 sparse candidates with aliases and neither/nonperiodic cases; assign cost to realistic image/forced-photometry requests rather than individual cheap light-curve points, including wide posterior regions, missing coverage and noisy predictions. Compare conditional information gain to random, chronological, deepest-first and gain-per-byte heuristics at identical byte/request caps. Freeze observations and measure true posterior coverage, confidently wrong solutions, correct resolution, abstention, cost. Cap at 5 CPU minutes and no downloads in first test. If no incremental value, stop. Only after a suitable real target exists, retrieve bounded independent observations and use conventional BLS/transit fits or forced PSF photometry/astrometry. No real V2 search approved by this plan.

Possible later application: optical/IR transient model disagreement. Dust reprocessing can produce delayed IR echoes [11]; jointly test an optical outburst with NEOWISE epochs, rather than assuming that optical dimming implies missing energy reappears in our line of sight. Line-of-sight extinction, anisotropic emission, dust geometry and sparse MIR sampling prevent a universal energy closure. Use known TDEs and dusty variables as controls. Grey dimming/IR excess alone cannot establish technology.

## 4. V3: complement reflected-light discovery with shadow likelihood

The existing [correlation study](correlation.md) is a valuable constraint: blind linking of six dips for 200–800 km objects at 42 au failed in the simulation; known-track stacking had useful sensitivity but small samples. Do not revive brute-force all-sky occultation orbit search. Nonlinear digital tracking [12], probabilistic precovery [13] and orbit nondetection tests [14] also exist. The proposed extension is a *cross-observable* posterior refinement and independent prediction test, not another digital tracking engine.

- Search a small Roman overlap tile using the planned shift-and-stack/streaming architecture. Fit a posterior over orbit and reflected-light amplitude (not a precise circular distance from a short arc). Record detection and non-detection likelihood with masks and expected brightness; don't treat unobserved epochs as exclusions.
- For each high-posterior trajectory, use `correlate track` to predict star crossings at actual observer positions and exposure times. Reuse its likelihood and finite exposure/own-light treatment. Average the shadow likelihood over orbit/astrometric uncertainty and physical radii, or optimize with full trial accounting. A candidate guided by reflected-light data is not an independent discovery if its shadow evidence shares pixels/reference/noise. Use disjoint images/stars or explicitly model covariance.
- A genuine moving body should predict future/held-out positive PSF detections at positions consistent with orbit, not merely a set of weak dips. Only test shadow evidence if expected crossing count, dilution and timing precision justify it; diffraction and finite source effects may matter for small bodies. Known TNOs may validate orbit/precovery even when no detectable occultation exists.
- If both signals are measurable, compare reflected brightness and radius posterior to constrain albedo under a physical phase model; selection bias, rotation, shape and distance dominate uncertainties. Treat albedo as conditional, not a standalone composition or technosignature diagnosis.

**Gate 0 — settle crossing rate and exposure dilution before joint implementation.** The first review estimates very few detectable crossings for faint 20–50 km TNOs at 42 au, given ~55 s Roman L2 exposures and ~7.5% duty cycle *(updated ROTAC/STScI Nov 2026 GBTDS specs: **67 s** `F146` exposures, **9.2%** duty cycle, six **~70.5-day** high-cadence seasons, **~1.7 deg²** total, and four low-cadence seasons)*; the second review notes that [correlation.md](correlation.md) reports 80% known-track recovery for 50 km bodies in its small simulation. These are not directly comparable without matching star density/flux, crossing geometry, actual exposure durations, masks, own-light, diffraction, track uncertainty, number of trials and whether the endpoint is individual dips or a stacked score. Neither reviewer estimate establishes the real rate. Compute N_cross = integral rho_usable(x,t) * effective angular width * angular speed * live-exposure dt along each track; use exposure-integrated depth, finite source/diffraction and noise to compute expected matched-filter gain, not only geometrical crossing count. At 42 au a 20–50 km diameter is ~0.66–1.64 mas; a 1 s fully dark event averaged over 55 s is at most ~1.8% deep even before blending (or ~1.5% over 67 s). Duty cycle applies to the path integral, not as an extra independent factor if live exposures are already included. Reproduce the original known-track simulation and vary the faint-object population and actual cadence; report expected usable crossings and recovery with controls. If sensitivity is negligible, **do reflected-light precovery and coverage-qualified upper limits only**. Roman L1 ramp reads may improve time resolution but require verified product access, calibration and an independent feasibility study. No shadow likelihood code until Gate 0 agrees with the old simulation or explains the difference.

Pilot (conditional on Gate 0): extend existing synthetic `correlate` examples with <=100 injected trajectories, a separate image/noise subset and actual documented exposure geometry where available. Compare reflected-only posterior, current known-track shadow score, and the joint approach at equal false-alert budget; include wrong orbit/offset controls and no shadow scenarios. Do not claim improvement from reusing the same noise. Then test 3–5 known Roman movers on a limited tile or saved source lists. Proposed cap <=10 CPU minutes / <=1 GB transfer; use existing data rather than downloading full 1400. If the shadow path has no measurable gain, keep the reflected-light pipeline and test a conventional precovery/nondetection likelihood as an optimization.

## 5. V4: astrometric lens trails (high risk; no blind implementation)

A nearby moving mass can weakly deflect several background stars along its path. Mesolensing predicts sequences of events [15]; matched filters for collective astrometric motion and compact-object transient-lensing pipelines already exist [16,17]. This is not a new theoretical effect. Our possible extension is a photometric-event- or catalogue-anchored shared trajectory in `correlate`, coupled with independent image predictions and a coherent *epoch* AL-vector likelihood over multiple source stars.

For a dark point lens, centroid displacement of unresolved images relative to the unlensed source is

```text
delta_theta = theta_E * u_vec / (u^2 + 2)
theta_E^2 = kappa * M * pi_rel
kappa = 8.144 mas / solar mass
```

Here u_vec points from lens to source in units of theta_E, pi_rel is relative parallax, and the expression assumes no luminous blend. Each background star has its own proper motion, distance and nuisance astrometric fit. Forward project onto Gaia AL scan directions and include observer parallax; test a shared lens trajectory with physical mass/distance priors. In the far field delta_theta ~ theta_E^2/b, but much of a slowly varying signal can be absorbed by refitting position/proper motion/parallax. The residual template, not the raw deflection, determines detectability. Correlated attitude/calibration residuals and ordinary binaries are dangerous nulls.

Order-of-magnitude sanity check: a 10 solar-mass lens at 100 pc, distant background sources, pi_rel ~10 mas, theta_E ~28.5 mas. At a 0.5 mas *raw deflection* cut, b_max ~1.63 arcsec in the weak limit; a 0.5 arcsec/year lens moves 2.5 arcsec in five years. Swept strip alone is ~8.1 square arcsec (plus end caps), so at an illustrative 0.25 suitable sources per square arcsec the strip intersects ~2 sources. This is not an expected detection count: Gaia-quality astrometry source density, parallax, cadence, nuisance projection, relative motion and population abundance can shrink it dramatically. The first reviewer notes typical G~19–20 per-transit AL errors may be 2–10 mas in crowded fields; do not pair the 0.5 mas bright-star example with the total crowded-field source density. At raw cuts of 2 and 10 mas the weak-limit b_max falls to ~0.41 and ~0.081 arcsec respectively (the latter is no longer far from theta_E, so use the exact displacement and maximum), before projection and nuisance absorption. For a Jupiter-mass lens at the same distance theta_E ~0.28 mas; maximum centroid shift is ~0.10 mas even before systematics. A generic FFP multiblip search is implausible under the illustrative 0.5 mas noise scale.

Gate zero: use a synthetic star field and actual scan/cadence samples for a few known predicted stellar lens events [18]; project out five-parameter fits, estimate number of measurable sources for known or plausible lens tracks and expected rate under explicit population assumptions. <=1 CPU minute analytic/toy test; no blind parameter grid or all-sky download. If fewer than two usable sources per track or negligible expected yield, stop. If promising, use conventional astrometric microlensing fitting plus independent photometric microlensing or resolved lens imaging where feasible; no unsupported mass claims from a matched-filter peak. A dark lens may lack an optical counterpart, so absence is not confirmation.

## 6. V5: optimizations if novel combinations fail

- **Seeded periodic search:** candidate dips from existing event kernels generate period aliases and narrow BLS/FFA refinement windows; benchmark against full-grid searches on sparse and dense injected curves. Do not use as sole search because subthreshold individual dips never seed it. Use coverage-qualified nondetections to reject aliases. Report speed at matched recall and null rate.
- **Sparse template statistics:** for independent Gaussian data and known template, profile a linear amplitude using weighted dot products (with nuisance projection). Cache baseline sufficient statistics and batch only sources/exposures intersecting predicted time windows. Use exposure-integrated templates, retain exact f64 refinement and compare against brute-force reference. For correlated noise whiten or fit the correct covariance; no approximation without parity tests.
- **Orbit-grid cascade:** use existing catalogue links, coarse orbit posterior and uncertainty-aware image footprints to restrict costly PSF evaluations; coarse scores must not silently drop faint/curved orbits. Compare against a full fine-grid on tiny tiles and known injections. This overlaps existing KBMOD/THOR plans; implement only measured improvements.

PR #22 (batched GPU Lomb–Scargle) and #28 (dense BLS/FFA and shared-spread NUFFT) are merged according to the reviews; reuse them. Seeded periodic work is mainly relevant for sparse/ultra-long-period dippers, not replacing fast dense FFA. All optimization proposals require matched recovery and false-alert rates, deterministic regression tests, CPU/transfer/memory measurements on identical arrays. Existing optimized BLS/FFA and streaming subtraction work should be used rather than rewritten.

## 7. Approval and publication gates

No production implementation is included here. The only code is a standalone toy experiment, without network, dependencies beyond NumPy, or changes to Rust/survey config. Approve V1a calibration first, with V2 synthetic only as an optional independent benchmark; do not start V1b, a real V2 search or V3 joint implementation without passing the relevant gates. Assign a separate experimental run directory. Suggested aggregate initial budget: <=10 CPU minutes for any one pilot, <=1 GB downloaded data, no paid resources without explicit approval. Proposed limits are not measured needs.

- Freeze known positives, physical nulls, real instrument artifacts, development and holdout observations before threshold tuning. Record where detections could have been made (and where they could not).
- Verify using established source-position fits, spectroscopy, conventional periodograms/lens/orbit models or independently observed repeats. Do not use the same pixels, processing products or fitted thresholds as independent evidence.
- Archive the prediction *before* opening holdout data: timestamp, source/coordinate, uncertainty, epoch/window, expected flux/spectrum/position, alternative hypotheses, observation IDs, model/seed/commit. Include failed predictions. Crossmatch with existing publications and catalogues.
- Use the four validation levels in [science.md](science.md). A null or a demonstration that a proposed method cannot beat systematics is an acceptable outcome; a publishable method requires a meaningful improvement at equal false-alert/review/compute budget. No candidate status change on a toy score.

Review decisions: accept calibration-only V1a and its control/verification manifest? Is a synthetic V2 ledger worth pursuing while waiting for useful full-run leads? Which published VIM sources and isolated chromatic controls are available? Can we reproduce the existing crossing simulation under the new exposure assumptions before proposing V3? Existing review disagreements and blockers are preserved above; no novelty claim or full implementation authorization follows from merging a plan.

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
19. Reviewer-supplied reference: [vimbinary, DR4-like variability-induced motion simulation](https://www.aanda.org/articles/aa/pdf/forth/aa61416-26.pdf). Link could not be opened in this revision; check primary paper before claiming novelty.
20. Reviewer-supplied reference: [Gaia Sees Blazars Move](https://doi.org/10.3847/2041-8213/ae84d1). Link could not be opened in this revision; verify primary paper.
21. Decin et al. (2026), *Already eccentric on the asymptotic giant branch: Gaia DR4 orbits and convective photocentre motion of AGB stars*, [arXiv:2612.08306](https://arxiv.org/abs/2612.08306). Abstract checked; not a general event-chromaticity prevalence study.
