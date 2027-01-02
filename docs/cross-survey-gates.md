# V2–V5 — Offline cross-survey feasibility gates

**Offline research gates · 29 December 2026 · baseline `0c215cb` (consolidated 2 January 2027)**

These bounded offline screens evaluate proposals V2–V5 from [cross-survey-hypotheses.md](cross-survey-hypotheses.md) using NumPy-only synthetic and analytic benchmarks (no archive downloads, no production code or active Gaia run changes). For V1a's real Gaia DR4 astrometric calibration, see [v1a-calibration.md](v1a-calibration.md).

| Gate | Script(s) | Outcome |
| --- | --- | --- |
| **V2 — Budgeted archive selection** | [research_archive_selection.py](../python/research_archive_selection.py), [research_archive_uncertainty.py](../python/research_archive_uncertainty.py) | **Parked (real-target gate closed):** gain/MB improves resolution in synthetic ledgers, and latent period marginalization cuts stress errors, but matched-risk calibration on measured archive economics and a viable real target are not established. |
| **V3 — TNO occultation shadow crossing rate** | [research_geometry_gates.py](../python/research_geometry_gates.py) | **Held:** reconciles prior crossing-rate estimates via stellar density (`9.448` vs `0.25` stars/arcsec²), but does not reproduce the Rust `track::sum` experiment or real-data sensitivity. Prioritize reflected-light precovery ([precovery.md](precovery.md)). |
| **V4 — Astrometric lens-trail screen** | [research_geometry_gates.py](../python/research_geometry_gates.py) | **Stopped (blind search):** projected SNR after 5-parameter astrometric nuisance subtraction does not give two measurable background stars per track in typical conditions. |
| **V5 — Event-seeded period search** | [research_seeded_periods.py](../python/research_seeded_periods.py) | **Rejected as exclusive search:** loses 3/4 of weak periodic dippers compared with full-grid search; full optimized BLS/FFA remains the discovery baseline. |

---

## V2: Synthetic budgeted archive selection

Implements the synthetic-only option in [cross-survey-hypotheses.md](cross-survey-hypotheses.md), not the real archive planner. No actual archive requests, observations, new candidates, or production code changes.

### Experimental design

[research_archive_selection.py](../python/research_archive_selection.py) uses NumPy alone. Two discovery dips separated by 80–180 days define eight possible periods gap/k. A ninth hypothesis is neither/nonperiodic (illustrative independent 6% dip occupancy, not a complete astrophysical or artifact model). The synthetic truth is drawn from the same prior used by the inference model: 0.1 per alias, 0.2 for neither. All methods first receive the same cheap extracted light curve, 35 epochs, at no incremental image-request cost. This is intended to model retrieving the *whole* cheap curve before making expensive requests; its cost is not included in the image-budget comparison.

Each case has a ledger of 70 proposed requests, excluding ~12% with no useful coverage. An indivisible request returns 1–3 binary dip/non-dip measurements with varying sensitivity and probability of usable footprint. Requests cost 1–4 MB for ordinary cutouts and 4–7 MB for illustrative wider regions; these are toy cost labels, not measured archive transfer sizes. Costs and outcomes are frozen for all policies, with the outcome used only after selection. The likelihood accounts for an illustrative 1.5% spurious-detection rate and incomplete sensitivity/coverage. It assumes conditional independence of exposures given H and fixed periods/duration; it does not fit real fluxes or propagate timing uncertainty.

Per case, the maximum is 12 synthetic MB and six requests. Stop when one hypothesis reaches posterior 0.90 or no further request fits. Include cheap-only baseline, random, oldest-first, highest sensitivity (deepest proxy), greedy expected information gain and greedy gain per MB. The last two update the posterior after every request. The binary-outcome joint likelihood of a bundle is enumerated exactly (at most eight outcomes). No theoretical greedy approximation guarantee is claimed under these budgets. CPU/review cost are not simulated; transfer/request caps are the only optimization constraints here.

Two 300-case ensembles, fixed seed 291229:
- Nominal: data and inference model agree.
- Stress: a shared fractional period error drawn from N(0, 0.0006²) shifts all historical dip predictions, while inference still uses the nominal aliases. This is an illustrative misspecification test, not a measured ephemeris-error distribution; it does not preserve identical random cases across ensembles.

Run:

```sh
OPENBLAS_NUM_THREADS=1 python python/research_archive_selection.py
```

The local execution completed in **8.204 s**, including assertions of normalized bundle likelihood, zero information for an uninformative measurement, log(2) information for a perfect binary discriminator, exact posterior update, and abstention when no request fits the budget.

### Fixed-period results

All percentages refer to the 300 simulated cases in each ensemble, including neither. A correct/wrong confident outcome requires posterior >=0.90; the rest abstain. Coverage90 is the frequency with which the true hypothesis is inside the smallest descending-probability set reaching 90% posterior mass (discrete credible sets can be conservative). Mean MB/requests include cases already resolved by the cheap curve. Entropy and log loss are in nats; lower is better.

#### Nominal ensemble

| Selection | Confident correct | Confident wrong | Abstain | Coverage90 | Mean MB | Mean requests | Entropy | Log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cheap only | 21.7% | 0.3% | 78.0% | 96.0% | 0 | 0 | 1.141 | 1.101 |
| Random | 25.0% | 0.7% | 74.3% | 94.7% | 9.19 | 3.38 | 1.076 | 1.072 |
| Oldest first | 27.0% | 0.3% | 72.7% | 96.7% | 9.11 | 3.35 | 1.052 | 0.985 |
| Deepest proxy | 29.0% | 0.3% | 70.7% | 95.3% | 9.16 | 3.36 | 1.001 | 0.969 |
| Gain | 48.0% | 2.7% | 49.3% | 95.3% | 7.48 | 2.83 | 0.681 | 0.678 |
| Gain/MB | 49.0% | 2.7% | 48.3% | 95.0% | 6.77 | 3.33 | 0.674 | 0.704 |

#### Stress ensemble

| Selection | Confident correct | Confident wrong | Abstain | Coverage90 | Mean MB | Mean requests | Entropy | Log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cheap only | 20.3% | 0.7% | 79.0% | 90.7% | 0 | 0 | 1.180 | 1.334 |
| Random | 26.3% | 1.7% | 72.0% | 90.3% | 9.12 | 3.40 | 1.095 | 1.226 |
| Oldest first | 24.7% | 1.7% | 73.7% | 90.0% | 9.18 | 3.40 | 1.072 | 1.295 |
| Deepest proxy | 27.3% | 2.0% | 70.7% | 92.0% | 8.96 | 3.23 | 1.045 | 1.207 |
| Gain | 43.3% | 3.7% | 53.0% | 91.0% | 7.78 | 2.93 | 0.744 | 0.989 |
| Gain/MB | 43.7% | 3.7% | 52.7% | 91.7% | 7.08 | 3.39 | 0.722 | 0.904 |

Gain/MB resolves 147/300 nominal cases correctly versus 87/300 for deepest-first, with ~26% lower mean modeled transfer. In the stress case it resolves 131/300 versus 82/300 with ~21% lower mean transfer. However, confident mistakes increase from 1 to 8 nominally and 6 to 11 under stress. More decisive measurements mean more confident classifications, including wrong ones. Thus this is **not a pass at matched false-alert rate**; it only demonstrates a plausible efficiency benefit under a deliberately simple model. No archive yield, precision, data transfer savings, or comparative scientific performance is established.

### Follow-up: shared ephemeris uncertainty and held-out confidence

[research_archive_uncertainty.py](../python/research_archive_uncertainty.py) retains 13 weighted fractional period offsets per alias (−0.0018 to +0.0018, Gaussian weights with width 0.0006), plus the neither state. Offset is a shared latent state across all requests, not redrawn independently per exposure. Information gain marginalizes the latent states into the nine hypotheses before computing entropy; posterior updates retain the latent states. The fixed-period policies have identical ledgers and observations. Each policy uses the same 12 MB/six-request cap without early confidence stopping, then a threshold is chosen on 200 development cases to allow at most 2% confidently wrong per case. Report on 300 untouched cases per ensemble with a separate seed. Nominal and stress ensembles are not identical draws. The chosen thresholds are not guarantees of equal realized error rates. The timing prior is illustrative and deliberately matches the stress generator; broader misspecification and measured archive metadata are still needed.

Run `OPENBLAS_NUM_THREADS=1 python python/research_archive_uncertainty.py` (with `PYTHONPATH=python` if running under `PYTHONSAFEPATH=1` / `python -P`; local wall time 31.2 s). The latent prior normalization assertion passed. Results:

| Ensemble / policy | Threshold | Correct confident | Wrong confident | Abstain | Mean MB | Mean log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Nominal deepest fixed | .900 | 26.7% | 0.3% | 73.0% | 11.95 | 1.065 |
| Nominal gain/MB fixed | .900 | 42.3% | 0.7% | 57.0% | 11.20 | .703 |
| Nominal gain/MB latent | .900 | 39.0% | 0.3% | 60.7% | 11.17 | .747 |
| Stress deepest fixed | .955 | 18.7% | 1.3% | 80.0% | 11.94 | 1.185 |
| Stress gain/MB fixed | .900 | 37.0% | 2.7% | 60.3% | 11.16 | .963 |
| Stress gain/MB latent | .900 | 44.3% | 0.7% | 55.0% | 11.22 | .674 |

The stress latent policy correctly resolves 133 versus 111 cases for fixed gain, with 2 versus 8 wrong confident outcomes. Nominal results show a cost to marginalization when the period is exactly known. One of 51 stress neither cases was confidently misclassified by each gain policy. The small counts and matched-to-generator timing prior make this a promising robustness test, **not a passed matched-risk science gate**.

**V2 decision — real-target gate remains closed.** A viable target must have credible hypotheses, independent archived exposures at useful times/depth, affordable footprint, and measured request economics; PR #33 reviews explicitly identified two-visit Gaia leads and short Roman arcs as insufficient. Further offline work should include multiple natural/artifact alternatives, calibrated flux and nondetection likelihoods, class-specific (`neither`) errors, paired uncertainty intervals, multiple uncertainty distributions, budgets, measured request economics, and best-single or small combinatorial batch selection; do not use this evaluation set to retune.

---

## V3: TNO occultation crossing-rate reconciliation

[research_geometry_gates.py](../python/research_geometry_gates.py) uses NumPy only; local run completed in 2.53 seconds (2.01 user CPU seconds), with two basic limiting-case assertions passed.

The pinned [sim.rs](../crates/correlate/src/sim.rs) assumes a 72-day season, 66 s integrations, 12.1 minute cadence, homogeneous stellar counts to F146=25 and density 240 million stars per 1.96 square degrees = 9.448 stars per square arcsecond. *(Update, Jan 2027: ROTAC/STScI Nov 2026 GBTDS specs use **67 s** `F146` exposures [9.2% duty cycle at 12.1-min cadence], six **~70.5-day** high-cadence seasons, **~1.7 deg²** total, and four low-cadence seasons; this does not change the V3 hold decision below.)* The earlier illustrative 0.25 stars per square arcsecond is **not the same population**. At a magnitude limit of 19 the simulation's count is 0.228 per square arcsecond, close to the latter density. Actual usable density depends on crowding, blending, flux errors and coverage; neither number is measured from a Roman GBTDS field here.

A point star and a body of angular radius r crossing at speed v over a live exposure T have geometric swept area 2 r v T + pi r². The cap term includes intersections that begin/end inside the exposure. For constant speed and density, the expected number of exposure/star intersections is this area times density times the number of integrations. This counts pairs, not distinct stars. Duty cycle is already included; do not multiply again. The central-chord depth upper bound is min(1, 2r/(vT)), before blending or own light. A 50 km body at 42 au spans 1.64 mas, so at the illustrative 0.8 arcsec/hour speed the central chord lasts 7.4 s, not universally 1 s. Shorter chords and faster motion dilute more.

At 42 au, 0.8 arcsec/hour, 72 days, 12.1 minute cadence, 9.448 stars/arcsec²:

| Diameter km | Geometric crossings (55 / 66 s) | Max central depth (55 / 66 s) | Ideal fraction SNR >=5 (55 / 66 s) |
| ---: | ---: | ---: | ---: |
| 20 | 0.68 / 0.81 | 5.4% / 4.5% | 8.2% / 9.0% |
| 30 | 1.04 / 1.23 | 8.1% / 6.7% | 16.7% / 18.4% |
| 50 | 1.80 / 2.12 | 13.4% / 11.2% | 36.3% / 40.0% |
| 100 | 3.93 / 4.58 | 26.9% / 22.4% | 75.5% / 80.8% |
| 200 | 9.24 / 10.54 | 53.7% / 44.8% | 98.3% / 99.2% |

Ideal SNR is the quadrature sum of the injected chord depth divided by the modeled per-star error, sampling 10,000 Poisson tracks per size/integration. It follows the magnitude distribution and noise prescription in `sim.rs` (background scales with exposure); ignores end caps in the SNR simulation, body light, finite stars, diffraction, positional uncertainties, masks, repeated stars, reference covariance and trials. It is an oracle-template sensitivity metric, **not** a detection fraction at a fixed false-positive rate, and not the actual `track::sum` statistic. At 50 km/66 s, the median ideal SNR is 3.14; 14.3% of the interior-only simulations have no crossing.

At 50 km/66 s, changing speed gives:

| Speed arcsec/hour | Geometric crossings at 9.448/arcsec² | At 0.25/arcsec² |
| ---: | ---: | ---: |
| 0.25 | 0.780 | 0.021 |
| 0.8 | 2.120 | 0.056 |
| 3 | 7.480 | 0.198 |

**Interpretation:** the review's <0.1 crossings estimate is plausible for its low-density assumption and some speeds, not a universal statement about the crowded-field simulation. The other review's ~80% 50 km recovery is the small existing [summing.rs](../crates/correlate/examples/summing.rs) experiment (5–8 bodies/size, best of 40 side tracks, exact simulated orbital geometry). Its criterion is not SNR>=5. We have explained a major assumption mismatch, **not reproduced the Rust experiment or settled real-data sensitivity**. The 0.8 arcsec/hour speed is illustrative, not the actual time-integrated speed of those orbits. A geometric intersection of a faint star is not evidence of a detected shadow.

**V3 decision:** do not implement joint shadow likelihood yet. Prioritize reflected-light precovery ([precovery.md](precovery.md)). Next gate before revisiting is a small Rust reproduction (`cargo run --release -p correlate --example summing`) with the same seed, orbit/observer geometry, star counts, exposure/duty cycle and side-track thresholds, reporting geometric and usable crossings, per-track ideal SNR, and matched-filter null results separately, then varying cadence, magnitude limit, track uncertainty, and own light, using real observation footprints/noise when available.

---

## V4: Astrometric lens-trail screen

Also evaluated by [research_geometry_gates.py](../python/research_geometry_gates.py).

For a dark point lens with angular Einstein radius theta_E, the absolute unresolved centroid shift peaks at theta_E/(2 sqrt(2)). The radii where shift exceeds a raw cut c satisfy c/theta_E = u/(u²+2), giving an annulus between the two positive roots when c is below the maximum. Use the exact expression rather than the far-field approximation near the peak.

Illustrative lenses at 100 pc, distant background stars (relative parallax 10 mas), proper motion 0.5 arcsec/year, 48 uniformly random visits and scan directions over 5 years. Draw background stars uniformly along the swept strip defined by the outer raw-cut radius, closest-approach time uniform in the interval. Project each noiseless point-lens signal onto AL, divide by assumed equal per-transit noise, and project out five fitted position, proper-motion and circular annual parallax basis terms. This is a simple straight-line geometry with no observer parallax in the lens trajectory, no finite source/light, no real Gaia scan law, no correlated errors and no lens-population prior. The score is the norm of a known signal, not an observed test statistic.

| Lens mass | AL sigma mas | Peak shift mas | Outer raw-cut radius mas | Median projected SNR | Fraction projected SNR>=5 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Jupiter | 0.5 | 0.099 | none | — | — |
| 1 solar mass | 0.5 | 3.191 | 161.9 | 2.24 | 8.8% |
| 1 solar mass | 2 | 3.191 | 36.2 | 1.08 | 0% |
| 10 solar masses | 0.5 | 10.090 | 1627.8 | 2.03 | 25% |
| 10 solar masses | 2 | 10.090 | 403.2 | 2.88 | 20% |
| 10 solar masses | 10 | 10.090 | 46.1 | 1.34 | 0% |

400 simulated stars per nonempty row. The 10-solar-mass, 0.5 mas cut has an illustrative strip area 2*1.628*2.5 = 8.14 arcsec². Combining this with 0.25 *suitable* stars/arcsec² and the ideal fraction yields ~0.51 stars with projected SNR>=5 inside that strip, not a detection-rate estimate. At 2 mas, the analogous value is ~0.10. The density and sigma cannot be assigned independently in a real field. Slow far-field deflections are largely absorbed by the fitted nuisance parameters (for the bright 10-solar-mass case, median raw SNR 7.55 falls to 2.03). The strip excludes endcaps and stars outside the chosen raw-cut domain; subthreshold deflections could still add coherently, so it is not a rigorous upper bound for a multi-star likelihood. A raw Jupiter-mass peak below 0.5 mas is likewise not a proof of zero stacked sensitivity.

**V4 decision:** V4 does not pass the blind-search gate. This illustrative calculation does not show two measurable stars per track in typical conditions and contains no reliable population rate, so there is no basis for an all-sky search. Only reconsider for known/predicted nearby lens tracks with actual usable density, scan geometry, motion/parallax and joint projected sensitivity. *(For Roman, [arXiv:2608.24998](https://arxiv.org/abs/2608.24998) forecasts `>3.3×10⁷` bulge stars at 1-day-binned `σ_ast ≤ 0.1 mas` [1.1 mas single-exposure floor, 4.7 yr baseline], which likewise applies primarily to individual known/tracked lenses rather than an unguided blind trail search.)* A standard astrometric microlensing fit to individual stars remains the appropriate baseline. No implementation beyond the toy is justified.

---

## V5: Sparse event-seeded period search benchmark

[research_seeded_periods.py](../python/research_seeded_periods.py) tests the proposed seed-and-refine shortcut in [cross-survey-hypotheses.md](cross-survey-hypotheses.md). It is not a replacement for the optimized Rust BLS/FFA engines or a benchmark of their speed.

Use 72 random observation times over 360 days, unit independent Gaussian flux errors, 1.2-day rectangular dips, and a 1,200-period linear grid from 8 to 80 days (`ΔP = 0.060 d`, which undersamples a 1.2-day box over 360 d below `P ≈ 18 d` — exact hits occur only because injections are drawn on-grid). Inject a random grid period and phase. Full search maximizes a fixed-duration box signal-to-noise over each observed phase as the box start (all discrete placements for this duration), requiring at least two in-box and two out-of-box measurements. The seeded search uses exactly the same objective but retains only periods for which some pair of flux points >3 sigma below the median have separation within one duration of an integer multiple of the trial period. The seed condition is intentionally cheap and permissive. Threshold score >=5 is illustrative, not calibrated to a survey-wide FAP. A correct period is within a one-duration accumulated phase drift over the actual baseline, not merely a harmonic. Single-epoch dips, unobserved events and aliases are not resolved by assumption.

Run `OPENBLAS_NUM_THREADS=1 python python/research_seeded_periods.py`. Fixed seed 812, 60 independent synthetic curves for each injected depth. The empty-seed assertion passed. Total measured full-search time 24.30 s and seeded-search time 2.41 s, both excluding synthetic data generation.

| Dip depth (sigma) | Mean retained periods | Full/seeded flags >=5 | Full/seeded correct flagged periods | Full/seeded time (s) |
| ---: | ---: | ---: | ---: | ---: |
| 0 (null) | 0 | 0/60, 0/60 | N/A | 8.19 / 0.015 |
| 2 | 5.17 | 8/60, 2/60 | 4/60, 1/60 | 8.22 / 0.056 |
| 5 | 363.48 | 50/60, 36/60 | 18/60, 18/60 | 7.89 / 2.34 |

On strong dips the average grid is 30.3% of full size; the toy is 3.4 times faster and has the same aggregate number of correct flagged periods (not proof that they are the same individual sources). On weaker dips it loses three of four correct flagged periods in this small ensemble's aggregate counts. A null sample of 60 is too small to demonstrate matched false-alarm rates. No actual Gaia cadence, heteroscedastic noise, variable baseline, exposure integration, or optimizations of the production BLS kernel are modeled. The large aggregate speedup is mostly skipping weak/empty cases, precisely where sensitivity is lost; it must not be advertised as a production speedup at fixed recall.

**V5 decision:** reject event seeding as an exclusive search. It can be an optional candidate-prioritization/refinement path where multiple convincing dips already exist, followed by the full conventional periodogram for verification. The optimized existing full search (`gaiaphot::bls` / `gaiaphot::ffa`) remains the discovery baseline, especially for weak or non-seeding periodic signals. Do not modify the active Gaia run. Before any integration, test real cadence/noise and the actual Rust BLS implementation, match empirical false-alert rates and recall, measure wall time and memory, and retain a full-search fallback. This experiment does not establish an improvement at matched sensitivity.
