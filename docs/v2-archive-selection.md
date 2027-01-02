# V2 — Synthetic budgeted archive selection

**Initial offline benchmark · 29 December 2026 · baseline `0c215cb`**

Independent of V1a (whose real-data DR4 calibration ran on 30 December 2026; [v1a-calibration.md](v1a-calibration.md)). Implements the synthetic-only option in [cross-survey-hypotheses.md](cross-survey-hypotheses.md), not the real archive planner. No actual archive requests, observations, new candidates or production code changes.

## Experimental design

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

The local execution completed in **8.204 s**, including assertions of normalized bundle likelihood, zero information for an uninformative measurement, log(2) information for a perfect binary discriminator, exact posterior update, and abstention when no request fits the budget. No archive access or full workspace test suite needed or attempted.

## Results

All percentages refer to the 300 simulated cases in each ensemble, including neither. A correct/wrong confident outcome requires posterior >=0.90; the rest abstain. Coverage90 is the frequency with which the true hypothesis is inside the smallest descending-probability set reaching 90% posterior mass (discrete credible sets can be conservative). Mean MB/requests include cases already resolved by the cheap curve. Entropy and log loss are in nats; lower is better.

### Nominal ensemble

| Selection | Confident correct | Confident wrong | Abstain | Coverage90 | Mean MB | Mean requests | Entropy | Log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cheap only | 21.7% | 0.3% | 78.0% | 96.0% | 0 | 0 | 1.141 | 1.101 |
| Random | 25.0% | 0.7% | 74.3% | 94.7% | 9.19 | 3.38 | 1.076 | 1.072 |
| Oldest first | 27.0% | 0.3% | 72.7% | 96.7% | 9.11 | 3.35 | 1.052 | 0.985 |
| Deepest proxy | 29.0% | 0.3% | 70.7% | 95.3% | 9.16 | 3.36 | 1.001 | 0.969 |
| Gain | 48.0% | 2.7% | 49.3% | 95.3% | 7.48 | 2.83 | 0.681 | 0.678 |
| Gain/MB | 49.0% | 2.7% | 48.3% | 95.0% | 6.77 | 3.33 | 0.674 | 0.704 |

### Stress ensemble

| Selection | Confident correct | Confident wrong | Abstain | Coverage90 | Mean MB | Mean requests | Entropy | Log loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cheap only | 20.3% | 0.7% | 79.0% | 90.7% | 0 | 0 | 1.180 | 1.334 |
| Random | 26.3% | 1.7% | 72.0% | 90.3% | 9.12 | 3.40 | 1.095 | 1.226 |
| Oldest first | 24.7% | 1.7% | 73.7% | 90.0% | 9.18 | 3.40 | 1.072 | 1.295 |
| Deepest proxy | 27.3% | 2.0% | 70.7% | 92.0% | 8.96 | 3.23 | 1.045 | 1.207 |
| Gain | 43.3% | 3.7% | 53.0% | 91.0% | 7.78 | 2.93 | 0.744 | 0.989 |
| Gain/MB | 43.7% | 3.7% | 52.7% | 91.7% | 7.08 | 3.39 | 0.722 | 0.904 |

## Interpretation and next gate

Gain/MB resolves 147/300 nominal cases correctly versus 87/300 for deepest-first, with ~26% lower mean modeled transfer. In the stress case it resolves 131/300 versus 82/300 with ~21% lower mean transfer. However, confident mistakes increase from 1 to 8 nominally and 6 to 11 under stress. More decisive measurements mean more confident classifications, including wrong ones. Thus this is **not a pass at matched false-alert rate**; it only demonstrates a plausible efficiency benefit under a deliberately simple model. No archive yield, precision, data transfer savings, or comparative scientific performance is established.

A next offline iteration (not implemented here) should integrate timing/period posterior samples as shared latent parameters across requests, include multiple natural/artifact alternatives, calibrated flux and nondetection likelihoods, and compare at fixed confidently-wrong rates using separate development and untouched evaluation seeds. Report uncertainty intervals for paired policy differences and class-specific errors, particularly neither. Test multiple budgets and request-cost/coverage distributions derived from actual metadata once available; include best-single or small combinatorial batch selection as appropriate. Do not tune a confidence threshold on this reported ensemble and call it held-out validation.

**Real-target gate remains closed.** A viable target must have credible hypotheses, independent archived exposures at useful times/depth, affordable footprint and measured request economics. The current two-visit Gaia leads and short Roman arcs were explicitly identified as insufficient in PR #33 reviews. Do not issue archive requests or make candidate claims until review approves the next step.


## Follow-up: shared ephemeris uncertainty and held-out confidence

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

The stress latent policy correctly resolves 133 versus 111 cases for fixed gain, with 2 versus 8 wrong confident outcomes. Nominal results show a cost to marginalization when the period is exactly known. One of 51 stress neither cases was confidently misclassified by each gain policy. The small counts and matched-to-generator timing prior make this a promising robustness test, **not a passed matched-risk science gate**. No archive accesses or real targets. Further work should compare paired uncertainty intervals, multiple uncertainty distributions, budgets and measured request economics; do not use this evaluation set to retune. This follow-up supersedes the earlier proposed next step concerning period marginalization, but the real-target gate remains closed.
