# V5 — Sparse event-seeded period search benchmark

**Offline research · 2026-12-29 · baseline 0c215cb**

[research_seeded_periods.py](../python/research_seeded_periods.py) tests the proposed seed-and-refine shortcut in [cross-survey-hypotheses.md](cross-survey-hypotheses.md). It is not a replacement for the optimized Rust BLS/FFA engines or a benchmark of their speed.

Use 72 random observation times over 360 days, unit independent Gaussian flux errors, 1.2-day rectangular dips, and a 1,200-period linear grid from 8 to 80 days (`ΔP = 0.060 d`, which undersamples a 1.2-day box over 360 d below `P ≈ 18 d` — exact hits occur only because injections are drawn on-grid). Inject a random grid period and phase. Full search maximizes a fixed-duration box signal-to-noise over each observed phase as the box start (all discrete placements for this duration), requiring at least two in-box and two out-of-box measurements. The seeded search uses exactly the same objective but retains only periods for which some pair of flux points >3 sigma below the median have separation within one duration of an integer multiple of the trial period. The seed condition is intentionally cheap and permissive. Threshold score >=5 is illustrative, not calibrated to a survey-wide FAP. A correct period is within a one-duration accumulated phase drift over the actual baseline, not merely a harmonic. Single-epoch dips, unobserved events and aliases are not resolved by assumption.

Run `OPENBLAS_NUM_THREADS=1 python python/research_seeded_periods.py`. Fixed seed 812, 60 independent synthetic curves for each injected depth. The empty-seed assertion passed. Total measured full-search time 24.30 s and seeded-search time 2.41 s, both excluding synthetic data generation; no archive access, no Rust build or full test suite.

| Dip depth (sigma) | Mean retained periods | Full/seeded flags >=5 | Full/seeded correct flagged periods | Full/seeded time (s) |
| ---: | ---: | ---: | ---: | ---: |
| 0 (null) | 0 | 0/60, 0/60 | N/A | 8.19 / 0.015 |
| 2 | 5.17 | 8/60, 2/60 | 4/60, 1/60 | 8.22 / 0.056 |
| 5 | 363.48 | 50/60, 36/60 | 18/60, 18/60 | 7.89 / 2.34 |

On strong dips the average grid is 30.3% of full size; the toy is 3.4 times faster and has the same aggregate number of correct flagged periods (not proof that they are the same individual sources). On weaker dips it loses three of four correct flagged periods in this small ensemble's aggregate counts. A null sample of 60 is too small to demonstrate matched false-alarm rates. No actual Gaia cadence, heteroscedastic noise, variable baseline, exposure integration, or optimizations of the production BLS kernel are modeled. The large aggregate speedup is mostly skipping weak/empty cases, precisely where sensitivity is lost; it must not be advertised as a production speedup at fixed recall.

**Decision:** reject event seeding as an exclusive search. It can be an optional candidate-prioritization/refinement path where multiple convincing dips already exist, followed by the full conventional periodogram for verification. The optimized existing full search remains the discovery baseline, especially for weak or non-seeding periodic signals. Do not modify the active Gaia run. Before any integration, test real cadence/noise and the actual Rust BLS implementation, match empirical false-alert rates and recall, measure wall time and memory, and retain a full-search fallback. This experiment does not establish an improvement at matched sensitivity. No production implementation proposed in this PR.
