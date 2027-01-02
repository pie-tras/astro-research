# V3 and V4 — Offline geometry and sensitivity gates

**Research results · 2026-12-29 · baseline 0c215cb**

Companion to [cross-survey-hypotheses.md](cross-survey-hypotheses.md). These are small analytic/Monte Carlo screens, not production detection algorithms. [research_geometry_gates.py](../python/research_geometry_gates.py) uses NumPy only; local run completed in 2.53 seconds (2.01 user CPU seconds), with two basic limiting-case assertions passed. No downloaded observations, no Rust execution, no changes to survey settings.

## V3: reconcile the crossing-rate estimates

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

Ideal SNR is the quadrature sum of the injected chord depth divided by the modeled per-star error, sampling 10,000 Poisson tracks per size/integration. It follows the magnitude distribution and noise prescription in sim.rs (background scales with exposure); ignores end caps in the SNR simulation, body light, finite stars, diffraction, positional uncertainties, masks, repeated stars, reference covariance and trials. It is an oracle-template sensitivity metric, **not** a detection fraction at a fixed false-positive rate, and not the actual track::sum statistic. At 50 km/66 s, the median ideal SNR is 3.14; 14.3% of the interior-only simulations have no crossing.

At 50 km/66 s, changing speed gives:

| Speed arcsec/hour | Geometric crossings at 9.448/arcsec² | At 0.25/arcsec² |
| ---: | ---: | ---: |
| 0.25 | 0.780 | 0.021 |
| 0.8 | 2.120 | 0.056 |
| 3 | 7.480 | 0.198 |

**Interpretation:** the review's <0.1 crossings estimate is plausible for its low-density assumption and some speeds, not a universal statement about the crowded-field simulation. The other review's ~80% 50 km recovery is the small existing [summing.rs](../crates/correlate/examples/summing.rs) experiment (5–8 bodies/size, best of 40 side tracks, exact simulated orbital geometry). Its criterion is not SNR>=5. We have explained a major assumption mismatch, **not reproduced the Rust experiment or settled real-data sensitivity**. The 0.8 arcsec/hour speed is illustrative, not the actual time-integrated speed of those orbits. A geometric intersection of a faint star is not evidence of a detected shadow.

**Decision:** do not implement joint shadow likelihood yet. Prioritize reflected-light precovery. Next gate is a small actual Rust reproduction with the same seed, orbit/observer geometry, star counts, exposure/duty cycle and side-track thresholds; report geometric and usable crossings, per-track ideal SNR and matched-filter null results separately. Vary cadence, magnitude limit, track uncertainty and own light; use real observation footprints/noise when available. Cargo is not available in this execution environment, so that step remains blocked here independently of ESA access.

## V4: astrometric lens-trail screen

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

**Decision:** V4 does not pass the blind-search gate. This illustrative calculation does not show two measurable stars per track in typical conditions and contains no reliable population rate, so there is no basis for an all-sky search. Only reconsider for known/predicted nearby lens tracks with actual usable density, scan geometry, motion/parallax and joint projected sensitivity. *(For Roman, [arXiv:2608.24998](https://arxiv.org/abs/2608.24998) forecasts `>3.3×10⁷` bulge stars at 1-day-binned `σ_ast ≤ 0.1 mas` [1.1 mas single-exposure floor, 4.7 yr baseline], which likewise applies primarily to individual known/tracked lenses rather than an unguided blind trail search.)* A standard astrometric microlensing fit to individual stars remains the appropriate baseline. No implementation beyond the toy is justified.
