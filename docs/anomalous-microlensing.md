# Anomalous microlensing: binary caustics, mass-drop lenses, and relativistic-collapse limits

**Validated (Levels 1–4); offline post-processing screen isolated from `survey`.**

`gaiaphot anomalous-microlens` runs a second-stage physical model comparison on top of the single-lens baseline ([microlensing.md](microlensing.md)) to recover **binary and planetary caustic crossings**, **time-varying-mass / truncated lensing events**, and **caustic-echo substructure**, while separating them from single-peak flares, multi-peak flares, and repeating variable stars.

```sh
# Saved Gaia DR4 full-run light curves (common measurements table, G band alone)
gaiaphot anomalous-microlens store/measurements/part-00000.parquet --bands G --only-events --out anom.parquet

# Difference-image photometry (Roman diffphot / MOA-II)
gaiaphot anomalous-microlens flux.parquet --bands F146 --difference-flux --only-events --out anom.csv
```

From Rust use `gaiaphot::anomalous_lens::classify` / `classify_all`; from Python use `gaiaphot.anomalous_microlens` and `gaiaphot.mass_drop_magnification`.

---

## 1. Search goal and scientific motivation

The baseline single-lens classifier ([microlensing.md](microlensing.md)) fits only a symmetric single-lens Paczyński / finite-source curve against one empirical flare template. That design works well for isolated free-floating planets (`1L1S`), but it leaves two major blind spots across both Roman and Gaia DR4:

1. **Binary and planetary caustics (`2L1S`) are buried in `neither`.** In the repository's own MOA-II benchmark ([microlensing.md#real-light-curves](microlensing.md#real-light-curves)), **55 of 71** real binary lenses ended up as `neither` (mixed in with variable stars) and **5** were misclassified as flares, leaving only **12.7%** recovered as lensing. Bound exoplanets, binary stars, and compact-object (white-dwarf, neutron-star, black-hole) binary lenses are therefore largely discarded.
2. **Rapidly truncated / mass-losing lenses are misclassified as reversed flares.** Because `lens::Shape::Flare` permits a rise-to-decay ratio up to `exp(3) ≈ 20.1`, a slow Paczyński rise followed by a steep brightness drop is often fit better by a time-reversed flare than by a symmetric Paczyński curve (`34.0%` misclassified as `flare` at Roman cadence and `36.2%` at Gaia DR4 cadence).

Our search goal is to **screen high-cadence Roman light curves and saved Gaia DR4 full-run light curves for quiet-baseline anomalous brightenings** across three physical target families:

| Target family | Observable optical signature | Primary astrophysical sources |
| --- | --- | --- |
| **Binary & planetary caustics (`2L1S`)** | Paczyński envelope plus either a localized planetary bump/dip or a double-horned fold-caustic crossing (steep outer rise + `1/sqrt(Δt)` inner decay, elevated U-trough, `1/sqrt(Δt)` inner rise + steep outer cliff) | Bound exoplanets, stellar binaries, dark-remnant (WD/NS/BH) binaries |
| **Time-varying-mass / truncated lensing (`mass_drop_lens`)** | Smooth Paczyński rise on timescale `t_E` followed by a rapid transition (`tau_drop << t_E`) to a lower remnant mass `f_rem * M_0` (or unlensed baseline) | Relativistic mass-losing lenses, sudden lens disruption/ejection, extreme unresolved occultation/truncation anomalies |
| **Caustic-echo / complex compact lensing (`anomalous_lens`)** | Paczyński wings with multiple localized sharp spikes or non-standard compact-lens substructure that still beats single and double physical flares in BIC | Triple lenses, strong-field / relativistic caustics, complex high-magnification anomalies |

### Relation to vacuum gravitational collapse and naked singularities (honest scope limits)

This search goal was partly motivated by the December 30, 2026 OpenAI mathematical-relativity preprints on vacuum gravitational collapse ([*Vacuum gravitational collapse I: Failure of weak and strong cosmic censorship in vacuum*](https://github.com/openai/math/blob/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf), Family 390), which construct classical vacuum Einstein initial data exhibiting naked-singularity behaviour.

We explicitly separate **what optical photometry can and cannot test** ([science.md](science.md)):

* **Optical microlensing is not a primary discovery channel for vacuum gravitational collapse or naked singularities.** Gravitational-wave interferometers (LIGO/Virgo/KAGRA, LISA) and high-energy transient monitors are the direct physical probes.
* **Timescale mismatch:** the dynamical collapse timescale of a stellar-mass compact object is `t_collapse ~ G M / c^3 ≈ 5 µs (M / M_☉)`, far shorter than Roman's 12.1-minute cadence or Gaia's 6-hour scan-law pairs. Any relativistic mass loss during an ongoing microlensing event would therefore appear optically as an unresolved step/truncation (`tau_drop << t_E`), not a resolved collapse profile.
* **Rate and amplitude limits:** the geometric probability that a rare catastrophic relativistic collapse happens inside the Einstein ring of a monitored background star during a survey window is minuscule (roughly `10^-16` per collapse at Galactic bulge optical depths `τ ~ 10^-6`), and ordinary black-hole mergers radiate at most `~5–10%` of their rest mass in gravitational waves (`f_rem ≈ 0.90–0.95`), whereas a high-significance `mass_drop_lens` detection requires substantial effective mass drop (`f_rem <= 0.70`).
* **Practical value:** framing the detector around general **anomalous microlensing** (`2L1S` caustics + `mass_drop_lens` + `anomalous_lens`) yields real, high-value science on ordinary binary/planetary/compact-object lenses immediately — while guaranteeing that any extreme truncated-mass or multi-spike relativistic lensing anomaly sitting in Roman or Gaia data is flagged cleanly rather than silently discarded as `flare` or `neither`.

---

## 2. Models and classification logic

`gaiaphot::anomalous_lens::classify` first runs the unchanged baseline `gaiaphot::lens::classify`. Stars classified as `nothing` exit immediately.

### Quiet baseline and localized episode rescue

A periodic variable star fails baseline `elsewhere` across the entire light curve and exits immediately as `variable`. However, on a wide double-horned `2L1S` binary caustic, the single-lens baseline fit can lock onto one sharp horn and count the second horn in `base.elsewhere` (causing `23%` of synthetic Roman `2L1S` caustics to be mislabelled `variable` before rescue).

When `base.elsewhere` exceeds the baseline limit, `localized_episode` checks whether **all** `> 4σ` excursions fall inside one contiguous brightening episode covering at most `38%` of the light-curve span, with:

* at least `20` points and `45%` of the light curve outside the padded episode window,
* net brightening (`max_pos_snr > 1.5 * max_neg_snr`) so eclipses and deep dips are never rescued, and
* outside multi-width boxcar residuals passing the same `elsewhere` threshold relative to the outside weighted mean and outside variance `out_unit`.

If rescued, `unit` is updated to the true outside baseline variance `out_unit`, and all second-stage models are evaluated using the compact episode extent so a diverged single-lens `t_E` (`> span`) cannot smear out sharp caustic horns during thinning or peak discovery.

### Competing physical models

For every quiet-baseline (or episode-rescued) event that is not an obvious fast-rise single flare (`base.verdict == Flare`, `rise <= 1.5`, `misfit <= 1.8`, `preference < -25`), `classify` fits four physical model families with identical glitch rejection and non-negative blend constraints (`--difference-flux` disables the blend floor):

1. **Single lens (`SingleLens`, `k = 3` point / `k = 4` limb-darkened disc):** unchanged `lens::classify` fits.
2. **Physical single & double stellar flare (`Flare`, `k = 3`; `MultiFlare`, `k = 6 + n_bands`):**
   * Single Davenport (2014) flare refit with `rise <= max_flare_rise` (default `3.5`). Across 113 real TESS flares and 34 real MOA novae called `flare` by baseline, none exceed `rise = 3.75` and `3.0` respectively, whereas truncated lenses routinely hit `rise = 8–20`.
   * Two-component non-negative least-squares Davenport flare with each component capped at `rise <= min(max_flare_rise, 1.8)`. Capping double-flare rise enforces physical fast-to-moderate flare parity so a second flare cannot turn backwards to mimic a slow-rise/cliff-drop caustic exit.
3. **Time-varying-mass / truncated point lens (`MassDropLens`, `k = 6`):**
   * Lens mass transitions smoothly as `M(t) / M_0 = f_rem + (1 - f_rem) / (1 + exp((t - t_drop) / tau_drop))`, scaling the Einstein radius as `theta_E(t) ∝ sqrt(M(t) / M_0)` and hence `u_eff(t) = u_0(t) / sqrt(M(t) / M_0)` (taking `A -> 1` cleanly as `M -> 0`).
   * Valid `MassDropLens` requires `f_rem <= 0.70`, BIC gain `>= anomaly_margin` (default `25.0`) over single lens, and BIC gain `>= 10.0` over the best physical flare/double-flare model.
4. **Paczyński envelope + caustic substructure (`AnomalousLens`):** competes two sub-models in BIC and picks the better one:
   * **Single localized bump/dip (`k = 5 + n_bands`):** `PSPL + Gaussian`, with signed perturbation allowed only when the total flux stays above baseline and `w1 <= 0.25 * t_E`; requires the Paczyński host to carry at least `6%` of total excess.
   * **Double-horn fold caustic + U-trough (`k = 7 + 3 * n_bands`):** strictly non-negative linear combination of Paczyński wings, an **entry fold horn** (steep Gaussian outer edge + `(1 + (t - t1)/w1)^(-1/2)` inner decay cut off past `t2`), an **exit fold horn** (`(1 + (t2 - t)/w2)^(-1/2)` inner rise + steep Gaussian outer cliff), and an interior sigmoid U-trough. Notice the opposite parity on the second peak relative to a double stellar flare, with zero extra parameters; requires the Paczyński host to carry at least `2.5%` of total peak excess.

### Verdicts

| Verdict | Meaning |
| --- | --- |
| `single_lens` | Clean single-lens Paczyński or finite-source disc; anomalous models do not earn `anomaly_margin` in BIC |
| `anomalous_lens` | Quiet-baseline event where Paczyński + localized caustic/fold-crossing model beats single lens by `>= 25` BIC and beats single/double physical flares by `>= 10` BIC, with both rise and fall inside the data |
| `mass_drop_lens` | Quiet-baseline event where truncated/mass-drop lensing (`f_rem <= 0.70`) beats single lens by `>= 25` BIC, beats single/double physical flares by `>= 10` BIC, and beats caustic models |
| `flare` | Single physical flare (`rise <= 3.5`) wins by `>= 10` BIC |
| `multi_flare` | Two-component physical flare (`rise <= 1.8` each) wins by `>= 10` BIC |
| `variable` | Significant variability outside the event that is not a single compact brightening episode |
| `other_anomaly` | Quiet-baseline, high-misfit complex brightening where neither anomalous lensing nor double flare wins clearly |
| `unclear` | Competing models within margin, or event edges fall outside the time span |
| `nothing` | Chi-squared improvement `< 100` or fewer than `5` points in the event |

---

## 3. Four-level validation

Validation follows [science.md](science.md) with frozen parameters tuned only on development `seed=7` and evaluated without change on an independent blind holdout `seed=99` plus real MOA-II and TESS data.

### Level 1: Arithmetic parity and synthetic physics

The synthetic benchmark generator (`python/anomalous_lens_sim.py`) solves the exact binary-lens (`2L1S`) equation via Witt's (1990) 5th-degree complex polynomial in Skowron–Gould lighter-lens-at-origin coordinates with 3 Newton-Raphson polish iterations, paired with localized inverse ray shooting (`irs_grid`) for finite limb-darkened sources near caustics.

| Level 1 check | Measured error | Limit |
| --- | ---: | ---: |
| Witt 5th-deg lens-equation residual (`s ∈ [0.8, 2.2]`, `q ∈ [10^-4, 1.0]`) | `1.98e-14` to `9.85e-14` | `1.0e-10` |
| `2L1S` `q = 10^-9` point-source limit vs analytic PSPL | `5.45e-09` | `1.0e-07` |
| `2L1S` finite-source IRS (`q = 10^-10`, `gamma = 0.0 / 0.36`) vs `gaiaphot.lens_magnification` | `4.99e-03 / 3.23e-03` | `5.0e-03` |
| `mass_drop_magnification` Rust vs Python parity (`1,001` points) | `8.88e-16` | `1.0e-13` |
| `gaiaphot.lens_magnification(u=0.0, rho=0.15, gamma=0.36)` finiteness fix | `1.55e-13` | `1.0e-08` |

> **Bug fixed during Level 1 validation:** `lens::magnification(u=0.0, rho, gamma > 0)` in `crates/gaiaphot/src/lens.rs` previously returned `NaN` because `k = (0/rho).asin() = 0` evaluated `0.0 * uniform(0.0, 0.0)` (`0 * inf`). Guarding `if u > 0.0 && u < rho` restored exact finite values (`err = 1.55e-13` vs `u = 1e-7`) and passed all `lens_validate.py --fast` checks unchanged.

### Level 2: Synthetic recovery — Roman GBTDS (12.1-min, 70 d)

Each class has `n = 100` light curves (`~8,330` epochs each), with `Δχ^2 ∈ [10^3, 10^5]` over the baseline.

#### Development seed (`seed = 7`) — Before (`microlens`) vs After (`anomalous-microlens`)

| Synthetic class (`n = 100`) | Baseline `lens` | Baseline `flare` | Baseline `neither` | New `1L1S` | New `AnomL` | New `MDrop` | **New `AnyL`** | New `Flare` | New `MFlr` | New `Var` | New `Noth` | `ms/star` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1L1S planet` | 100.0% | 0.0% | 0.0% | 100.0% | 0.0% | 0.0% | **100.0%** | 0.0% | 0.0% | 0.0% | 0.0% | 38.9 |
| `2L1S binary caustic` | 22.0% | 8.0% | 61.0% | 4.0% | 84.0% | 2.0% | **90.0%** | 1.0% | 6.0% | 0.0% | 0.0% | 68.2 |
| `2L1S planetary anom` | 56.0% | 8.0% | 34.0% | 25.0% | 66.0% | 4.0% | **95.0%** | 0.0% | 2.0% | 1.0% | 0.0% | 68.5 |
| `Mass-drop / trunc` | 37.0% | **34.0%** | 20.0% | 20.0% | 4.0% | 64.0% | **88.0%** | **0.0%** | 0.0% | 0.0% | 0.0% | 41.2 |
| `Caustic-echo lens` | 49.0% | 8.0% | 31.0% | 21.0% | 68.0% | 1.0% | **90.0%** | 0.0% | 0.0% | 0.0% | 0.0% | 53.6 |
| `Single flare` | 0.0% | 100.0% | 0.0% | 0.0% | 0.0% | 0.0% | **0.0%** | 100.0% | 0.0% | 0.0% | 0.0% | 20.3 |
| `Multi-peak flare` | 0.0% | 20.0% | 79.0% | 0.0% | 5.0% | 0.0% | **5.0%** | 6.0% | 86.0% | 0.0% | 0.0% | 53.5 |
| `Periodic variable` | 0.0% | 0.0% | 54.0% | 0.0% | 0.0% | 0.0% | **0.0%** | 0.0% | 0.0% | 54.0% | 46.0% | 25.4 |
| `Pure noise` | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | **0.0%** | 0.0% | 0.0% | 0.0% | 100.0% | 10.7 |

#### Independent blind holdout (`seed = 99`, zero parameter changes)

| Synthetic class (`n = 100`) | `1L1S` | `AnomL` | `MDrop` | **`AnyL`** | `Flare` | `MFlr` | `Uncl` | `OthA` | `Var` | `Noth` | Gate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `1L1S planet` | 99.0% | 0.0% | 0.0% | **99.0%** | 0.0% | 0.0% | 1.0% | 0.0% | 0.0% | 0.0% | `>= 90%` (`1L1S`) PASS |
| `2L1S binary caustic` | 4.0% | 86.0% | 1.0% | **91.0%** | 1.0% | 5.0% | 2.0% | 1.0% | 0.0% | 0.0% | `>= 75%` PASS |
| `2L1S planetary anom` | 13.0% | 80.0% | 1.0% | **94.0%** | 0.0% | 4.0% | 2.0% | 0.0% | 0.0% | 0.0% | `>= 85%` PASS |
| `Mass-drop / trunc` | 19.0% | 8.0% | 67.0% | **94.0%** | 0.0% | 0.0% | 6.0% | 0.0% | 0.0% | 0.0% | `>= 80%` PASS |
| `Caustic-echo lens` | 21.0% | 69.0% | 2.0% | **92.0%** | 0.0% | 0.0% | 8.0% | 0.0% | 0.0% | 0.0% | `>= 85%` PASS |
| `Single flare` | 0.0% | 0.0% | 0.0% | **0.0%** | 100.0% | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | `<= 2%` PASS |
| `Multi-peak flare` | 0.0% | 8.0% | 0.0% | **8.0%** | 4.0% | 85.0% | 2.0% | 1.0% | 0.0% | 0.0% | `<= 12%` PASS |
| `Periodic variable` | 0.0% | 0.0% | 0.0% | **0.0%** | 0.0% | 0.0% | 0.0% | 0.0% | 52.0% | 48.0% | `<= 2%` PASS |
| `Pure noise` | 0.0% | 0.0% | 0.0% | **0.0%** | 0.0% | 0.0% | 0.0% | 0.0% | 0.0% | 100.0% | `== 0%` PASS |

### Level 2B: Synthetic recovery — Gaia DR4 sparse cadence (5.5 yr, ~90–130 epochs, `t_E = 35–160 d`)

| Gaia DR4 class (`n = 80`) | Baseline `lens` (`seed=7`) | Baseline `flare` (`seed=7`) | New `AnyL` (`seed=7`) | New `AnomL / MDrop` (`seed=7`) | New `AnyL` (`seed=99` holdout) | New `AnomL / MDrop` (`seed=99`) | `ms/star` |
| --- | ---: | ---: | ---: | --- | ---: | --- | ---: |
| `Gaia 1L1S long lens` | 67.5% | 0.0% | **67.5%** | 0.0% / 0.0% | **67.5%** | 0.0% / 0.0% | 3.9–4.2 |
| `Gaia 2L1S binary` | 32.5% | 6.2% | **73.8%** | 41.2% / 2.5% | **67.5%** | 46.2% / 1.2% | 4.4–4.8 |
| `Gaia Mass-drop` | 27.5% | **36.2%** | **71.2%** | 3.8% / **50.0%** | **82.5%** | 5.0% / **53.8%** | 4.6–4.8 |
| `Gaia Outburst/flare` | 0.0% | 100.0% | **0.0%** | 0.0% / 0.0% | **0.0%** | 0.0% / 0.0% | 2.4–2.9 |
| `Gaia Pure noise` | 0.0% | 0.0% | **0.0%** | 0.0% / 0.0% | **0.0%** | 0.0% / 0.0% | 0.6–0.8 |

At ~`4–5 ms/star` on Gaia DR4 curves (~100 epochs), screening 100,000 saved Gaia DR4 event light curves takes under 10 minutes on a single multi-core machine.

### Level 3 & Level 4: Real MOA-II survey curves and real TESS flares

Evaluated on 332 real MOA-II difference-image light curves (`difference_flux=True`: all 72 available `cb` binary lenses across fields 3/18/19 plus 120 `c`, 80 `v`, and 60 `n` curves) and all 298 real TESS flares from the 9 active stars in [microlensing.md](microlensing.md).

| Real survey class | `n` | Baseline `lens` | Baseline `neither` | New `1L1S` | New `AnomL` | New `MDrop` | **New `AnyL`** | New `Flare` | New `MFlr` | New `Var` | New `Noth` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **MOA-II binary (`cb`)** | 72 | **12.5%** | 76.4% | 2.8% | **66.7%** | 1.4% | **70.8%** | 2.8% | 8.3% | 5.6% | 1.4% |
| **MOA-II single (`c`)** | 120 | 88.3% | 0.0% | 81.7% | 5.0% | 1.7% | **88.3%** | 0.0% | 0.0% | 0.0% | 0.0% |
| **MOA-II variable (`v`)** | 80 | 1.2% | 68.8% | 1.2% | 2.5% | **0.0%** | **3.8%** | 3.8% | 2.5% | 66.2% | 0.0% |
| **MOA-II nova/flare (`n`)** | 60 | 8.3% | 28.3% | 3.3% | 13.3% | **0.0%** | **16.7%** | 51.7% | 8.3% | 10.0% | 5.0% |
| **TESS flares 12 min** | 298 | 1.3% | 7.4% | 0.7% | 1.3% | 0.3% | **2.3%** | 7.7% | 5.7% | 0.0% | 77.2% |
| **TESS flares 2 min** | 298 | 0.7% | 50.3% | 0.3% | 7.4% | **0.0%** | **7.7%** | 30.9% | 29.9% | 18.1% | 7.0% |

Key takeaways from real data:
* Real MOA-II binary-lens recovery jumped **5.7×**, from **12.5%** (`9/72`) to **70.8%** (`51/72`, with `48/72` specifically flagged `anomalous_lens`), while preserving **88.3%** recovery on real single lenses (`0.0%` misclassified as flare).
* At Roman's 12-minute cadence, real TESS flare contamination stays low at **2.3%** (`7/298`, vs `4/298` for baseline `microlens`), and **`mass_drop_lens` false positives are near zero across every real confounder class** (`0/80` MOA variables, `0/60` MOA novae, `0/298` TESS 2-min flares, `1/298` TESS 12-min flares).

---

## 4. Known limitations and required vetting

Just as in [microlensing.md#known-failures](microlensing.md#known-failures), a verdict of `anomalous_lens` or `mass_drop_lens` means **the light-curve shape passes the BIC screen**, not that the source is a confirmed lens:

* **Novae and complex multi-peak flares remain the main astrophysical confounder.** `16.7%` of real MOA-II `n` outbursts and `7.7%` of 2-minute TESS flares pass as `anomalous_lens`. Every shortlisted candidate requires multi-band colour constancy (microlensing is achromatic; flares and novae are strongly chromatic), historical quiescence checks (ZTF, OGLE, Gaia, VSX), and pixel/image inspection.
* **No ensemble or moving-object check yet.** Simultaneous brightenings across neighbouring stars (camera/flat-field/sky artifacts, such as MOA's `j` class) and asteroids crossing a background star still pass single-star shape tests. Cross-check against `vet` coincidence metrics, `diffphot` `moving` events, and SkyBoT / JPL Horizons.
* **Screening template vs full physical binary-lens fit.** The Rust fold-caustic + U-trough basis is an analytic screening model designed for speed (`~5–70 ms/star`). Confirmed `anomalous_lens` candidates must be refitted with an exact 2L1S solver (such as `python/anomalous_lens_sim.py` or `VBMicrolensing`) to measure physical `(s, q, alpha, rho)`.
* **Gaia cadence and band choice.** As noted in [microlensing.md#known-failures](microlensing.md#known-failures), fit Gaia DR4 in **G band alone** (`--bands G` on the common `measurements` table) because BP/RP contain frequent single-epoch outliers; use BP and RP afterwards to test achromaticity.
* **Active Gaia full-run isolation.** `anomalous_lens` does not touch `crates/survey`, `events.rs`, `vet.rs`, `run.toml`, or `lens::Verdict`. Do not fold it into `survey` mid-run; instead run it offline on the saved `store/measurements/` Parquet files once the Spot VM run exports or finishes ([gcp-gaia.md](gcp-gaia.md)).

---

## 5. Output columns and usage

`gaiaphot anomalous-microlens` reads either DR4 epoch Parquet (`source_id`, `<band>_obs_time`, `<band>_flux`, `<band>_flux_error`) or the common `measurements` table ([photometry-format.md](photometry-format.md)) and writes Parquet or CSV with:

* `source_id`, `verdict`, `base_verdict`, `quiet_outside`
* Baseline single-lens parameters: `t0`, `te`, `u0`, `rho`, `noise`, `misfit`, `elsewhere`
* BIC comparison scores: `lens_bic`, `flare_bic`, `mass_drop_bic`, `caustic_bic`, `anomaly_preference` (`flare_bic - min(mass_drop_bic, caustic_bic)`), `anomaly_gain` (`lens_bic - min(mass_drop_bic, caustic_bic)`)
* Best mass-drop parameters: `mass_drop_t`, `mass_drop_tau`, `mass_drop_f_rem`
* Best caustic parameters: `caustic_t1`, `caustic_w1`, `caustic_t2`, `caustic_double_horn`

### Running on saved Gaia DR4 full-run light curves

After the GCP Spot VM run exports or completes ([gcp-gaia.md](gcp-gaia.md), [run-manager.md](run-manager.md)), screen every saved passing-event light curve in `store/measurements/` without re-downloading any ESA data:

```sh
for f in /mnt/gaia/run/store/measurements/*.parquet; do
  out="data/gaia-anom/$(basename "$f")"
  mkdir -p data/gaia-anom
  gaiaphot anomalous-microlens "$f" --bands G --only-events --out "$out"
done
```

Keep only `verdict IN ('anomalous_lens', 'mass_drop_lens')` with `anomaly_preference > 25` and `anomaly_gain > 25`, then verify achromaticity in `BP`/`RP`, check `store/events/` `vet_status`, and cross-match against Gaia DR3/DR4 microlensing tables, OGLE, ZTF, and VSX.

### Repeat the validation

```sh
./setup-python && . .venv/bin/activate
python python/anomalous_lens_sim.py --verify                       # Level 1 arithmetic checks (~2 s)
python python/anomalous_lens_validate.py --fast                    # Fast Level 1-2 CI smoke check (~30 s)
python python/anomalous_lens_validate.py --seed 7 --gaia --real    # Full dev + Gaia + real MOA-II/TESS
python python/anomalous_lens_validate.py --seed 99 --gaia          # Independent blind holdout seed
```
