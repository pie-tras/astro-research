# Anomalous microlensing: lenses that are two bodies

**Status: on hold until the full Gaia run has finished. Main target: Roman.** It reads saved light curves and changes nothing in `survey`.

`gaiaphot anomalous-microlens` is a second step after the [single-lens fit](microlensing.md). It finds **binary lenses**: two stars, or a star with a planet, that brighten a star behind them in a shape with extra peaks. The single-lens fit throws most of these away: of 72 real binary lenses found by MOA-II it recovers 12.5%, this step 70.8%.

```sh
# Difference images (Roman diffphot, MOA-II)
gaiaphot anomalous-microlens flux.parquet --bands F146 --difference-flux --only-events --out anom.csv

# Gaia DR4: find in G, then ask BP and RP for the same brightening
gaiaphot anomalous-microlens store/measurements/part-00000.parquet --bands G --color-bands BP,RP --only-events --out anom.parquet
```

From Rust use `gaiaphot::anomalous_lens::classify` / `classify_all` and `color`; from Python use `gaiaphot.anomalous_microlens`.

## 1. What it is for

| Target | What the light curve shows |
| --- | --- |
| Two stars, or a dark remnant with a star | Two sharp peaks with a raised floor between them, on top of a smooth rise and fall |
| A star with a planet | A smooth rise and fall with one short bump or dip |

It does **not** look for naked singularities or any other collapse. Those give off gravitational waves and no light ([naked-singularities.md](naked-singularities.md)). An earlier version had a "mass drop" model, a lens that suddenly loses mass. It was removed: no known event does this, and on real Gaia stars it only found false alarms.

---

## 2. Models and classification logic

`gaiaphot::anomalous_lens::classify` first runs the unchanged single-lens fit, `gaiaphot::lens::classify`. Stars it calls `nothing` stop there.

### Quiet outside the event

A star that varies all the time is called `variable` and stops. One exception: the single-lens fit can lock onto one of two sharp peaks and count the other as variation elsewhere. So when all excursions above 4 sigma lie inside one brightening that covers at most 38% of the light curve, with at least 20 points and 45% of the light curve outside it, and the star is quiet there, the star goes on to the next step.

### Competing physical models

For every quiet-baseline (or episode-rescued) event that is not an obvious fast-rise single flare (`base.verdict == Flare`, `rise <= 1.5`, `misfit <= 1.8`, `preference < -25`), `classify` fits three model families with identical glitch rejection and non-negative blend constraints (`--difference-flux` disables the blend floor):

1. **Single lens (`SingleLens`, `k = 3` point / `k = 4` limb-darkened disc):** unchanged `lens::classify` fits.
2. **Physical single & double stellar flare (`Flare`, `k = 3`; `MultiFlare`, `k = 6 + n_bands`):**
   * Single Davenport (2014) flare refit with `rise <= max_flare_rise` (default `3.5`). Across 113 real TESS flares and 34 real MOA novae called `flare` by baseline, none exceed `rise = 3.75` and `3.0` respectively, so a flare that runs backwards is not accepted.
   * Two-component non-negative least-squares Davenport flare with each component capped at `rise <= min(max_flare_rise, 1.8)`. Capping double-flare rise enforces physical fast-to-moderate flare parity so a second flare cannot turn backwards to mimic a slow-rise/cliff-drop caustic exit.
3. **Paczyński envelope + caustic substructure (`AnomalousLens`):** competes two sub-models in BIC and picks the better one:
   * **Single localized bump/dip (`k = 5 + n_bands`):** `PSPL + Gaussian`, with signed perturbation allowed only when the total flux stays above baseline and `w1 <= 0.25 * t_E`; requires the Paczyński host to carry at least `6%` of total excess.
   * **Double-horn fold caustic + U-trough (`k = 7 + 3 * n_bands`):** strictly non-negative linear combination of Paczyński wings, an **entry fold horn** (steep Gaussian outer edge + `(1 + (t - t1)/w1)^(-1/2)` inner decay cut off past `t2`), an **exit fold horn** (`(1 + (t2 - t)/w2)^(-1/2)` inner rise + steep Gaussian outer cliff), and an interior sigmoid U-trough. Notice the opposite parity on the second peak relative to a double stellar flare, with zero extra parameters; requires the Paczyński host to carry at least `2.5%` of total peak excess.

### Checks on a binary lens

A better fit than the others is not enough. On real Gaia stars most false alarms were a few odd points on a faint star. So `anomalous_lens` also needs:

* at least `8` points that the brightening lifts clearly (`min_clear_points`), and an event no longer than half the light curve; otherwise `unclear`;
* a good fit: a misfit of at most 3, or at most 10% of the improvement left over (`max_left_over`); otherwise `other_anomaly`.

### Color

A lens brightens all colors by the same factor. `--color-bands` fits the same shape to other bands and writes `color`:

| `color` | Meaning |
| --- | --- |
| `agrees` | At least one other band clearly brightens with it, by half to twice the factor, and none disagrees |
| `differs` | They do not, or by another factor. Mostly false, but 8 to 18% of faint real lenses end up here because of light from neighbors |
| `unknown` | The other bands are too noisy to tell |

For Gaia, start with `agrees`. The comparison needs the star's own light in the flux, so difference images always give `unknown`.

### Verdicts

| Verdict | Meaning |
| --- | --- |
| `single_lens` | One lens explains the brightening |
| `anomalous_lens` | A binary lens beats one lens by 25 or more in BIC and beats one or two flares by 10 or more, and passes the checks above |
| `flare`, `multi_flare` | One or two flares win by 10 or more in BIC |
| `variable` | The star also varies outside the event |
| `other_anomaly` | A real-looking brightening that no model fits |
| `unclear` | Models too close, too few clear points, or the event runs past the data |
| `nothing` | Chi-squared improvement below 100, or fewer than 5 points in the event |

---

## 3. Validation

Limits were first chosen on seed 7; seed 99 was not used for choosing any. The checks on points and fit quality were then chosen on four real Gaia files and tested on four others. **The real MOA-II and TESS light curves were used to tune the flare limits, so their rates are not independent.**

### Level 1: arithmetic

`python/anomalous_lens_sim.py` solves the exact binary-lens equation (Witt's fifth-degree polynomial) and shoots rays back for sources of finite size.

| Check | Error | Limit |
| --- | ---: | ---: |
| Residual of the lens equation, 5 geometries | `2.0e-14` to `9.9e-14` | `1.0e-10` |
| Very light second body against the exact single lens | `5.5e-09` | `1.0e-07` |
| The same for a source of finite size, uniform / limb-darkened | `5.0e-03` / `3.2e-03` | `5.0e-03` |
| `lens_magnification(u=0, rho=0.15, gamma=0.36)` is finite | `1.6e-13` | `1.0e-08` |

The last one was a bug: `lens::magnification` gave NaN for a limb-darkened source exactly behind the lens. Fixed in `lens.rs`.

### Level 2: made-up light curves

Percent of 100 per class at Roman's cadence (every 12.1 minutes, 70 days) and 80 per class at Gaia's (about 100 points in 5.5 years, events of 35 to 160 days). "Any lens" is `single_lens` or `anomalous_lens`. The multi-spike shape is invented, to see what happens to a lens more complex than the models.

| Class | `anomalous_lens`, seed 7 | Any lens, seed 7 | `anomalous_lens`, seed 99 | Any lens, seed 99 |
| --- | ---: | ---: | ---: | ---: |
| Roman, one lens | 0 | 100 | 0 | 99 |
| Roman, two stars | 81 | 86 | 84 | 88 |
| Roman, star and planet | 68 | 93 | 80 | 93 |
| Roman, multi-spike | 60 | 94 | 70 | 97 |
| Roman, flare | 0 | 0 | 0 | 0 |
| Roman, several flares | 8 | 8 | 4 | 4 |
| Roman, periodic star or noise | 0 | 0 | 0 | 0 |
| Gaia, one lens | 0 | 67.5 | 0 | 67.5 |
| Gaia, binary lens | 41.2 | 71.2 | 43.8 | 63.8 |
| Gaia, outburst or noise | 0 | 0 | 0 | 0 |

### Level 3: known real stars

332 light curves of MOA-II, with the types given by its authors, and 298 TESS flares of nine active stars.

| Real class | Stars | `single_lens` | `anomalous_lens` | Any lens |
| --- | ---: | ---: | ---: | ---: |
| MOA binary lens (`cb`) | 72 | 2.8% | 68.1% | **70.8%** |
| MOA single lens (`c`) | 120 | 82.5% | 5.8% | 88.3% |
| MOA variable (`v`) | 80 | 1.2% | 1.2% | 2.5% |
| MOA nova or flare (`n`) | 60 | 3.3% | 13.3% | **16.7%** |
| TESS flares, every 12 min | 298 | 0.7% | 1.0% | 1.7% |
| TESS flares, every 2 min | 298 | 0.3% | 6.7% | 7.0% |

### Level 4: real Gaia stars

**False alarms.** Eight DR4 files, all stars, `--bands G --color-bands BP,RP`. Almost everything found here should be false.

| Files | Stars | `anomalous_lens` | of these `agrees` / `differs` / `unknown` |
| --- | ---: | ---: | --- |
| 4 used to choose the checks | 320,971 | 26 (183 before the checks, 21 of them "mass drop") | **0** / 7 / 19 |
| 4 others | 352,822 | 45 | **0** / 12 / 33 |

Without the color that would be roughly 200,000 over all of Gaia, far more than the real ones. With `agrees` it was 0 in 674,000 stars. That only says fewer than about 1 in 220,000 (95%), so up to some 8,000 in 1.8 billion stars are still possible.

**Losses.** Binary lenses of 35 to 160 days added to 600 real Gaia stars, in all three bands:

| G | `anomalous_lens` | Any lens | Single-lens fit alone | Light curve saved by `survey` |
| --- | ---: | ---: | ---: | ---: |
| 13 to 16 | 74% | 87% | 21% | 32% |
| 16 to 18 | 64% | 81% | 22% | 31% |
| 18 to 19.5 | 45% | 83% | 43% | 13% |
| 19.5 to 20.7 | 30% | 67% | 41% | 9% |

Of the 320 found as `anomalous_lens`, 290 have `color` `agrees`.

**The last column is the main limit for Gaia.** `survey` saves light curves only of stars with a short event that passes its filter, and long lensing events mostly do not. A search of the saved curves therefore misses 70 to 90% of them before it starts. A full Gaia search would have to read all files again.

---

## 4. Known limits

`anomalous_lens` is a shape that passes, not a confirmed lens.

* **Novae are the main false alarm:** 17% of MOA-II's pass. Check the color, older data (ZTF, OGLE, VSX) and the images.
* **Single stars only.** Nothing here notices neighbors that brighten together (camera or sky) or an asteroid that passes over a star.
* **The model is a quick stand-in.** Refit every candidate with an exact binary-lens solver, such as `python/anomalous_lens_sim.py` or VBMicrolensing, to get masses and separations.
* **Speed:** about 2 to 15 ms per Gaia star and 20 to 220 ms per Roman season, on a shared 4-core machine.
* **Not yet run on real Roman light curves.** Roman's bulge survey looks where such lenses are common and measures every 12.1 minutes.

### After the Gaia run

1. Keep this separate from `survey`: the run must finish with the settings it started with.
2. Try it on Roman's public bulge light curves from `diffphot` and measure the false alarms there, before any list of candidates.
3. Then run it on Gaia's saved light curves, knowing what those miss.

---

## 5. Output columns and usage

`gaiaphot anomalous-microlens` reads either DR4 epoch Parquet (`source_id`, `<band>_obs_time`, `<band>_flux`, `<band>_flux_error`) or the common `measurements` table ([photometry-format.md](photometry-format.md)) and writes Parquet or CSV with:

* `source_id`, `verdict`, `base_verdict`, `quiet_outside`
* Baseline single-lens parameters: `t0`, `te`, `u0`, `rho`, `noise`, `misfit`, `elsewhere`
* BIC scores: `lens_bic`, `flare_bic`, `caustic_bic`, `anomaly_preference` (`flare_bic - caustic_bic`), `anomaly_gain` (`lens_bic - caustic_bic`)
* Best binary lens: `caustic_t1`, `caustic_w1`, `caustic_t2`, `caustic_double_horn`, `caustic_te` (days), `caustic_points` (clearly lifted points), `caustic_misfit`
* `color`: `agrees`, `differs` or `unknown`

### On Gaia's saved light curves, after the run

```sh
mkdir -p data/gaia-anom
for f in /mnt/gaia/run/store/measurements/*.parquet; do
  gaiaphot anomalous-microlens "$f" --bands G --color-bands BP,RP --only-events --out "data/gaia-anom/$(basename "$f")"
done
```

Keep `verdict = 'anomalous_lens' AND color = 'agrees'`, then check `vet_status` in `store/events/` and the published lists (Gaia DR4 microlensing, OGLE, ZTF, VSX).

### Repeat the validation

```sh
./setup-python && . .venv/bin/activate
python python/anomalous_lens_sim.py --verify                       # Level 1 arithmetic checks (~2 s)
python python/anomalous_lens_validate.py --fast                    # Fast Level 1-2 CI smoke check (~30 s)
python python/anomalous_lens_validate.py --seed 7 --gaia --real    # Full, with real MOA-II and TESS stars in data/
python python/anomalous_lens_validate.py --seed 99 --gaia          # Independent blind holdout seed
```
