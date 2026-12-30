# Roman Program 1018 One-Time Brightening Search & Middle-Visit Direct-Image Audit (`wfi06` + `wfi08`)

**Research report · 2026-12-30 · Roman WFI LMC Bar (CAR 166 · Detectors `wfi06` & `wfi08`)**

This report presents a dedicated **one-time brightening (free-floating-planet microlensing & stellar flare) search** and **empirical false-positive benchmark** across Roman Program 1018 detectors **`wfi06`** and **`wfi08`**, built from `main` commit `0eec575` (including PR #55's missed-dither `diffphot` fix `4c015c7` and PR #52's pixel-phase fix). Rather than focusing only on repeating stars, we target short, non-repeating brightenings across both the **21.11 h Nov 29–30 visit** (`r0101802001001`) and the **6.85 h Nov 17 middle visit** (`r0101801003001`), calibrate `diffphot`'s 3–5 h median-reference self-subtraction on real images, measure Nov 17 candidates **directly on calibrated L2 ASDF images**, enforce strict prior-art ordering starting with Skydex's 16,978-star short-period table, and harvest a bonus catalog of two-visit phase-confirmed faint eclipsing binaries.

> **Status discipline ([science.md](science.md)):** Every candidate reported here is a photometric **candidate**, not a confirmed free-floating planet, flare, or eclipsing binary. Across **`15,373,786` star-hours (`1,753.8` star-years)** of monitored exposure (`301,214` stars on `wfi06` and `290,079` on `wfi08` over `21.11 h` on Nov 29–30; `205,709` on `wfi06` and `216,355` on `wfi08` over `6.85 h` on Nov 17), we find **zero (`N = 0`) genuine high-amplitude (`ΔF/F > 20%`, `t_E = 0.25–8 h`) free-floating-planet microlensing candidates**, yielding calibrated 95% Poisson rate upper limits of **`Γ_95 < 2.11–4.98 × 10⁻³` events star⁻¹ yr⁻¹**. At low amplitude (`+1.5%–6.6%` window-mean excess, peak up to `+6.5%`), visual direct-image cutout vetting and full prior-art auditing leave **22 truly unlisted localized brightening candidates** (**5** Tier 1 two-visit-quiet, **14** Tier 2 sharp Nov 29–30, **3** Tier 2 Nov 17 direct-image) alongside **3/3 blindly recovered Skydex `slow-events.csv` positive controls** ([findings/roman_lmc_wfi06_wfi08_brightenings.csv](../findings/roman_lmc_wfi06_wfi08_brightenings.csv)). As a bonus periodic harvest, **68 truly unlisted, deduplicated two-visit phase-confirmed faint eclipsing binary candidates** (`37` on `wfi06`, `31` on `wfi08`; `r_nov17 = 0.811–0.977`, `F146 = 21.74–24.94` AB) are recorded in [findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv](../findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv).

## Executive Summary

| Quantity | `wfi06` | `wfi08` | Combined / Notes |
| --- | ---: | ---: | --- |
| Nov 29–30 `diffphot` stars (`r0101802001001`, 162 exp, `21.11 h`) | 321,509 (`301,214` searched) | 305,922 (`290,079` searched) | **591,293** stars searched (`≥45` clean epochs); PR #55 `diffphot` |
| Nov 29–30 `diffphot` saved events / unassoc. transients | 1,315 / 23 (`0` multi-dither pos.) | 1,156 / 22 (`0` multi-dither pos.) | `2,471` events; `0` multi-dither unassociated positive transients |
| Nov 29–30 brightening scan (`raw` / `clean` pos vs `neg`; `scrambled`) | 667 / 355 vs 890 / 835 (`1`) | 571 / 273 vs 788 / 725 (`5`) | `gaiaphot.single_events(threshold=6.5, max_width=50)` + inverted/scrambled controls |
| Nov 17 direct L2 scan (`r0101801003001`, 108 exp, `6.85 h`) | 401,509 cat (`205,709` searched) | 385,922 cat (`216,355` searched) | **422,064** stars searched (`≥40` clean epochs); degree-5 GWCS (`0.0010–0.0034 px`) |
| Nov 17 direct scan (`raw` / `clean` pos vs `neg`; `scrambled`) | 313 / 281 vs 391 / 390 (`21`) | 372 / 331 vs 477 / 473 (`24`) | `100%` flux retention (zero median-ref self-subtraction) |
| Total monitored exposure | 7,767,927 star-h | 7,605,859 star-h | **`15,373,786` star-hours (`1,753.8` star-years)** |
| High-amplitude short FFP candidates (`ΔF/F > 20%`, `0.25–8 h`) | **0** | **0** | **`N = 0`**; `Γ_95 < 2.11–4.98 × 10⁻³` events star⁻¹ yr⁻¹ (`7,200` Paczyński inj.) |
| Visually-vetted unlisted low-amplitude brightenings | **10** (`2` T1, `6` T2-Nov29, `2` T2-Nov17) | **12** (`3` T1, `8` T2-Nov29, `1` T2-Nov17) | **22** unlisted + **3/3** Skydex `slow-events.csv` positive controls (`5` unvetted excluded) |
| IMCCE SkyBoT Solar System check (`r = 0.6°`, both visits) | 0 | 0 | `nrows="0"` on Nov 17 (`JD 2461362.32`) and Nov 30 (`JD 2461374.92`) |
| Bonus unlisted two-visit phase-confirmed faint EBs | **37** | **31** | **68** clean deduplicated unlisted EBs (`r = 0.811–0.977`, `F146 = 21.74–24.94`) |

---

## 1. Middle-Visit (`r0101801003001`, `6.85 h`) Double-Check & Empirical Attenuation

Two critical effects govern the 6.85 h Nov 17 middle visit (`r0101801003001`), and both must be handled explicitly before trusting any 3–5 h brightening search there:

### 1.1 Smooth `0.233°` commissioning roll defeats fixed-frame `diffphot build-ref`
During `r0101801003001` (`108` exposures at `--every 2` over `6.851 h`), Roman rolled smoothly by **`0.233°`**, shifting stars near the detector corners by **`8–11 px`**. Because `diffphot build-ref` enforces a rigid alignment spread cut (`a.spread <= 0.1 px`), it rejects `107 / 108` exposures (`Error: only 1 images line up`) on the middle visit.

To measure every star on Nov 17 without losing frames or introducing template-subtraction bias, we built a **degree-5 GWCS direct L2 forced-aperture scanner** that fits per-exposure sky-to-pixel polynomial mappings directly from each calibrated L2 ASDF's GWCS solution (maximum polynomial residual **`0.00096 px`** on `wfi06`, **`0.00337 px`** on `wfi08`), evaluates dual apertures (`r = 1.5` and `2.0 px`, local sky annulus `5–8 px`) on a combined catalog of all Nov 29 stars plus `80,000` extra Nov 17-only strip stars per SCA, and applies robust per-exposure zero-point calibration. Because fluxes are measured directly against calibrated science pixels rather than a visit-median reference image, **flux retention is `100.0%`** regardless of event duration.

### 1.2 Empirical real-image `diffphot --inject` attenuation on a `6.96 h` visit
To quantify exactly how much of a `3–5 h` brightening `diffphot` loses to median-reference self-subtraction on a ~7 h visit, we ran an end-to-end real-image injection calibration (`diffphot build-ref --inject` followed by `diffphot subtract --inject`) on **`54` real fixed-roll `wfi06` exposures** spanning **`6.963 h`**. We injected **`30` real Gaussian PSFs** (`+100%` of `ref_flux`, 6 stars each at top-hat durations `1, 2, 3, 4, 5 h`) directly into the science pixels and measured (a) the fraction absorbed into the median reference image (`med_ref_absorbed`), (b) the positive excess retained above the reference (`med_above_ref_retained`), and (c) the full in-event minus out-of-event step (`med_step_retained`). In parallel, we measured median-reference peak retention for **`3,360` smooth Paczyński microlensing bells** injected onto our Nov 17 light curves (`t_E = 0.25–5.0 h`):

| Duration / `t_E` | Fraction of `6.96 h` visit | Real-image `--inject` absorbed into median ref | Real-image `--inject` positive excess above ref | Real-image `--inject` full step (in − out) | Smooth Paczyński bell peak retained (med-ref) | Direct L2 forced aperture retained |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `1.0 h` | `14.4%` | `-0.1%` | `99.7%` | `99.6%` | `96.3%` | **`100.0%`** |
| `2.0 h` | `28.7%` | `-0.4%` | `99.4%` | `99.5%` | `79.5%` | **`100.0%`** |
| `3.0 h` | `43.1%` | **`+8.7%`** | **`86.1%`** | `99.0%` | **`59.6%`** | **`100.0%`** |
| `4.0 h` | `57.4%` | **`+76.4%`** | **`25.3%`** | `98.1%` | **`46.4%`** | **`100.0%`** |
| `5.0 h` | `71.8%` | **`+99.7%`** | **`0.4%`** | `99.6%` | **`35.3%`** | **`100.0%`** |

Key takeaway: once a flat-topped brightening exceeds half the visit duration (`> 3.5 h` in a `6.96 h` visit), the per-pixel median stack **absorbs `76%–100%` of the event into the reference image**, driving the positive excess above the reference down to `25%` at `4 h` and **`0.4%` at `5 h`** (turning the brightening into negative edge dips during the quiet baseline). Even for sharply peaked Paczyński bells, median subtraction suppresses peak amplitude to **`59.6%` (`3 h`), `46.4%` (`4 h`), and `35.3%` (`5 h`)**. Direct L2 photometry eliminates this loss completely.

![Empirical 6.96 h real-image diffphot attenuation, 7,200-injection Paczyński FFP completeness, and calibrated LMC 95% rate upper limits](assets/roman_wfi06_wfi08_attenuation_and_completeness.png)

---

## 2. Synthetic FFP Injection-Recovery & Calibrated LMC Rate Upper Limits

We injected **`7,200` synthetic Paczyński point-lens microlensing events** (`3,840` across `wfi06` + `wfi08` on Nov 29–30 spanning `t_E = 0.25–8.0 h`, and `3,360` across `wfi06` + `wfi08` on Nov 17 direct L2 spanning `t_E = 0.25–5.0 h`, drawn over real quiet field-star light curves with uniform impact parameter `u_0 ∈ [0.05, 0.8]` and random peak time inside each visit) and passed them through the exact `gaiaphot.single_events(threshold=6.5, max_width=50)` + multi-dither + `gaiaphot.microlens` classification chain ([microlensing.md](microlensing.md)):

| Einstein timescale `t_E` | Nov 29–30 `diffphot` completeness (`ε_nov29`) | Nov 29–30 classified `'lens'` | Nov 17 direct L2 completeness (`ε_nov17`) | Effective exposure `E_eff` (star-yr) | 95% Poisson UL `Γ_95` (`events star⁻¹ yr⁻¹`) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| `0.25 h` | `34.7%` (`31.9%` / `37.5%`) | `15.6%` | `32.7%` (`32.1%` / `33.3%`) | `601.1` | **`< 4.98 × 10⁻³`** |
| `0.50 h` | `39.4%` (`37.8%` / `40.9%`) | `30.6%` | `36.5%` (`35.0%` / `37.9%`) | `680.6` | **`< 4.40 × 10⁻³`** |
| `1.00 h` | `37.0%` (`37.5%` / `36.6%`) | `33.9%` | `69.4%` (`68.3%` / `70.4%`) | `756.4` | **`< 3.96 × 10⁻³`** |
| `2.00 h` | `45.2%` (`46.3%` / `44.1%`) | `43.6%` | `96.9%` (`96.7%` / `97.1%`) | `962.9` | **`< 3.11 × 10⁻³`** |
| `4.00 h` | `73.9%` (`74.1%` / `73.8%`) | `68.9%` | `92.3%` (`95.0%` / `89.6%`) | `1,356.6` | **`< 2.21 × 10⁻³`** |
| `8.00 h` | `99.7%` (`99.7%` / `99.7%`) | `73.0%` | — (`> 6.85 h` visit) | `1,419.5` | **`< 2.11 × 10⁻³`** |

*(Individual `wfi06` / `wfi08` recovery fractions are shown in parentheses.)*

Two operational lessons emerge from the injection benchmark:
1. **Cadence dominates short-`t_E` sensitivity:** Because Nov 29–30 was sampled at `--every 4` (`~7.8 min` cadence) whereas Nov 17 was sampled at `--every 2` (`~3.8 min` cadence), Nov 17 direct L2 photometry achieves **`69.4%`** completeness at `t_E = 1.0 h` and **`96.9%`** at `t_E = 2.0 h`, compared to `37.0%` and `45.2%` on Nov 29–30 (`--every 4`) where shorter events span fewer clean dithered samples.
2. **Negligible lens-to-flare misclassification:** Across all `3,840` Nov 29–30 synthetic microlensing events (`median_ref_attenuated`), `gaiaphot.microlens` misclassified **`0 / 3,840 (0.00%)`** as `'flare'` (`1 / 3,840 = 0.03%` in `direct_amp`), confirming that genuine symmetric Paczyński brightenings are not being lost to the flare classifier.
3. **Physical expectation:** In the LMC bar, expected Galactic-halo + LMC-self-lensing FFP optical depths predict `≪ 1` event in `~1,400` effective star-years. Our `N = 0` null result is consistent with astrophysical expectations and sets a calibrated, empirical baseline ahead of Roman's Galactic Bulge Time-Domain Survey.

---

## 3. Empirical Field Guide: Seven Roman Brightening False-Positive Modes

Every single high-SNR raw brightening candidate in `wfi06` and `wfi08` fell into one of **seven concrete instrumental or astrophysical false-positive modes**, all documented below and illustrated in the forensic gallery so future Roman transient pipelines can screen them automatically:

![Empirical field guide to six real Roman brightening false-positive modes caught in WFI06 and WFI08](assets/roman_wfi06_wfi08_artifact_gallery.png)

1. **Median-reference self-subtraction (`3–5 h` on `6.9 h` visits):** Proven empirically via `--inject` (`76.4%` absorbed at `4 h`, `99.7%` at `5 h`; Section 1.2). *Mitigation:* Use direct L2 forced-aperture photometry (or an out-of-visit reference) for any visit shorter than `~3×` the target event duration.
2. **Smooth commissioning roll (`0.233°` on Nov 17):** Breaks rigid shift-only reference stacking (`107/108` frames dropped). *Mitigation:* Per-exposure GWCS polynomial coordinate tracking (`< 0.004 px` residual).
3. **Block-switched pointing + single-dither-position (`ep % 3 == 1`) artifacts (Panel 1):** Nov 29–30 splits into three pointing blocks (`A1` `0–7 h`, `B` `7–14.5 h` shifted by `~2.5 px`, `A2` `14.5–21.1 h`). Stars like `wfi06 160168502072535` (`F146 = 24.6`) and `159813262072016` jump by `+50%–80%` strictly on dither phase `ep % 3 == 1` during Block B while the other two dithers stay flat. *Mitigation:* Require `≥ 2` distinct dither positions independently `≥ 2σ` positive and `dither_balance >= 0.35`.
4. **Neighbor / sky bleed invisible to single-aperture difference flux (Panel 2):** `wfi06 159476742066740` (`F146 = 23.87`) produced an apparent `1.83 h`, `+12.5%` brightening in `diffphot` (`r = 2.0 px` direct `SNR = 3.4`), yet its inner core `r = 1.5 px` showed **`direct_snr15 = 0.50`** and aperture concentration **`ev_conc_15_20 = 0.13`** (expected `~0.75–1.0` for an on-source point spread function). *Mitigation:* Require dual-aperture agreement (`direct_snr15 >= 5`, `ev_conc_15_20 >= 0.65`) and centered sub-pixel difference stamps (`diff_rad_px <= 0.5 px`).
5. **Global ZP/jitter glitches & coincident bright-star PSF excursions (Panel 3):** A 4-frame global excursion at `t = 4.05–4.25 h` on Nov 17 triggered simultaneous false pulses across both `wfi06` and `wfi08`. On Nov 29–30 (`wfi08`), two bright stars on opposite detector edges—`160913242074893` (`x = 856`, `F146 = 19.2`) and `160937822082203` (`x = 3244`, `F146 = 19.4`)—peaked synchronously to the exact frame at `t = 1.58`, `2.36`, and `2.49 h`. *Mitigation:* Cross-star peak-time coincidence clustering across each detector and across SCAs.
6. **Static detector-frame persistence / hot patch under telescope roll (Panel 4 — textbook FFP mimic!):** During the `0.233°` Nov 17 roll on `wfi08`, star **`161101642082026`** exhibited a striking **20-minute `+9.5%` "flare"** with a brief pre-dip at `t = 1.8 h` right as its sky position crossed detector pixel **`(3678.5, 3815.4)`**. Two hours later at `t = 3.8 h`, a completely unrelated star **`161104242082014`** drifted over the **exact same detector coordinate `(3678.7, 3815.7)`** and reproduced the identical `+9.5%` spike! *Mitigation:* Mandatory detector-coordinate `(x_det, y_det)` recurrence check whenever telescope roll or drift moves stars across pixels.
7. **Rolling intra-visit & `12°`-rotated inter-visit diffraction spikes (Panels 5 & 6):** On Nov 17, rotating diffraction spikes from bright off-frame/nearby stars swept across faint targets (`wfi08 9000000025880`, `9000000072427`), producing coherent multi-hour bumps with unmistakable diagonal positive/negative stripes in direct difference cutouts. Between Nov 17 and Nov 29–30, the **`12°` spacecraft roll difference** rotated diffraction spikes onto or off faint stars, explaining **all 10 of our strongest isolated inter-visit brightening candidates** (e.g., `wfi06 159716102067176`, apparent `-0.53 mag` excess). *Mitigation:* Sub-pixel aligned `21×21` direct-image difference cutout inspection + diffraction-spike orientation masking.

---

## 4. Visually-Vetted Localized Low-Amplitude Brightening Candidates & Positive Controls

After applying multi-dither balance, dual-aperture direct L2 photometry (`r = 1.5` & `2.0 px`), detector hot-pixel checks, peak-time coincidence filtering, periodic variable rejection (e.g., `161034722077937`, `161261262070798`), visual inspection of **19 contact sheets** (`21×21` science + sub-pixel aligned difference stamps), and the complete 25-source prior-art audit (Section 5), we retain **25 rows** in [findings/roman_lmc_wfi06_wfi08_brightenings.csv](../findings/roman_lmc_wfi06_wfi08_brightenings.csv):

- **3 / 3 blindly recovered Skydex `slow-events.csv` positive controls** (`wfi06`: `159470762067451`, `159930062066634`, `159748442071573`), validating end-to-end sensitivity to real `+2.4%–6.1%` localized slow brightenings and adding independent **Nov 17 quietness confirmation** for the two overlapping stars (`χ²_ν = 0.86` and `1.52`).
- **5 Tier 1 two-visit-quiet truly unlisted candidates:** Localized `+2.3%–4.2%` brightenings (`3.8–6.4 h`) on a dead-centered PSF (`diff_rad_px = 0.13–0.32 px`) that are **independently verified quiet (`χ²_ν = 0.41–1.07`) on the other visit** (`12.6 d` away):
  - `wfi06` Nov 29–30 (quiet Nov 17): `159652942071039` (`+3.0%`, `6.4 h`, `χ²_ν = 0.58`), `159755062068362` (`+3.5%`, `6.4 h`, `χ²_ν = 0.76`).
  - `wfi08` Nov 29–30 (quiet Nov 17): `160961022076514` (`+3.7%`, `6.3 h`, `χ²_ν = 0.41`), `160872482080587` (`+2.3%`, `5.5 h`, `χ²_ν = 0.57`).
  - `wfi08` Nov 17 direct L2 (quiet Nov 29–30): `161108982081977` (`+4.2%`, `3.8 h`, `χ²_ν = 1.07`).
- **14 Tier 2 sharp single-visit Nov 29–30 truly unlisted candidates** (`6` on `wfi06`, `8` on `wfi08`; lying in the `~22%` non-overlapping strip on Nov 17): led by fast-rise/exponential-decay flare-like candidate **`159996082065395`** (`wfi06`, `F146 = 22.29`, peak `+6.5%` over `~3.5 h` on a `15 h` flat baseline), symmetric `4.0 h` bump **`161161462081803`** (`wfi08`, `F146 = 22.28`, peak `+6.0%`, `SNR15 = 15.0`, `r = 0.25 px`), **`159968602073416`** (`wfi06`, `r = 0.09 px`), **`161334962080653`** (`wfi08`, `r = 0.24 px`), **`161210482078203`** (`wfi08`, `3.8 h`), and **`161275622077338`** (`wfi08`, `2.8 h`, `r = 0.05 px`).
- **3 Tier 2 direct-image Nov 17 truly unlisted candidates** (`9000000039470` `4.4 h +5.2%` and `9000000046280` `1.9 h +6.6%` on `wfi06`; `9000000015189` `3.3 h +2.7%` on `wfi08`): notably, `9000000039470` (`4.4 h`) falls squarely in the middle-visit `3–5 h` attenuation zone where `diffphot` would suppress half or more of its signal.
- *Excluded `unvetted` overlaps:* Five additional visually-vetted low-amplitude brightenings—all three broad `10–15 h` smooth variables (`160157022072308`, `160037322066672`, `161155642072324`) and two Nov 17 strip stars (`9000000032708`, `9000000005036`)—matched positions in `vishnu597` and/or full in-memory `scope-ml/roman` (`0.001"–0.078"`) and were conservatively removed from the unlisted table.

![Top six visually-vetted unlisted localized brightening candidates across WFI06 and WFI08 compared with recovered Skydex slow-events.csv positive control #1](assets/roman_wfi06_wfi08_top_brightenings.png)

### Complete 25-row visually-vetted brightening & positive-control table

| `source_id` | SCA | Visit | Tier | RA, Dec (deg) | `F146` | Dur (h) | Direct amp | `SNR15` / `conc` | `diff r` (px) | Other visit (`χ²_ν`) | Status |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `159652942071039` | `wfi06` | `nov29` | `tier1_two_visit_quiet` | `79.826477, -69.289610` | 22.21 | 6.43 | `+2.99%` | 13.8 / 0.85 | 0.13 | `QUIET_NOV17` (`0.58`) | `unlisted` |
| `159755062068362` | `wfi06` | `nov29` | `tier1_two_visit_quiet` | `79.877531, -69.316380` | 22.40 | 6.45 | `+3.51%` | 13.4 / 0.88 | 0.14 | `QUIET_NOV17` (`0.76`) | `unlisted` |
| `160961022076514` | `wfi08` | `nov29` | `tier1_two_visit_quiet` | `80.480517, -69.234855` | 22.23 | 6.29 | `+3.67%` | 15.6 / 0.85 | 0.32 | `QUIET_NOV17` (`0.41`) | `unlisted` |
| `160872482080587` | `wfi08` | `nov29` | `tier1_two_visit_quiet` | `80.436247, -69.194123` | 22.67 | 5.51 | `+2.27%` | 6.4 / 0.74 | 0.32 | `QUIET_NOV17` (`0.57`) | `unlisted` |
| `161108982081977` | `wfi08` | `nov17_dir` | `tier1_two_visit_quiet` | `80.554492, -69.180222` | 22.93 | 3.78 | `+4.20%` | 17.3 / 0.81 | 0.14 | `QUIET_NOV29` (`1.07`) | `unlisted` |
| `159996082065395` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `79.998041, -69.346044` | 22.29 | 6.06 | `+2.39%` (`+6.5%` pk) | 8.3 / 0.90 | 0.33 | `no_overlap` | `unlisted` |
| `159968602073416` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `79.984305, -69.265831` | 22.41 | 4.86 | `+3.06%` | 12.1 / 0.81 | 0.09 | `no_overlap` | `unlisted` |
| `159656422076717` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `79.828215, -69.232821` | 21.64 | 6.43 | `+2.10%` | 14.2 / 0.72 | 0.10 | `no_overlap` | `unlisted` |
| `159611962072251` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `79.805985, -69.277486` | 22.14 | 5.90 | `+1.98%` | 10.8 / 1.02 | 0.07 | `no_overlap` | `unlisted` |
| `160012242066887` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `80.006125, -69.331125` | 21.49 | 6.43 | `+1.74%` | 13.2 / 0.86 | 0.14 | `no_overlap` | `unlisted` |
| `160226342072886` | `wfi06` | `nov29` | `tier2_single_visit_sharp` | `80.113178, -69.271139` | 22.10 | 6.43 | `+1.89%` | 9.6 / 0.86 | 0.39 | `no_overlap` | `unlisted` |
| `161161462081803` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.580732, -69.181961` | 22.28 | 5.01 | `+4.09%` (`+6.0%` pk) | 15.0 / 0.80 | 0.25 | `no_overlap` | `unlisted` |
| `161334962080653` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.667488, -69.193470` | 22.19 | 6.30 | `+2.43%` | 12.9 / 0.75 | 0.24 | `no_overlap` | `unlisted` |
| `161210482078203` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.605241, -69.217963` | 22.46 | 3.81 | `+3.11%` | 9.2 / 0.78 | 0.33 | `no_overlap` | `unlisted` |
| `161397922074321` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.698969, -69.256786` | 22.23 | 6.42 | `+3.29%` | 15.6 / 0.76 | 0.49 | `no_overlap` | `unlisted` |
| `161292502080253` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.646259, -69.197461` | 22.22 | 6.45 | `+2.14%` | 12.5 / 0.82 | 0.29 | `no_overlap` | `unlisted` |
| `161411562075328` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.705782, -69.246714` | 21.97 | 6.43 | `+1.87%` | 10.1 / 0.72 | 0.12 | `no_overlap` | `unlisted` |
| `161239742082323` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.619874, -69.176769` | 21.41 | 5.01 | `+1.50%` | 9.6 / 0.86 | 0.46 | `no_overlap` | `unlisted` |
| `161275622077338` | `wfi08` | `nov29` | `tier2_single_visit_sharp` | `80.637819, -69.226616` | 22.04 | 2.76 | `+2.87%` | 6.1 / 0.74 | 0.05 | `no_overlap` | `unlisted` |
| `9000000039470` | `wfi06` | `nov17_dir` | `tier2_nov17_direct` | `79.971557, -69.392109` | 22.54 | 4.36 | `+5.16%` | 19.9 / 1.04 | 0.25 | `no_overlap_same_sca` | `unlisted` |
| `9000000046280` | `wfi06` | `nov17_dir` | `tier2_nov17_direct` | `79.895259, -69.365343` | 22.50 | 1.93 | `+6.57%` | 6.5 / 0.76 | 0.05 | `no_overlap_same_sca` | `unlisted` |
| `9000000015189` | `wfi08` | `nov17_dir` | `tier2_nov17_direct` | `80.454345, -69.286068` | 21.79 | 3.33 | `+2.71%` | 14.1 / 0.90 | 0.42 | `no_overlap_same_sca` | `unlisted` |
| `159470762067451` | `wfi06` | `nov29` | `control_skydex_slow_event` | `79.735380, -69.325487` | 22.49 | 6.42 | `+6.15%` | 21.2 / 0.80 | 0.23 | `QUIET_NOV17` (`0.86`) | `skydex_bright:slow-events.csv` |
| `159930062066634` | `wfi06` | `nov29` | `control_skydex_slow_event` | `79.965038, -69.333658` | 22.29 | 5.92 | `+2.38%` | 8.8 / 1.01 | 0.11 | `QUIET_NOV17` (`1.52`) | `skydex_bright:slow-events.csv` |
| `159748442071573` | `wfi06` | `nov29` | `control_skydex_slow_event` | `79.874227, -69.284263` | 21.92 | 3.16 | `+2.41%` | 9.3 / 0.87 | 0.19 | `no_overlap` | `skydex_bright:slow-events.csv` |

*Honest physical caveat:* All 22 unlisted candidates are low-amplitude (`+1.5%–6.6%`) events, consistent with stellar flares, magnetic/rotational spot brightenings, pulsational beats, or low-magnification/heavily blended lensing. In particular, the 17 single-visit candidates cannot yet distinguish a true one-time event from a slow (`P ≳ 1 d`) periodic variable without checking a second visit (e.g., Program 1006 or adjacent SCAs on Nov 17).

---

## 5. Strict Prior-Art Audit Order (Skydex 16,978 First)

Every surviving brightening candidate and bonus eclipsing binary was audited on **30 December 2026 UTC** in strict priority order—comparing **first** against Skydex's `roman-lmc-short-period-variable-candidates`, **second** against Skydex's brightening searches, **third** against all remaining live Skydex LMC entries (including commits through `64b952fbb`), **fourth** against classical/space variable catalogs and live ESA Gaia DR4 TAP, and **fifth** against Zenodo and unvetted ML lists (`vishnu597` and in-memory positional-only `scope-ml/roman`, with zero `scope-ml` rows or labels stored):

| Priority | Source | Rows checked | Radius | Hits among 22 unlisted brightenings | Hits among 68 unlisted EBs |
| :---: | --- | ---: | ---: | ---: | ---: |
| 1 | Skydex `roman-lmc-short-period-variable-candidates` (`positions_periodic`, `positions_eclipse_events`, `slow_variables`, `dips_dateA_only_unvetted`, `rejected_periodic`) | 25,591 (`17,468` periodic) | `1.5"` | **0** | **0** |
| 2 | Skydex `roman-lmc-short-brightening-event-search` (`pixel_vetting_survivors`, `survivors_D_inv`, `slow-events.csv`) + `roman-j052226-692032` + `three-lmc-events-flare-or-lens` | 2,461 | `1.5"` | **0** *(3 controls tagged separately)* | **0** |
| 3 | All other live Skydex LMC entries (through commit `64b952fbb`) | 6,881 | `1.5"` | **0** | **0** |
| 4 | OGLE-IV (`8,181`) + OGLE-III (`17,004`) + ESO VMC DR7 (`12,735`) + Gaia DR3 (`I/358/vclass`, `I/358/veb`, `I/357/tbooc`; `12,063`) | 49,983 | `1.5"` | **0** | **0** |
| 4 | Live ESA Gaia DR4 TAP (`VARIABLE` across `wfi06` + `wfi08`) | 35,134 | `0.5"` | **0** *(4 removed upstream)* | **0** *(2 removed upstream)* |
| 4 | Live IDIA VizieR (`VSX` `8,535`, `MACHO` `1,885`, `EROS-2` `9,923`, `ASAS-SN` `101`, `DECam Franco+23` `16`) + IDIA `SIMBAD` (`4,957`) + `NED TAP` (`27,990`) + `HCV` (`758`) | 54,165 | `1.5"` (`0.5"` NED) | **0** | **0** |
| 5 | Zenodo Roman LMC archives: Cao (`25146633` `45,594`, `25148215` `22`), Prashanth (`25322565`, `25406915`, `25474319`, `25661008`, `25735643`, `25736734`, `25740149`), Hernandez (`25522371` `440`) | 52,073 | `1.5"` | **0** | **0** |
| 5 | Unvetted Roman lists: `vishnu597` (`4,076`, CC0) + in-memory positional-only `scope-ml/roman` (`12,680` coords from `m_eye_labels`, `label_disagreements`, `m_keep_aperture`, `q_vetted`) | 16,756 | `1.5"` | **0** *(5 removed as `unvetted`)* | **0** *(17 removed as `unvetted`)* |
| 6 | IMCCE SkyBoT cone search (`r = 0.6°`, Nov 17 & Nov 30) | Solar System | `0.6°` | **0** (`nrows="0"`) | — |

---

## 6. Bonus Harvest: 68 Unlisted Two-Visit Phase-Confirmed Faint Eclipsing Binaries

Because our Nov 29–30 `diffphot` reductions and Nov 17 direct L2 forced-aperture scanner already measure every star on both visits (`12.6 d` baseline), we ran a bonus periodic dip harvest (`gaiaphot` two-band FFA + Nov 17 phase-lock check) across both detectors. Starting from `90` two-visit phase-confirmed candidates, our full audit removed `2` live Gaia DR4 variables, `17` `unvetted` overlaps (`vishnu597` and/or full `scope-ml/roman`), `1` internal `0.30"` aperture-wing blend (`159934162065891`, duplicate of `159934082065883`), and `2` negative-baseline background-oversubtracted ultra-faint rows (`160840622074978`, `161096202082775`), yielding **68 clean, deduplicated, truly unlisted two-visit faint eclipsing binary candidates**:

- **Breakdown:** **`37`** on `wfi06`, **`31`** on `wfi08` ([findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv](../findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv)).
- **Parameter range:** `F146 = 21.74–24.94` AB (median **`23.65` AB**), `P_best = 0.1071–0.9906 d` (`2.57–23.77 h`), two-visit Pearson phase correlation **`r_nov17 = 0.811–0.977`** (median **`0.923`**), nearest prior listed variable **`1.98"–13.70"`**.
- **Notable examples:** `wfi06 159761022069047` (`F146 = 23.12`, `P = 4.07 h`, `r = 0.977`), `wfi06 159799242070834` (`F146 = 23.18`, `P = 3.83 h`, `r = 0.976`), `wfi08 161039462081834` (`F146 = 22.59`, `P = 5.18 h`, `r = 0.973`), `wfi08 160739062075158` (`F146 = 24.11`, `P = 2.97 h`, `r = 0.966`), and ultra-faint systems **`wfi08 161090242073694`** (`F146 = 24.94`, `P = 2.57 h`, `r = 0.909`) and **`wfi08 161049742078556`** (`F146 = 24.65`, `P = 2.87 h`, `r = 0.921`).

![Eight showcase unlisted faint eclipsing binaries phase-locked across 12.6 days on WFI06 and WFI08](assets/roman_wfi06_wfi08_bonus_ebs.png)

> **Recommended follow-up before any Skydex posting:** Unlike our `wfi01` and `wfi13`/`wfi04` Skydex entries ([roman-lmc-multi-sca.md](roman-lmc-multi-sca.md)), these 68 bonus `wfi06`/`wfi08` EBs have **two-visit** confirmation (Nov 17 + Nov 29–30) and have not yet undergone third-visit Program 1006 `F146` cross-checking or individual `REF`/`DIFF` cutout inspection by eye. Both checks should be completed before publishing any subset as a Skydex entry.

---

## 7. Reproducibility & Caveats

1. **Software versions:** All reductions used `main` commit `0eec575` (containing PR #55 `diffphot` missed-dither fix `4c015c7`, PR #52 pixel-phase fix, and `gaiaphot` `single_events` / `microlens` Python bindings with `difference_flux=True/False`).
2. **Cadence stride:** Nov 29–30 was reduced at `--every 4` (`162` exposures, `~7.8 min` median spacing) and Nov 17 at `--every 2` (`108` exposures, `~3.8 min` spacing). Sub-15-minute spikes (`t_E < 0.25 h`) are therefore only partially sampled (`33%–35%` completeness at `t_E = 0.25 h`).
3. **Zero-point & magnitude convention:** `diffphot` `ref_flux` is calibrated in μJy (`F146_AB = 23.90 − 2.5 log10(ref_flux)`). Direct L2 forced-aperture fluxes are cross-matched per exposure against isolated Nov 29 catalog stars to maintain a common `F146` scale.
4. **Prior-art timestamp:** All external and Skydex comparisons reflect archive states on **30 December 2026 UTC** (`macrogrants/skydex` through commit `64b952fbb`); re-checking Skydex on the day of any future posting remains mandatory.
