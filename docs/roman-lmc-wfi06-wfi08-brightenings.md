# Roman Program 1018 Short-Brightening Search, Middle-Visit Direct-Image Audit & Bonus Eclipsing Binaries (`wfi06` + `wfi08`)

**Research report · 2026-12-30 · Roman WFI LMC Bar (CAR 166 · Detectors `wfi06` & `wfi08`)**

This report presents a search for **short high-amplitude brightenings (free-floating-planet microlensing & stellar flares)**, a **middle-visit direct-image attenuation audit**, an **empirical false-positive field guide**, and a **bonus two-visit eclipsing binary harvest** across Roman Program 1018 detectors **`wfi06`** and **`wfi08`**, built from `main` commit `0eec575` (including PR #55's missed-dither `diffphot` fix `4c015c7` and PR #52's pixel-phase fix). We analyze both the **21.11 h Nov 29–30 visit** (`r0101802001001`) and the **6.85 h Nov 17 middle visit** (`r0101801003001`), calibrate `diffphot`'s 3–5 h median-reference self-subtraction on real images via `--inject`, measure Nov 17 stars **directly on calibrated L2 ASDF images**, audit prior art starting with Skydex's 16,978-star short-period table, and provide the main analysis scripts in [`python/roman_wfi06_wfi08/`](../python/roman_wfi06_wfi08/) (they do not yet rebuild both tables from the raw images; see Section 7).

> **Status discipline ([science.md](science.md)):** Every candidate reported here is a photometric **candidate**, not a confirmed planet, flare, or eclipsing binary. Across **`15,373,786` star-hours (`1,753.8` star-years)** of monitored exposure (`301,214` stars on `wfi06` and `290,079` on `wfi08` over `21.11 h` on Nov 29–30; `205,709` on `wfi06` and `216,355` on `wfi08` over `6.85 h` on Nov 17), we find **zero (`N = 0`) genuine high-amplitude (`ΔF/F > 20%`, `t_E = 0.25–8 h`) short brightening / FFP microlensing candidates**, yielding **light-curve-level** 95% Poisson upper limits of **`Γ_95,LC < 2.35–4.98 × 10⁻³` events star⁻¹ yr⁻¹** (which omit pixel-level dual-aperture, centering, and by-eye vetting cuts; for comparison, Skydex's all-18-detector search [`roman-lmc-short-brightening-event-search`](https://skydex.org/roman-lmc-short-brightening-event-search) sets a stricter **`0.93–1.5 × 10⁻³` events star⁻¹ yr⁻¹** limit over `0.1–4 h` on the same two dates). At low amplitude (`+1.5%–6.6%` window-mean direct excess), visual cutout vetting and full prior-art auditing leave **22 truly unlisted localized slow brightening candidates** (none demonstrated to be one-time; Section 4) alongside **3 of 8** `wfi06` Skydex `slow-events.csv` positive controls surviving our full shortlist (`7 of 8` recovered at raw `6.5σ` + multi-dither; [findings/roman_lmc_wfi06_wfi08_brightenings.csv](../findings/roman_lmc_wfi06_wfi08_brightenings.csv)). As a bonus periodic harvest, **68 truly unlisted, deduplicated, jointly-fitted two-visit eclipsing binary candidates** (`37` on `wfi06`, `31` on `wfi08`; Nov 17 correlation `r17_oos = 0.817–0.986`, with the shape from Nov 29–30 alone but the period chosen using both dates, `F146 = 21.74–24.94` AB; orbital period likely `2×` listed dip period for contact pairs below `~4.9 h`) are recorded in [findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv](../findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv).

## Executive Summary

| Quantity | `wfi06` | `wfi08` | Combined / Notes |
| --- | ---: | ---: | --- |
| Nov 29–30 `diffphot` stars (`r0101802001001`, 162 exp, `21.11 h`) | 321,509 (`301,214` searched) | 305,922 (`290,079` searched) | **591,293** stars searched (`≥45` clean epochs); PR #55 `diffphot` |
| Nov 29–30 `diffphot` saved events / unassoc. transients | 1,315 / 23 (`0` multi-dither pos.) | 1,156 / 22 (`0` multi-dither pos.) | `2,471` events; `0` multi-dither unassociated positive transients |
| Nov 29–30 brightening scan (`raw` / `clean` pos vs `neg`; `scrambled`) | 667 / 355 vs 890 / 835 (`1`) | 571 / 273 vs 788 / 725 (`5`) | `gaiaphot.single_events(threshold=6.5, max_width=50)` + inverted/scrambled controls |
| Nov 17 direct L2 scan (`r0101801003001`, 108 exp, `6.85 h`) | 401,509 cat (`205,709` searched) | 385,922 cat (`216,355` searched) | **422,064** stars searched (`≥40` clean epochs); degree-5 GWCS (`0.0010–0.0034 px`) |
| Nov 17 direct scan (`raw` / `clean` pos vs `neg`; `scrambled`) | 313 / 281 vs 391 / 390 (`21`) | 372 / 331 vs 477 / 473 (`24`) | Avoids visit-median template self-subtraction by construction |
| Total monitored exposure | 7,767,927 star-h | 7,605,859 star-h | **`15,373,786` star-hours (`1,753.8` star-years)** |
| High-amplitude short FFP candidates (`ΔF/F > 20%`, `0.25–8 h`) | **0** | **0** | **`N = 0`**; LC-level `Γ_95,LC < 2.35–4.98 × 10⁻³` events star⁻¹ yr⁻¹ (omits pixel/eye cuts) |
| Skydex `slow-events.csv` `wfi06` positive controls (`8` total) | **7 / 8** raw+dither; **3 / 8** full | 0 in catalog | Exact loss stage documented for all 8 events (Section 4.1) |
| Visually-vetted unlisted localized slow brightenings | **10** (`2` quiet-17, `6` Nov29, `2` Nov17) | **12** (`3` quiet-other, `8` Nov29, `1` Nov17) | **22** unlisted slow brightenings (not shown one-time; `5` unvetted excluded) |
| IMCCE SkyBoT Solar System check (`r = 0.6°`, both visits) | 0 | 0 | `nrows="0"` on Nov 17 (`JD 2461362.32`) and Nov 30 (`JD 2461374.92`) |
| Bonus unlisted two-visit jointly-fitted faint EBs | **37** | **31** | **68** clean EBs (`r17_oos = 0.817–0.986`, median `Δχ²_nov29,sc = 1.21`; `57/68` `< 4.9 h` → likely `2P`) |

---

## 1. Middle-Visit (`r0101801003001`, `6.85 h`) Double-Check & Empirical Attenuation

Two critical effects govern the 6.85 h Nov 17 middle visit (`r0101801003001`), and both must be handled explicitly when searching for 3–5 h brightenings there:

### 1.1 Smooth `0.233°` commissioning roll defeats fixed-frame `diffphot build-ref`
During `r0101801003001` (`108` exposures at `--every 2` over `6.851 h`), Roman rolled smoothly by **`0.233°`**, shifting stars near the detector corners by **`8–11 px`**. Because `diffphot build-ref` enforces a pure-translation alignment spread cut (`a.spread <= 0.1 px`), it rejects `107 / 108` exposures (`Error: only 1 images line up`) on the middle visit.

To measure every star on Nov 17 without losing frames or introducing median-template self-subtraction, we built [`python/roman_wfi06_wfi08/scan_nov17_direct.py`](../python/roman_wfi06_wfi08/scan_nov17_direct.py), a **degree-5 GWCS direct L2 forced-aperture scanner** that fits per-exposure sky-to-pixel polynomial mappings from each calibrated L2 ASDF's GWCS solution (maximum polynomial residual **`0.00096 px`** on `wfi06`, **`0.00337 px`** on `wfi08`), evaluates forced apertures (`r = 2.0 px`, local sky annulus `5–8 px`, plus dual `r = 1.5/2.0 px` on vetted cutouts) on a combined catalog of all Nov 29 stars plus `80,000` extra Nov 17-only strip stars per SCA, and applies robust per-exposure zero-point calibration. Because fluxes are measured directly on each calibrated science frame rather than after subtracting a visit-median reference image, **direct L2 photometry avoids visit-median template self-subtraction by construction** (this is a structural property of the method, not an empirically injected-PSF measurement on the rolling Nov 17 images; any fixed aperture/sky-annulus loss does not vary with event duration).

### 1.2 Empirical real-image `diffphot --inject` attenuation on a `6.96 h` visit
To quantify how much of a `3–5 h` brightening `diffphot` loses to median-reference self-subtraction on a ~7 h visit, we ran an end-to-end real-image injection calibration ([`brightening_recovery.py --mode attenuation`](../python/roman_wfi06_wfi08/brightening_recovery.py), executing `diffphot build-ref --inject` followed by `diffphot subtract --inject`) on **`54` real fixed-roll `wfi06` exposures** spanning **`6.963 h`**. We injected **`30` Gaussian PSFs** (`+100%` of `ref_flux`, 6 stars each at top-hat durations `1, 2, 3, 4, 5 h`) directly into the science pixels and measured (a) the fraction absorbed into the median reference image (`med_ref_absorbed`), (b) the positive excess retained above the reference (`med_above_ref_retained`), and (c) the full in-event minus out-of-event step (`med_step_retained`). In parallel, we measured analytical median-reference peak retention for **`3,360` smooth Paczyński microlensing bells** injected onto our Nov 17 light curves (`t_E = 0.25–5.0 h`):

| Duration / `t_E` | Fraction of `6.96 h` visit | Real-image `--inject` absorbed into median ref | Real-image `--inject` positive excess above ref | Real-image `--inject` full step (in − out) | Smooth Paczyński bell peak retained (med-ref) | Direct L2 forced aperture |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `1.0 h` | `14.4%` | `-0.1%` | `99.7%` | `99.6%` | `96.3%` | No med-ref subtraction |
| `2.0 h` | `28.7%` | `-0.4%` | `99.4%` | `99.5%` | `79.5%` | No med-ref subtraction |
| `3.0 h` | `43.1%` | **`+8.7%`** | **`86.1%`** | `99.0%` | **`59.6%`** | No med-ref subtraction |
| `4.0 h` | `57.4%` | **`+76.4%`** | **`25.3%`** | `98.1%` | **`46.4%`** | No med-ref subtraction |
| `5.0 h` | `71.8%` | **`+99.7%`** | **`0.4%`** | `99.6%` | **`35.3%`** | No med-ref subtraction |

Key takeaway: once a flat-topped brightening exceeds half the visit duration (`> 3.5 h` in a `6.96 h` visit), the per-pixel median stack **absorbs `76%–100%` of the event into the reference image**, driving the positive excess above the reference down to `25.3%` at `4 h` and **`0.4%` at `5 h`** (turning the brightening into negative edge dips during the quiet baseline). Even for sharply peaked Paczyński bells, median subtraction suppresses peak amplitude to **`59.6%` (`3 h`), `46.4%` (`4 h`), and `35.3%` (`5 h`)**. Direct L2 photometry eliminates median-template self-subtraction entirely.

![Empirical 6.96 h real-image diffphot attenuation, 7,200-injection light-curve recovery with multi-dither cuts, and light-curve-level LMC 95% rate upper limits compared with Skydex all-18-SCA limits](assets/roman_wfi06_wfi08_attenuation_and_completeness.png)

---

## 2. Synthetic FFP Light-Curve Recovery & Rate Upper Limits (vs All-18-SCA Skydex Search)

We injected **`7,200` synthetic Paczyński point-lens microlensing events** (`3,840` across `wfi06` + `wfi08` on Nov 29–30 spanning `t_E = 0.25–8.0 h`, `u_0 ∈ {0.1, 0.3, 0.5, 0.7}`, via [`brightening_recovery.py --mode recover`](../python/roman_wfi06_wfi08/brightening_recovery.py); and `3,360` across `wfi06` + `wfi08` on Nov 17 direct L2 spanning `t_E = 0.25–5.0 h`, `u_0 ∈ {0.1, 0.3, 0.5, 0.8}`, via [`scan_nov17_direct.py`](../python/roman_wfi06_wfi08/scan_nov17_direct.py)). On Nov 29–30 we evaluate **both** boxcar detection (`gaiaphot.single_events >= 6.5σ`, `width >= 3`, `n_dithers >= 2`, `outside_chi2 < 4.0`) and **automated downstream light-curve vetting** (`n_pos_dithers_2sig >= 2`, `dither_balance >= 0.35`, `not step_art`, `not edge_touch`):

| Einstein timescale `t_E` | Nov 29–30 boxcar only | Nov 29–30 + multi-dither / step / edge cuts (`ε_nov29,vet`) | Nov 29–30 `'lens'` by `gaiaphot` | Nov 17 direct L2 boxcar (`ε_nov17`) | Effective LC exposure `E_eff,LC` (star-yr) | **LC-level** 95% UL `Γ_95,LC` (`events star⁻¹ yr⁻¹`) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0.25 h` | `34.7%` | `34.7%` (`31.9%` / `37.5%`) | `15.6%` | `32.7%` (`32.1%` / `33.3%`) | `601.1` | **`< 4.98 × 10⁻³`** |
| `0.50 h` | `39.4%` | `39.4%` (`37.8%` / `40.9%`) | `30.6%` | `36.5%` (`35.0%` / `37.9%`) | `680.6` | **`< 4.40 × 10⁻³`** |
| `1.00 h` | `37.0%` | `37.0%` (`37.5%` / `36.6%`) | `33.9%` | `69.4%` (`68.3%` / `70.4%`) | `756.4` | **`< 3.96 × 10⁻³`** |
| `2.00 h` | `45.2%` | `45.2%` (`46.3%` / `44.1%`) | `43.6%` | `96.9%` (`96.7%` / `97.1%`) | `962.9` | **`< 3.11 × 10⁻³`** |
| `4.00 h` | `73.9%` | **`68.1%`** (`68.4%` / `67.8%`) | `68.9%` | `92.3%` (`95.0%` / `89.6%`) | `1,274.4` | **`< 2.35 × 10⁻³`** |
| `8.00 h` | `99.7%` | **`84.1%`** (`84.4%` / `83.8%`) | `73.0%` | — (`> 6.85 h` visit) | `1,197.1` | **`< 2.50 × 10⁻³`** |

*(Individual `wfi06` / `wfi08` efficiencies are shown in parentheses.)*

### Important scope caveats & comparison with the all-18-SCA Skydex limit
1. **Light-curve-level limit only (omits pixel-level and visual cuts):** While the table above now incorporates the automated multi-dither balance, Block-B step-artifact, and edge-touch cuts on Nov 29–30 (which trim recovery from `73.9% → 68.1%` at `4 h` and `99.7% → 84.1%` at `8 h`), the synthetic light-curve injections do **not** simulate downstream pixel-level dual-aperture (`r = 1.5/2.0 px`) concentration, sub-pixel difference-stamp centering, or by-eye cutout inspection (nor saturation at extreme magnification). Consequently, **`Γ_95,LC < 2.35–4.98 × 10⁻³` events star⁻¹ yr⁻¹** is an **optimistic, light-curve-level upper limit**, not a full end-to-end vetted limit. For reference, `@pmcao, Anna Cao, & Alex Cao` measured an image-level to catalogue-level efficiency ratio of **`0.74`** across all 18 detectors; applying a comparable factor here would relax our end-to-end upper limits by roughly `~1.35×` (`~3.2–6.7 × 10⁻³` events star⁻¹ yr⁻¹).
2. **Comparison with Skydex [`roman-lmc-short-brightening-event-search`](https://skydex.org/roman-lmc-short-brightening-event-search):** On the exact same two Roman Program 1018 dates (`2026-11-17` and `2026-11-29/30`), `@pmcao, Anna Cao, & Alex Cao` (2026-12-12) searched **`2,792,042` light curves** (`40.2 million` star-hours; `17–28 million` efficiency-weighted star-hours at 2-minute cadence) across all 18 WFI detectors and reported a stricter 95% rate limit of **`< 0.93–1.5 × 10⁻³` events star⁻¹ yr⁻¹** for `t_E = 0.1–4 h` (`1.6×` higher if the published hour-long event `Roman J052226.92-692032.8` is counted as lensing). Our 2-detector run is therefore **not** a competitive rate limit; its value is methodological—quantifying `diffphot`'s real-image 6.96 h attenuation via `--inject`, benchmarking `gaiaphot.microlens` (`0 / 3,840` flare misclassifications on `median_ref_attenuated` lenses; [microlensing.md](microlensing.md)), testing direct L2 photometry across the rolling Nov 17 visit, and cataloging concrete instrumental false-positive modes before Roman's Galactic Bulge Time-Domain Survey.

---

## 3. Empirical Field Guide: Seven Roman Brightening False-Positive Modes

Every high-SNR raw brightening trigger in `wfi06` and `wfi08` fell into one of **seven concrete instrumental or astrophysical false-positive modes**, illustrated below so future Roman transient pipelines can screen them automatically:

![Empirical field guide to six real Roman brightening false-positive modes caught in WFI06 and WFI08](assets/roman_wfi06_wfi08_artifact_gallery.png)

1. **Median-reference self-subtraction (`3–5 h` on `6.9 h` visits):** Proven empirically via `--inject` (`76.4%` absorbed at `4 h`, `99.7%` at `5 h`; Section 1.2). *Mitigation:* Use direct L2 forced-aperture photometry (or an out-of-visit reference) whenever a visit is shorter than `~3×` the target event duration.
2. **Smooth commissioning roll (`0.233°` on Nov 17):** Breaks rigid shift-only reference stacking (`107/108` frames dropped). *Mitigation:* Per-exposure GWCS polynomial coordinate tracking (`< 0.004 px` residual).
3. **Block-switched pointing + single-dither-position (`ep % 3 == 1`) artifacts (Panel 1):** Nov 29–30 splits into three pointing blocks (`A1` `0–7 h`, `B` `7–14.5 h` shifted by `~2.5 px`, `A2` `14.5–21.1 h`). Stars like `wfi06 160168502072535` (`F146 = 24.6`) and `159813262072016` jump by `+50%–80%` strictly on dither phase `ep % 3 == 1` during Block B while the other two dithers stay flat. *Mitigation:* Require `≥ 2` distinct dither positions independently `≥ 2σ` positive and `dither_balance >= 0.35`.
4. **Neighbor / sky bleed invisible to single-aperture difference flux (Panel 2):** `wfi06 159476742066740` (`F146 = 23.87`) produced an apparent `1.83 h`, `+12.5%` brightening in `diffphot` (`r = 2.0 px` direct `SNR = 3.4`), yet its inner core `r = 1.5 px` showed **`direct_snr15 = 0.50`** and aperture concentration **`ev_conc_15_20 = 0.13`** (expected `~0.75–1.0` for an on-source PSF). *Mitigation:* Require dual-aperture agreement (`direct_snr15 >= 5`, `ev_conc_15_20 >= 0.65`) and centered sub-pixel difference stamps (`diff_rad_px <= 0.5 px`).
5. **Global ZP/jitter glitches & coincident bright-star PSF excursions (Panel 3):** A 4-frame global excursion at `t = 4.05–4.25 h` on Nov 17 triggered simultaneous false pulses across both `wfi06` and `wfi08`. On Nov 29–30 (`wfi08`), two bright stars on opposite detector edges—`160913242074893` (`x = 856`, `F146 = 19.2`) and `160937822082203` (`x = 3244`, `F146 = 19.4`)—peaked synchronously to the exact frame at `t = 1.58`, `2.36`, and `2.49 h`. *Mitigation:* Cross-star peak-time coincidence clustering across each detector and across SCAs.
6. **Static detector-frame persistence / bad patch under telescope roll (Panel 4 — independently verified!):** During the `0.233°` Nov 17 roll on `wfi08`, star **`161101642082026`** exhibited a striking **20-minute `+9.5%` false "flare"** with a brief pre-dip at `t = 1.8 h` right as its sky position crossed detector pixel **`(3678.5, 3815.4)`**. Two hours later at `t = 3.8 h`, a completely unrelated star **`161104242082014`** drifted over the **exact same detector coordinate `(3678.7, 3815.7)`** and reproduced the identical spike. (This artifact was independently confirmed in review on a separate reduction of `wfi08` Nov 17, showing two stars jumping by `7%` and `15%` about two hours apart near `(3678, 3815)`.) *Mitigation:* Mandatory detector-coordinate `(x_det, y_det)` recurrence check whenever telescope roll or drift moves stars across pixels.
7. **Rolling intra-visit & `12°`-rotated inter-visit diffraction spikes (Panels 5 & 6):** On Nov 17, rotating diffraction spikes from bright stars swept across faint targets (`wfi08 9000000025880`, `9000000072427`), producing coherent multi-hour bumps with diagonal positive/negative stripes in direct difference cutouts. Between Nov 17 and Nov 29–30, the **`12°` spacecraft roll difference** rotated diffraction spikes onto or off faint stars, explaining **all 10 of our strongest isolated inter-visit brightening candidates** (e.g., `wfi06 159716102067176`, apparent `-0.53 mag` excess). *Mitigation:* Sub-pixel aligned `21×21` direct-image difference cutout inspection + diffraction-spike masking.

---

## 4. Positive-Control Audit & Visually-Vetted Localized Slow Brightenings

### 4.1 Positive-control audit: all 8 `wfi06` events in Skydex `slow-events.csv`
Skydex's follow-up table `slow-events.csv` (`54` rows across all 18 SCAs) contains **`8` events on `wfi06`** (`0` on `wfi08`). Tracing all 8 through our pipeline via [`python/roman_wfi06_wfi08/vet_brightenings.py`](../python/roman_wfi06_wfi08/vet_brightenings.py) shows **`7 / 8`** are blindly detected by `gaiaphot.single_events(threshold=6.5)` and pass multi-dither vetting, while **`3 / 8`** survive our downstream `interior_bump` shortlist cut (requiring a flat baseline both before and after the event inside the 21.1 h window):

| `slow-events` `#` | `source_id` | `F146` | `n_clean` | Boxcar `SNR` / height | Passed `6.5σ` + multi-dither? | `interior_bump`? | Pipeline outcome |
| ---: | --- | ---: | ---: | ---: | :---: | :---: | --- |
| `#2` | `159470762067451` | 22.49 | 162 | `9.50` / `+4.96%` | Yes (`6` dith, `bal=0.99`) | Yes | **Recovered** (all stages; quiet Nov 17 `χ²_ν=0.86`) |
| `#6` | `159874342070097` | 22.82 | 107 | `8.43` / `+5.41%` | Yes (`4` dith, `bal=0.79`) | **No** | **Lost at `interior_bump` shortlist gate** (late peak `15.7 h`, 55 flagged epochs) |
| `#11` | `159721382068055` | 21.34 | 162 | `5.85` / `+1.38%` | **No** (`SNR < 6.5`) | No | **Lost at raw `6.5σ` threshold** (`SNR=5.85`; also listed on Skydex 11–12 Dec) |
| `#21` | `159945502068490` | 21.91 | 162 | `8.53` / `+2.52%` | Yes (`6` dith, `bal=0.86`) | **No** | **Lost at `interior_bump` gate** (late peak `16.5 h`; also in `slow_variables.csv`) |
| `#23` | `160071662062603` | 22.67 | 120 | `7.20` / `+2.88%` | Yes (`5` dith, `bal=0.74`) | **No** | **Lost at `interior_bump` gate** (early peak `4.9 h`, 42 flagged epochs) |
| `#29` | `159930062066634` | 22.29 | 162 | `8.87` / `+2.40%` | Yes (`6` dith, `bal=0.98`) | Yes | **Recovered** (all stages; quiet Nov 17 `χ²_ν=1.52`) |
| `#36` | `159748442071573` | 21.92 | 162 | `7.82` / `+2.06%` | Yes (`6` dith, `bal=0.95`) | Yes | **Recovered** (all stages; off `wfi06` on Nov 17) |
| `#38` | `159752422071109` | 21.66 | 162 | `8.13` / `+1.35%` | Yes (`6` dith, `bal=0.71`) | **No** | **Lost at `interior_bump` gate** (also in `slow_variables.csv`) |

### 4.2 Twenty-two unlisted localized slow brightenings (not shown to be one-time)
After multi-dither balance, dual-aperture direct L2 photometry (`r = 1.5` & `2.0 px`), detector hot-pixel checks, peak-time coincidence filtering, visual inspection of **19 contact sheets** (`21×21` science + sub-pixel aligned difference stamps), and full prior-art auditing (Section 5), **22 truly unlisted localized slow brightening candidates** plus the **3** recovered `slow-events.csv` controls remain in [findings/roman_lmc_wfi06_wfi08_brightenings.csv](../findings/roman_lmc_wfi06_wfi08_brightenings.csv). Five additional visually-vetted candidates (`160157022072308`, `160037322066672`, `161155642072324`, `9000000032708`, `9000000005036`) matched positions in `vishnu597` and/or in-memory `scope-ml/roman` (`0.001"–0.078"`) and were conservatively excluded as `unvetted`.

**Why these 22 stars are slow brightening candidates and NOT demonstrated one-time events** (reproducible via [`vet_brightenings.py`](../python/roman_wfi06_wfi08/vet_brightenings.py)):
1. **Window ceiling:** **`10 / 18`** Nov 29–30 unlisted candidates hit our `max_width = 50` boxcar cap (`dur_h = 6.29–6.45 h`, with `8` at `6.42–6.45 h`), so their true durations may exceed `6.4 h`.
2. **Periodic wave fits equally well or better for most candidates:** Comparing a 1-harmonic periodic sinusoid (`10–24 h` on Nov 29–30; `2–12 h` on Nov 17) against a single positive Gaussian bump (same 4 free parameters) shows a periodic wave fits comparably or better (`Δχ²_wave − Δχ²_bump <= 4`) for **`11 / 18`** Nov 29–30 candidates and **`4 / 4`** Nov 17 candidates.
3. **Nov 17 morphologies look like ordinary/step variability:** On Nov 17 (`6.85 h`), `9000000046280` (`4.45 h` wave wins by `Δχ² = 62.9`) and `9000000039470` (`6.20 h` wave wins by `Δχ² = 14.3`) go **down–up–down within 6.85 h** like repeating variables, while `161108982081977` **rises and stays elevated** through the end of the visit.
4. **Slow dips are at least as common as slow bumps:** Across **`119,471` searched stars** in `F146 = 21.4–22.7` (`65,719` `wfi06` + `53,752` `wfi08`), our `6.5σ` clean scan (`width >= 3`, `outside_chi2 < 4.0`) finds **`245` positive stars vs `558` negative stars**, and restricting to slow (`≥ 2 h`), non-edge events yields **`171` slow bumps (`95` `wfi06`, `76` `wfi08`) vs `230` slow dips (`126` `wfi06`, `104` `wfi08`)**—confirming that low-amplitude slow bumps sit squarely inside the symmetric tail of ordinary stellar variability (rotational spots, pulsations, or irregular activity).
5. **A quiet `6.85 h` window on Nov 17 does not exclude a `10–24 h` wave:** Even for the 4 Nov 29–30 stars that were quiet during Nov 17 (`159652942071039`, `159755062068362`, `160961022076514`, `160872482080587`), all four are well-fit by `15–23 h` waves (`Δχ²_wave − Δχ²_bump` between `-5.4` and `+3.4`), and a `6.85 h` visit can easily fall across a flatter phase of a slow variable. The 7 Nov 29–30 stars where a single bump is preferred over a pure 1-harmonic sinusoid by `Δχ² > 8` (`159968602073416`, `161334962080653`, `161161462081803`, `161411562075328`, `159996082065395`, `159656422076717`, `161397922074321`) all lie in the single-visit strip outside `wfi06`/`wfi08` on Nov 17 and therefore require additional epochs (e.g., Program 1006 or adjacent SCAs) before calling any of them non-repeating.

![Showcase localized slow brightening candidates across WFI06 and WFI08 compared with recovered Skydex slow-events.csv positive control #2](assets/roman_wfi06_wfi08_top_brightenings.png)

### Complete 25-row visually-vetted slow brightening & control table

| `source_id` | SCA | Visit | Group | RA, Dec (deg) | `F146` | Dur (h) | Direct amp | `SNR15` / `conc` | `diff r` (px) | `Δχ²(w−b)` (`P_w`) | Other visit (`χ²_ν`) | Status |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `159652942071039` | `wfi06` | `nov29` | `quiet_other_visit` | `79.826477, -69.289610` | 22.21 | 6.43* | `+2.99%` | 13.8 / 0.85 | 0.13 | `+3.4` (`23.1 h`) | `QUIET_NOV17` (`0.58`) | `unlisted` |
| `159755062068362` | `wfi06` | `nov29` | `quiet_other_visit` | `79.877531, -69.316380` | 22.40 | 6.45* | `+3.51%` | 13.4 / 0.88 | 0.14 | `+1.5` (`21.8 h`) | `QUIET_NOV17` (`0.76`) | `unlisted` |
| `160961022076514` | `wfi08` | `nov29` | `quiet_other_visit` | `80.480517, -69.234855` | 22.23 | 6.29* | `+3.67%` | 15.6 / 0.85 | 0.32 | `+1.3` (`18.3 h`) | `QUIET_NOV17` (`0.41`) | `unlisted` |
| `160872482080587` | `wfi08` | `nov29` | `quiet_other_visit` | `80.436247, -69.194123` | 22.67 | 5.51 | `+2.27%` | 6.4 / 0.74 | 0.32 | `-5.4` (`15.1 h`) | `QUIET_NOV17` (`0.57`) | `unlisted` |
| `161108982081977` | `wfi08` | `nov17_dir` | `quiet_other_visit` | `80.554492, -69.180222` | 22.93 | 3.78 | `+4.20%` (step) | 17.3 / 0.81 | 0.14 | `-2.1` (`12.0 h`) | `QUIET_NOV29` (`1.07`) | `unlisted` |
| `159968602073416` | `wfi06` | `nov29` | `nov29_single_visit` | `79.984305, -69.265831` | 22.41 | 4.86 | `+3.06%` | 12.1 / 0.81 | 0.09 | `+66.7` (`22.5 h`) | `no_overlap` | `unlisted` |
| `161334962080653` | `wfi08` | `nov29` | `nov29_single_visit` | `80.667488, -69.193470` | 22.19 | 6.30* | `+2.43%` | 12.9 / 0.75 | 0.24 | `+30.9` (`21.2 h`) | `no_overlap` | `unlisted` |
| `161161462081803` | `wfi08` | `nov29` | `nov29_single_visit` | `80.580732, -69.181961` | 22.28 | 5.01 | `+4.09%` (`+6.0%` pk) | 15.0 / 0.80 | 0.25 | `+21.8` (`17.8 h`) | `no_overlap` | `unlisted` |
| `161411562075328` | `wfi08` | `nov29` | `nov29_single_visit` | `80.705782, -69.246714` | 21.97 | 6.43* | `+1.87%` | 10.1 / 0.72 | 0.12 | `+15.1` (`19.0 h`) | `no_overlap` | `unlisted` |
| `159996082065395` | `wfi06` | `nov29` | `nov29_single_visit` | `79.998041, -69.346044` | 22.29 | 6.06 | `+2.39%` (`+6.5%` pk) | 8.3 / 0.90 | 0.33 | `+13.9` (`19.1 h`) | `no_overlap` | `unlisted` |
| `159656422076717` | `wfi06` | `nov29` | `nov29_single_visit` | `79.828215, -69.232821` | 21.64 | 6.43* | `+2.10%` | 14.2 / 0.72 | 0.10 | `+12.1` (`20.6 h`) | `no_overlap` | `unlisted` |
| `161397922074321` | `wfi08` | `nov29` | `nov29_single_visit` | `80.698969, -69.256786` | 22.23 | 6.42* | `+3.29%` | 15.6 / 0.76 | 0.49 | `+8.8` (`23.1 h`) | `no_overlap` | `unlisted` |
| `160012242066887` | `wfi06` | `nov29` | `nov29_single_visit` | `80.006125, -69.331125` | 21.49 | 6.43* | `+1.74%` | 13.2 / 0.86 | 0.14 | `+2.5` (`23.8 h`) | `no_overlap` | `unlisted` |
| `161239742082323` | `wfi08` | `nov29` | `nov29_single_visit` | `80.619874, -69.176769` | 21.41 | 5.01 | `+1.50%` | 9.6 / 0.86 | 0.46 | `+2.5` (`19.9 h`) | `no_overlap` | `unlisted` |
| `161275622077338` | `wfi08` | `nov29` | `nov29_single_visit` | `80.637819, -69.226616` | 22.04 | 2.76 | `+2.87%` | 6.1 / 0.74 | 0.05 | `-1.8` (`15.5 h`) | `no_overlap` | `unlisted` |
| `161292502080253` | `wfi08` | `nov29` | `nov29_single_visit` | `80.646259, -69.197461` | 22.22 | 6.45* | `+2.14%` | 12.5 / 0.82 | 0.29 | `-2.2` (`17.3 h`) | `no_overlap` | `unlisted` |
| `160226342072886` | `wfi06` | `nov29` | `nov29_single_visit` | `80.113178, -69.271139` | 22.10 | 6.43* | `+1.89%` | 9.6 / 0.86 | 0.39 | `-3.4` (`24.0 h`) | `no_overlap` | `unlisted` |
| `159611962072251` | `wfi06` | `nov29` | `nov29_single_visit` | `79.805985, -69.277486` | 22.14 | 5.90 | `+1.98%` | 10.8 / 1.02 | 0.07 | `-5.1` (`20.2 h`) | `no_overlap` | `unlisted` |
| `161210482078203` | `wfi08` | `nov29` | `nov29_single_visit` | `80.605241, -69.217963` | 22.46 | 3.81 | `+3.11%` | 9.2 / 0.78 | 0.33 | `-16.3` (`10.4 h`) | `no_overlap` | `unlisted` |
| `9000000015189` | `wfi08` | `nov17_dir` | `nov17_direct` | `80.454345, -69.286068` | 21.79 | 3.33 | `+2.71%` | 14.1 / 0.90 | 0.42 | `+0.1` (`10.0 h`) | `no_overlap_same_sca` | `unlisted` |
| `9000000039470` | `wfi06` | `nov17_dir` | `nov17_direct` | `79.971557, -69.392109` | 22.54 | 4.36 | `+5.16%` (var) | 19.9 / 1.04 | 0.25 | `-14.3` (`6.2 h`) | `no_overlap_same_sca` | `unlisted` |
| `9000000046280` | `wfi06` | `nov17_dir` | `nov17_direct` | `79.895259, -69.365343` | 22.50 | 1.93 | `+6.57%` (var) | 6.5 / 0.76 | 0.05 | `-62.9` (`4.5 h`) | `no_overlap_same_sca` | `unlisted` |
| `159470762067451` | `wfi06` | `nov29` | `control_skydex` | `79.735380, -69.325487` | 22.49 | 6.42* | `+6.15%` | 21.2 / 0.80 | 0.23 | `+40.5` (`20.6 h`) | `QUIET_NOV17` (`0.86`) | `slow-events.csv #2` |
| `159930062066634` | `wfi06` | `nov29` | `control_skydex` | `79.965038, -69.333658` | 22.29 | 5.92 | `+2.38%` | 8.8 / 1.01 | 0.11 | `+16.0` (`19.6 h`) | `QUIET_NOV17` (`1.52`) | `slow-events.csv #29` |
| `159748442071573` | `wfi06` | `nov29` | `control_skydex` | `79.874227, -69.284263` | 21.92 | 3.16 | `+2.41%` | 9.3 / 0.87 | 0.19 | `+3.5` (`17.8 h`) | `no_overlap` | `slow-events.csv #36` |

*(\* Hit `max_width = 50` boxcar cap on Nov 29–30. `Δχ²(w−b) = χ²_wave − χ²_bump`; negative means a 1-harmonic periodic wave fits better than a single positive Gaussian bump.)*

---

## 5. Strict Prior-Art Audit Order (Skydex 16,978 First)

Every surviving slow brightening candidate and bonus eclipsing binary was audited on **30 December 2026 UTC** in strict priority order—comparing **first** against Skydex's `roman-lmc-short-period-variable-candidates`, **second** against Skydex's brightening searches, **third** against all remaining live Skydex LMC entries (through commit `64b952fbb`), **fourth** against classical/space variable catalogs and live ESA Gaia DR4 TAP, and **fifth** against Zenodo and unvetted ML lists (`vishnu597` and in-memory positional-only `scope-ml/roman`, with zero `scope-ml` rows or labels stored):

| Priority | Source | Rows checked | Radius | Hits among 22 unlisted slow brightenings | Hits among 68 unlisted EBs |
| :---: | --- | ---: | ---: | ---: | ---: |
| 1 | Skydex `roman-lmc-short-period-variable-candidates` (`positions_periodic`, `positions_eclipse_events`, `slow_variables`, `dips_dateA_only_unvetted`, `rejected_periodic`) | 25,591 (`17,468` periodic) | `1.5"` | **0** | **0** |
| 2 | Skydex `roman-lmc-short-brightening-event-search` (`pixel_vetting_survivors`, `survivors_D_inv`, `slow-events.csv`) + `roman-j052226-692032` + `three-lmc-events-flare-or-lens` | 2,461 | `1.5"` | **0** *(3 controls tagged separately)* | **0** |
| 3 | All other live Skydex LMC entries (through commit `64b952fbb`) | 6,881 | `1.5"` | **0** | **0** |
| 4 | OGLE-IV (`8,181`) + OGLE-III (`17,004`) + ESO VMC DR7 (`12,735`) + Gaia DR3 (`I/358/vclass`, `I/358/veb`, `I/357/tbooc`; `12,063`) | 49,983 | `1.5"` | **0** | **0** |
| 4 | Live ESA Gaia DR4 TAP (`VARIABLE` across `wfi06` + `wfi08`) | 35,134 | `0.5"` | **0** *(4 removed upstream)* | **0** *(2 removed upstream)* |
| 4 | Live IDIA VizieR (`VSX` `8,535`, `MACHO` `1,885`, `EROS-2` `9,923`, `ASAS-SN` `101`, `DECam Franco+23` `16`) + IDIA `SIMBAD` (`4,957`) + `NED TAP` (`27,990`) + `HCV` (`758`) | 54,165 | `1.5"` (`0.5"` NED) | **0** | **0** |
| 5 | Zenodo Roman LMC archives: Cao (`25146633` `45,594`, `25148215` `22`), Prashanth (`25322565`, `25406915`, `25474319`, `25661008`, `25735643`, `25736734`, `25740149`), Hernandez (`25522371`: `candidates.csv` `440` and `candidates_shape_cut.csv` `433`) | 52,506 | `1.5"` | **0** | **0** |
| 5 | Unvetted Roman lists: `vishnu597` (`4,076`, CC0) + in-memory positional-only `scope-ml/roman` (`12,680` coords from `m_eye_labels`, `label_disagreements`, `m_keep_aperture`, `q_vetted`) | 16,756 | `1.5"` | **0** *(5 removed as `unvetted`)* | **0** *(17 removed as `unvetted`)* |
| 6 | IMCCE SkyBoT cone search (`r = 0.6°`, Nov 17 & Nov 30) | Solar System | `0.6°` | **0** (`nrows="0"`) | — |

---

## 6. Bonus Harvest: 68 Unlisted Jointly-Fitted Two-Visit Faint Eclipsing Binaries

Using our Nov 29–30 `diffphot` light curves and Nov 17 direct L2 forced-aperture photometry (`12.6 d` baseline), we harvested periodic dip candidates (`gaiaphot` two-band FFA) and performed a **joint two-visit harmonic period fit, cycle-alias enumeration, and Nov 17 check of the Nov 29–30 shape** in [`python/roman_wfi06_wfi08/fit_two_visit_ebs.py`](../python/roman_wfi06_wfi08/fit_two_visit_ebs.py). Starting from `90` two-visit candidates, auditing and deduplication removed `2` live Gaia DR4 variables, `17` `unvetted` overlaps (`vishnu597` and/or `scope-ml/roman`), `1` internal `0.30"` aperture-wing blend (`159934162065891`), and `2` negative-baseline background-oversubtracted ultra-faint rows (`160840622074978`, `161096202082775`), leaving **68 clean, truly unlisted two-visit eclipsing binary candidates** (**`37`** on `wfi06`, **`31`** on `wfi08`; [findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv](../findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv)):

- **Joint two-visit period fit (both visits consistent):** Every star is converted to a common BJD_TDB time scale and fitted jointly across Nov 29–30 and Nov 17 with a shared 3-harmonic template (+ per-visit baseline offset and per-visit error scaling `sqrt(max(chi2_nu_min, 1))`), requiring consistency with Nov 29–30 alone. Relative to the best Nov 29–30-only period `p_nov29_d`, the joint period `p_joint_d` incurs a median error-scaled Nov 29–30 penalty of **`dchi2_nov29_scaled = 1.21`** (**`0 / 68` > 25**, only `2 / 68` > 9, max `11.84`; raw `dchi2_nov29_raw` median `2.05`, `1 / 68` > 25).
- **Nov 17 prediction (`verify.py` convention; only the shape is out-of-sample, because `p_joint_d` was chosen using Nov 17 too):** Fitting the harmonic shape **strictly on Nov 29–30 alone** at `p_joint_d` and predicting Nov 17 with only a single additive offset yields **`r17_oos = 0.817–0.986`** (median **`0.936`**) and error-scaled **`dchi2_17_oos_scaled = 42.2–3,904`** (median **`455.8`**). *(Note: predicting Nov 17 from the single-night period `p_nov29_d` alone—with zero Nov 17 information even in the period—yields `r >= 0.5` for only `15 / 68` stars because a `~0.5%` single-night period error drifts by `~0.5` cycle across the 12.6-day gap; `r17_from_nov29_only` is also recorded in the CSV.)*
- **Explicit cycle-alias ambiguity across 12.6 days:** Because two visits separated by `12.6 d` produce a comb of cycle aliases `Δ(1/P) ≈ k / 12.6 d`, **`30 / 68`** stars have ≥ 1 distinct cycle alias within `Δχ²_joint_scaled <= 9` and **`60 / 68`** have ≥ 1 within `Δχ²_joint_scaled <= 25`. Every alias within `Δχ² <= 25` is enumerated explicitly in `alias_periods_d` in [findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv](../findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv).
- **Orbital period is likely `2 × p_joint_d` for most systems:** **`57 / 68`** candidates have single-dip periods `p_joint_d < 4.9 h` (median **`3.15 h`**). Because contact eclipsing binaries (W UMa) produce two nearly equal minima per orbit and rarely have orbital periods below `~5 h`, the true orbital period for most of these systems is likely **`p_orb_2x_d = 2 × p_joint_d`** (both columns are reported in the CSV). Furthermore, **`11 / 68`** stars already show statistically significant unequal primary/secondary minima in a 6-harmonic `2P` joint fit (`dchi2_2p_gain_scaled > 25`), led by **`wfi08 161039462081834`** (`2P = 10.55 h`, `Δχ²_2P = 170.1`, `r17_oos_2p = 0.981`—clearly displaying distinct primary and secondary eclipses in Figure 4 below!), `wfi06 159936502063971` (`2P = 19.64 h`, `Δχ²_2P = 98.1`), and `wfi08 160804102079116` (`2P = 10.36 h`, `Δχ²_2P = 92.0`).
- **Parameter range:** `F146 = 21.74–24.94` AB (median **`23.65` AB**), nearest prior listed variable **`1.98"–13.70"`**, including ultra-faint systems **`wfi08 161090242073694`** (`F146 = 24.94`, `P_dip = 2.55 h` / `2P = 5.10 h`, `r17_oos = 0.925`) and **`wfi08 161049742078556`** (`F146 = 24.65`, `P_dip = 2.81 h` / `2P = 5.62 h`, `r17_oos = 0.930`).

![Eight showcase unlisted faint eclipsing binaries folded on jointly-fitted two-visit periods with Nov 17 predicted from the Nov 29–30 shape; the periods use both dates](assets/roman_wfi06_wfi08_bonus_ebs.png)

### 6.1 Third visit: 40 of the 68 hold up (31 December 2026)

Program 1006 looked at this field on 9–10 November, 20.5 days before the images of the search. We measured all 68 stars in its 288 `F146` images that cover them (43 to 60 usable measurements each, on 7 to 13 detectors), and looked at images of the changing light. **40 stars pass, 28 are held back.** All are in [roman_lmc_wfi06_wfi08_three_visit.csv](../findings/roman_lmc_wfi06_wfi08_three_visit.csv), which replaces the periods of the two-visit table.

- **The test.** Shape and depth come from the first two dates, which also leave a short list of possible periods. On 9–10 November only the average level is free. A star passes with a correlation of at least 0.85 on 17 November, at least 0.75 and a chi-squared gain of 28 on 9–10 November, a next-best period worse by 30, scatter of at most 3 per point, a change centered within 0.35 pixel, and the same result with both aperture sizes.
- **Ordinary stars.** None of 240 tests on 228 stars of like brightness passes, although they may use any period that the first two dates allow.
- **Periods.** Three of the 40 needed another of their possible periods: `159550562065517`, `159812002070837` and `161073122077753`.
- **Wrong star.** In `159950482069383` and `159872842070991` the light change comes from a close neighbor, 0.24 and 0.15 arcsec away.
- **Held back is not the same as false.** Several long-period stars had no dip during the third visit. Others sit beside bright stars.

The 40 are [on Skydex](https://skydex.org/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries) since 31 December 2026 UTC ([our copy](../findings/skydex/findings/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries.md)). The `verify.py` there repeats the test. [measure_third_visit.py](../python/roman_wfi06_wfi08/measure_third_visit.py) makes the measurements.

---

## 7. Reproducibility & Caveats

1. **Committed analysis scripts ([`python/roman_wfi06_wfi08/`](../python/roman_wfi06_wfi08/)):**
   - [`scan_nov17_direct.py`](../python/roman_wfi06_wfi08/scan_nov17_direct.py) — Degree-5 GWCS direct L2 forced-aperture scanner for rolling Nov 17 exposures, inverted/scrambled controls, and Nov 17 synthetic Paczyński injections.
   - [`brightening_recovery.py`](../python/roman_wfi06_wfi08/brightening_recovery.py) — Nov 29–30 synthetic Paczyński FFP recovery (both boxcar and automated multi-dither/step-artifact/edge-touch cuts, `--mode recover`) and real-image 6.96 h `diffphot --inject` attenuation calibration (`--mode attenuation`).
   - [`vet_brightenings.py`](../python/roman_wfi06_wfi08/vet_brightenings.py) — Stage-by-stage trace of all 8 `wfi06` Skydex `slow-events.csv` controls, `F146 = 21.4–22.7` slow dip-vs-bump symmetry measurement, and 1-harmonic wave vs single Gaussian bump comparison.
   - [`fit_two_visit_ebs.py`](../python/roman_wfi06_wfi08/fit_two_visit_ebs.py) — Joint BJD_TDB two-visit harmonic period fitter, cycle-alias enumerator (`Δχ² <= 9` and `<= 25`), `2P` unequal-minima check, and `verify.py`-style out-of-sample Nov 17 predictor.
   - [`measure_third_visit.py`](../python/roman_wfi06_wfi08/measure_third_visit.py) — Program 1006 `F146` third-visit forced photometry, image checks, and quiet-star negative controls for the 68 two-visit EBs (§6.1).
   - **What these scripts do not cover yet:** they do not run from start to finish. `scan_nov17_direct.py` does not save the per-star Nov 17 table that `fit_two_visit_ebs.py` reads as `--nov17-wfi06` and `--nov17-wfi08`. `fit_two_visit_ebs.py` also needs a starting `dip_period` column, which the committed CSV does not have (`p_joint_d` can take its place). The steps that made the shortlists and direct-image measurements read by `vet_brightenings.py` are not included.
   - **Checked in review:** the dip and bump counts, the detection strengths of all 8 controls and the Nov 29–30 recovery table came out the same from a fresh reduction. A separate fit with its own Nov 17 photometry agrees with all 68 periods within `Δχ² = 9`.
2. **Software versions:** All reductions used `main` commit `0eec575` (containing PR #55 `diffphot` missed-dither fix `4c015c7`, PR #52 pixel-phase fix, and `gaiaphot` `single_events` / `microlens` Python bindings with `difference_flux=True/False`).
3. **Cadence stride:** Nov 29–30 was reduced at `--every 4` (`162` exposures, `~7.8 min` median spacing) and Nov 17 at `--every 2` (`108` exposures, `~3.8 min` spacing). Sub-15-minute spikes (`t_E < 0.25 h`) are therefore only partially sampled (`33%–35%` light-curve recovery at `t_E = 0.25 h`).
4. **Zero-point & magnitude convention:** `diffphot` `ref_flux` is calibrated in μJy (`F146_AB = 23.90 − 2.5 log10(ref_flux)`). Direct L2 forced-aperture fluxes are cross-matched per exposure against isolated Nov 29 catalog stars to maintain a common `F146` scale.
5. **Prior-art timestamp:** All external and Skydex comparisons reflect archive states on **30 December 2026 UTC** (`macrogrants/skydex` through commit `64b952fbb`); re-checking Skydex on the day of any future posting remains mandatory.
