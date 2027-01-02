# Roman Program 1018 & 1006 Multi-SCA LMC Bar Search (`wfi13` + `wfi04`)

**Research report · 2026-12-30 · Roman WFI LMC Bar (CAR 166 · Detectors `wfi13` & `wfi04`)**

This report extends our full-star Roman Program 1018/1006 image-subtraction and three-visit confirmation pipeline ([docs/roman-lmc-search.md](roman-lmc-search.md)) from `wfi01` (**350,491** stars; live Skydex entry [roman-lmc-wfi01-faint-eclipsing-binaries](https://skydex.org/roman-lmc-wfi01-faint-eclipsing-binaries)) to **two additional unsearched WFI detectors**—**`wfi13`** (**346,897** stars) and **`wfi04`** (**327,597** stars)—bringing our cumulative searched LMC bar sample to **1,024,985 stars** across three detectors, using our PR #52 dither-step-corrected `diffphot` pixel-phase model (`crates/diffphot/src/phase.rs`).

> **Status discipline ([science.md](science.md)):** Every object reported here is a photometric **candidate**, not a spectroscopically confirmed binary. Across `wfi13` and `wfi04`, **95** blind candidates passed initial three-visit confirmation (`36` on `wfi13`, `59` on `wfi04`). A complete **23-source prior-art audit** with zero mirror gaps (including ESA Gaia DR4 TAP across both SCAs, NED TAP, Hubble Catalog of Variables `J/A+A/630/A92/tableb2`, JWST Wang et al. 2025, live Skydex through 2026-12-30 05:39 UTC, newest Zenodo Roman LMC catalogs, `vishnu597`, and an in-memory positional-only overlap check against all 13,295 `scope-ml/roman` coordinates) removed **29** listed or unvetted-list overlaps, leaving **66** unlisted candidates. Visual inspection of their phase folds and `REF`/`DIFF` cutouts rejected **1** noisy edge stamp, leaving **65** visually checked unlisted three-visit eclipsing binary candidates ([findings/roman_lmc_wfi13_wfi04_three_visit.csv](../findings/roman_lmc_wfi13_wfi04_three_visit.csv)). Applying our gold gate (**`0 / 453`** Nov 17 and **`0 / 518`** Program 1006 quiet controls passing) yields **42 three-visit gold faint eclipsing binary candidates** (**21** on `wfi13`, **21** on `wfi04`), [posted on Skydex](https://skydex.org/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries) on 30 December 2026 UTC ([our copy](../findings/skydex/findings/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries.md)).

## 1. 18-SCA Overlap and Prior-Art Survey

Before running new detectors, we indexed all **15,570** Program 1018 L2 exposures (`r0101802001001` Nov 29–30 and `r0101801003001` Nov 17) and **13,392** Program 1006 LMC L2 exposures (Nov 9–10, all 8 filters `F062`–`F213`) from MAST CAOM and cross-matched all 18 WFI footprints against the full-field OGLE-III/IV, ESO VMC DR7, Gaia DR3, Hubble Catalog of Variables (`J/A+A/630/A92/tableb2`, 758 variables—all strictly on `wfi01`), JWST Wang et al. (2025, strictly on `wfi01`), and all **56,397** LMC rows across 85 live Skydex slugs:

| SCA | Center RA, Dec (deg) | Bar sep | Nov 17 overlap | P1006 `F146` | Joint 3-visit | Filters ≥50% | HCV rows | JWST rows |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `wfi03` | 79.743, -69.421 | 0.520° | 84.2% | 88.9% | **77.7%** | 3/8 | 0 | 0 |
| `wfi04` **← selected** | 80.679, -69.377 | 0.386° | 73.1% | 89.0% | **73.1%** | 6/8 | 0 | 0 |
| `wfi13` **← selected** | 80.354, -69.768 | 0.187° | 76.0% | 93.5% | **71.4%** | 3/8 | 0 | 0 |
| `wfi14` | 79.950, -69.726 | 0.328° | 81.2% | 83.2% | **66.0%** | 6/8 | 0 | 0 |
| `wfi06` | 79.927, -69.299 | 0.566° | 78.0% | 77.0% | **63.7%** | 6/8 | 0 | 0 |
| `wfi12` | 79.630, -69.551 | 0.483° | 74.5% | 77.7% | **63.6%** | 1/8 | 0 | 0 |
| `wfi05` | 80.281, -69.336 | 0.470° | 72.4% | 74.6% | **58.1%** | 5/8 | 0 | 0 |
| `wfi10` | 80.389, -69.630 | 0.215° | 79.0% | 38.4% | **37.6%** | 1/8 | 0 | 0 |
| `wfi01` (live entry) | 80.499, -69.500 | 0.290° | 90.6% | 42.1% | **35.9%** | 4/8 | 758 | 5304 |

*(For `wfi01`, `758` is the HCV `tableb2` variable count and `5,304` is the full VizieR `J/ApJS/279/56` catalog, which contains `304` periodic variables.)*

*(Table counts for HCV and JWST are full-catalog rows in `wfi01`; the variable subsets are `758` HCV variables in `tableb2` and `304` JWST periodic variables in Wang et al. 2025.)*

We selected **`wfi13`** and **`wfi04`** because:
1. Both sit in the top three of all 18 SCAs for joint three-visit overlap (**71.4%** on `wfi13`, **73.1%** on `wfi04`, vs 35.9% on `wfi01`), with **93.5%** and **89.0%** Program 1006 `F146` coverage.
2. **`wfi13`** is the single closest detector to the LMC bar center (`0.187°`) and is confirmed in Program 1006 on **100% independent detectors** (`wfi14`, `wfi15`).
3. **`wfi04`** enjoys 6 of 8 Program 1006 filters at ≥50% overlap and very sparse prior non-25k Skydex coverage.
4. Neither detector overlaps the Hubble Catalog of Variables (`0` rows), JWST Wang et al. (2025, `0` rows), or `@palvimaki`'s `roman-lmc-three-visits` (`wfi14`/`wfi12`/`wfi06`, `0` rows).

## 2. Pipeline Execution and Calibrations (`wfi13` + `wfi04`)

Both SCAs were reduced with the PR #52 dither-step-corrected `diffphot` binary (`build-ref` + `subtract --batch-size 4 --max-events 2000`, uniform `--every 4` stride → 162 exposures over 21.11 h), followed by blind `gaiaphot` NUFFT Lomb-Scargle + two-band FFA, range-truncated streaming forced aperture photometry (`r_ap = 1.5, 2.0 px`, zero persistent raw ASDF storage) on Nov 17 and Program 1006, and direct Roman L4 `psf_flux` calibration:

| Stage | `wfi13` | `wfi04` | Combined / Notes |
| --- | ---: | ---: | --- |
| Nov 29–30 stars searched (`diffphot`) | **346,897** (223 s) | **327,597** (213 s) | **674,494** new stars (**1,024,985** with `wfi01`) |
| Saved `diffphot` events | 1,482 (`1,446` var, `36` tran) | 1,358 (`1,312` var, `46` tran) | 2,840 events with `(42×42×162)` `REF`/`SCI`/`DIFF` cubes |
| Blind isolated unlisted periodic dips | 168 | 135 | NUFFT LS (~10 s/SCA) + two-band FFA (~10 s/SCA) |
| Nov 17 streaming confirmation | 72 frames (`wfi13, wfi14`) | 36 frames (`wfi04`) | 15,209 + 13,779 measurements (`1.26%–1.27%` ZP scatter) |
| Program 1006 8-filter streaming | 49 frames (`wfi14, wfi15`) | 57 frames (`wfi01, wfi04`) | `F062`–`F213`; L4 PSF ZP scatter **`1.14%–1.86%`** (`wfi13`), **`0.76%–1.65%`** (`wfi04`) |
| Raw 3-visit gold candidates | 36 | 59 | 95 total before 23-source external audit |
| Surviving truly unlisted 3-visit gold | 29 | 37 | **66** after removing 29 external/unvetted/Gaia DR4 hits |
| Visually checked candidates | 29 / 29 | 36 / 37 (`#04` rejected) | **65** saved in `findings/roman_lmc_wfi13_wfi04_three_visit.csv` |
| **Gold sample** | **21** | **21** | **42** posted on Skydex (`0/453` Nov 17, `0/518` P1006 FP) |

### Positive and negative controls
- **OGLE-IV 10-year positive-control period accuracy:** On known OGLE-IV variables recovered across all three Roman visits (`r17 >= 0.7`, `r09 >= 0.7`), our 20.5-day three-visit phase locks recover published 10-year OGLE-IV periods to **`0.0046%`** median relative error on `wfi13` (max `0.023%`) and **`0.0247%`** median relative error on `wfi04` (max `0.077%`).
- **Negative controls (971 ordinary field stars across `wfi13` + `wfi04`):** Scoring every quiet reference star identically with our 6-harmonic out-of-sample verifier (`verify.py`) yields:
  - **Nov 17 `F146` (`n = 453`):** median MAD **`1.54%`**, max `Δχ² = 18.68` → **`0 / 453 (0.00%)`** pass `Δχ² >= 20` (and `0 / 453` pass our `Δχ² >= 75` target gate).
  - **Program 1006 `F146` (`n = 518`):** median MAD **`2.94%`**, max `Δχ² = 26.67` → **`0 / 518 (0.00%)`** pass our `r09 >= 0.75, Δχ² >= 28.0` target gate (and `0 / 518` pass `Δχ² >= 28.0` alone).

### Positive-pulse / short-brightening channel (null result)
Sign-flipped FFA and transient brightening checks across all 674,494 stars on `wfi13` and `wfi04` yielded **zero** confirmed short microlensing-like outbursts. The strongest single-visit brightener on `wfi04` (`161192902068986`, `+116%` step during `obs 003` with only `54/162` unflagged Nov 29 frames) is completely flat on both Nov 17 (`34` frames, `flux15 = 8.4–10.4`) and Program 1006 `F146` (`15` frames, `flux15 = 8.7–10.6`), confirming a single-visit detector/flagging artifact.

## 3. Complete 23-Source Prior-Art Audit

All 95 raw three-visit gold candidates were cross-matched on **30 December 2026** against 23 classical catalogues, space-based variable catalogs, and public Roman LMC lists with **zero mirror gaps** (ESA Gaia DR4 TAP succeeded on both `wfi13` and `wfi04`, and NED TAP succeeded on both fields). Hits occurring exclusively in `vishnu597` or `scope-ml/roman` are labeled `unvetted` and excluded conservatively from the `truly_unlisted` pool; `scope-ml/roman` was checked strictly in memory for positional overlap only (no rows, labels, or fields saved or copied):

| Category | Source | Coverage | Removed from 95 raw gold | Min sep to 42 gold |
| --- | --- | --- | ---: | ---: |
| classical_optical | OGLE-IV LMC | 8181 rows across full 18-SCA Program 1018 box | 0 | `5.53"` |
| classical_optical | OGLE-III LMC | 17004 rows across full 18-SCA Program 1018 box | 0 | `5.51"` |
| classical_ir | ESO VMC DR7 | 11303 varCat_V3 + typed RR Lyrae/Cepheid/ECL/AGB tables | 0 | `5.63"` |
| classical_optical | Gaia DR3 Variability | 9623 vari + 651 VizieR I/358/veb + I/357/tbooc in WFI13/WFI04 | 0 | `5.45"` |
| classical_optical | Gaia DR4 TAP (VARIABLE) | 25007 VARIABLE rows across WFI13 (12177) + WFI04 (12830); 5 bright hits <=0.30" removed | 5 | `0.96"` |
| classical_optical | AAVSO VSX | 2216 VizieR B/vsx/vsx rows across WFI13 (1155) + WFI04 (1061) | 0 | `>1.50"` |
| classical_database | SIMBAD (IDIA TAP) | 1588 rows across WFI13 (821) + WFI04 (767) | 0 | `>1.50"` |
| classical_optical | MACHO Variables | 536 VizieR II/247/machovar rows across WFI13 (257) + WFI04 (279) | 0 | `>1.50"` |
| classical_optical | EROS-2 Variables | 2386 rows (J/A+A/536/A60 & 566/A43) across WFI13 + WFI04 | 0 | `>1.50"` |
| classical_optical | ASAS-SN Variables | 23 VizieR II/366/catv2021 rows across WFI13 + WFI04 | 0 | `>1.50"` |
| classical_database | NED (objdir TAP) | 4495 rows across WFI13 (2240) + WFI04 (2255) | 0 | `1.54"` |
| space_ir_pre_roman | JWST Wang et al. (2025) | 5304 rows (VizieR J/ApJS/279/56; footprint on WFI01 only) | 0 | `135.47"` |
| space_optical_pre_roman | Hubble Catalog of Variables (Bonanos+ 2019) | 758 variables (VizieR J/A+A/630/A92/tableb2; footprint on WFI01 only) | 0 | `154.63"` |
| roman_public | Skydex (all live LMC entries incl. PR #5511) | 56397 LMC rows across 85 live slugs + PR #5511 (5 hits <=1.5" removed) | 5 | `1.86"` |
| roman_public | Skydex roman-lmc-wfi01-faint-eclipsing-binaries (ours) | 18 stars posted 2026-12-30 UTC on WFI01 | 0 | `63.31"` |
| roman_public | Cao et al. (Zenodo) | zenodo.25146633 (45594 LMC rows) & 25148215 (22 rows) | 0 | `1.86"` |
| roman_public | Prashanth BN (Zenodo) | 25740149/25736734/25735643/25694611/25692374/25651786/25661008 + earlier (5 hits removed) | 5 | `3.12"` |
| roman_public | Nicholas Hernandez (Zenodo) | zenodo.25522371: `candidates.csv` (440 rows) and `candidates_shape_cut.csv` (433 rows; 1 hit at 0.02" removed) | 1 | `2.99"` |
| roman_public_unvetted | vishnu597 (Hugging Face) | 4076 rows (CC0; 6 unvetted hits <=1.5" removed) | 6 | `1.99"` |
| roman_public_unvetted | scope-ml/roman (GitHub) | 13295 in-memory LMC positions (positional overlap check only; 7 unvetted hits <=1.5" removed) | 7 | `1.98"` |
| roman_public | N. M. Kamat (Zenodo) & 25637048 | zenodo.25114896 (ROUS-LMC-0001) + zenodo.25637048 observing list | 0 | `>60.0"` |
| roman_public | pmcao/illinisky & aeterna-sky-monitor (GitHub) | all tables with LMC coordinates | 0 | `267.32"` |
| classical_optical | DECam LMC variables (Franco et al. 2023) | 1266 rows (VizieR J/other/NewA/103.J2043); stars around WFI04, none near the south and west of WFI13, so WFI13 may not be fully covered | 0 | `221.31"` |

`Roman J052235.78-692008.6` passed every test below but is not new: Nicholas Hernandez listed it on 22 December as `RLMC-3742`. The "Nearest prior" column in section 4 leaves out Gaia DR4 `VARIABLE` sources; with them the nearest is 0.96" away (median 1.98"), each a different, brighter star.

## 4. Visual Vetting and the 42 Gold Candidates

The unlisted candidates were visually inspected across 12 contact sheets displaying side-by-side `1×` and `2×` three-visit phase folds alongside `2.75" × 2.75"` `REF` and peak-eclipse `DIFF` stamps. One candidate (`wfi04` `161289782069040`) was rejected due to a noisy checkerboard difference stamp (`dipole_ratio = 0.54`). The remaining **65** show a clean difference centred on the star (`dipole_ratio <= 0.19`).

Applying our gold criteria—`r_nov17 >= 0.85`, `Δχ²_nov17 >= 75`, `r_p1006_f146 >= 0.75`, `Δχ²_p1006_f146 >= 28.0`, `alias_dchi2_gap >= 30.0`, `DIFF Δr <= 0.25 px` (measured from exact catalog coordinates to the stacked negative-PSF Gaussian center), and `min_prior_sep >= 1.80"`—yields **42 gold candidates** (**21** on `wfi13`, **21** on `wfi04`). The Program 1006 limit of 28 is just above the highest quiet star (26.67), so candidates near it are the least certain:

- **Brightness & completeness gain:** `F146 = 21.60–24.83` AB (median `23.20` AB), `flux_rank = 36,526–318,441` (median `171,435`), extending **0.72 mag fainter** than our `wfi01` sample (`24.11` AB).
- **Astrometric lock:** `DIFF Δr = 0.006–0.230 px` (median **`0.096 px = 10.5 mas`**), 0 dipoles.
- **Colours:** **33 / 42** have both `F062` and `F158`, from 1 to 3 images each at an unknown point of the cycle. Values down to -0.64 are too blue for the faint dwarfs these would be, so the colours do not show what kind of stars these are.

![Roman WFI13 and WFI04 three-visit candidates, period against brightness, and quiet control separation](assets/roman-lmc-wfi13-wfi04-overview.png)

### Standout highlights
- **`Roman J052145.72-694500.6` (`wfi13`, `F146 = 23.01` AB, `P = 0.270728` d = `6.50` h):** Lead unequal-minima eclipsing binary (`37%` primary, `31%` secondary—fixing the true orbital period unambiguously), confirmed across **3 visits** (`r17 = 0.986`, `Δχ²_17 = 1,250`; `r09 = 0.984`, `Δχ²_09 = 280.5` on independent detectors `wfi14`/`wfi15`; `DIFF Δr = 0.08 px`).
- **`Roman J052240.12-692338.7` (`wfi04`, `F146 = 22.93` AB, `P = 0.311632` d = `7.48` h):** Strongest Program 1006 confirmation in the sample (`r09 = 0.964`, **`Δχ²_09 = 492.8`**, `alias Δχ² = 566.6`, **`DIFF Δr = 0.033 px = 3.6 mas`**).
- **`Roman J052255.57-692135.0` (`wfi04`, `F146 = 24.83` AB, `F062 - F158 = +1.22`, `P = 0.203553` d = `4.89` h):** Faintest, reddest, and shortest-period system in our entire multi-SCA survey—a **24.83-magnitude, 4.89-hour, 60%-deep** red contact binary candidate detected in all 8 Roman filters right at the ~5-hour period cutoff (`r17 = 0.930`, `r09 = 0.950`, `DIFF Δr = 0.08 px`, `2.98"` from nearest prior variable).
- **`Roman J052056.33-694435.3` (`wfi13`, `F146 = 23.67` AB, `P = 0.268850` d):** Deepest eclipses in the sample (`62.9%` primary and `52%` secondary unequal minima, `r17 = 0.976`, `r09 = 0.953`, across 3 detectors `wfi13/14/15`).
- **Detached and unequal-minima systems:** Five narrow detached eclipsing binaries (J052225.44-692242.0, J052252.04-691941.0, J052230.84-692528.6, J052203.15-694340.3, J052242.62-692138.6) and six unequal-minima detached/Beta Lyrae binaries (`Roman J052104.77-694504.6`, `Roman J052046.95-694709.7`, `Roman J052208.87-692527.6`, `Roman J052233.15-692536.3`, `Roman J052143.08-694255.9`, plus `Roman J052224.69-692206.4` in the held-back list).

### Complete 42-star three-visit gold catalogue

| Designation | SCA | `source_id` | RA, Dec (deg) | `F146` (AB) | `F062 − F158` | `P` (d) | Depth | `r17` / `Δχ²_17` | `n09` / `r09` / `Δχ²_09` | Alias Δχ² | `DIFF Δr` (px) | Nearest prior | Morphology |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `Roman J052145.72-694500.6` | `wfi13` | `160881002024982` | `80.440501, -69.750176` | 23.01 | -0.64 | 0.270728 | 37.1% | 0.986 / 1,250 | 10 / 0.984 / 280.5 | 126.3 | 0.08 | 3.21" | Unequal-minima contact/semi-detached EB |
| `Roman J052240.12-692338.7` | `wfi04` | `161334322060592` | `80.667166, -69.394072` | 22.93 | +0.23 | 0.311632 | 34.5% | 0.981 / 1,446 | 13 / 0.964 / 492.8 | 566.6 | 0.03 | 3.46" | Contact binary (W UMa) |
| `Roman J052255.57-692135.0` | `wfi04` | `161463102064027` | `80.731552, -69.359723` | 24.83 | +1.22 | 0.203553 | 60.2% | 0.930 / 257 | 11 / 0.950 / 62.6 | 102.2 | 0.08 | 2.98" | Contact binary (W UMa) |
| `Roman J052225.44-692242.0` | `wfi04` | `161211982062166` | `80.605998, -69.378331` | 22.87 | +0.17 | 0.602308 | 37.3% | 0.874 / 1,599 | 12 / 0.867 / 418.9 | 174.9 | 0.20 | 8.12" | Detached narrow eclipse (P or 2P) |
| `Roman J052252.04-691941.0` | `wfi04` | `161433642067193` | `80.716827, -69.328061` | 22.84 | +0.23 | 0.335645 | 26.2% | 0.940 / 408 | 12 / 0.899 / 282.7 | 310.0 | 0.08 | 7.83" | Detached narrow eclipse (P or 2P) |
| `Roman J052100.63-694449.4` | `wfi13` | `160505242025295` | `80.252623, -69.747047` | 22.57 | +0.15 | 0.316562 | 34.8% | 0.988 / 1,080 | 13 / 0.928 / 267.3 | 419.6 | 0.18 | 5.09" | Contact binary (W UMa) |
| `Roman J052258.09-692254.5` | `wfi04` | `161484122061818` | `80.742061, -69.381815` | 22.50 | +0.00 | 0.342599 | 29.2% | 0.979 / 1,036 | 9 / 0.920 / 257.4 | 282.7 | 0.20 | 4.35" | Contact binary (W UMa) |
| `Roman J052102.38-694331.4` | `wfi13` | `160519802027461` | `80.259908, -69.725389` | 22.55 | -0.29 | 0.349595 | 33.8% | 0.978 / 1,036 | 12 / 0.949 / 229.3 | 312.1 | 0.07 | 2.25" | Contact binary (W UMa) |
| `Roman J052230.84-692528.6` | `wfi04` | `161257002057538` | `80.628508, -69.424613` | 23.51 | +0.27 | 0.376252 | 29.3% | 0.947 / 113 | 16 / 0.971 / 188.8 | 135.8 | 0.01 | 6.59" | Detached narrow eclipse (P or 2P) |
| `Roman J052251.55-692201.0` | `wfi04` | `161429602063305` | `80.714808, -69.366943` | 24.13 | +0.53 | 0.219269 | 51.3% | 0.957 / 358 | 12 / 0.940 / 179.2 | 233.0 | 0.06 | 7.46" | Contact binary (W UMa) |
| `Roman J052209.58-692102.0` | `wfi04` | `161079842064945` | `80.539923, -69.350549` | 23.93 | +0.52 | 0.246033 | 47.2% | 0.970 / 429 | 13 / 0.952 / 177.9 | 209.0 | 0.01 | 5.30" | Contact binary (W UMa) |
| `Roman J052056.33-694435.3` | `wfi13` | `160469402025686` | `80.234709, -69.743133` | 23.67 | — | 0.268850 | 62.9% | 0.976 / 883 | 12 / 0.953 / 165.7 | 287.6 | 0.17 | 3.81" | Unequal-minima contact/semi-detached EB |
| `Roman J052223.35-691834.5` | `wfi04` | `161194562069041` | `80.597290, -69.309581` | 23.24 | +0.34 | 0.271051 | 31.4% | 0.968 / 510 | 14 / 0.947 / 157.3 | 197.7 | 0.14 | 1.94" | Contact binary (W UMa) |
| `Roman J052231.96-692414.2` | `wfi04` | `161266362059605` | `80.633183, -69.403943` | 23.15 | -0.51 | 0.297229 | 36.2% | 0.973 / 506 | 12 / 0.960 / 143.7 | 245.4 | 0.18 | 1.99" | Contact binary (W UMa) |
| `Roman J052224.85-692044.2` | `wfi04` | `161207082065439` | `80.603546, -69.345605` | 23.56 | +0.41 | 0.273207 | 40.3% | 0.967 / 498 | 12 / 0.964 / 138.2 | 284.5 | 0.05 | 4.55" | Contact binary (W UMa) |
| `Roman J052103.12-694333.5` | `wfi13` | `160525982027403` | `80.262998, -69.725964` | 23.49 | +0.05 | 0.260229 | 35.3% | 0.968 / 374 | 12 / 0.902 / 120.7 | 110.8 | 0.10 | 5.69" | Contact binary (W UMa) |
| `Roman J052057.71-694246.5` | `wfi13` | `160480902028708` | `80.240453, -69.712912` | 22.51 | -0.10 | 0.320856 | 30.0% | 0.987 / 517 | 14 / 0.907 / 110.7 | 276.0 | 0.01 | 3.81" | Contact binary (W UMa) |
| `Roman J052251.01-692143.1` | `wfi04` | `161425062063803` | `80.712538, -69.361964` | 23.81 | +0.03 | 0.246088 | 41.7% | 0.953 / 387 | 12 / 0.954 / 90.7 | 104.1 | 0.17 | 6.62" | Contact binary (W UMa) |
| `Roman J052128.32-694426.9` | `wfi13` | `160736002025918` | `80.368007, -69.740814` | 23.84 | +0.36 | 0.275036 | 51.1% | 0.960 / 326 | 12 / 0.963 / 81.8 | 224.6 | 0.23 | 3.80" | Contact binary (W UMa) |
| `Roman J052223.55-692257.7` | `wfi04` | `161196222061730` | `80.598118, -69.382698` | 23.22 | +0.08 | 0.271532 | 38.5% | 0.858 / 77 | 13 / 0.901 / 81.6 | 89.5 | 0.21 | 5.63" | Contact binary (W UMa) |
| `Roman J052302.48-692116.0` | `wfi04` | `161520662064556` | `80.760337, -69.354432` | 23.50 | +0.85 | 0.252213 | 27.3% | 0.931 / 304 | 7 / 0.980 / 64.7 | 91.8 | 0.15 | 5.54" | Contact binary (W UMa) |
| `Roman J052134.89-694523.6` | `wfi13` | `160790722024345` | `80.395364, -69.756546` | 23.44 | +0.73 | 0.262193 | 36.4% | 0.970 / 290 | 8 / 0.977 / 60.3 | 90.9 | 0.13 | 10.95" | Contact binary (W UMa) |
| `Roman J052053.53-694355.7` | `wfi13` | `160446122026785` | `80.223062, -69.732147` | 22.48 | — | 0.350884 | 44.8% | 0.986 / 2,989 | 12 / 0.849 / 59.7 | 122.3 | 0.03 | 3.48" | Contact binary (W UMa) |
| `Roman J052104.77-694504.6` | `wfi13` | `160539762024872` | `80.269883, -69.751277` | 23.39 | — | 0.408688 | 43.1% | 0.931 / 117 | 10 / 0.971 / 57.3 | 137.4 | 0.16 | 6.44" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052058.71-694321.2` | `wfi13` | `160489242027744` | `80.244621, -69.722551` | 23.20 | — | 0.263296 | 35.5% | 0.958 / 237 | 12 / 0.954 / 55.3 | 91.6 | 0.12 | 4.76" | Unequal-minima contact/semi-detached EB |
| `Roman J052043.82-694529.8` | `wfi13` | `160365122024171` | `80.182569, -69.758289` | 22.85 | -0.58 | 0.318359 | 31.0% | 0.955 / 256 | 11 / 0.952 / 53.3 | 60.8 | 0.23 | 5.79" | Unequal-minima contact/semi-detached EB |
| `Roman J052218.87-692441.0` | `wfi04` | `161157282058860` | `80.578644, -69.411393` | 23.79 | — | 0.251063 | 39.6% | 0.961 / 338 | 13 / 0.926 / 52.7 | 91.6 | 0.02 | 3.15" | Contact binary (W UMa) |
| `Roman J052154.93-694541.7` | `wfi13` | `160957722023842` | `80.478860, -69.761580` | 22.95 | +0.84 | 0.257911 | 45.6% | 0.922 / 193 | 9 / 0.939 / 51.5 | 137.1 | 0.03 | 3.12" | Contact binary (W UMa) |
| `Roman J052203.15-694340.3` | `wfi13` | `161026262027214` | `80.513132, -69.727855` | 22.54 | -0.09 | 0.464648 | 20.2% | 0.937 / 616 | 8 / 0.865 / 46.2 | 121.4 | 0.04 | 5.01" | Detached narrow eclipse (P or 2P) |
| `Roman J052208.87-692527.6` | `wfi04` | `161073942057567` | `80.536970, -69.424327` | 22.11 | -0.21 | 0.367652 | 18.5% | 0.968 / 778 | 14 / 0.866 / 44.5 | 187.9 | 0.05 | 2.63" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052248.38-691954.0` | `wfi04` | `161403122066834` | `80.701566, -69.331658` | 23.99 | +0.95 | 0.232177 | 48.1% | 0.945 / 443 | 12 / 0.892 / 42.2 | 100.6 | 0.17 | 6.29" | Unequal-minima contact/semi-detached EB |
| `Roman J052230.62-692424.8` | `wfi04` | `161255122059311` | `80.627566, -69.406886` | 23.52 | +0.58 | 0.260831 | 30.2% | 0.971 / 379 | 11 / 0.847 / 42.0 | 37.3 | 0.09 | 5.45" | Contact binary (W UMa) |
| `Roman J052046.95-694709.7` | `wfi13` | `160391222021396` | `80.195620, -69.786031` | 21.60 | — | 0.707972 | 22.4% | 0.942 / 1,946 | 8 / 0.786 / 41.2 | 150.0 | 0.12 | 3.43" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052053.43-694328.0` | `wfi13` | `160445282027554` | `80.222644, -69.724458` | 23.22 | — | 0.250609 | 26.1% | 0.957 / 382 | 13 / 0.879 / 40.4 | 90.8 | 0.03 | 5.53" | Contact binary (W UMa) |
| `Roman J052142.46-694449.3` | `wfi13` | `160853782025297` | `80.426898, -69.747023` | 22.62 | — | 0.327949 | 45.9% | 0.989 / 2,156 | 10 / 0.916 / 38.0 | 368.0 | 0.16 | 3.89" | Unequal-minima contact/semi-detached EB |
| `Roman J052103.32-694627.2` | `wfi13` | `160527682022576` | `80.263842, -69.774231` | 23.08 | -0.32 | 0.261273 | 20.0% | 0.932 / 244 | 11 / 0.791 / 38.0 | 55.1 | 0.13 | 3.62" | Contact binary (W UMa) |
| `Roman J052233.15-692536.3` | `wfi04` | `161276242057326` | `80.638128, -69.426739` | 23.14 | — | 0.548308 | 23.8% | 0.950 / 128 | 13 / 0.886 / 35.6 | 71.0 | 0.14 | 3.53" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052304.37-692223.3` | `wfi04` | `161536422062686` | `80.768218, -69.373137` | 23.16 | -0.14 | 0.254703 | 23.4% | 0.967 / 418 | 7 / 0.886 / 35.2 | 107.1 | 0.02 | 5.17" | Contact binary (W UMa) |
| `Roman J052125.69-694639.9` | `wfi13` | `160714062022225` | `80.357037, -69.777741` | 23.47 | +0.01 | 0.253931 | 29.5% | 0.938 / 372 | 7 / 0.923 / 35.1 | 58.8 | 0.06 | 9.73" | Unequal-minima contact/semi-detached EB |
| `Roman J052042.81-694723.0` | `wfi13` | `160356702021028` | `80.178357, -69.789718` | 23.34 | -0.56 | 0.277255 | 38.0% | 0.979 / 819 | 7 / 0.964 / 30.3 | 119.1 | 0.05 | 1.86" | Contact binary (W UMa) |
| `Roman J052143.08-694255.9` | `wfi13` | `160858962028446` | `80.429488, -69.715534` | 23.20 | +0.22 | 0.586339 | 30.8% | 0.881 / 75 | 11 / 0.956 / 29.6 | 42.9 | 0.02 | 3.65" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052242.62-692138.6` | `wfi04` | `161355162063927` | `80.677581, -69.360730` | 23.12 | +0.46 | 0.441243 | 28.2% | 0.909 / 98 | 13 / 0.830 / 28.7 | 96.6 | 0.17 | 6.02" | Detached narrow eclipse (P or 2P) |

*(Note: `Δχ²_17` and `Δχ²_09` values above match the published Skydex verification bundle [`targets.csv`](../findings/skydex/findings/code/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries/targets.csv), which differ by up to `2.8` in `Δχ²_17` and `0.8` in `Δχ²_09` from [`findings/roman_lmc_wfi13_wfi04_three_visit.csv`](../findings/roman_lmc_wfi13_wfi04_three_visit.csv) due to light-curve CSV export rounding.)*

### Held-back candidates (23 stars)
Twenty-three additional unlisted three-visit candidates (`161260302057668`, `161107182059173`, `161015022059378`, `161129702068553`, `161205742063155`, `161507662060749`, `160428482025245`, `161115262067398`, `160986842021642`, `160822582025559`, `160975022060491`, `161447302064969`, `161214862062347`, `160765862019891`, `160911062026671`, `160378822024055`, `161222942065798`, `161375842061998`, `160428062021371`, `161373822062309`, `160879162025704`, `161470262057052`, `161172282061714`) are preserved with full metrics and exact hold reasons in [findings/roman_lmc_wfi13_wfi04_three_visit.csv](../findings/roman_lmc_wfi13_wfi04_three_visit.csv) (`tier = held_back_23`), held back from the Skydex entry because Program 1006 sampled mainly their baseline (`Δχ²_09 < 28`; one star, `Roman J052220.68-692258.3`, fails to repeat with `r09 = 0.22`, `Δχ²_09 = -8.2` and is downgraded to `weak` in companion PR #95), `alias_dchi2_gap < 30`, `DIFF Δr` fell between `0.25–0.40 px` (`Roman J052244.86-692236.9` at `0.251 px`), or `min_prior_sep` fell between `1.53"–1.75"`.

## 5. Skydex Entry and Reproduction

The 42 gold candidates were [posted on Skydex](https://skydex.org/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries) on 30 December 2026 UTC ([our copy](../findings/skydex/findings/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries.md)). Running `python3 findings/skydex/findings/code/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries/verify.py` reproduces all 42 three-visit out-of-sample confirmations and all 971 quiet-star negative-control calibrations directly from the committed CSVs.
