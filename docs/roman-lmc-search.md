# Roman Program 1018 LMC Variable Search and Two-Visit Confirmation

**Research report · 2026-12-29 · Roman WFI01 F146 (CAR 166)**

This note reports the end-to-end science run of the upgraded streaming image-subtraction pipeline (`diffphot build-ref` + `diffphot subtract`, PR #29) and fast period-search kernels (`gaiaphot lightcurves` NUFFT Lomb-Scargle + `gaiaphot.fast_fold` FFA, PR #28) on Roman Space Telescope commissioning Program 1018 in the Large Magellanic Cloud bar (`wfi01`, `F146`), together with closure of the external catalogue checks for the 300 legacy leads in [findings/input/lmc_variables.csv](../findings/input/lmc_variables.csv) and independent two-visit confirmation using the 17 November 2026 observation.

> **Status discipline ([science.md](science.md)):** The 84 periodic variables in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv) pass independent two-visit confirmation (12.1 days apart, +13° detector roll, independent forced-aperture photometry vs difference imaging) and on-star difference-image localization, and are **unlisted** in OGLE-IV, OGLE-III, ESO VMC DR7, Gaia DR3/DR4 and live Skydex (29 December 2026). **Unlisted is not the same as newly discovered**: CDS VSX/SIMBAD TAP endpoints were unreachable from this VM and must be checked before any external posting, and two-visit periods carry discrete 12.1-day cycle-count aliases (`P_k = ΔT / (N_0 + k)`) and `P` vs `2P` orbital-period ambiguity for equal-minima systems.

## 1. Legacy 300-lead catalogue closure

[findings/README.md](../findings/README.md) previously left 148 of the 300 legacy Roman 1018 LMC leads (`50,133`-star pre-PR #29 run) as not fully checked because OGLE and ESO VMC were unreachable. We queried live **OGLE-IV LMC** (443 entries in the WFI01 box, 438 with periods), **OGLE-III LMC** (907 entries, 889 with periods), **ESO VMC DR7** (`varCat_V3`: 570 rows plus typed RR Lyrae, Cepheid, AGB and QSO tables), **Gaia DR3** `vari_classifier_result` (611 rows), and **live Skydex** (`macrogrants/skydex`, 8,162 LMC rows on 29 December 2026).

In the crowded LMC bar (~0.5 Roman stars/arcsec²), a 1.5" cone pulls in ~3.5 unrelated field stars (matching the crowding limit documented in [science.md](science.md#the-same-star-in-two-catalogues)). We therefore enforce a **strict `<= 0.5"` counterpart match** (41 of 43 new OGLE-IV matches lie within `0.3"`), and audited all four borderline `0.5"–1.0"` matches individually by period and neighbour variability:

- **Accepted (`0.596"`):** `RLMC-161012782054292` matches `OGLE-LMC-ECL-48481` (`P = 0.70919 d`); its Roman FFA period `0.35488 d` equals `P / 2 = 0.35460 d` to `0.08%` while closer Roman stars (`0.23"`, `0.27"`) are non-variable (`LS power = 0.07`).
- **Rejected (`0.526"`):** `RLMC-160777322053368` sits `0.526"` from `OGLE-LMC-RRLYR-12629` (`P = 0.53627 d`), but the true counterpart is the brighter star `160776442053376` (`F146 = 19.79`, already in the 300-lead list) at `0.105"` with `LS = 0.517 d`.
- **Left as neighbour notes (`0.77"`):** `RLMC-161046742048853` (`0.766"` from `OGLE-LMC-ECL-32283`) and `RLMC-161222562053782` (`0.765"` from `VMC-DR7-varCat J052226.60-692743.31`) remain outside the strict `0.5"` cut.

| Status in [findings/ranked.csv](../findings/ranked.csv) | Before | After | Change |
| --- | ---: | ---: | ---: |
| `known` (OGLE-IV/III, VMC DR7, Gaia DR3/DR4, EROS-2) | 63 | **108** | +45 (+20 from `not checked`, +23 from `unvetted list`, +2 from `published`) |
| `published` (vetted Skydex entries) | 89 | **87** | -2 promoted to `known` |
| `unvetted list` (unvetted Skydex lists only) | 43 | **23** | -23 promoted to `known`, +3 new live Skydex matches |
| `unlisted` (checked, not in above catalogues) | 0 | **82** | +82 (48 `good`, 18 `fair`, 16 `weak`) |
| `not checked` | 105 | **0** | -105 (closed) |

Notable reclassifications among the legacy 300 leads:

- The highest-S/N featured variable in [findings/visuals/roman-lmc-variable/README.md](../findings/visuals/roman-lmc-variable/README.md) (`LMC-160930382053599`, S/N 119.1) is **`OGLE-LMC-ECL-13722`** (`0.127"`).
- The top two unchecked `transient` rows (`161380402051326`, S/N 65.8 and `161380282051325`, S/N 63.5) are a split detection pair of **`OGLE-LMC-ECL-14154`**.
- The highest-S/N unchecked `variable` row (`161093442047625`, S/N 92.0) is **`OGLE-LMC-ECL-13870`**.
- **Period check on the 67 short-period (`P <= 0.85 d`) `<= 0.5"` OGLE matches:** 60/67 (**89.6%**) match the published OGLE period (`44/67`) or its `P/2` eclipsing-binary harmonic (`16/67`) within the single-visit Rayleigh resolution (`Δf = 1/T = 1.14 d⁻¹`); one more matches `P/3`.

## 2. Upgraded 350,491-star search and Level-3 benchmark

We reduced the main 29–30 November 2026 visit (`r0101802001001`, `wfi01 f146`, uniform `--every 4` stride -> **162 exposures**, 21.11 hours, cadence `7.86 min`, 0 gaps > 29 min) with the PR #29 streaming pipeline and PR #28 period kernels:

| Stage | Command / Kernel | Scale | Wall time | Output |
| --- | --- | --- | ---: | --- |
| Reference model | `diffphot build-ref` | 162 frames, deg-4 TAN-SIP (`2.7e-7 px`), unbounded catalog | **66.2 s** | **350,491 stars** kept (7.0× legacy 50,133 cap) |
| Streaming subtraction | `diffphot subtract --batch-size 4 --max-events 2000` | 350,491 × 162 = **56.8M** measurements | **210.3 s** | **1,474 events** (`1,431` variable, `43` transient), 831 MB `flux.parquet`, 3.39 GB cutouts |
| Blind Lomb-Scargle | `gaiaphot lightcurves` (NUFFT) | All **350,491 stars** / 56.8M epochs | **12.4 s** | 4.40 s compute + 8.00 s I/O; 2,814 stars with `n >= 40` & `FAP < 1e-4` |
| Blind two-band FFA | `gaiaphot.fast_fold` (negative dips + positive pulses) | 3,918 pre-selected variable/dip stars | **8.7 s** | 140 clean isolated unlisted periodic dip candidates (`> 1.5"` known, `> 1.0"` Skydex, `> 5"` any known variable) |
| Nov 17 confirmation | `diffphot.read_roman` + `pixel_to_sky` + `photometry` | 514 targets × 108 frames (`r_ap = 1.5, 2.0 px`) | **139.6 s** | 50,874 independent aperture measurements (`0.5 s` barycentric sync, `0.50%` ZP scatter) |

### Event yield and slow-variable recovery

Of the **1,474** saved events (recovering 286/300 legacy leads within `0.5"`), **129** match known catalogues within `0.5"` (62 OGLE-IV, 34 Gaia DR3, 29 OGLE-III, 4 VMC DR7), **554** match Skydex within `1.0"` only, and **791** are unlisted (`763` variable, `28` transient; 121 steady non-linear coherent and 18 coherent slow/linear). Removing the 50,000-star cap shifted the median event magnitude from `F146 = 21.28` (legacy 300) to `22.04` (1,188 newly added events), reaching `F146 > 24`.

Events with a strong monotonic trend (`straight_line_share >= 0.70`, the slow-variable regime directly targeted by PR #29's slow-variable refit) increased **8.5×**, from **4** in the legacy 300 run to **34** (30 newly recovered: 5 known OGLE/Gaia variables, 3 Skydex-only, 26 unlisted).

### Level-3 known-object recovery on WFI01 (`<= 0.5"` counterparts)

| Catalogue & Class | On WFI01 | Legacy 300 | Upgraded 1,474 | Blind NUFFT LS (`FAP < 1e-4`) | Notes |
| --- | ---: | ---: | ---: | ---: | --- |
| OGLE-IV `RRab` | 41 | 40 (97.6%) | **40 (97.6%)** | 37 (90.2%) | High-amplitude pulsators |
| OGLE-IV `RRc` / `RRd` | 14 | 14 (100%) | **12 (85.7%)** | 13 (92.9%) | Overall RR Lyrae: 52/55 (94.5%) |
| OGLE-IV `dsct` (`singlemode`) | 20 | 3 (15.0%) | **17 (85.0%)** | **17 (85.0%)** | **5.7× gain** from unbounded catalog + refit |
| OGLE-IV `ecl` (`NC`) | 73 | 44 (60.3%) | **51 (69.9%)** | 51 (69.9%) | Remaining 22 mostly long-period detached EBs with no eclipse in 21.1 h |
| OGLE-III `EC` / `ESD` | 11 | 6 (54.5%) | **10 (90.9%)** | 9 (81.8%) | `EC`: 2/2 (100%); `ESD`: 8/9 (88.9%) |
| OGLE-III `ED` (detached) | 31 | 18 (58.1%) | **19 (61.3%)** | 18 (58.1%) | Single-visit geometric duty-cycle limit |
| OGLE-III LPVs (`Mira`/`OSARG`/`SRV`) | 51 | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | Bright AGB/RGB saturation + 20–400 d periods over 21.1 h |

On the 47 unique-counterpart OGLE-IV variables with periods inside our single-visit FFA band (`0.045–0.748 d`), **FFA outperformed Lomb-Scargle on eclipsing binaries** (**6/7 = 86%** vs **4/7 = 57%**), while Lomb-Scargle led slightly on sinusoidal δ Scuti stars (**15/18 = 83%** vs **14/18 = 78%**).

### Positive-pulse / short-brightening channel (null result)

Sign-flipped FFA and brightening cuts across all 350,491 stars returned **zero** short microlensing-like events passing two-visit vetting on WFI01. The top two positive-pulse candidates (`160803842045716` at `F146 = 20.53` and `161312702053545` at `F146 = 19.21`) are low-amplitude (1.5–4%) slow variables/drifts (`160803842045716` also varies slowly on Nov 17 with `r17 = 0.73`), consistent with the null result on WFI01 in Skydex `roman-lmc-short-brightening-event-search`.

## 3. Two-visit confirmation across 12.1 days and +13° roll

To apply Gate-4 confirmation independent of single-visit detector geometry and difference-imaging systematics, we reduced **108 exposures** (`--every 2`, 3.9 min cadence, 6.92 hours) from the earlier 17 November 2026 visit (`r0101801003001`, `wfi01 f146`, **12.1 days earlier** and rotated by **+13°** in `pa_v3`, `152.2°` vs `165.1°`) using independent WCS-inverted **forced aperture photometry** (`diffphot.read_roman` + `pixel_to_sky` + `photometry`, `r_ap = 1.5 px` for crowded faint targets, calibrated per frame to 300 quiet reference stars).

### Positive and negative controls

- **Negative controls (271 quiet field stars on Nov 17):** **`0 / 271 (0.00%)`** pass `nov17_coh > 0.50` and `chi2_red > 3` (median `nov17_coh = -0.522`, 95th percentile `-0.205`, because small sub-pixel aperture jitter produces anti-correlated adjacent residuals on constant stars).
- **Positive controls (28 OGLE-IV variables with `P <= 0.85 d`):** **24 / 28 (85.7%)** confirm across both visits, with **median `|ΔP / P| = 0.018%`** against 10-year published OGLE-IV periods (e.g., `OGLE-LMC-ECL-48547`: `2 * P_lock = 0.58706 d` vs `P_OGLE = 0.58706 d`, `0.001%` error; `OGLE-LMC-RRLYR-12885`: `0.57195 d` vs `0.57188 d`, `0.013%` error).

### Confirmed unlisted variable yield

Of the **126** blind unlisted periodic candidates from Nov 29 that fall inside the rotated Nov 17 WFI01 footprint:

- **84 / 126 (66.7%)** pass strict two-visit confirmation (`r17 >= 0.55`, `Δχ²_17 >= 30`, `nov17_coh >= 0.40`), and **95 / 126 (75.4%)** show strong/likely recurrence (`r17 >= 0.45`, `Δχ²_17 >= 15`).
- **75 / 84 (89.3%)** have `flux_rank > 50,000` (median `F146 = 22.69`, range `21.13–24.81`; 71 fainter than `22.0`, 25 fainter than `23.0`), meaning nearly nine in ten were **completely inaccessible under the legacy 50,000-star `diffphot` cap** and below the single-epoch sensitivity of OGLE, Gaia and VISTA VMC.
- **79 / 84** have saved `diffphot` difference cutouts, and **79 / 79 (100.0%)** pass strict on-star PSF bullseye localization (`Δr < 0.45 px`, `dipole_ratio < 0.25`, median **`Δr = 0.158 px` = `17 mas`**, max `0.433 px`, 0 dipoles).

![Roman Program 1018 LMC two-visit confirmed eclipsing binaries](assets/roman-lmc-two-visit-ebs.png)

### Showcase visually vetted two-visit unlisted eclipsing binaries

All 14 systems below were visually inspected across both light curves, phase-locked 12.1-day overlays, `REF`/`DIFF` stamps, and ESO VMC DR7 PSF catalogues (only `160910282047185` at `F146 = 21.58` is even detected in stacked VMC DR7 PSF photometry, at `J = 19.33, Ks = 18.72`; the fainter 11 have no VMC DR7 detection). The complete 84-star catalogue is saved in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv).

| `source_id` | RA, Dec (deg) | `F146` (AB) | Flux rank | `P_lock` (d) | Depth | `r17` | `Δχ²_17` | `DIFF Δr` (px) | Nearest known / Skydex | Morphology & period note |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- |
| `160750982052734` | `80.375491, -69.472657` | 22.51 | 108,557 | 0.17233 | 27.1% | 0.994 | 10,904 | 0.12 | 7.7" / 7.4" | W UMa contact EB (`2P = 0.34466 d`) |
| `160841262048338` | `80.420631, -69.516618` | 23.16 | 173,658 | 0.35424 | 34.2% | 0.984 | 8,011 | 0.19 | 7.7" / 3.9" | Faint unequal-minima EB (both minima seen on Nov 17) |
| `161058222045408` | `80.529115, -69.545912` | 22.93 | 148,927 | 0.17203 | 26.6% | 0.992 | 6,885 | 0.09 | 14.6" / 5.2" | W UMa contact EB (`2P = 0.34406 d`) |
| `161102902047015` | `80.551452, -69.529846` | 22.52 | 109,559 | 0.41786 | 22.6% | 0.985 | 6,352 | 0.28 | 7.3" / 6.2" | Narrow detached EB (`P = 0.41786 d` or `2P`) |
| `161102442051252` | `80.551228, -69.487472` | 22.44 | 102,043 | 0.22534 | 21.3% | 0.991 | 6,060 | 0.31 | 5.1" / 3.9" | Unequal-minima Beta Lyrae EB (`2P = 0.45068 d`) |
| `161116022046300` | `80.558010, -69.536997` | 22.03 | 68,764 | 0.22068 | 19.3% | 0.986 | 4,631 | 0.15 | 5.4" / 9.1" | Contact/semi-detached EB (`P = 0.22068 d` or `2P`) |
| `161252102044850` | `80.626055, -69.551493` | 22.92 | 147,879 | 0.16804 | 24.7% | 0.985 | 4,181 | 0.14 | 7.0" / 3.3" | W UMa contact EB (`2P = 0.33608 d`) |
| `160791602045296` | `80.395807, -69.547037` | 22.60 | 116,536 | 0.29739 | 26.8% | 0.977 | 3,477 | 0.15 | 18.1" / 8.2" | Unequal-minima Beta Lyrae EB (`2P = 0.59478 d`) |
| `161178282053133` | `80.589148, -69.468667` | 21.35 | 33,481 | *ladder* | 20.9% | 0.883 | 2,317 | 0.05 | 9.3" / 4.5" | Two-eclipse detached EB: `Δt = 12.22902 d`, `P = Δt / N` (`N = 1..16`) |
| `160738162055514` | `80.369088, -69.444855` | 21.28 | 31,007 | 0.68799 | 11.1% | 0.866 | 1,617 | 0.36 | 16.7" / 6.0" | Beta Lyrae EB (unequal minima + ellipsoidal, Nov 17 catches secondary) |
| **`161004502054487`** | `80.502251, -69.455121` | **24.15** | **273,406** | 0.28963 | **54.4%** | 0.955 | 1,075 | 0.16 | 8.2" / 8.2" | Very faint deep detached EB (`P = 0.28963 d` or `2P`, 3 eclipses Nov 29 + 1 Nov 17) |
| `161044822054403` | `80.522413, -69.455965` | 22.80 | 135,988 | 0.49535 | 20.1% | 0.947 | 1,038 | 0.17 | 14.8" / 6.4" | Narrow detached EB (`P = 0.49535 d` or `2P`) |
| `161166622045133` | `80.583310, -69.548664` | 21.91 | 60,878 | 0.39761 | 11.8% | 0.941 | 972 | 0.11 | 12.2" / 3.9" | Narrow detached EB (`P = 0.39761 d` or `2P`) |
| `160910282047185` | `80.455145, -69.528142` | 21.58 | 42,978 | 0.51982 | 10.3% | 0.846 | 520 | 0.14 | 6.2" / 6.3" | Unequal flat-bottomed total/annular EB (`2P = 1.03964 d`) |

**Standout highlights:**
- **`161004502054487` (`F146 = 24.15` AB, `flux_rank = 273,406`):** An isolated, 24.15-mag detached eclipsing binary with 54–70% deep sharp eclipses — 3 consecutive eclipses on Nov 29 and a matching 55% eclipse on Nov 17 (`r17 = 0.955, Δχ²_17 = 1,075, DIFF Δr = 0.16 px`).
- **`161178282053133` (`F146 = 21.35`, also an unlisted legacy lead `RLMC-161178282053133`):** Showed one clean 20.9%-deep detached eclipse on Nov 29 (`T_mid = 6177.09850` BJD-2455197.5) and a second full detached eclipse on Nov 17 (`T_mid = 6164.86948`, `Δt = 12.22902 d`), constraining its orbital period to the 16 unexcluded integer-cycle values `P = 12.22902 d / N` (`N = 1..16`, `0.764 d` to `12.229 d`).

Two additional visually vetted periodic EBs (`160760542057298` at `F146 = 21.59, P = 0.3421 d` and `160622802046005` at `F146 = 21.52, P = 0.3913 d`) fell just outside the rotated Nov 17 `wfi01` footprint (both pass Nov 29 `DIFF` bullseye vetting, `Δr = 0.34 px` and `0.09 px`, and remain strong single-visit candidates). Four additional single-eclipse detached candidates (`161303882053074`, `160691022047020`, `160814322049440`, `161246782049339`) were cleanly quiet during the 6.9-hour Nov 17 window, consistent with longer-period (`P > 1 d`) detached binaries.

## 4. Commissioning systematics discovered in `diffphot`

Two concrete instrumental/pipeline behaviours emerged during vetting and should be accounted for in future Roman runs:

1. **Dither-pattern baseline step on single-eclipse stars (`diffphot build-ref`):** Visit `r0101802001001` consists of three 7-hour sub-visits (`obs 1`, `obs 2`, `obs 3`), where `obs 1` and `obs 3` share Dither Pattern A while `obs 2` shifts to Dither Pattern B. When a real detached binary (including the known binary `OGLE-LMC-ECL-13870` = `161093442047625` and unlisted `161303882053074`, `161242502054366`, `161033462055036`) undergoes a single deep eclipse during `obs 1` or `obs 3` (Dither A), the eclipse pulls the degree-4 pixel-phase polynomial (`coef.f32`) down specifically at Dither A's `(dx, dy)` locus, inducing a **`+3%` to `+5%` baseline step** in `DIFF` during the other Dither-A sub-visit relative to `obs 2` (`+4.5%` in `DIFF` while raw `SCI` 11×11 flux is flat within 1%). Symmetrically, `161324302048992` (eclipsing during `obs 2`, Dither B) shows a `+5.4%` baseline elevation throughout out-of-eclipse `obs 2` relative to both `obs 1` and `obs 3`. Outlier-masked / iteratively sigma-clipped pixel-phase fitting in `build-ref` would eliminate this step.
2. **Smooth roll drift during Nov 17 (`r0101801003001`):** Across the 6.92-hour Nov 17 visit, `pa_v3` drifted smoothly by **`0.233°`** (`152.165° -> 152.398°`, ~8 pixels of corner rotation). Because `diffphot build-ref` currently enforces a strict pure-translation guard (`a.spread <= 0.1 px`), 107 of 108 frames were rejected relative to exposure 0. Allowing local/resampled reference alignment or short roll-grouped references would unlock full `diffphot` subtraction on slowly rolling commissioning visits.

## 5. Remaining checks before external publication

1. **CDS VSX, SIMBAD, MACHO, and EROS-2 cross-match:** Both `tapvizier.cds.unistra.fr` and `simbad.cds.unistra.fr` timed out or returned HTTP 404 from this VM. Run a live cone query on the 84 coordinates in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv) (and any legacy leads from [findings/unlisted.csv](../findings/unlisted.csv)) before posting externally.
2. **Third-epoch period disambiguation:** Cross-matching the top showcase EBs against Roman Program 1006 (8-filter LMC exposures from 9–10 November 2026) would break the discrete 12.1-day cycle-count aliases and supply multi-band colours (`F062`–`F213`) to place each binary on the LMC colour-magnitude diagram.
3. **Same-day live Skydex re-check:** Repeat the Skydex comparison on the day of any posting, per [findings/README.md](../findings/README.md#before-anything-is-published).
