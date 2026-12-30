# Roman Program 1018 & 1006 LMC Variable Search and Three-Visit Confirmation

**Research report · 2026-12-29 (updated 2026-12-30) · Roman WFI LMC Bar (CAR 166)**

This note reports the end-to-end science run of the upgraded streaming image-subtraction pipeline (`diffphot build-ref` + `diffphot subtract`, PR #29) and fast period-search kernels (`gaiaphot lightcurves` NUFFT Lomb-Scargle + `gaiaphot.fast_fold` FFA, PR #28) on Roman Space Telescope commissioning Program 1018 in the Large Magellanic Cloud bar (`wfi01`, `F146`), together with:

1. Full **19-source prior-art audit** of all 84 two-visit periodic variables in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv) (including our newly posted [roman-lmc-nineteen-variable-stars](../findings/skydex/findings/roman-lmc-nineteen-variable-stars.md) and Zenodo `25661008`);
2. Independent **two-visit confirmation** (17 November 2026, `+13°` roll) and **third-visit eight-filter (`F062`–`F213`) confirmation** using Roman Program 1006 (9–10 November 2026, **20.5 days earlier**, `-25°` roll, across 10–14 different WFI detectors);
3. External period-accuracy validation (`median 0.013%`) against multi-year JWST NIRCam periodic variables (Wang et al. 2025, `J/ApJS/279/56`); and
4. A staged, validator-checked Skydex draft for the **18 disjoint pure-`F146` three-visit gold unlisted faint eclipsing binaries** at [findings/skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md](../findings/skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md).

> **Status discipline ([science.md](science.md)):** Every entry here is a candidate, not a confirmed discovery. Of the **84** two-visit periodic variables in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv), **48** match one or more external Hubble, JWST or public Roman variable lists within `0.5"`, and **7** match our newly posted [roman-lmc-nineteen-variable-stars](../findings/skydex/findings/roman-lmc-nineteen-variable-stars.md) (`posted_by_us`), leaving **29** still unlisted across all checked classical catalogues and public lists. Of those 29, **18** pass strict pure-`F146` three-visit confirmation on Roman Program 1006 (`r09_f146 >= 0.72`, `Δχ²_09 >= 17.4` vs `0/199` quiet-star controls, `alias_dchi2_gap >= 54.6`, `DIFF Δr <= 0.25 px`, `min_prior_sep >= 2.21"`, `>= 9.76"` from `roman-lmc-nineteen-variable-stars`). **Unlisted is not the same as newly discovered**: equal-minima detached and contact binaries retain a factor-of-two (`P` vs `2P`) orbital-period ambiguity where odd/even eclipse depths are indistinguishable, and ESA's Gaia DR4 TAP returned intermittent HTTP 503 errors on the eastern half of the box (though all 18 gold targets sit at `F146 = 22.14–24.11` AB, well below Gaia's `G ~ 20.8–21.0` detection limit).

## 1. Legacy 300-lead cross-check notes

The legacy 300-lead ranking table ([findings/ranked.csv](../findings/ranked.csv) and [findings/unlisted.csv](../findings/unlisted.csv)) is maintained by [findings/rank.py](../findings/rank.py), [findings/match_ogle.py](../findings/match_ogle.py), and [findings/repeat_lmc.py](../findings/repeat_lmc.py), incorporating the JWST Wang et al. (2025, `J/ApJS/279/56`) correction from PR #47 (**121** known [including 25 JWST matches, 13 of them newly promoted], **101** published, **40** unvetted list, **16** posted in `roman-lmc-nineteen-variable-stars`, and **22** unlisted). Three stars in `roman-lmc-nineteen-variable-stars` (`RLMC-160841242048338` = `Wang25 Seq 71`, `0.016"`; `RLMC-160983362052887` = `Seq 223`, `0.026"`; `RLMC-160985342050332` = `Seq 58`, `0.012"`) carry that correction in [roman-lmc-nineteen-variable-stars.md](../findings/skydex/findings/roman-lmc-nineteen-variable-stars.md).

- **Period check on the 67 short-period (`P <= 0.85 d`) `<= 0.5"` OGLE matches:** 60/67 (**89.6%**) match the published OGLE period (`44/67`) or its `P/2` eclipsing-binary harmonic (`16/67`) within the single-visit Rayleigh resolution (`Δf = 1/T = 1.14 d⁻¹`); one more matches `P/3`.

## 2. Upgraded 350,491-star search and Level-3 benchmark

We reduced the main 29–30 November 2026 visit (`r0101802001001`, `wfi01 f146`, uniform `--every 4` stride -> **162 exposures**, 21.11 hours, cadence `7.86 min`, 0 gaps > 29 min) with the PR #29 streaming pipeline and PR #28 period kernels:

| Stage | Command / Kernel | Scale | Wall time | Output |
| --- | --- | --- | ---: | --- |
| Reference model | `diffphot build-ref` | 162 frames, deg-4 TAN-SIP (`2.7e-7 px`), unbounded catalog | **66.2 s** | **350,491 stars** kept (7.0× legacy 50,133 cap) |
| Streaming subtraction | `diffphot subtract --batch-size 4 --max-events 2000` | 350,491 × 162 = **56.8M** measurements | **210.3 s** | **1,474 events** (`1,431` variable, `43` transient), 831 MB `flux.parquet`, 3.39 GB cutouts |
| Blind Lomb-Scargle | `gaiaphot lightcurves` (NUFFT) | All **350,491 stars** / 56.8M epochs | **12.4 s** | 4.40 s compute + 8.00 s I/O; 2,814 stars with `n >= 40` & `FAP < 1e-4` |
| Blind two-band FFA | `gaiaphot.fast_fold` (negative dips + positive pulses) | 3,918 pre-selected variable/dip stars | **8.7 s** | 140 clean isolated periodic dip candidates (`> 1.5"` OGLE/VMC/Gaia, `> 1.0"` Skydex, `> 5"` any bright known variable) |
| Nov 17 confirmation | `diffphot.read_roman` + `pixel_to_sky` + `photometry` | 514 targets × 108 frames (`r_ap = 1.5, 2.0 px`) | **139.6 s** | 50,874 independent aperture measurements (`0.5 s` barycentric sync, `0.50%` ZP scatter) |
| Nov 9–10 Program 1006 | 8-filter forced aperture (`F062`–`F213`, 14 WFI SCAs) | 284 targets × 52 L2 `_cal.asdf` frames | **554.0 s** | 7,927 calibrated 8-band measurements (`1.55%–2.05%` scatter vs Roman L4 PSF fluxes) |

### Event yield and slow-variable recovery

Of the **1,474** saved events (recovering 286/300 legacy leads within `0.5"`), **129** match OGLE/Gaia/VMC within `0.5"` (62 OGLE-IV, 34 Gaia DR3, 29 OGLE-III, 4 VMC DR7), **554** match Skydex within `1.0"` only, and **791** had no match in OGLE/VMC/Gaia/Skydex (`763` variable, `28` transient; 121 steady non-linear coherent and 18 coherent slow/linear). Removing the 50,000-star cap shifted the median event magnitude from `F146 = 21.28` (legacy 300) to `22.04` (1,188 newly added events), reaching `F146 > 24`.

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

### Positive and negative controls (Nov 17)

- **Negative controls (271 quiet field stars on Nov 17):** **`0 / 271 (0.00%)`** pass `nov17_coh > 0.50` and `chi2_red > 3` (median `nov17_coh = -0.537`).
- **Positive controls (28 OGLE-IV variables with `P <= 0.85 d`):** **24 / 28 (85.7%)** confirm across both visits, with **median `|ΔP / P| = 0.018%`** against 10-year published OGLE-IV periods (e.g., `OGLE-LMC-ECL-48547`: `2 * P_lock = 0.58706 d` vs `P_OGLE = 0.58706 d`, `0.001%` error; `OGLE-LMC-RRLYR-12885`: `0.57195 d` vs `0.57188 d`, `0.013%` error).

### Two-visit periodic variable yield

Of the **126** blind periodic candidates from Nov 29 that fall inside the rotated Nov 17 WFI01 footprint:

- **84 / 126 (66.7%)** pass strict two-visit confirmation (`r17 >= 0.55`, `Δχ²_17 >= 30`, `nov17_coh >= 0.40`), and **95 / 126 (75.4%)** show strong/likely recurrence (`r17 >= 0.45`, `Δχ²_17 >= 15`).
- **79 / 84** have saved `diffphot` difference cutouts, and **79 / 79 (100.0%)** pass strict on-star PSF bullseye localization (`Δr < 0.45 px`, `dipole_ratio < 0.25`, median **`Δr = 0.158 px` = `17 mas`**, max `0.433 px`, 0 dipoles).

## 4. Prior-art audit and external JWST validation

Before drafting any external submission, we cross-matched all **84** two-visit variables on 29–30 December 2026 against classical catalogues, JWST infrared surveys, live Skydex (including our newly posted [roman-lmc-nineteen-variable-stars](../findings/skydex/findings/roman-lmc-nineteen-variable-stars.md)), and public Roman LMC variable lists using live mirrors (`simbad.idia.ac.za`, AAVSO VSX API, `vizier.china-vo.org`, `vizier.idia.ac.za`, `NEDTAP.objdir`, ESA Gaia DR4 TAP, `macrogrants/skydex`, Zenodo, Hugging Face, GitHub, and arXiv):

| Category | Source | Coverage / Rows in Box | Matches among 84 (`<= 0.5"`) | Min sep to 18 gold |
| --- | --- | --- | ---: | ---: |
| Classical optical/IR | OGLE-IV & OGLE-III LMC | 443 + 907 (+ 773 VizieR) | 0 | `> 5.08"` |
| Classical optical/IR | ESO VMC DR7 (`varCat_V3` + Muraveva+) | 570 + 15 | 0 | `> 5.08"` |
| Classical optical/IR | Gaia DR3 (`vclassre`, `veb`, `tbooc`, `gaiadr3`) | 2,307 + 669 | 0 | `> 5.08"` |
| Classical optical/IR | Gaia DR4 TAP (partial box/cone, intermittent 503) | 24,353 + 5,000 | 0 | `> 5.08"` |
| Classical optical/IR | AAVSO VSX (live API 79/79 + VizieR `B/vsx/vsx`) | 79 cones + 2,321 | 0 | `> 5.08"` |
| Classical optical/IR | SIMBAD (IDIA TAP mirror) | 1,370 | 0 (min `4.14"`) | `> 5.08"` |
| Classical optical/IR | MACHO (`II/247/machovar`) | 490 | 0 (min `4.41"`) | `> 5.08"` |
| Classical optical/IR | EROS-2 (`J/A+A/536/A60`, `J/A+A/566/A43`) | 686 + 1,494 | 0 (min `5.13"`) | `> 5.08"` |
| Classical optical/IR | NED (`NEDTAP.objdir`) | 25,317 | 0 (0 within `1.0"`) | `> 1.0"` |
| Space IR (pre-Roman) | **JWST NIRCam LMC** (Wang et al. 2025, `J/ApJS/279/56`) | 304 periodic variables | **17** | **`4.86"`** |
| Space optical (pre-Roman) | **Hubble Catalog of Variables** (Bonanos et al. 2019, `J/A+A/630/A92`) | 585 candidate variables, part of the field | **7** (one of them on no other list) | **`11.6"`** |
| Roman public lists | Live Skydex prior entries (`macrogrants/skydex`) | 8,162 LMC rows | 0 | **`2.21"`** |
| Roman public lists | Our posted `roman-lmc-nineteen-variable-stars` (30 Dec 2026) | 19 stars | **8** (7 unlisted + 1 JWST) | **`9.76"`** |
| Roman public lists | Cao et al. (`zenodo.25146633`, `25148215`) | 26,000+ rows | 0 | **`2.21"`** |
| Roman public lists | Prashanth BN (`zenodo.25322565`, `25406915`, `25661008`, `25474319`, `25249155`, `25276047`) | 1,790 + 769 + cluster/LCs | **5** | **`2.21"`** |
| Roman public lists | Nicholas Hernandez (`zenodo.25522371`, `nichher/roman-lmc-eclipses`) | 440 + 433 rows | **2** | **`3.25"`** |
| Roman public lists | `vishnu597` (`huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables`) | 4,076 rows (CC0) | **11** | **`2.22"`** |
| Roman public lists | `scope-ml/roman` (`eyelabels` + `disagreements`, positional overlap only) | 10,867 rows | **32** | **`3.22"`** |
| Roman public lists | N. M. Kamat (`zenodo.25114896`, `ROUS-LMC-0001`) | 1 target | 0 | `> 60"` |
| Literature / arXiv | arXiv Dec 2026 Roman LMC search (`arXiv:2612.34368v1`, microlensing) | — | 0 | — |

In total, **48 / 84** two-visit stars matched at least one external Roman, Hubble or JWST list within `0.5"` (`listed_elsewhere`), and **7 / 84** additional stars matched our own posted `roman-lmc-nineteen-variable-stars` (`posted_by_us`). The remaining **29 / 84** are **still unlisted everywhere** (`> 0.5"` across all checked sources).

**Added on 30 December, later:** `Roman J052143.62-692845.6`, then the lead star of the draft, is a candidate in the Hubble Catalog of Variables (MatchID 28834872, `0.017"` away), so it left the draft.
None of our 16 posted stars, nor any unlisted star in [findings/ranked.csv](../findings/ranked.csv), is in that catalogue. The newest versions of the Zenodo lists (`25740149`, `25736734`, `25735643`, `25694611`, `25692374`, `25651786`)
and the GitHub projects `pmcao/illinisky` and `Aeterna-Data-AI-ML-Research/aeterna-sky-monitor` hold none of the 18. Not compared: the 1,266 new variables from DECam (`arXiv:2304.08133`), whose table could not be reached.

A separate search of all three visits for periods gave the same period for all of the then 19 stars but one: `Roman J052152.65-693201.6` fits better at `0.32301 d` than at `0.33147 d` (`Δχ² = 55`, and `r09` rises from `0.78` to `0.98`).

**Why earlier Roman searches missed these 29 systems:** Prior Roman LMC variable searches started from the official Roman L4 single-exposure source catalogues (which taper off near `F146 ~ 22.4–22.6` AB in the crowded LMC bar) or our earlier 50,000-star `diffphot` cap. Our unbounded 350,491-star co-added reference + direct image subtraction pushes ~1.5–2.0 mag deeper (`F146 = 22.1–24.2` AB), cleanly detecting solar-type and K/M-dwarf eclipsing binaries on the LMC bar lower main sequence.

### External validation against JWST Wang et al. (2025)

The **17** stars in our 84-star table that overlap Wang et al. (2025, `ApJS 279, 56`) provide an end-to-end external benchmark of our three-visit period-locking accuracy against multi-year JWST NIRCam photometry. Adding Roman Program 1006 broke 12.1-day two-visit cycle-count aliases on **5** overlapping stars (`160966802047208`, `161070122049779`, `161030742050843`, `160971162047159`, `161036822048082`). Across **11 / 12** clean EW matches (`P_3visit` vs `2 × P_JWST`), our 20.5-day Roman periods agree with JWST to **`0.0011%–0.036%` (median `0.013%`)** — for example, `161102442051252` (`0.450650 d` vs `0.450645 d`, `0.0011%`) and `161030742050843` (`0.266042 d` vs `0.266054 d`, `0.0045%`).

## 5. Roman Program 1006 eight-filter photometry, LMC CMD, and three-visit confirmation

To break the 12.1-day cycle-count aliases, test recurrence across **different WFI detectors and telescope roll angles**, and place every binary on the LMC colour-magnitude diagram, we reduced **52 calibrated L2 `_cal.asdf` exposures** from Roman Program 1006 (9–10 November 2026, `MJD 61353.50–61354.51`, 24.20 h span, **20.5 days before Nov 29**, `pa_v3 = 140.1°–141.0°` = **`-24.5°` roll** relative to Nov 29) across **all 8 WFI filters** (`24 F146` + `4` each of `F062, F087, F106, F129, F158, F184, F213`) spanning **14 WFI detectors** (`wfi01`–`wfi17`), yielding **7,927** forced-aperture measurements (`r_ap = 1.5, 2.0 px`).

- **L4 photometric calibration:** Each filter's `r_ap = 1.5 px` aperture flux was calibrated directly onto official Roman L4 `psf_flux` (nJy) using 347–400 isolated LMC stars per band, achieving **`1.55%–2.05%` per-star scatter** across all 8 filters (`1.83%` in `F146`). These official L4-calibrated AB magnitudes (`F146_ab_p1006`) supersede the earlier uncalibrated `diffphot` zero-point estimates (which were systematically `0.2–0.6 mag` fainter at `F146 > 23`).
- **Crowding-dilution alignment:** `diffphot` measured `ref_flux` inside `r_ap = 3.0 px`, which diluted Nov 29 fractional depths on crowded stars (or over-scaled very faint stars with background residuals) relative to the tight `r_ap = 1.5 px` apertures used identically on Nov 17 and Program 1006. Linearly mapping Nov 29's difference flux onto Nov 17's `r_ap = 1.5 px` scale places all three visits onto one consistent physical depth scale.
- **Negative control on Program 1006 `F146`:** Across **199** quiet LMC bar reference stars measured identically in Program 1006 `F146` (`>= 4` clean frames), the median fractional MAD is `1.51%`, and **`0 / 199 (0.00%)`** exceed `Δχ² = 17.0` (max `16.03`, even when allowing a free non-negative template amplitude).

### Disjoint three-visit gold sample (`19` unlisted faint eclipsing binaries)

All **29** still-unlisted two-visit stars were visually inspected across all three visits and `REF`/`DIFF` stamps; all 29 are real, pixel-locked eclipsing binaries. Applying our strict **pure-`F146` three-visit gold criteria** — `min_prior_sep > 1.5"`, `jwst_sep > 1.5"`, `>= 9.76"` from `roman-lmc-nineteen-variable-stars`, `DIFF Δr <= 0.25 px` (median `0.11 px = 12 mas`, 0 dipoles), `r17 >= 0.92`, `Δχ²_17 >= 350`, `r09_f146 >= 0.72` (median **`0.970`**), `Δχ²_09_f146 >= 17.4` (beating **`0 / 199`** quiet controls, median **`68.2`**), and `alias_dchi2_gap >= 54.6` (median **`157.7`**) — yields **18 completely disjoint gold unlisted faint eclipsing binaries** across **10 independent WFI detectors** in Program 1006 (`wfi01, wfi02, wfi07, wfi08, wfi10, wfi11, wfi13, wfi14, wfi15, wfi17`). (Four additional three-visit gold binaries — `161004502054487`, `161058222045408`, `161252102044850`, and `160668342046303` — independently confirm four stars already posted in `roman-lmc-nineteen-variable-stars` across 20.5 days and are excluded from the new draft.)

All 18 have `flux_rank = 82,788–304,286` (100% inaccessible under the legacy 50,000-star cap) and calibrated out-of-eclipse magnitudes `F146 = 22.14–24.11` AB (`M_F146 = +3.66` to `+5.63` at LMC distance modulus `μ = 18.48`). All **18 / 18** have both `F062` and `F158` measurements (`12 / 18` also detected in `F213`), tracing the **LMC bar lower main sequence** from solar-type G dwarfs (`F062 - F158 ~ -0.1` to `+0.2`) down to cool K/M dwarfs (`+0.43` to `+1.03`), well below the Red Clump / RGB quiet reference stars (`F146 ~ 18–19`, median `F062 - F158 = +0.54`).

The picture still shows 19 stars, with `J052143.62-692845.6`, and `J052152.65-693201.6` at its old period:

![Three-visit faint eclipsing binaries in the LMC bar and colour-magnitude diagram](assets/roman-lmc-two-visit-ebs.png)

| Designation | `source_id` | RA, Dec (deg) | `F146` (AB) | `F062 − F158` | `P_3visit` (d) | Depth (`r=1.5`) | `r17` / `Δχ²_17` | `n09` / `r09` / `Δχ²_09` | Alias Δχ² | `DIFF Δr` (px) | Nearest prior | Morphology & period note |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `Roman J052121.31-693046.8` | `160677562048700` | `80.338788, -69.512998` | 22.14 | -0.31 | 0.35124 | 24.6% | 0.985 / 3,819 | 8 / 0.965 / 32.3 | 232.8 | 0.10 | 5.01" | W UMa contact EB |
| `Roman J052141.51-693120.8` | `160845902047755` | `80.422954, -69.522444` | 22.64 | -0.15 | 0.30445 | 31.4% | 0.984 / 3,342 | 10 / 0.976 / 217.8 | 883.6 | 0.13 | 2.69" | W UMa contact EB (highest P1006 `Δχ²`, 7 SCAs) |
| `Roman J052134.11-692749.5` | `160784262053625` | `80.392132, -69.463742` | 22.68 | -0.05 | 0.32962 | 35.1% | 0.985 / 3,291 | 7 / 0.988 / 92.3 | 493.8 | 0.01 | 3.52" | W UMa contact EB (`Δr = 0.01 px`) |
| `Roman J052149.69-692658.6` | `160914042055039` | `80.457023, -69.449606` | 22.58 | -0.44 | 0.33342 | 27.3% | 0.978 / 2,673 | 9 / 0.726 / 44.6 | 138.6 | 0.20 | 5.97" | W UMa contact EB |
| `Roman J052233.47-692820.4` | `161278882052766` | `80.639447, -69.472339` | 23.19 | +0.24 | 0.28294 | 38.4% | 0.980 / 2,205 | 8 / 0.969 / 161.5 | 248.1 | 0.05 | 3.98" | Unequal-minima contact EB |
| `Roman J052203.01-692648.1` | `161025102055330` | `80.512557, -69.446697` | 23.32 | -0.07 | 0.27422 | 37.5% | 0.980 / 2,098 | 6 / 0.982 / 93.2 | 277.2 | 0.12 | 7.93" | Unequal-minima contact EB |
| `Roman J052152.65-693201.6` | `160938722046622` | `80.469361, -69.533770` | 22.80 | +0.09 | 0.32301 | 28.2% | 0.971 / 2,056 | 12 / 0.975 / 42.4 | 55.0 | 0.06 | 6.73" | W UMa contact EB |
| `Roman J052145.24-692730.2` | `160876962054161` | `80.438489, -69.458387` | 23.19 | +0.02 | 0.25120 | 29.2% | 0.963 / 1,549 | 7 / 0.967 / 67.7 | 341.3 | 0.15 | 5.76" | Faint W UMa contact EB |
| `Roman J052226.96-692915.0` | `161224702051250` | `80.612353, -69.487492` | 22.44 | -0.10 | 0.60428 | 26.2% | 0.955 / 1,412 | 10 / 0.985 / 205.2 | 165.6 | 0.20 | 8.43" | Unequal-minima detached/Beta Lyrae EB |
| `Roman J052156.14-692632.5` | `160967842055762` | `80.483922, -69.442373` | 22.94 | -0.14 | 0.27410 | 20.8% | 0.957 / 1,354 | 8 / 0.980 / 78.4 | 149.8 | 0.06 | 9.72" | W UMa contact EB |
| `Roman J052139.15-693254.8` | `160826242045144` | `80.413123, -69.548560` | 23.26 | +0.23 | 0.26069 | 22.2% | 0.958 / 1,118 | 10 / 0.970 / 68.6 | 146.0 | 0.07 | 6.54" | Faint W UMa contact EB |
| `Roman J052200.59-693149.9` | `161004922046946` | `80.502466, -69.530538` | **24.11** | **+1.03** | **0.21774** | 39.5% | 0.938 / 1,035 | 12 / 0.973 / 87.6 | 152.4 | 0.21 | 2.70" | **5.2 h 24.1-mag K/M-dwarf contact EB** |
| `Roman J052202.20-692634.1` | `161018322055718` | `80.509166, -69.442814` | 22.54 | +0.24 | 0.33747 | 19.3% | 0.928 / 932 | 4 / 0.994 / 74.3 | 99.6 | 0.11 | 6.64" | Narrow detached EB (`P` or `2P`) |
| `Roman J052219.23-692756.1` | `161160222053442` | `80.580115, -69.465574` | 22.98 | -0.23 | 0.25302 | 18.1% | 0.944 / 863 | 8 / 0.941 / 51.0 | 107.9 | 0.03 | 5.19" | W UMa contact EB (`Δr = 0.03 px`) |
| `Roman J052231.14-692851.5` | `161259522051903` | `80.629768, -69.480962` | 23.17 | +0.11 | 0.26020 | 18.1% | 0.938 / 608 | 8 / 0.914 / 22.3 | 54.6 | 0.10 | 10.32" | W UMa contact EB |
| `Roman J052205.00-692627.5` | `161041642055902` | `80.520822, -69.440972` | 22.74 | +0.37 | 0.37936 | 27.1% | 0.928 / 534 | 6 / 0.950 / 53.8 | 233.4 | 0.25 | 2.21" | Narrow detached EB (`P` or `2P`) |
| `Roman J052152.54-693147.8` | `160937842047004` | `80.468923, -69.529958` | 23.67 | +0.03 | **0.20741** | 35.0% | 0.957 / 430 | 9 / 0.916 / 17.4 | 96.2 | 0.14 | 7.62" | Ultra-short 5.0 h contact EB |
| `Roman J052217.92-693210.6` | `161149282046371` | `80.574648, -69.536282` | 23.62 | +0.43 | 0.24363 | 42.1% | 0.948 / 428 | 11 / 0.934 / 48.7 | 162.9 | 0.16 | 6.21" | Faint unequal-minima EB |

**Standout highlights:**
- **`Roman J052143.62-692845.6` (`160863522052065`, `F146 = 23.41` AB, `flux_rank = 226,082`):** A 23.41-mag, 39.0%-deep W UMa contact eclipsing binary (`P = 0.26394 d`) sampled by 13 Program 1006 `F146` exposures across **9 different WFI detectors** (`r09 = 0.987, Δχ²_09 = 146.1`, `alias_gap = 383.1`, `DIFF Δr = 0.18 px`, a candidate in the Hubble Catalog of Variables, so not in the draft).
- **`Roman J052200.59-693149.9` (`161004922046946`, `F146 = 24.11` AB, `flux_rank = 304,286`):** An ultra-short 5.23-hour (`0.21774 d`), 39.5%-deep contact binary at the bottom-red end of our LMC bar lower main sequence (`F062 - F158 = +1.03`, `M_F146 = +5.63`), consistent with a late-K / early-M dwarf contact binary near the short-period cutoff, confirmed by 12 Program 1006 `F146` exposures across 7 SCAs (`r09_f146 = 0.973, Δχ²_09 = 87.6`).

**Other 11 still-unlisted two-visit binaries:** The remaining 11 still-unlisted stars in [findings/roman_lmc_wfi01_two_visit.csv](../findings/roman_lmc_wfi01_two_visit.csv) are also visually vetted real binaries (`160794942051267`, `160766722052247`, `161218642045573`, `160737402046623`, `161072322045557`, `160724882045504`, `161239282048244`, `160910282047185`, `161242842048139`, `161256862050061`, `160726522048868`) held back from the Skydex batch because Program 1006 sampled mainly their flat baselines or had `DIFF Δr` between `0.26–0.43 px`.

Two additional visually vetted periodic EBs (`160760542057298` at `F146 = 21.59, P = 0.3421 d` and `160622802046005` at `F146 = 21.52, P = 0.3913 d`, the latter posted in `roman-lmc-nineteen-variable-stars`) fell just outside the rotated Nov 17 `wfi01` footprint, and four single-eclipse detached candidates (`161303882053074`, `160691022047020`, `160814322049440`, `161246782049339`) were flat during the 6.9-hour Nov 17 window, consistent with longer-period (`P > 1 d`) detached binaries.

## 6. Commissioning systematics discovered in `diffphot`

Two concrete instrumental/pipeline behaviours emerged during vetting and should be accounted for in future Roman runs:

1. **Dither-pattern baseline step on single-eclipse stars (`diffphot build-ref`):** Visit `r0101802001001` consists of three 7-hour sub-visits (`obs 1`, `obs 2`, `obs 3`), where `obs 1` and `obs 3` share Dither Pattern A while `obs 2` shifts to Dither Pattern B. When a real detached binary (including the known binary `OGLE-LMC-ECL-13870` = `161093442047625` and unlisted `161303882053074`, `161242502054366`, `161033462055036`) undergoes a single deep eclipse during `obs 1` or `obs 3` (Dither A), the eclipse pulls the degree-4 pixel-phase polynomial (`coef.f32`) down specifically at Dither A's `(dx, dy)` locus, inducing a **`+3%` to `+5%` baseline step** in `DIFF` during the other Dither-A sub-visit relative to `obs 2` (`+4.5%` in `DIFF` while raw `SCI` 11×11 flux is flat within 1%). Symmetrically, `161324302048992` (eclipsing during `obs 2`, Dither B) shows a `+5.4%` baseline elevation throughout out-of-eclipse `obs 2` relative to both `obs 1` and `obs 3`. Outlier-masked / iteratively sigma-clipped pixel-phase fitting in `build-ref` would eliminate this step.
2. **Smooth roll drift during Nov 17 (`r0101801003001`):** Across the 6.92-hour Nov 17 visit, `pa_v3` drifted smoothly by **`0.233°`** (`152.165° -> 152.398°`, ~8 pixels of corner rotation). Because `diffphot build-ref` currently enforces a strict pure-translation guard (`a.spread <= 0.1 px`), 107 of 108 frames were rejected relative to exposure 0. Allowing local/resampled reference alignment or short roll-grouped references would unlock full `diffphot` subtraction on slowly rolling commissioning visits.

## 7. Staged Skydex draft and pre-submission check

The 18 completely disjoint three-visit gold faint eclipsing binaries are staged as a schema-compliant Skydex draft in [findings/skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md](../findings/skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md), with compressed WebP cutouts/overview figure, an interactive `chart.py`-generated three-visit phase plot backed by `lead_lightcurve.csv`, full three-visit photometry and quiet-control CSVs, and a self-contained `verify.py` reproduction script validated against `macrogrants/skydex`'s `check_finding.py` (including internal dedup against `roman-lmc-nineteen-variable-stars.md`). Before opening a pull request against `macrogrants/skydex`, re-check `macrogrants/skydex` on the day of submission per [findings/README.md](../findings/README.md#before-anything-is-published).
