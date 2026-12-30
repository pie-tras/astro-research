---
id: roman-lmc-wfi01-faint-eclipsing-binaries
name: "Roman J052200.54-692718.4"
batch_count: 23
short_description: "23 faint eclipsing binaries in the LMC bar (F146 22.1-24.1 AB), confirmed across three Roman visits"
claim: "23 candidate faint eclipsing binaries (AB 22.1-24.1 in F146) in the Large Magellanic Cloud bar, unlisted across 18 classical catalogues, JWST Wang et al. (2025), and prior public Roman lists, each confirmed across three Roman visits spanning 20.5 days, three roll angles, and multiple WFI detectors."
claim_type: candidate-detection
kind: eclipsing-binary
uat:
  - Eclipsing binary stars
  - Large Magellanic Cloud
  - Contact binary stars
  - Detached binary stars
  - Infrared astronomy
moving: false
discoverer: "@pie-tras with Gemini (Google)"
discovered_date: "2026-12-30"
viewer: data-plot
images:
  cutouts:
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200_ref.webp
      label: "Roman J052200.54-692718.4 · mean F146 reference (AB 23.57, 2.75 arcsec)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200_diff.webp
      label: "Roman J052200.54-692718.4 · eclipse minimum difference (46% dip, offset 0.16 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052226_ref.webp
      label: "Roman J052226.96-692915.0 · mean F146 reference (AB 22.44, P = 0.60428 d)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052226_diff.webp
      label: "Roman J052226.96-692915.0 · eclipse minimum difference (offset 0.20 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052143_ref.webp
      label: "Roman J052143.62-692845.6 · mean F146 reference (AB 23.41, contact EB)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052143_diff.webp
      label: "Roman J052143.62-692845.6 · eclipse minimum difference (39% dip, offset 0.18 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200k_ref.webp
      label: "Roman J052200.59-693149.9 · mean F146 reference (AB 24.11, 5.2 h K/M dwarf)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200k_diff.webp
      label: "Roman J052200.59-693149.9 · eclipse minimum difference (40% dip, offset 0.21 px)"
      crosshair: [0.5, 0.5]
  fov_arcsec: 2.75
  figure: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/figure.webp
  figure_caption: "Left: three-visit phase-folded F146 light curves and 1.65 arcsec REF/DIFF cutouts for six showcase binaries (blue: Nov 29-30; orange: Nov 17 at +13 deg; teal: Nov 9-10 Program 1006 at -25 deg on other WFI detectors). Right: Program 1006 F062-F158 vs F146 colour-magnitude diagram showing the 23 binaries along the LMC bar lower main sequence below the ~22.5 AB single-exposure catalogue limit."
coords:
  ra_deg: 80.502251
  dec_deg: -69.455121
  epoch_mjd: 61373.92
identifiers:
  - "Roman J052200.54-692718.4"
  - "Roman J052206.99-693245.3"
  - "Roman J052230.25-693305.4"
  - "Roman J052121.31-693046.8"
  - "Roman J052141.51-693120.8"
  - "Roman J052134.11-692749.5"
  - "Roman J052149.69-692658.6"
  - "Roman J052233.47-692820.4"
  - "Roman J052203.01-692648.1"
  - "Roman J052152.65-693201.6"
  - "Roman J052120.20-693213.1"
  - "Roman J052143.62-692845.6"
  - "Roman J052145.24-692730.2"
  - "Roman J052226.96-692915.0"
  - "Roman J052156.14-692632.5"
  - "Roman J052139.15-693254.8"
  - "Roman J052200.59-693149.9"
  - "Roman J052202.20-692634.1"
  - "Roman J052219.23-692756.1"
  - "Roman J052231.14-692851.5"
  - "Roman J052205.00-692627.5"
  - "Roman J052152.54-693147.8"
  - "Roman J052217.92-693210.6"
summary_rows:
  - label: brightness
    value: "AB 22.14-24.11 in F146 (median 22.94)"
    dim: "L4-calibrated out-of-eclipse; 1.5-2 mag below typical single-exposure catalogues"
  - label: periods
    value: "0.207-0.604 days (5.0-14.5 hours)"
    dim: "20.5-day three-visit lock (median 0.013% error on 11 JWST Wang+2025 overlaps)"
  - label: three-visit confirmation
    value: "23 of 23 in Nov 9-10 (P1006), Nov 17 & Nov 29-30 (P1018)"
    dim: "median r09 = 0.967, delta-chi2 = 68.6 across 10 WFI detectors and 3 roll angles"
  - label: negative controls
    value: "0 of 199 (P1006) and 0 of 271 (Nov 17) quiet LMC stars pass"
    dim: "max P1006 quiet-star delta-chi2 = 16.0 even with free amplitude"
  - label: difference localization
    value: "0.01-0.25 px (median 0.13 px = 14 mas)"
    dim: "all 23 on-star PSF bullseyes with zero dipoles"
  - label: nearest prior entry
    value: "2.21-10.32 arcsec (median 5.97 arcsec)"
    dim: "across 18 classical catalogues, JWST Wang+2025, Skydex, and public Roman lists"
reproduce:
  command: python3 findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/verify.py
  files:
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/verify.py
      label: Recomputes out-of-sample Nov 17 and Program 1006 confirmation and quiet-control rates
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/targets.csv
      label: Positions, 8-filter AB magnitudes, 3-visit periods, eclipse depths, and audit metrics for all 23 binaries
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/lead_lightcurve.csv
      label: Three-visit F146 phase-folded photometry for lead star Roman J052200.54-692718.4
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/three_visit_photometry.csv
      label: Full three-visit F146 photometry for all 23 binaries across Programs 1018 and 1006
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/quiet_controls.csv
      label: Negative-control metrics for 199 Program 1006 and 271 Nov 17 quiet LMC reference stars
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/known_check_summary.csv
      label: Per-catalogue cross-match audit across all 18 classical, JWST, and public Roman sources
  repo: https://github.com/pie-tras/astro-research
  data_inputs: "Public Roman WFI commissioning L2 calibrated images (Programs 1018 and 1006) and L4 calibration catalogues at MAST/AWS Open Data"
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, programs 1018 and 1006"
  measured_by: "@pie-tras with Gemini (Google), on Roman public L2 calibrated images"
  found_by: "@pie-tras with Gemini (Google). Earlier LMC variable searches in this field by Wang et al. (2025, JWST), @pmcao and colleagues, Prashanth BN, Nicholas Hernandez, @vishnu597, scope-ml/roman, @palvimaki, @rubind, and N. M. Kamat"
data:
  survey: Roman WFI commissioning programs 1018 and 1006, Large Magellanic Cloud bar
  release: "MAST / AWS Open Data public commissioning products, 9-30 November 2026"
  usage_rules: Public data without exclusive access
known_check:
  date: "2026-12-30"
  sources:
    - "OGLE-IV and OGLE-III LMC variable catalogues"
    - "ESO VMC DR7 (varCat_V3, typed tables, Muraveva et al.)"
    - "Gaia DR3 (vari_classifier_result, vari_eclipsing_binary, tbooc, gaiadr3) and Gaia DR4 TAP (partial box/cone; eastern half returned HTTP 503)"
    - "AAVSO VSX (live cone API and VizieR B/vsx/vsx)"
    - "SIMBAD (IDIA TAP), MACHO (II/247/machovar), EROS-2 (J/A+A/536/A60, 566/A43), NED (NEDTAP.objdir)"
    - "JWST NIRCam LMC periodic variables (Wang et al. 2025, ApJS 279, 56, J/ApJS/279/56)"
    - "Skydex (macrogrants/skydex, all LMC entries as of 2026-12-30)"
    - "Public Roman LMC variable lists on Zenodo (Cao et al. 25146633/25148215; Prashanth BN 25322565/25406915/25474319/25249155/25276047; Nicholas Hernandez 25522371; N. M. Kamat 25114896), Hugging Face (vishnu597), GitHub (scope-ml/roman, positional overlap check only), and arXiv"
  result: "Zero matches within 2.21 arcsec for any of the 23 binaries (median nearest prior entry 5.97 arcsec; >= 4.86 arcsec from JWST Wang et al. 2025; >= 5.08 arcsec from OGLE/VMC/Gaia/VSX/SIMBAD/MACHO/EROS-2). Among the wider 84 two-visit sample, 47 matched prior JWST or public Roman lists within 0.5 arcsec and were excluded. ESA Gaia DR4 TAP returned intermittent HTTP 503 on the eastern half of the field, but all 23 stars sit at F146 = 22.14-24.11 AB, well below Gaia's G ~ 21 detection limit."
reported_to: "not yet"
viewer_data:
  plot:
    made_from: {"file": "findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/lead_lightcurve.csv", "x": "phase", "y": ["rel_flux_pct"], "err": "rel_err_pct", "by": "visit"}
    mode: "scatter"
    x_label: "Orbital phase (P = 0.28963 d, primary minimum at 0.25)"
    y_label: "Relative F146 brightness (%)"
    series:
      - label: "Nov 17 (P1018, +13 deg)"
        style: points
        points:
          [[0.0056, -0.12, 3.9], [0.0147, -6.47, 3.98], [0.0333, -6.69, 4.04], [0.0427, -4.04, 3.87], [0.0571, 1.85, 4], [0.0662, -5.15, 3.88], [0.0754, -4.36, 3.91], [0.0845, 0.68, 4.11],
           [0.0937, -7.72, 4.14], [0.1029, -8.74, 3.71], [0.112, -6.19, 4.04], [0.1212, -13.88, 3.83], [0.1303, -11.38, 3.92], [0.1394, -15.51, 4.03], [0.1486, -15.67, 3.81], [0.1577, -14.56, 3.78],
           [0.1669, -27.71, 3.71], [0.176, -18.73, 4.02], [0.1852, -28.43, 3.65], [0.1944, -34.31, 3.85], [0.2036, -40.32, 3.59], [0.2128, -44.72, 3.29], [0.222, -45.87, 3.62], [0.2311, -43.58, 3.59],
           [0.2402, -47.98, 3.56], [0.2493, -50.48, 3.76], [0.2585, -49.07, 3.71], [0.2677, -46.9, 3.81], [0.2769, -41.32, 3.65], [0.286, -35.55, 3.66], [0.2951, -37.55, 3.75], [0.3044, -30.87, 3.83],
           [0.3135, -22.29, 3.84], [0.3226, -29.44, 3.58], [0.3318, -19.69, 3.86], [0.3409, -16.88, 3.86], [0.3501, -13.16, 3.88], [0.3594, -11.52, 3.74], [0.3685, -9.18, 3.79], [0.3778, -11.41, 3.72],
           [0.3871, -6.19, 4.18], [0.3964, -6.1, 3.85], [0.4147, -8.96, 3.97], [0.4239, -2.3, 3.74], [0.4332, 6.11, 3.95], [0.4424, -9.85, 3.93], [0.4703, -2.84, 3.97], [0.4982, 0.69, 3.87],
           [0.5261, -6.54, 4.02], [0.5536, -2.21, 4], [0.581, -5.56, 4.09], [0.6089, -9.28, 3.83], [0.6365, 0.39, 3.91], [0.6642, -2.33, 3.9], [0.6825, -2.25, 3.96], [0.6917, -6.88, 3.81],
           [0.7102, -5.26, 3.9], [0.7195, -5.96, 3.77], [0.7287, -12.14, 3.85], [0.7379, -7.75, 3.85], [0.7469, -8.72, 3.85], [0.756, 0.35, 3.9], [0.7654, -13.03, 3.82], [0.7836, -3.28, 3.98],
           [0.7926, -4.1, 3.98], [0.8016, -2.7, 3.72], [0.8111, -9.83, 3.87], [0.8203, -4.79, 3.91], [0.8387, -0.65, 3.82], [0.8479, -5.37, 3.71], [0.8665, -8.39, 3.81], [0.8758, -8.32, 4.05],
           [0.8944, -10.08, 3.72], [0.9037, -7.95, 3.85], [0.922, -10.1, 3.96], [0.9312, -4.16, 3.89], [0.9501, -4.97, 4.01], [0.9593, 0.13, 3.94], [0.9779, -7.81, 3.88], [0.9873, -9.1, 3.79]]
      - label: "Nov 29-30 (P1018, wfi01)"
        style: points
        points:
          [[0.0081, -8.37, 3.16], [0.0102, -7.43, 3.08], [0.0113, -0.33, 3.2], [0.0272, -11.03, 3.13], [0.0286, -4.16, 3.13], [0.0302, -8.33, 3.17], [0.0456, -5.91, 3.12], [0.0472, -6.7, 3.18],
           [0.0497, -3.84, 3.13], [0.0651, -9.68, 3.16], [0.0663, -6.31, 3.15], [0.0682, -0.66, 3.17], [0.0842, -4.8, 3.15], [0.0854, -8.99, 3.15], [0.0873, -1.43, 3.19], [0.103, -6.9, 3.19],
           [0.1046, -9.49, 3.14], [0.1057, -2.66, 3.23], [0.1215, -10.47, 3.15], [0.1232, -6.38, 3.13], [0.1242, -9.58, 3.1], [0.14, -13.47, 3.08], [0.1424, -16.45, 3.09], [0.1431, -12.8, 3.1],
           [0.159, -32.64, 3.04], [0.1613, -14.98, 3.12], [0.1617, -25.53, 3.04], [0.1776, -26.43, 3.04], [0.1806, -26.85, 3.07], [0.181, -29.06, 3.01], [0.1971, -38.38, 3], [0.1995, -26.88, 3.01],
           [0.1996, -37.85, 2.94], [0.2161, -50.44, 2.94], [0.2183, -36.69, 3.01], [0.2184, -38.68, 2.98], [0.2353, -47.74, 2.94], [0.2372, -54.22, 2.88], [0.2373, -42.51, 2.95], [0.2545, -52.98, 2.84],
           [0.2555, -48.95, 2.92], [0.2559, -48.73, 2.97], [0.2735, -43.08, 2.96], [0.2741, -43.2, 2.96], [0.275, -36.32, 2.99], [0.2922, -33.92, 3.01], [0.293, -42.72, 2.92], [0.294, -21.15, 3.3],
           [0.3114, -31.52, 2.95], [0.3119, -32.18, 2.96], [0.3133, -32.45, 3.03], [0.3302, -15.55, 3.15], [0.3307, -20.8, 3.04], [0.332, -21.4, 3.06], [0.3491, -17.65, 3.11], [0.3495, -22.22, 3.03],
           [0.351, -14.68, 3.09], [0.3678, -13.52, 3.12], [0.3682, -10.34, 3.06], [0.3697, -11.6, 3.19], [0.3866, -4.83, 3.15], [0.3867, -8.98, 3.15], [0.3881, -6.13, 3.15], [0.4051, -13.23, 3.14],
           [0.4059, -6.33, 3.13], [0.407, -7.42, 3.16], [0.4245, -6.09, 3.12], [0.4249, -10.09, 3.11], [0.4258, -9.22, 3.19], [0.4432, -11.14, 3.15], [0.4441, -4.28, 3.17], [0.4444, -2.36, 3.14],
           [0.4617, 0.08, 3.12], [0.4627, -4.44, 3.12], [0.4638, -11.1, 3.1], [0.4802, -6.18, 3.15], [0.4817, -9.4, 3.22], [0.4828, -3.77, 3.08], [0.4989, -8.53, 3.23], [0.5005, -8.93, 3.16],
           [0.5012, -4.08, 3.15], [0.518, 0.17, 3.15], [0.5183, -0.66, 3.19], [0.5195, 1.87, 3.21], [0.52, -4.29, 3.21], [0.5366, -3.11, 3.16], [0.5372, -0.46, 3.23], [0.5387, -6.75, 3.15],
           [0.5397, -9, 3.16], [0.5552, -8.16, 3.2], [0.5558, -5.14, 3.16], [0.5574, -0.6, 3.17], [0.5593, 0.45, 3.17], [0.5743, 1.71, 3.22], [0.5763, -6.2, 3.12], [0.5777, -1.95, 3.18],
           [0.5939, -0.11, 3.17], [0.595, -4.53, 3.16], [0.5966, -10.84, 3.15], [0.6126, -4.31, 3.22], [0.614, -3.49, 3.2], [0.6156, -3.83, 3.15], [0.6318, -2.23, 3.2], [0.6329, -2.31, 3.15],
           [0.6339, -7.53, 3.13], [0.6505, -0.92, 3.2], [0.6522, -5.2, 3.13], [0.653, -7.56, 3.13], [0.6695, 1.42, 3.19], [0.671, -0.68, 3.14], [0.6714, -8.2, 3.15], [0.6891, -3.49, 3.14],
           [0.6894, -3.29, 3.15], [0.6905, -6.29, 3.15], [0.7078, -8.92, 3.2], [0.7081, -6.28, 3.18], [0.7089, -5.06, 3.2], [0.7271, -6.45, 3.13], [0.7271, -5.36, 3.17], [0.7282, -8.16, 3.19],
           [0.7457, -9.27, 3.11], [0.7463, -4.49, 3.12], [0.7467, -6.38, 3.16], [0.7641, -4.27, 3.18], [0.7654, -2.18, 3.15], [0.7657, -1.25, 3.22], [0.7828, 10.78, 4.61], [0.7838, 0.05, 3.17],
           [0.7842, 0.86, 3.18], [0.8022, -3.01, 3.49], [0.8028, -4.05, 3.15], [0.8034, 0.94, 3.19], [0.821, -3.6, 3.17], [0.8217, 3.76, 3.25], [0.8222, 3.1, 3.2], [0.8397, -0.58, 3.2],
           [0.8406, -3.4, 3.17], [0.8409, -1.19, 3.17], [0.8582, -0.69, 3.18], [0.8589, 0.03, 3.13], [0.8599, -2.95, 3.18], [0.8771, -1.87, 3.15], [0.8782, -1.17, 3.23], [0.8794, -3.37, 3.17],
           [0.8962, -12.88, 3.16], [0.8975, -6.38, 3.22], [0.8983, -5.65, 3.16], [0.9148, -2.59, 3.16], [0.9158, -6.2, 3.15], [0.9174, -14.93, 3.05], [0.9333, -9.72, 3.12], [0.9344, -11.12, 3.15],
           [0.9362, -7.2, 3.1], [0.952, -6.79, 3.2], [0.9537, -2.22, 3.2], [0.9546, -10.63, 3.13], [0.9714, -0.93, 3.12], [0.9722, -13.1, 3.08], [0.9735, -11.75, 3.17], [0.9897, -5.07, 3.17],
           [0.9909, -8.04, 3.19], [0.992, -1.02, 3.17]]
      - label: "Nov 9-10 (P1006, 5 SCAs)"
        style: points
        points:
          [[0.2154, -48.69, 4.55], [0.2991, -35.6, 4.11], [0.3825, -13.97, 4.97], [0.4044, -3.43, 4.67], [0.9398, -0.85, 4.68], [0.9712, -7.17, 4.32], [0.9849, -2.38, 4.52]]
---

## Plain-language summary
Twenty-three faint pairs of sun-like and smaller stars in the bar of the Large Magellanic Cloud regularly dim by 18 to 46 percent as one star passes in front of its partner every 5 to 14.5 hours. Earlier Roman searches missed them because they sit below the brightness limit of single-exposure star catalogues; deep image subtraction and three separate Roman visits confirm every one.

## Introduction
Several teams have catalogued variable stars in the Roman Program 1018 LMC bar field — including [short-period variables by @pmcao and colleagues](https://skydex.org/roman-lmc-short-period-variable-candidates), [three-visit variables by @palvimaki](https://skydex.org/roman-lmc-three-visits), [shallow dips by @rubind](https://skydex.org/roman-lmc-wfi01-shallow-dips), and public lists by Prashanth BN, Nicholas Hernandez, @vishnu597, and `scope-ml/roman` — alongside multi-year JWST NIRCam monitoring by Wang et al. (2025). Those Roman searches drew targets from L4 single-exposure catalogues, which taper off near F146 ~ 22.5 AB in the crowded LMC bar. Here we search an unbounded 350,491-star co-added reference with direct image subtraction and keep only binaries absent from all 18 checked catalogues and public lists.

## Methods
We built a 162-exposure co-added `wfi01` F146 reference on the 29-30 November 2026 visit (21.1 h) and ran blind period searches (NUFFT Lomb-Scargle and Fast Folding Algorithm) across all 350,491 stars. Candidates were tested independently on 108 exposures from 17 November 2026 (12.1 days earlier, +13 deg roll) and 52 calibrated L2 exposures across all eight filters (`F062`–`F213`) from Roman Program 1006 on 9-10 November 2026 (20.5 days earlier, -25 deg roll, 14 WFI detectors) using tight `r = 1.5 px` forced-aperture photometry calibrated onto official L4 PSF fluxes (1.6-2.1% scatter). Across 11 clean overlapping JWST Wang et al. (2025) eclipsing binaries, our three-visit periods match multi-year JWST periods to 0.001-0.036% (median 0.013%).

## Results
Of 84 two-visit periodic variables, 47 matched prior JWST or Roman lists within 0.5 arcsec and were excluded; 37 were unlisted everywhere, and 23 pass our strict pure-F146 three-visit gold cuts (`r_Nov17 >= 0.92`, `delta-chi2_Nov17 >= 428`, `r_P1006 >= 0.72` [median 0.967], `delta-chi2_P1006 >= 17.4` [median 68.6], cycle-count alias gap >= 40.9, on-star difference PSF offset <= 0.25 px [median 14 mas, 0 dipoles]). Zero of 199 Program 1006 and zero of 271 Nov 17 quiet LMC reference stars pass these cuts. All 23 trace the LMC bar lower main sequence (`M_F146 = +3.7` to `+5.6`, G through early-M dwarfs). Six showcase systems appear below; all 23 are in `targets.csv`.

| Designation | F146 (AB) | F062-F158 | Period (d) | Depth | P1006 r / dchi2 | Type |
|---|---:|---:|---:|---:|---:|---|
| Roman J052200.54-692718.4 | 23.57 | +0.18 | 0.28963 | 46.4% | 0.972 / 97.7 | Isolated detached EB (lead, 5 SCAs) |
| Roman J052226.96-692915.0 | 22.44 | -0.10 | 0.60428 | 26.2% | 0.985 / 205.2 | Unequal detached / Beta Lyrae EB |
| Roman J052143.62-692845.6 | 23.41 | -0.01 | 0.26394 | 39.0% | 0.987 / 146.1 | Faint W UMa contact EB (9 SCAs) |
| Roman J052200.59-693149.9 | 24.11 | +1.03 | 0.21774 | 39.5% | 0.973 / 87.6 | 5.2 h K/M-dwarf contact EB |
| Roman J052233.47-692820.4 | 23.19 | +0.24 | 0.28294 | 38.4% | 0.969 / 161.5 | Unequal contact EB (offset 0.05 px) |
| Roman J052202.20-692634.1 | 22.54 | +0.24 | 0.33747 | 19.3% | 0.994 / 74.3 | Narrow detached EB |

## Discussion
These are photometric candidates without spectroscopy. For detached and symmetric contact binaries with indistinguishable odd and even eclipse depths (including the lead star `Roman J052200.54-692718.4`), the true orbital period may be `2P` rather than `P`. Crowding in the LMC bar can dilute single-aperture depths slightly, though all 23 localize on the target pixel with zero dipoles across three roll angles and up to nine independent WFI detectors. Fourteen further unlisted two-visit binaries were held back because Program 1006 sampled mainly their flat baselines or had difference offsets between 0.26 and 0.43 px.
