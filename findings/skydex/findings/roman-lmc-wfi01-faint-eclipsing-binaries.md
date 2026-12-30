---
id: roman-lmc-wfi01-faint-eclipsing-binaries
name: "Roman J052143.62-692845.6"
batch_count: 19
short_description: "19 more faint LMC bar eclipsing binaries (F146 22.1-24.1 AB), confirmed across three Roman visits"
claim: "19 candidate faint eclipsing binaries (AB 22.1-24.1 in F146) in the Large Magellanic Cloud bar, disjoint from our posted roman-lmc-nineteen-variable-stars entry and unlisted across 18 classical catalogues, JWST Wang et al. (2025), and prior public Roman lists, each confirmed across three Roman visits spanning 20.5 days, three roll angles, and up to nine WFI detectors."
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
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052143_ref.webp
      label: "Roman J052143.62-692845.6 · mean F146 reference (AB 23.41, 2.75 arcsec)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052143_diff.webp
      label: "Roman J052143.62-692845.6 · eclipse minimum difference (39% dip, offset 0.18 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052226_ref.webp
      label: "Roman J052226.96-692915.0 · mean F146 reference (AB 22.44, P = 0.60428 d)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052226_diff.webp
      label: "Roman J052226.96-692915.0 · eclipse minimum difference (offset 0.20 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052141_ref.webp
      label: "Roman J052141.51-693120.8 · mean F146 reference (AB 22.64, contact EB)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052141_diff.webp
      label: "Roman J052141.51-693120.8 · eclipse minimum difference (31% dip, offset 0.13 px)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200k_ref.webp
      label: "Roman J052200.59-693149.9 · mean F146 reference (AB 24.11, 5.2 h K/M dwarf)"
      crosshair: [0.5, 0.5]
    - src: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/j052200k_diff.webp
      label: "Roman J052200.59-693149.9 · eclipse minimum difference (40% dip, offset 0.21 px)"
      crosshair: [0.5, 0.5]
  fov_arcsec: 2.75
  figure: findings/assets/roman-lmc-wfi01-faint-eclipsing-binaries/figure.webp
  figure_caption: "Left: three-visit phase-folded F146 light curves and 1.65 arcsec REF/DIFF cutouts for six showcase binaries (blue: Nov 29-30; orange: Nov 17 at +13 deg; teal: Nov 9-10 Program 1006 at -25 deg on other WFI detectors). Right: Program 1006 F062-F158 vs F146 colour-magnitude diagram showing all 19 disjoint binaries along the LMC bar lower main sequence below the ~22.5 AB single-exposure catalogue limit."
coords:
  ra_deg: 80.431767
  dec_deg: -69.479345
  epoch_mjd: 61373.92
identifiers:
  - "Roman J052143.62-692845.6"
  - "Roman J052121.31-693046.8"
  - "Roman J052141.51-693120.8"
  - "Roman J052134.11-692749.5"
  - "Roman J052149.69-692658.6"
  - "Roman J052233.47-692820.4"
  - "Roman J052203.01-692648.1"
  - "Roman J052152.65-693201.6"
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
    value: "AB 22.14-24.11 in F146 (median 22.98)"
    dim: "L4-calibrated out-of-eclipse; 1.5-2 mag below typical single-exposure catalogues"
  - label: periods
    value: "0.207-0.604 days (5.0-14.5 hours)"
    dim: "20.5-day three-visit lock (median 0.013% error on 11 JWST Wang+2025 overlaps)"
  - label: three-visit confirmation
    value: "19 of 19 in Nov 9-10 (P1006), Nov 17 & Nov 29-30 (P1018)"
    dim: "median r09 = 0.969, delta-chi2 = 68.6 across 10 WFI detectors and 3 roll angles"
  - label: negative controls
    value: "0 of 199 (P1006) and 0 of 271 (Nov 17) quiet LMC stars pass"
    dim: "max P1006 quiet-star delta-chi2 = 16.0 even with free amplitude"
  - label: difference localization
    value: "0.01-0.25 px (median 0.12 px = 13 mas)"
    dim: "all 19 on-star PSF bullseyes with zero dipoles"
  - label: nearest prior entry
    value: "2.21-10.32 arcsec (median 6.21 arcsec); >= 9.76 arcsec from roman-lmc-nineteen-variable-stars"
    dim: "across 18 classical catalogues, JWST Wang+2025, Skydex, and public Roman lists"
reproduce:
  command: python3 findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/verify.py
  files:
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/verify.py
      label: Recomputes out-of-sample Nov 17 and Program 1006 confirmation and quiet-control rates
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/targets.csv
      label: Positions, 8-filter AB magnitudes, 3-visit periods, eclipse depths, and audit metrics for all 19 binaries
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/lead_lightcurve.csv
      label: Three-visit F146 phase-folded photometry for lead star Roman J052143.62-692845.6
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/three_visit_photometry.csv
      label: Full three-visit F146 photometry for all 19 binaries across Programs 1018 and 1006
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/quiet_controls.csv
      label: Negative-control metrics for 199 Program 1006 and 271 Nov 17 quiet LMC reference stars
    - path: findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/known_check_summary.csv
      label: Per-catalogue cross-match audit across all classical, JWST, Skydex, and public Roman sources
  repo: https://github.com/pie-tras/astro-research
  data_inputs: "Public Roman WFI commissioning L2 calibrated images (Programs 1018 and 1006) and L4 calibration catalogues at MAST/AWS Open Data"
credit:
  observed_by: "NASA Nancy Grace Roman Space Telescope, Wide Field Instrument, programs 1018 and 1006"
  measured_by: "@pie-tras with Gemini (Google), on Roman public L2 calibrated images"
  found_by: "@pie-tras with Gemini (Google). Complements our brighter entry roman-lmc-nineteen-variable-stars (@pie-tras with Claude); earlier LMC variable searches in this field by Wang et al. (2025, JWST), @pmcao and colleagues, Prashanth BN, Nicholas Hernandez, @vishnu597, scope-ml/roman, @palvimaki, @rubind, and N. M. Kamat"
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
    - "Skydex (macrogrants/skydex through 2026-12-30, including our own roman-lmc-nineteen-variable-stars)"
    - "Public Roman LMC variable lists on Zenodo (Cao et al. 25146633/25148215; Prashanth BN 25322565/25406915/25661008/25474319/25249155/25276047; Nicholas Hernandez 25522371; N. M. Kamat 25114896), Hugging Face (vishnu597), GitHub (scope-ml/roman, positional overlap check only), and arXiv"
  result: "Zero matches within 2.21 arcsec for any of the 19 binaries (median nearest prior entry 6.21 arcsec; >= 9.76 arcsec from roman-lmc-nineteen-variable-stars; >= 4.86 arcsec from JWST Wang et al. 2025; >= 5.08 arcsec from OGLE/VMC/Gaia/VSX/SIMBAD/MACHO/EROS-2). Among the wider 84 two-visit sample, 47 matched prior JWST or external Roman lists and 7 matched roman-lmc-nineteen-variable-stars (4 of them gold), all excluded here. ESA Gaia DR4 TAP returned intermittent HTTP 503 on the eastern half of the field, but all 19 stars sit at F146 = 22.14-24.11 AB, well below Gaia's G ~ 21 limit."
reported_to: "not yet"
viewer_data:
  plot:
    made_from: {"file": "findings/code/roman-lmc-wfi01-faint-eclipsing-binaries/lead_lightcurve.csv", "x": "phase", "y": ["rel_flux_pct"], "err": "rel_err_pct", "by": "visit"}
    mode: "scatter"
    x_label: "Orbital phase (P = 0.26394 d, primary minimum at 0.25)"
    y_label: "Relative F146 brightness (%)"
    series:
      - label: "Nov 17 (P1018, +13 deg)"
        style: points
        points:
          [[0.0051, -6.35, 3.19], [0.0154, -10.71, 3.28], [0.0256, -7.48, 3.17], [0.0357, -5.35, 3.26], [0.046, -3.16, 3.25], [0.0564, -3.76, 3.15], [0.0665, -3.7, 3.22], [0.0766, -7.55, 3.18],
           [0.0867, -12.38, 3.09], [0.0968, -12.17, 3.05], [0.1068, -9.9, 3.22], [0.1167, -14.82, 3.21], [0.1267, -11.41, 3.09], [0.1368, -21.74, 3.09], [0.147, -19.58, 2.99], [0.1572, -23.01, 3.11],
           [0.1674, -26.71, 3.08], [0.1775, -25.66, 3.02], [0.1878, -30.13, 3.18], [0.1977, -34.6, 2.99], [0.208, -34.97, 3.01], [0.2182, -40.19, 3.01], [0.2282, -41.93, 3.23], [0.2382, -40.86, 2.91],
           [0.2483, -44.91, 3.05], [0.2584, -39.43, 2.9], [0.2686, -44.94, 2.94], [0.2786, -40.17, 3.04], [0.2989, -30.77, 3.01], [0.309, -31.51, 3.13], [0.3189, -28.19, 3.12], [0.3288, -29.68, 2.96],
           [0.3392, -23.26, 3.18], [0.3592, -12.98, 3.05], [0.369, -17.39, 3.04], [0.379, -16.84, 3.19], [0.3893, -10.95, 3.15], [0.3995, -11.24, 3.06], [0.4197, -12.6, 3.07], [0.4298, -3.28, 3.25],
           [0.4501, -8.4, 3.08], [0.4604, -5.95, 3.33], [0.4807, -6.14, 3.14], [0.491, -8.31, 3.19], [0.511, -2.54, 3.28], [0.5212, -4.81, 3.36], [0.5419, -1.05, 3.24], [0.552, -2.58, 3.2],
           [0.562, -9.03, 3.07], [0.5621, -7.92, 3.28], [0.5719, -9.01, 3.26], [0.5724, -8.91, 3.33], [0.582, -3.7, 3.27], [0.5827, -10.52, 3.31], [0.592, -12.72, 3.14], [0.5928, -12.73, 3.1],
           [0.6021, -9.87, 3.26], [0.6028, -11.26, 3.24], [0.6122, -6.72, 3.14], [0.6128, -10.29, 3.17], [0.6222, -15.74, 3.19], [0.623, -16.93, 3.13], [0.6323, -16.72, 3.33], [0.6331, -18.99, 3.15],
           [0.6423, -18, 3.03], [0.6435, -25.53, 3.32], [0.6522, -21.02, 3.11], [0.6623, -20.82, 3.15], [0.6723, -16.9, 3.17], [0.6824, -32.71, 3.09], [0.6924, -31.27, 3.1], [0.7025, -32.81, 3.13],
           [0.7126, -37.23, 2.93], [0.7227, -40.73, 3.04], [0.7328, -42.47, 3.03], [0.7429, -42.47, 2.92], [0.7529, -43.73, 3], [0.7629, -39.44, 3.06], [0.7728, -44.86, 3.02], [0.7829, -40.41, 3.05],
           [0.793, -35.94, 3.16], [0.8032, -35.99, 2.99], [0.8131, -34.88, 3.02], [0.8231, -29.49, 3.06], [0.8333, -22.63, 3.15], [0.8433, -21.52, 3.26], [0.8533, -19.25, 3.09], [0.8634, -12.97, 3.18],
           [0.8733, -14.37, 3.15], [0.8834, -13.94, 3.3], [0.8937, -7.3, 3.13], [0.9037, -10.53, 3.23], [0.9139, -6.72, 3.22], [0.924, -12.34, 3.33], [0.9343, -6.2, 3.27], [0.9442, -2.11, 3.14],
           [0.9543, -10.15, 3.18], [0.9644, -3.27, 3.29], [0.9747, -0.28, 3.33], [0.9848, -3.74, 3.17], [0.995, -6.39, 3.26]]
      - label: "Nov 29-30 (P1018, wfi01)"
        style: points
        points:
          [[0.0009, -2.05, 3.39], [0.0052, -8.16, 3.41], [0.0145, -1.36, 3.41], [0.0216, -9.12, 3.37], [0.0263, -0.8, 3.44], [0.0567, -4.08, 3.39], [0.0627, 0.6, 3.34], [0.0677, 3.88, 3.33],
           [0.0779, -11.91, 3.34], [0.0837, -6.42, 3.33], [0.0882, -11.8, 3.34], [0.1188, -12.39, 3.37], [0.1257, -17.71, 3.28], [0.1292, -12.7, 3.35], [0.1396, -15.22, 3.32], [0.1462, -17.74, 3.3],
           [0.1508, -20.07, 3.31], [0.156, -23.42, 3.26], [0.18, -32.22, 3.25], [0.1877, -28.63, 3.23], [0.1935, -31.96, 3.21], [0.1972, -28.07, 3.2], [0.2008, -37.67, 3.25], [0.2078, -44.71, 3.12],
           [0.2144, -41.86, 3.19], [0.2175, -36.5, 3.22], [0.2421, -45.78, 3.18], [0.2492, -32.92, 3.09], [0.2552, -39.35, 3.14], [0.2595, -44.79, 3.16], [0.2627, -49.97, 3.16], [0.2696, -40, 3.13],
           [0.2758, -44.71, 3.13], [0.2806, -45.85, 3.17], [0.3035, -33.47, 3.14], [0.3105, -27.49, 3.24], [0.317, -34.96, 3.28], [0.322, -26.52, 3.23], [0.3247, -23.64, 3.3], [0.3312, -19.26, 3.22],
           [0.3375, -23.17, 3.27], [0.3435, -21.51, 3.3], [0.3656, -13.03, 3.34], [0.3741, -10.97, 3.56], [0.3791, -20.75, 3.24], [0.3851, -24.14, 3.27], [0.3859, -14.42, 3.35], [0.3956, -16.22, 3.36],
           [0.4003, -7.96, 3.31], [0.4055, -12.79, 3.31], [0.4268, -5.9, 3.35], [0.4366, -4.94, 3.38], [0.4411, -11.94, 3.32], [0.4462, -5.83, 3.35], [0.4477, -6.99, 3.37], [0.4575, -7.78, 3.41],
           [0.4617, -3.14, 3.36], [0.4675, -7.81, 3.71], [0.4885, -6, 3.4], [0.4985, 0.33, 3.46], [0.5035, 2.25, 3.31], [0.5087, 1.38, 3.37], [0.5188, -5.54, 3.34], [0.5245, -9.59, 3.32],
           [0.529, -11.09, 3.3], [0.5599, -10.76, 3.33], [0.5656, -12.21, 3.35], [0.5706, -8.17, 3.36], [0.581, -2.74, 3.37], [0.5868, -7.79, 3.34], [0.5911, -11.04, 3.37], [0.6222, -12.08, 3.36],
           [0.6282, -15.26, 3.3], [0.6319, -11.5, 3.33], [0.6425, -16.76, 3.33], [0.6496, -22.52, 3.24], [0.6532, -21.52, 3.3], [0.6836, -35.81, 3.26], [0.6914, -18.8, 3.14], [0.6935, -30.34, 3.22],
           [0.7043, -32.79, 3.23], [0.7119, -45.37, 3.12], [0.7144, -42.37, 3.23], [0.7456, -37.61, 3.19], [0.7529, -35.41, 3.18], [0.756, -39.51, 3.2], [0.7668, -42.15, 3.21], [0.7732, -39.99, 3.13],
           [0.7771, -35.56, 3.23], [0.8073, -32.67, 3.21], [0.8151, -23.15, 3.23], [0.8179, -35.11, 3.26], [0.8285, -32.12, 3.26], [0.8364, -26.03, 3.26], [0.8383, -25.31, 3.27], [0.8693, -16.75, 3.35],
           [0.8777, -10.72, 3.33], [0.8795, -15.17, 3.27], [0.8904, -12.96, 3.36], [0.898, -7.07, 3.3], [0.9008, -11.58, 3.34], [0.9311, -4.8, 3.35], [0.9389, -10.8, 3.37], [0.9428, -9.09, 3.43],
           [0.9521, -4.6, 3.35], [0.9589, -3.04, 3.31], [0.9638, -3.21, 3.36], [0.9941, -5.72, 3.42]]
      - label: "Nov 9-10 (P1006, 9 SCAs)"
        style: points
        points:
          [[0.0096, -2.36, 3.77], [0.0344, -5.9, 3.29], [0.1172, -11.56, 3.42], [0.122, -13.92, 3.27], [0.1318, -16.71, 3.46], [0.1436, -17.86, 3.47], [0.1467, -21.36, 3.43], [0.1484, -18.52, 3.55],
           [0.1851, -32.49, 3.5], [0.1995, -36.23, 3.37], [0.291, -41.09, 3.67], [0.3151, -35.73, 3.38], [1, -7.88, 3.64]]
---

## Plain-language summary
Nineteen faint pairs of sun-like and smaller stars in the bar of the Large Magellanic Cloud regularly dim by 18 to 42 percent as one star passes in front of its partner every 5 to 14.5 hours. Earlier Roman searches — including our brighter 19-star entry from the 50,000-star catalogue — missed them because they sit below single-exposure catalogue limits; deep image subtraction across 350,491 stars and three separate Roman visits confirm every one.

## Introduction
Several teams have catalogued variable stars in the Roman Program 1018 LMC bar field — including [short-period variables by @pmcao and colleagues](https://skydex.org/roman-lmc-short-period-variable-candidates), [three-visit variables by @palvimaki](https://skydex.org/roman-lmc-three-visits), [shallow dips by @rubind](https://skydex.org/roman-lmc-wfi01-shallow-dips), our own brighter [19 variable stars](https://skydex.org/roman-lmc-nineteen-variable-stars), and public lists by Prashanth BN, Nicholas Hernandez, @vishnu597, and `scope-ml/roman` — alongside multi-year JWST NIRCam monitoring by Wang et al. (2025). Prior Roman searches drew from L4 single-exposure catalogues (which taper off near F146 ~ 22.5 AB) or our earlier 50,000-star reference cap. Here we search an unbounded 350,491-star co-added reference with direct image subtraction and keep only binaries disjoint from all checked lists.

## Methods
We built a 162-exposure co-added `wfi01` F146 reference on 29-30 November 2026 (21.1 h) and ran blind period searches (NUFFT Lomb-Scargle and Fast Folding Algorithm) across all 350,491 stars. Candidates were tested independently on 108 exposures from 17 November 2026 (12.1 days earlier, +13 deg roll) and 52 calibrated L2 exposures across all eight filters (`F062`–`F213`) from Roman Program 1006 on 9-10 November 2026 (20.5 days earlier, -25 deg roll, 14 WFI detectors) using `r = 1.5 px` forced-aperture photometry calibrated onto official L4 PSF fluxes (1.6-2.1% scatter). Across 11 clean overlapping JWST Wang et al. (2025) eclipsing binaries, our three-visit periods match multi-year JWST periods to 0.001-0.036% (median 0.013%).

## Results
Of 84 two-visit periodic variables, 47 matched prior JWST or external Roman lists within 0.5 arcsec and 7 matched our posted [roman-lmc-nineteen-variable-stars](https://skydex.org/roman-lmc-nineteen-variable-stars) (all excluded); 30 remain unlisted everywhere, and 19 pass our strict pure-F146 three-visit gold cuts (`r_Nov17 >= 0.92`, `delta-chi2_Nov17 >= 428`, `r_P1006 >= 0.72` [median 0.969], `delta-chi2_P1006 >= 17.4` [median 68.6], alias gap >= 40.9, on-star difference PSF offset <= 0.25 px [median 13 mas, 0 dipoles]). Zero of 199 Program 1006 and zero of 271 Nov 17 quiet LMC reference stars pass these cuts. All 19 have `F062` and `F158` colours tracing the LMC bar lower main sequence (`M_F146 = +3.7` to `+5.6`, G through early-M dwarfs). Six showcase binaries appear below; all 19 are in `targets.csv`.

| Designation | F146 (AB) | F062-F158 | Period (d) | Depth | P1006 r / dchi2 | Type |
|---|---:|---:|---:|---:|---:|---|
| Roman J052143.62-692845.6 | 23.41 | -0.01 | 0.26394 | 39.0% | 0.987 / 146.1 | Faint W UMa contact EB (lead, 9 SCAs) |
| Roman J052226.96-692915.0 | 22.44 | -0.10 | 0.60428 | 26.2% | 0.985 / 205.2 | Unequal detached / Beta Lyrae EB |
| Roman J052141.51-693120.8 | 22.64 | -0.15 | 0.30445 | 31.4% | 0.976 / 217.8 | Contact EB (7 SCAs, alias gap 884) |
| Roman J052200.59-693149.9 | 24.11 | +1.03 | 0.21774 | 39.5% | 0.973 / 87.6 | 5.2 h K/M-dwarf contact EB (7 SCAs) |
| Roman J052233.47-692820.4 | 23.19 | +0.24 | 0.28294 | 38.4% | 0.969 / 161.5 | Unequal contact EB (offset 0.05 px) |
| Roman J052202.20-692634.1 | 22.54 | +0.24 | 0.33747 | 19.3% | 0.994 / 74.3 | Narrow detached EB |

## Discussion
These are photometric candidates without spectroscopy. For detached and symmetric contact binaries with indistinguishable odd and even eclipse depths, the true orbital period may be `2P` rather than `P`. Crowding in the LMC bar can dilute single-aperture depths slightly, though all 19 localize on the target pixel with zero dipoles across three roll angles and up to nine independent WFI detectors. Eleven further unlisted two-visit binaries were held back because Program 1006 sampled mainly their flat baselines or had difference offsets between 0.26 and 0.43 px.
