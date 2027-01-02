# FFP Matched Filter, Multi-Band Achromaticity, and Streaming `lens-events`

This note documents the free-floating planet (FFP) matched filter and multi-band achromaticity
checks in [`crates/gaiaphot/src/ffp_filter.rs`](../crates/gaiaphot/src/ffp_filter.rs), together
with bounded-RAM streaming in [`crates/gaiaphot/src/lens_events.rs`](../crates/gaiaphot/src/lens_events.rs).
See [microlensing.md](microlensing.md) for the single-lens / flare classifier and section-level
vetting rules.

## Multi-scale Paczyński matched filter (`scan_ffp`)

`scan_ffp(t, y, dy, &FfpFilterOptions)` scans a single-band light curve across a log-spaced bank of
Einstein timescales `t_E ∈ [te_min, te_max]` (default `0.02` to `100.0`, `24` scales, `u0_ref = 0.3`).

- Non-finite timestamps, fluxes, or errors (`dy <= 0`) are discarded; unsorted curves are sorted by
  time before scanning.
- At each scale `t_E`, a two-pointer window covers `±4 t_E` while trial centers advance in steps of
  `0.25 t_E` (jumping across empty gaps with fewer than two observations).
- The symmetric kernel `K(Δt; t_E) = A(√(u0_ref² + (Δt / t_E)²)) - 1` reuses `gaiaphot::lens::point`.
- Baseline `f_0` is the median of points outside `±3 t_E` (falling back to the global median when
  fewer than 5 outside points exist). Weights are normalized by the minimum positive error so the
  statistic stays invariant across arbitrary flux scales:

  $$\mathrm{SNR}(t_0, t_E) = \frac{\sum_i w_i K_i (f_i - f_0)}{\sqrt{\sum_i w_i K_i^2}}, \qquad w_i = \frac{1}{\sigma_i^2}.$$

- To suppress repeating variables, greedy non-maximum suppression at `best_te` counts distinct
  excursions passing `snr > 0.5 * best_snr` and `snr >= 0.75 * min_snr` separated by
  `|Δt| > 4 * best_te`.
- `passes_prefilter` requires `best_snr >= min_snr` (default `6.0`),
  `n_in_event >= min_points_in_event` (default `4` points with `K >= 0.1 * K(0)`), and
  `n_distinct_peaks <= max_distinct_peaks` (default `2`).

The filter is off by default (`VetOptions::use_ffp_prefilter`), and no command turns it on. Keep it off for speed: on a quiet
star with Roman's 8,000 points it took 148 ms, while `lens::classify` turns the same star away in 2.1 ms. It lost none of
the simulated events in Roman-like data (`t_E` of 0.1 to 30 days), and 1 of 3 at 30 days in Gaia-like data.

## Multi-band achromaticity & angular source radius (`check_achromaticity`)

`check_achromaticity(bands, band_names, report, &AchromaticOptions)` evaluates the best lens fit
(`report.disc.as_ref().unwrap_or(&report.point)`) inside `|t - t0| <= event_half_width_te * te`
(default `2.5`).

- For each band with positive `source_flux[b]`, it solves the weighted linear scale `alpha_b` in
  `flux - (F_S + F_B) ≈ alpha_b * F_S * (A(t) - 1)` together with formal uncertainty `err_alpha_b`
  and the reduced chi-squared `band_chi2_red` of the fixed achromatic (`alpha_b = 1`) model.
- True achromatic microlensing yields `alpha_b ≈ 1.0` across bands, keeping `max_ratio_diff`
  (`max - min` across valid bands, or `|alpha_0 - 1|` for one band) `<= 0.35`,
  `max_scale_sigma <= 4.0`, and `band_chi2_red <= 3.0`. Against reference source fluxes, chromatic
  flares diverge directly in `alpha_b` and `max_ratio_diff`; under a joint `lens::classify` refit
  with `blend_flux >= 0`, absorbing a strong chromatic excess distorts the shared shape and spikes
  `band_chi2_red` and `max_scale_sigma`, failing `is_achromatic` as well.
- When a recognized blue/red band pair is present (`F087`/`F146`, `F146`/`F213`, `F087`/`F213`,
  `BP`/`RP`, `G`/`RP`, `BP`/`G`), `source_color_ab = -2.5 * log10(F_{S,blue} / F_{S,red})`.
- Using calibrated AB fluxes in `µJy` (`m_AB = 23.9 - 2.5 * log10(F_uJy)`, `photdata::AB_UJY`),
  `theta_star_uas` is estimated from an approximate unextincted dwarf/giant color–surface-brightness
  scaling (`log10(2 θ_* [mas]) = a_0 + a_1 (m_blue - m_red) - 0.2 m_red`). Real Galactic bulge
  candidates require extinction correction (`E(B-V)`, `A_red`) and calibrated zero points before
  treating `theta_star_uas` or `theta_e_mas` as precision measurements.
- When `report.disc` reports `rho > 0`, the angular Einstein radius is
  `theta_e_mas = (theta_star_uas / rho) * 1e-3`.

## Bounded-RAM streaming in `lens_events::save_with`

`lens_events::save_with` replaces single-shot section loading with a two-pass bounded-RAM pipeline
while preserving all existing public APIs and vetting behavior:

1. **Pre-scan:** streams `band`, `time`, `flux`, `flux_err`, and `flag` to obtain exact `(t_min, t_max)`
   bounds so the 8,192-bin `TimeHistogram` matches single-shot counts bit-for-bit.
2. **Pass 1 (chunked classification):** streams `Table::Measurements` in 65,536-row Arrow batches,
   grouping complete `source_id` light curves (never splitting a star across chunk boundaries) and
   flushing whenever accumulated valid points reach `VetOptions::chunk_points` (default `4_000_000`;
   `usize::MAX` loads a section as a single chunk). Each chunk updates the histogram, records a
   compact per-band `>= 13`-point eligibility mask, runs `lens::classify` in parallel (optionally
   gated by `scan_ffp` when `VetOptions::use_ffp_prefilter` is true), and retains only
   `Verdict::Lens` stars.
3. **Pass 2 (indexed neighbor loading):** if candidates were found, resolves coordinates from
   `Table::Sources` (with `gaia::cell_position` fallback for `gaia::DR4`), selects the exact same
   `<= max_neighbors` spatial neighbors per candidate, and reads only the union of uncached neighbor
   IDs via `photdata::store::read(..., Some(("source_id", &need_ids)))`, benefiting from Parquet
   page-index pushdown.

Verification tests live in [`crates/gaiaphot/tests/ffp_multiband.rs`](../crates/gaiaphot/tests/ffp_multiband.rs).
