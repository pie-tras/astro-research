# Multi-Band Periodograms, Cadence Aliases & Variability Features

[`gaiaphot::multiband`](../crates/gaiaphot/src/multiband/mod.rs) implements roadmap items
[`P3.4.2`–`P3.4.3`](roadmap/phase-3-science-engines.md#p34--general-time-series-multi-band-variability--nufft-speedups)
(plus flux-space periodograms from `P3.4.1`) with zero new crate dependencies:

- [`periodogram.rs`](../crates/gaiaphot/src/multiband/periodogram.rs): multi-harmonic GLS, regularized
  multi-band Lomb–Scargle (VanderPlas & Ivezić 2015), flux-space periodograms, weighted spectral
  window functions, and cadence alias flagging.
- [`features.rs`](../crates/gaiaphot/src/multiband/features.rs): single-band summary variability
  features (including Stetson `J`/`K`/`L` and von Neumann `eta`), Rayon-parallel CSR batch
  extraction, two-band synchronous Stetson `J`, and weighted Deming/York fractional-residual
  color-slope classification.

## Periodograms & Alias Flagging

| API | Description |
| --- | --- |
| `gls_harmonic` / `gls_harmonic_par` | Fits `y(t) = c_0 + sum_{m=1..=nterms} [a_m cos(2π m f t) + b_m sin(2π m f t)]` (`nterms` in `1..=5`) via inverse-variance weighted SPD Cholesky on the `(2K+1)×(2K+1)` normal equations (times centered at `t_mid`, weights normalized to sum to 1, `1e-12` ridge fallback on rank-deficient systems, exact constant-signal zero guard, output clamped to `[0, 1]`). Validates lengths, `nterms`, grid, finiteness, and `dy > 0`. |
| `multiband_ls` / `multiband_ls_par` | Joint VanderPlas & Ivezić (2015) model over `MultiBandCurve` (`BandSeries` slices) with shared base harmonics (`nterms_base` in `1..=5`, penalty `reg_base`), unregularized per-band zero-point offsets, and L2-regularized per-band residual harmonics (`nterms_band` in `0..=2`, penalty `reg_band`). Defaults: `(1, 1, 0.0, 1e-6)`. Subtracts each band's weighted mean baseline prior to fitting (with exact constant-band zero guard), filters non-finite/`err <= 0` points cleanly, and returns `P(f) = 1 - chi2(f) / chi2_band_means` clamped to `[0, 1]`. |
| `flux_periodogram` / `flux_periodogram_par` | Multi-harmonic GLS (`nterms` in `1..=5`) operating directly on arbitrary finite fluxes—including zero and negative difference fluxes—without magnitude conversion. |
| `window_function(t, dy, grid)` | Exact weighted spectral window `W(f) = |sum w_j exp(-2π i f t_j)|^2 / (sum w_j)^2` (uniform weights when `dy` is `None`, inverse-variance `1 / dy^2` otherwise). |
| `check_aliases(f_peak, t, dy, opt)` | Returns `AliasReport { is_alias, window_power_at_peak, matched_aliases }`. Checks `W(f_peak)`, standard cadence frequencies, if the data's own window peaks there (`1.000000 c/d` solar day, `1.002738 c/d` sidereal day, and Gaia 6-h spin harmonics `2, 4, 8, 12 c/d`), top local maxima of `W(f)` (skipping the DC main lobe), and beat frequencies `|f_peak ± f_win|` landing on significant window peaks (guarded away from DC). `AliasOptions::tol_df` is in cycles per time unit (days). Finds peaks made by the cadence alone. It does not tell a true frequency `f` from `f ± 1 c/d`. |

## Variability Features & Two-Band Helpers

`extract_features(t, y, dy, pair_dt_days)` filters non-finite timestamps/values and
non-finite/non-positive errors, sorts internally by time when unsorted, and returns `NaN` for
metrics undefined at small `n` without panicking or dividing by zero:

- **Moments & quantiles:** `n`, `weighted_mean`, `median`, `mad`, `iqr`, `std` (sample),
  `skewness` (adjusted Fisher–Pearson `G_1`, `n >= 3`), `kurtosis` (unbiased excess kurtosis
  `G_2`, expected `0.0` for Gaussian noise, `n >= 4`), `amplitude` (`(p95 - p5) / 2`).
- **Scatter & outlier fractions:** `reduced_chi2`, normalized `excess_variance`
  `(var - mean(dy^2)) / weighted_mean^2`, `beyond_1std` / `beyond_2std` (fraction with
  `|y_i - weighted_mean| > k * std`).
- **Coherence & Stetson (1996) indices:** `von_neumann_eta` (time-sorted `sum((y_{i+1}-y_i)^2) / sum((y_i-mean)^2)`, expected `2.0` for white noise, `<< 0.5` for smooth coherent variables),
  `stetson_k` (`mean(|delta|) / sqrt(mean(delta^2))`, expected `0.798` for Gaussian), `stetson_j`
  (non-overlapping adjacent pairs with `dt <= pair_dt_days`, or consecutive pairs `(0, 1), (2, 3), ...`
  when `pair_dt_days <= 0`), and `stetson_l = stetson_j * stetson_k / 0.798`.
- **Parallel batch:** `extract_features_batch(t, y, dy, offsets, pair_dt_days)` processes CSR-packed
  light curves across Rayon workers with scratch-buffer reuse.
- **Two-band helpers:** `stetson_j_two_band` and `color_slope` match epochs greedily one-to-one
  within `pair_dt_days`. `color_slope` runs York (2004) iteratively reweighted Deming regression on
  fractional flux residuals `(y2 / med2 - 1)` vs `(y1 / med1 - 1)` (yielding `slope ≈ 1.0` for
  achromatic microlensing of an unblended star without OLS attenuation bias, and `slope != 1.0` for chromatic flares).
  With light of other stars, a true lens gives the ratio of the bands' lensed shares instead: 2 for 60% and 30%.

## Usage Example

```rust
use gaiaphot::ls::Grid;
use gaiaphot::multiband::{
    AliasOptions, BandSeries, MultiBandCurve, MultiBandOptions, check_aliases, color_slope,
    extract_features, gls_harmonic_par, multiband_ls_par,
};

let grid = Grid::auto(&t, 5.0, 5.0);
let h3 = gls_harmonic_par(&t, &y, &dy, grid, 3)?;
let curve = MultiBandCurve {
    bands: vec![
        BandSeries { name: "G", time: &t_g, flux: &f_g, err: &e_g },
        BandSeries { name: "BP", time: &t_bp, flux: &f_bp, err: &e_bp },
        BandSeries { name: "RP", time: &t_rp, flux: &f_rp, err: &e_rp },
    ],
};
let mb = multiband_ls_par(&curve, grid, MultiBandOptions::default())?;
let alias = check_aliases(f_peak, &t_g, Some(&e_g), &AliasOptions::default());
let feats = extract_features(&t_g, &f_g, &e_g, 0.25)?;
let cs = color_slope(&t_bp, &f_bp, &e_bp, &t_rp, &f_rp, &e_rp, 0.1);
```

## Validated Results

Measured by [`crates/gaiaphot/tests/multiband_variability.rs`](../crates/gaiaphot/tests/multiband_variability.rs)
(8 integration tests passing, `clippy --all-targets -- -D warnings` clean):

| Test | Requirement | Measured |
| --- | --- | --- |
| `gls_harmonic(nterms=1)` vs [`ls::power_par`](../crates/gaiaphot/src/ls.rs) | `< 1e-11` | `n=53` (direct): `3.131e-13`; `n=220` (NUFFT): `6.505e-14` |
| Constant signal (`gls_harmonic` & `multiband_ls`) | exact `0.0` (no rounding blow-up) | pass |
| Eclipsing binary (`f_true = 0.250`, depths `0.60`/`0.18`, `width = 0.08`) | `n=1` picks `2*f_true`, `n=3` recovers `f_true` | `n=1`: `0.5000` (`P=0.571`, `P@f_true=0.336`); `n=3`: `0.2500` (`P=0.957`) |
| Sawtooth RR Lyrae (`f_true = 1.7241`) | `n=3` beats `n=1` on fundamental | `n=1`: `1.7250` (`P=0.768`); `n=3`: `1.7250` (`P=0.932`) |
| Sparse 3-band (`Gaia_G`/`ZTF_g`/`ZTF_r`, 9 epochs each, huge zero points) | joint recovers `f_true = 0.6370`; single bands fail | single bands peak at `1.6320` / `1.3120` / `2.3080`; multi-band: `0.6380` (`P=0.976`), `±1e7` offset max diff `7.098e-10` |
| `flux_periodogram` (difference flux with `0.0` and `< -100`) | recovers `f_true = 0.8120` | `f_est=0.8103`, `P=0.9715` |
| `window_function` & `check_aliases` | flags sidereal day & Gaia 6-h spin; clears real periods | sidereal `1.002738`: `is_alias=true`, `W=0.9993`; real `0.3115`: `is_alias=false`, `W=0.00031`; Gaia `4.0`: `is_alias=true`, `W=0.9998`; clean `1.37`: `is_alias=false`, `W=0.0139` |
| Gaussian noise (`n=5000`) | `kurtosis ≈ 0`, `eta ≈ 2`, `K ≈ 0.798`, `beyond_1std ≈ 0.317` | `kurt=0.0762`, `eta=2.0050`, `K=0.7953`, `J=0.0232`, `b1=0.3114`, `b2=0.0474`, `chi2r=1.0080` |
| Coherent variable (`n=200`) | `eta < 0.5`, `J > 2` | `eta=0.0091`, `J=15.9176`, `K=0.9005`, `L=17.9628`, `amp=0.4879` |
| Two-band `color_slope` & `stetson_j_two_band` | achromatic `≈ 1.0`, chromatic `> 2.0` | PSPL: `J2=27.668`, `slope=1.0215 ± 0.0034`, `corr=0.9991`; flare (`3×`): `slope=2.9109 ± 0.0460`, `corr=0.9833` |

Run verification locally:

```sh
cargo clippy -j 2 -p gaiaphot --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord
cargo test -j 2 -p gaiaphot -- multiband
cargo test -j 2 -p gaiaphot --test multiband_variability
```
