# Transit Detrending & Ensemble Systematics Removal

[`gaiaphot::detrend`](../crates/gaiaphot/src/detrend.rs) implements fast, zero-new-dependency Rust
detrending and ensemble cotrending kernels (roadmap item
[`P3.1.1`](roadmap/phase-3-science-engines.md#1-fast-rust-detrending--systematics-removal-priority-first))
designed to feed directly into [`gaiaphot::ffa`](../crates/gaiaphot/src/ffa.rs) and
[`gaiaphot::bls`](../crates/gaiaphot/src/bls.rs).

All time-series routines accept sorted timestamps `t` (irregular and gapped cadences supported,
duplicate timestamps supported in `gp_matern32`) and return `anyhow::Result`, validating array
lengths, monotonicity, finiteness, and parameter ranges without panicking.

## Single-Star Methods (`Method`)

| Variant | Algorithm | Notes |
| --- | --- | --- |
| `Biweight { window, cval }` | Wōtan-style Tukey biweight location (`u = (y_j - M) / (cval * MAD)`) in a two-pointer sliding time window | Robust to deep outliers/flares without masking. On steep rotation slopes, pair with `edge_cutoff = window / 2` and `max_iters = 0` (or `1`) so degree-0 hard-masking gaps do not erode slopes. |
| `Median { window }` | Sliding time-window median | Simple robust fallback for heavy outliers. |
| `TrimmedMean { window, proportion }` | Sliding symmetric trimmed mean (`proportion` in `[0.0, 0.5)`) | Trims extreme tails symmetrically inside each window. |
| `SavGol { window, poly_order }` | Local weighted polynomial regression (`poly_order` in `0..=4`) in scaled centered time `x = (t_j - t_i) / (window / 2)` | Works identically on irregular/gapped cadences; reproduces polynomials of degree `<= poly_order` to machine precision. Solves via SPD Cholesky with ridge fallback strictly on higher-order terms. |
| `PSpline { knot_spacing, lambda }` | Uniform cubic B-spline with second-difference roughness penalty `lambda * D2^T D2` | Solved in `O(N + K)` time via banded SPD Cholesky (`BW = 3`). Inverse-variance weights are mean-normalized so `lambda` is scale-independent. |
| `GpMatern32 { amp, length_scale }` | Exact `O(N)` state-space Matérn-3/2 Gaussian process posterior mean | Forward Kalman filter (Joseph-stabilized covariance update) + backward Rauch–Tung–Striebel smoother. Subtracts the segment median before calling the zero-mean GP core; masked points skip the measurement update so transits do not pull the trend. |

### Shared `Options`

- `break_tolerance`: split light curves into independent segments wherever `t[i] - t[i - 1] > break_tolerance` (`0.0` or `+inf` disables).
- `sigma_lower` / `sigma_upper`: asymmetric outlier masking thresholds multiplying Gaussian-consistent `1.4826 * MAD` (`f64::INFINITY` or `max_iters = 0` disables). On noiseless curves (`MAD == 0`), a `1e-12 * scale` floor preserves exact-fit residuals while still masking genuine transits and flares.
- `max_iters`: iterative masking passes after the initial fit.
- `min_points`: minimum unmasked points required in a window/segment to emit a finite trend.
- `edge_cutoff`: duration (in `t` units) left as `trend = NaN` at both ends of every segment (`0.0` disables).

Non-finite `y` values and non-finite or non-positive `dy` values are masked automatically in
`detrend`. `DetrendResult::flattened` stores `y / trend` wherever `y` is finite and `trend > 0`
(including masked transit points so BLS/FFA can detect them).

## Exact `O(N)` Matérn-3/2 GP

`gp_matern32(t, y, dy, amp, length_scale)` computes `(posterior_mean, posterior_var, marginal_log_likelihood)`
for a zero-mean prior with kernel `k(tau) = amp^2 * (1 + lambda * tau) * exp(-lambda * tau)`,
`lambda = sqrt(3) / length_scale`.

For small dimensionless steps `lambda * dt < 1.0`, the process noise covariance `Q(dt)` uses the
strictly positive Taylor tail `e^{2z} - (1 + 2z + 2z^2) = sum_{k>=3} (2z)^k / k!` to eliminate
catastrophic cancellation and preserve PSD symmetry across tiny cadences. Duplicate timestamps
(`dt == 0`) apply `Phi = I`, `Q = 0`, and RTS smoother gain `G = I` without matrix inversion.

## Ensemble Systematics Removal

- **Cotrending Basis Vectors (`extract_cbvs` / `apply_cbvs`)**:
  - `extract_cbvs(flux_matrix, n_components)` normalizes each star by its median (`f / med - 1.0` when `med > 0`, else `f - med`), fills non-finite entries with `0.0` after centering, and extracts up to `n_components` orthonormal temporal basis vectors and singular values via deflated power iteration (`M^T (M v)` without forming an `N × N` matrix) with double modified Gram–Schmidt orthogonalization.
  - `apply_cbvs(y, dy, basis, ridge, sigma_lower, max_iters)` removes the basis using iterative lower-tail (transit-preserving) masked ridge regression. The intercept `c0` is unpenalized; positive-median stars are scaled back to input flux units so `flattened = y / trend` sits near `1.0`.
- **SysRem (`sysrem`)**:
  - Implements alternating inverse-variance weighted least squares (Tamuz et al. 2005) extracting `n_components` rank-1 modes `c_k[star] * a_k[epoch]`, respecting `NaN` fluxes and non-positive/non-finite errors.

## Usage Example

```rust
use gaiaphot::detrend::{Method, Options, apply_cbvs, detrend, extract_cbvs};
use gaiaphot::ffa;

let opt = Options {
    method: Method::PSpline { knot_spacing: 0.7, lambda: 1.0 },
    break_tolerance: 0.5,
    sigma_lower: 3.0,
    sigma_upper: 3.0,
    max_iters: 4,
    min_points: 5,
    edge_cutoff: 0.0,
};
let det = detrend(&t, &y, Some(&dy), &opt)?;
let dy_norm: Vec<f64> = dy.iter().zip(&det.trend).map(|(&e, &tr)| e / tr).collect();
let search = ffa::search_par(&t, &det.flattened, &dy_norm, ffa_cfg)?;

// Or ensemble cotrending across a Roman SCA/block:
let basis = extract_cbvs(&flux_matrix, 2)?;
let cotrended = apply_cbvs(&flux_matrix[0], Some(&err_matrix[0]), &basis, 1e-8, 3.0, 5)?;
```

Use `detrend_batch(t, y, dy, offsets, &opt)` to detrend packed CSR arrays of stars in parallel
with Rayon (`offsets[0] == 0`, strictly increasing, last offset equal to `t.len()`).

## Validated Tolerances & Recovery Metrics

Unit tests (`crates/gaiaphot/src/detrend.rs`) and end-to-end integration tests
([`crates/gaiaphot/tests/detrend_recovery.rs`](../crates/gaiaphot/tests/detrend_recovery.rs))
verify:

| Check | Requirement | Measured |
| --- | --- | --- |
| `SavGol(poly_order=3)` / `PSpline(lambda=0)` cubic reproduction (irregular `t`) | `< 1e-11` max abs error | `SavGol3`: `6.66e-16`; `PSpline(0)`: `4.44e-16`; `PSpline(1e-3)`: `2.02e-4` |
| `Biweight` deep transit (`1.5%`) + flares (`8%`) | `< 2%` depth distortion, `> 20×` OOT RMS reduction | depth `0.014872` (`0.85%`), OOT RMS `0.016244 -> 0.000517` (`31.4×`) |
| `gp_matern32` vs dense `O(N^3)` Cholesky (`N=60`, heteroscedastic `dy`, 7.5 d gap, duplicate `t`) | `< 1e-10` on mean, var, and log-likelihood | mean `2.74e-16`, var `2.11e-18`, log-likelihood `1.14e-13` |
| `extract_cbvs` + `apply_cbvs` & `sysrem` (40 stars, 2 systematics, transit in star 0, NaNs) | `> 20×` RMS reduction, `< 1e-3` OOT RMS, depth preserved | pass |
| TESS-like 30-min curve (`2%` `10.5 d` rotation + flares + `0.2%` `P = 3.2 d` transit) | Raw FFA fails (`rel_err = 1.192`); detrended FFA & BLS recover `P = 3.2 d` (`< 1e-3`) | `Biweight`: `P = 3.200000`, depth `0.001593` (`-20.3%`), SNR `40.9`, RMS `0.01483 -> 0.00082`; `SavGol3`: `P = 3.200000`, depth `0.002001` (`+0.03%`), SNR `51.0`, RMS `0.01474 -> 0.00028`; `PSpline`: `P = 3.200000`, depth `0.002007` (`+0.35%`), SNR `51.2`, RMS `0.01472 -> 0.00030`; `GpMatern32`: `P = 3.200000`, depth `0.002014` (`+0.72%`), SNR `51.3`, RMS `0.01474 -> 0.00025` |
| Roman-like 40-star 12.1-min ensemble (`extract_cbvs -> apply_cbvs -> ffa::search_par`) | `> 10×` RMS reduction, `< 1e-3` period error | `P = 3.151042` (`rel = 0.000331`), depth `0.002360` vs `0.002500` (`-5.6%`), SNR `36.8`, RMS `0.01340 -> 0.00057` (`23.5×`) |

Run verification locally:

```sh
cargo clippy -j 2 -p gaiaphot --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord
cargo test -j 2 -p gaiaphot -- detrend
cargo test -j 2 -p gaiaphot --test detrend_recovery
```
