# Limb-Darkened Transit Least Squares (TLS) & Automated Vetting

[`gaiaphot::transit`](../crates/gaiaphot/src/transit/mod.rs) implements Keplerian period/duration
grid generation, quadratic limb-darkened Transit Least Squares (TLS) refinement, Pont+ (2006)
binned red-noise significance, Signal Detection Efficiency (SDE), automated false-positive vetting,
and iterative multi-planet search (roadmap item
[`P3.1.3`](roadmap/phase-3-science-engines.md#3-limb-darkened-transit-least-squares-tls--automated-vetting)).

It integrates directly with [`gaiaphot::detrend`](../crates/gaiaphot/src/detrend.rs),
[`gaiaphot::ffa`](../crates/gaiaphot/src/ffa.rs), and
[`gaiaphot::bls`](../crates/gaiaphot/src/bls.rs).

## Modules & Public API

| Module | Key Types & Functions | Purpose |
| --- | --- | --- |
| [`grid.rs`](../crates/gaiaphot/src/transit/grid.rs) | `StellarParams`, `TransitGrid`, `transit_duration_days`, `autoperiod` | Circular Keplerian `T14` duration and adaptive coherence-preserving period/duration grids from the Roche limit (`a / R_* = 3.0`) to `baseline / min_transits`. |
| [`tls.rs`](../crates/gaiaphot/src/transit/tls.rs) | `mandel_agol_quad`, `RedNoise`, `red_noise_stats`, `compute_sde`, `TransitCandidate`, `TlsOptions`, `TlsFit`, `refine_tls` | Quadratic limb-darkened flux evaluation, normalized impact-parameter template bank, anchored TLS refinement, Pont+ (2006) red noise, and detrended periodogram SDE. |
| [`vet.rs`](../crates/gaiaphot/src/transit/vet.rs) | `odd_even_test`, `secondary_eclipse_test`, `shape_test`, `centroid_shift_test`, `vet_candidate`, `SearchOptions`, `VetOptions`, `TransitVetReport`, `PlanetCandidate`, `search_multiplanet`, `reason_names` | Automated false-positive rejection battery (bitflags: `ODD_EVEN_MISMATCH`, `SECONDARY_ECLIPSE`, `V_SHAPED`, `CENTROID_SHIFT`, `LOW_TRANSIT_COUNT`) and iterative multi-planet extraction. |

## Algorithms

### Keplerian Grid (`autoperiod`)

- Sets `p_min` from a circular orbit at `a / R_* = 3.0` and `p_max = baseline / min_transits`.
- Walks descending in frequency with adaptive spacing
  `df(P) = T14(P) / (oversample * pi * baseline * P)` (proportionally rescaled if the natural
  count would exceed `25_000`). The cap is reached early: for a Sun-like star, the largest drift of a transit between two
  neighboring periods, in units of half its duration, is 0.1 over 27 days, 8 over one year and 360 over 2,000 days.
  `refine_tls` closes much of that gap: in simulated curves of 500 points over 2,000 days it found 23 of 24 strong
  transits, and a fine grid all 24. For weak transits in long data, pass a finer grid to `bls` or `ffa` directly.
- Generates log-spaced durations spanning `[0.5 * T14(p_min), min(2.0 * T14(p_max), 0.9 * p_min)]`
  so every duration satisfies the `d < p_min` constraint of both `bls::power_par` and
  `ffa::search_par`.
- Validates timestamps, baseline, stellar parameters (`mass_solar > 0`, `radius_solar > 0`,
  `u1 + u2 <= 1.0`, positive disk flux), `min_transits >= 1`, and `oversample > 0`, returning
  `anyhow::Error` instead of panicking.

### Quadratic Limb-Darkened Transit Model (`mandel_agol_quad`)

- Evaluates the exact 1D radial occultation integral for `I(mu) = 1 - u1 (1 - mu) - u2 (1 - mu)^2`:
  - The completely occulted inner disk `[0, min(1, p - z)]` (when `z < p`) is integrated
    analytically in `mu = sqrt(1 - r^2)`.
  - The partially occulted annulus `[|z - p|, min(1, z + p)]` uses a 32-point Gauss–Legendre rule
    under the cosine substitution `r(t) = (a + b)/2 - (b - a)/2 * cos(t)`, removing endpoint
    square-root singularities at both contact boundaries and the stellar limb `r = 1`.
  - Contact points `z = |1 ± p|` and `z = p` are clamped safely and free of `NaN`.

### TLS Refinement, Red Noise & SDE

- Precomputes symmetric 256-sample unit-depth templates (`g(0) = 1`, `g(1) = 0`) over
  `b in [0.0, 0.25, 0.5, 0.7, 0.85, 0.95]` (`DEFAULT_IMPACT_PARAMS`).
- Fits `y = c - d * g` analytically via weighted least squares (using weighted-mean-centered
  residuals, reducing identically to BLS for a boxcar template) across a three-pass anchored
  coordinate refinement over `(period, t0, duration, impact_param)`. Anchoring `t0` near the
  time-series midpoint decouples period and epoch scans.
- `red_noise_stats` bins residuals into contiguous `duration`-width windows (keeping bins with
  at least 2 points and half the median occupancy) and estimates correlated noise
  `sigma_r = sqrt(max(0, var_bin - var_w * mean(1 / M_b)))` (Pont et al. 2006).
- `refine_tls` adjusts depth uncertainty by both robust reduced chi-squared
  (`max(1.0, (1.4826 * MAD(r / dy))^2)`) and `sigma_r^2 / n_transits` to report `snr_red`.
- `compute_sde` detrends periodograms with a strided local running median (global median for
  `len < 64`) and scales residuals by `1.4826 * MAD`.

### Automated Vetting & Iterative Multi-Planet Search

- **Odd/even depth (`odd_even_test`)**: compares template-fitted depths across odd and even
  orbital epochs (`ODD_EVEN_MISMATCH`).
- **Secondary eclipse (`secondary_eclipse_test`)**: tests phase `0.5` and, when
  `scan_eccentric = true`, scans `[0.2, 0.8]` excluding primary transit (`SECONDARY_ECLIPSE`).
- **Shape (`shape_test`)**: compares U-shaped limb-darkened planet templates (`b in [0.0, 0.3, 0.5]`)
  against a V-shaped grazing triangle (`delta_chi2_uv = chi2_v - chi2_u`, positive for U-shaped)
  and fits a trapezoidal flat-bottom fraction `t23_over_t14` (`V_SHAPED` when
  `delta_chi2_uv < -4.0 && t23_over_t14 < 0.35`). Planets that only graze the star are V-shaped too: of 100 simulated
  planets at impact parameter 0.9, 24 to 88 were flagged, depending on the noise, against at most 7 up to 0.8.
- **Centroid shift (`centroid_shift_test`)**: compares in-transit vs. out-of-transit mean `(x, y)`
  centroids along the shift vector (`CENTROID_SHIFT`).
- **Transit count**: flags candidates with `fit.n_transits < opt.min_transits`
  (`LOW_TRANSIT_COUNT`).
- **Multi-planet loop (`search_multiplanet`)**: runs optional `detrend::detrend`, selects
  `ffa::search_par` on (possibly gapped) regular cadences or `bls::power_par` on irregular cadences
  (or when `force_bls = true`), computes SDE, forwards the top-K frequency-separated peaks to
  `refine_tls`, stops if `sde < min_sde` or `snr_red < min_snr`, records the vetted candidate, masks
  `±1.5 * duration` around every transit epoch, and iterates up to `max_planets`.
  Note: on unmasked multi-planet curves, an undetected companion's transits can trigger
  `secondary_eclipse` (under eccentric scanning) or `odd_even_mismatch` on the first extracted
  planet until companions are masked and re-vetted.

## Usage Example

```rust
use gaiaphot::detrend::{Method, Options as DetrendOptions};
use gaiaphot::transit::{SearchOptions, StellarParams, VetOptions, reason_names, search_multiplanet};

let opt = SearchOptions {
    detrend: Some(DetrendOptions {
        method: Method::PSpline { knot_spacing: 0.7, lambda: 1.0 },
        break_tolerance: 0.5,
        sigma_lower: 3.0,
        sigma_upper: 3.0,
        max_iters: 4,
        min_points: 5,
        edge_cutoff: 0.0,
    }),
    stellar: StellarParams::default(),
    min_transits: 3,
    max_planets: 4,
    min_sde: 7.0,
    min_snr: 7.0,
    top_k: 5,
    vet_options: VetOptions::default(),
    force_bls: false,
};

let planets = search_multiplanet(&t, &y, &dy, None, &opt)?;
for p in &planets {
    println!(
        "P={:.6} d depth={:.5} snr_red={:.1} pass={} ({})",
        p.fit.period,
        p.fit.depth,
        p.fit.snr_red,
        p.vet.pass,
        reason_names(p.vet.reasons)
    );
}
```

## Validated Accuracy & Recovery Metrics

Measured from unit tests in [`crates/gaiaphot/src/transit/mod.rs`](../crates/gaiaphot/src/transit/mod.rs)
and integration tests in [`crates/gaiaphot/tests/transit_recovery.rs`](../crates/gaiaphot/tests/transit_recovery.rs):

| Check | Requirement | Measured |
| --- | --- | --- |
| `mandel_agol_quad` vs exact analytic uniform disk (`u1=0, u2=0`, incl. contact points) | finite, high accuracy | `max_uniform_err = 2.220e-16` |
| `mandel_agol_quad` vs 1024x1024 2D disk integration (`b in [0, 0.4, 0.85, 0.98]`, `p in [0.02, 0.1, 0.25, 0.5]`, 3 LD pairs, contacts) | `< 1e-6`, zero `NaN` | `max_2d_err = 2.758e-7` |
| `autoperiod` solar bounds & validation | Roche `p_min ~ 0.60 d`, Earth `T14 ~ 0.54 d`, `Err` on invalid inputs | pass |
| `red_noise_stats` white vs AR(1) (`phi = 0.85`) | `sigma_r ~ 0` on white, `> 0.3 * sigma` on AR(1) | pass |
| `compute_sde` white noise vs sharp peak + slope | `< 5` on white noise, `> 10` on peak | pass |
| TLS vs box BLS (`P = 3.4 d`, `p = 0.12`, `u1 = 0.45`, `u2 = 0.25`) | `delta_chi2` & SNR strictly higher | BLS SNR `268.923` (`dchi2 = 72319.50`) vs TLS SNR `278.387` (`dchi2 = 77499.45`), gain `+3.52%` (`+5179.95`) |
| Vetting suite (odd/even EB, phase-0.5 secondary, V-shaped EB, `0.05 px` centroid shift, clean U-shaped planet) | flags all 4 FPs, passes clean planet | pass |
| Multi-planet recovery (`P1 = 2.7 d`, `P2 = 6.4 d`, `1.5%` rotation + flares, `PSpline` detrend) | recover both periods, `0` candidates on white noise | `P1 = 2.699107 d` (`snr_w = 93.44`, `snr_r = 40.88`, `sde = 21.92`, `n_tr = 15`); `P2 = 6.398810 d` (`snr_w = 45.56`, `snr_r = 24.79`, `sde = 26.12`, `n_tr = 5`, `pass = true`); white noise: `0` |

Run verification locally:

```sh
cargo clippy -j 2 -p gaiaphot --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord
cargo test -j 2 -p gaiaphot -- transit
cargo test -j 2 -p gaiaphot --test transit_recovery
```
