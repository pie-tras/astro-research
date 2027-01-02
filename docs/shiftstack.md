# `shiftstack`: GPU/CPU shift-and-stack engine

`crates/shiftstack` implements a KBMOD-style shift-and-stack discovery engine for faint trans-Neptunian objects (TNOs) and other slow-moving solar-system bodies. It operates on per-epoch likelihood (`psi`) and inverse-variance (`phi`) frames produced from difference images (including [`diffphot::zogy::ZogyResult`](../crates/diffphot/src/zogy.rs)) and exports vetted moving-object candidates to [`photdata`](photometry-format.md) Parquet tables.

## Architecture

| Module | Purpose |
| --- | --- |
| [`src/stack.rs`](../crates/shiftstack/src/stack.rs) | `PsiPhiFrame` (`from_diff_sigma`, `from_zogy`), `VelocityGrid`, `StackOptions`, `PixelBest`, `Candidate`, Rayon-parallel `best_map_cpu` and `search_cpu`, and non-maximum suppression clustering. |
| [`src/reflex.rs`](../crates/shiftstack/src/reflex.rs) | Exact `f64` barycentric L2 observer reflex-parallax projection (`reflex_pixel_shifts`, `reflex_pixel_shifts_rotated`, and `reflex_pixel_shifts_cd` for the `CD` matrix of a real image, which is usually mirrored) onto the local ICRS tangent plane `(east, north)` divided by `dist_au`. |
| [`src/gpu.rs`](../crates/shiftstack/src/gpu.rs) & [`src/shiftstack.wgsl`](../crates/shiftstack/src/shiftstack.wgsl) | `wgpu` compute backend (`@workgroup_size(8, 8, 1)`) compiled under the default `gpu` feature, with velocity batching to respect `max_storage_buffer_binding_size` and deferred in-shader top-2 outlier trimming. |
| [`src/vet.rs`](../crates/shiftstack/src/vet.rs) | Candidate vetting: `f64` sub-pixel/velocity refinement, split-half stack SNRs, untrimmed-vs-trimmed consistency ratio, and `7×7` stacked postage-stamp Gaussian PSF correlation. |
| [`src/export.rs`](../crates/shiftstack/src/export.rs) | `export_to_store` writer producing schema-checked `Table::Events` (`kind = "moving"`, `search = "shiftstack"`) and `Table::Detections` (`forced = true`). |
| [`src/main.rs`](../crates/shiftstack/src/main.rs) | `shiftstack` CLI (`info`, `bench`). |

### Deferred top-K trimming and sigma clipping

Both the CPU reference path and the WGSL compute shader apply identical outlier rejection in a single pass:

1. Compute the single-frame matched score $s_k = \psi_k / \sqrt{\phi_k}$ for valid epochs ($\phi_k > 0$).
2. Hold up to `trim_top_k` largest positive epochs ($s_k > 0$) **outside** the running coadd accumulators. Evicting displaced entries only when a larger positive value arrives avoids `f32` catastrophic cancellation from extreme cosmic rays (e.g. $10^6\sigma$).
3. When `clip_sigma > 0`, drop any remaining epoch with $|s_k| > \text{clip\_sigma}$.
4. Compute `flux = sum_psi / sum_phi`, `flux_err = 1 / sqrt(sum_phi)`, and `snr = sum_psi / sqrt(sum_phi)`.

The WGSL shader handles `trim_top_k <= 2` natively; larger values fall back cleanly to `best_map_cpu`. Nearest-neighbor sampling uses `floor(x + 0.5)` on both CPU and GPU so half-integer ties match.

## Backend selection (`--gpu`)

`shiftstack` follows the same `wgpu` adapter policy as `gaiaphot`:

| Mode | Behavior |
| --- | --- |
| `auto` (default) | Uses a hardware GPU if present; skips software renderers and falls back to Rayon CPU. |
| `on` | Requires a hardware GPU; errors if none is found. |
| `force` | Accepts any adapter including Mesa `llvmpipe`/`lavapipe` software Vulkan (used in CI parity tests). |
| `off` | Forces Rayon CPU execution. |

Build without `wgpu` using `--no-default-features`: `auto` and `off` run on CPU, while `on` and `force` report that the crate was built without the `gpu` feature.

`PsiPhiFrame::from_zogy` uses ZOGY's score, so `psi / sqrt(phi)` has noise of 1 and `psi / phi` is the flux of a point source centered on the pixel. `res.variance` belongs to the score, not to the difference image. For difference and noise maps from elsewhere, use `PsiPhiFrame::from_diff_sigma`. It takes each pixel alone, which loses much of a faint star's light: smooth the images with the star image first.

## Limits

- The command can only describe the GPU (`info`) and measure speed (`bench`). Searching real images needs code that reads them, lines them up and calls `search`; that does not exist yet.
- All frames must fit into one GPU buffer, so a whole Roman detector (4088 x 4088 pixels) has to be cut into tiles.
- The shifts are given for one distance. A search over unknown distances repeats `search` for each.

## CLI usage

```sh
shiftstack info --gpu auto
shiftstack info --gpu force
shiftstack bench --frames 64 --size 64 --velocities 64 --gpu force
shiftstack bench --frames 64 --size 64 --velocities 64 --gpu off
```

## Validation

Run tests with:

```sh
cargo test -p shiftstack
```

- **CPU/GPU parity (`gpu_matches_cpu_with_trimming`)**: runs under `GpuMode::ForceAny` (skips only if no adapter exists) across trimmed (`trim_top_k = 0, 1, 2`), sigma-clipped (`clip_sigma = 0, 5`), nearest-neighbor, and bilinear configurations, asserting `max |snr_cpu - snr_gpu| < 1e-3` and identical `(vx_idx, vy_idx, n_epochs)` per pixel.
- **L2 reflex geometry (`reflex::tests`)**: verifies the `~1/45 rad` per AU parallax amplitude over a 30-day Sun-Earth L2 arc at `45 AU`, high-declination projection, and detector roll rotation.
- **End-to-end recovery (`tests/recovery.rs`)**: simulates 64 epochs with a curved Sun-Earth L2 orbit at `45 AU`, one faint `1.8σ/frame` TNO (undetectable in single frames), and 10 bright `25σ` single-frame cosmic rays. Verifies stacked `SNR > 12σ`, refined position error `< 0.5 px`, velocity error `< 0.05 px/day`, 100% cosmic-ray rejection, large SNR drop when L2 reflex correction is omitted, and an export to `Table::Events` / `Table::Detections` that passes `Table::check` and follows the body's true path, parallax included.
