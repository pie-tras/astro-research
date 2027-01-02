# Solstein — FOSS Spin-Out Plan & Naming Rationale

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/solstein/solstein-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="assets/solstein/solstein-light.svg" />
    <img alt="solstein logo" src="assets/solstein/solstein-light.svg" width="520" />
  </picture>
</p>

> **Status: Planned (documentation only, 2 January 2027).**  
> This document records the chosen FOSS project name, naming rationale, visual identity, target crate layout, licensing plan, and pre-release engineering checklist for spinning the reusable Rust tooling and Python bindings out of `astro-research` into a standalone repository. Implementation will happen during the repository spin-out; no code or crate renames are performed here while the Gaia DR4 Spot run and Roman bulge rehearsal are active.

---

## 1. Name & Rationale: `solstein`

> **solstein** — *Fast Rust and Python tools for wide-field survey photometry and time-domain astronomy.*

### Origin and meaning
`solstein` is named after the Norse **sunstone** (*sólarsteinn*), attested in 13th–15th century Icelandic sagas (*Rauðúlfs þáttr*, *Hrafns saga Sveinbjarnarsonar*) and medieval church/monastic inventories, and widely associated with optical calcite (Iceland spar).

### Functional fit to this toolkit
1. **Recovering faint celestial signals from noisy or obscured skies (`diffphot`, `gaiaphot`):**  
   In optical calcite, light passing through an aperture splits into two polarized images whose **brightness difference** is compared to locate an unseen celestial source. That maps naturally onto difference imaging, forced photometry, and pulling faint transients, microlenses, and moving objects out of crowded or noisy frames.
2. **Independent empirical verification ([science.md](science.md)):**  
   In the primary saga passage (*Rauðúlfs þáttr*), King Olaf does not treat the *sólarsteinn* as magic—he holds it up against a thick, snowy sky specifically to **independently verify** Sigurður's astronomical time-reckoning prediction. That mirrors the core engineering ethos of this codebase: validating every kernel against `astropy`/`photutils`, synthetic injection-recovery, known-object ground truth, and null controls.
3. **Time-reckoning and sky coordinates (`photdata`, `correlate`):**  
   Historical sources place the *sólarsteinn* alongside **time-keeping and celestial orientation**, connecting cleanly to barycentric time scales, `HEALPix` sky indexing, and cross-epoch astrometry.

### Framing notes for public docs and papers
- **Describe accurately as Nordic saga lore / optical instrument**, not an Eddic deity, and avoid overclaiming settled Viking navigation archaeology (recent optics studies note practical limits under complete overcast).
- **Keep the survey-photometry and time-domain subtitle prominent** right beside the name so astronomers do not mistake `solstein` for a solar-physics or polarimetry package.
- **Suggested one-line origin note (for README / JOSS):**  
  *Named after the Norse sólarsteinn ("sunstone"), an optical crystal in the Icelandic sagas used to locate hidden celestial light and verify time-reckoning through obscured skies.*

### Registry and collision verification (2 January 2027)
Checked live against crates.io (`index.crates.io`), PyPI (`pypi.org`), and existing astronomy pipelines:
- **`solstein`** is **available on both crates.io and PyPI** with no astronomy software collisions.
- Adopting a single `solstein-*` namespace resolves all four current registry collisions (`diffphot` is taken on PyPI; `correlate`, `survey`, and `changes` are taken on both crates.io and PyPI) and separates survey-agnostic time-series kernels from the Gaia-specific name (as anticipated in [architecture.md](architecture.md#code-layout)).

### Visual assets & CLI banners
The vector brand assets under `docs/assets/solstein/` use an exact 3D projection of optical calcite's `74.9°` cleavage rhombohedron (water-clear silver-ice facets cradling a warm golden four-point star) paired with pure `<path>` geometric lowercase `solstein` lettering (no external font dependencies):

| Asset | Purpose | Dimensions |
| --- | --- | --- |
| [solstein-dark.svg](assets/solstein/solstein-dark.svg) | Horizontal README/docs banner on pure `#000000` black | `790×260` |
| [solstein-light.svg](assets/solstein/solstein-light.svg) | Horizontal README/paper banner on pure `#FFFFFF` white | `790×260` |
| [solstein-icon-dark.svg](assets/solstein/solstein-icon-dark.svg) | Square avatar / dark app icon on `#000000` black | `256×256` |
| [solstein-icon-light.svg](assets/solstein/solstein-icon-light.svg) | Square avatar / light app icon on `#FFFFFF` white | `256×256` |
| [solstein-icon.svg](assets/solstein/solstein-icon.svg) | Transparent dual-rim favicon / universal icon (dark & light) | `256×256` |

Optional terminal CLI banners for `solstein` commands (UTF-8 and 7-bit ASCII):

```text
      ╱╲
    ╱╱  ╲╲     █▀▀ █▀█ █   █▀▀ ▀█▀ █▀▀ ▀ █▄░█
   ╱╱ ✦  ╲╲    ▀▀█ █▄█ █▄▄ ▀▀█ ░█░ ██▄ █ █░▀█
   │╲    ╱│    wide-field survey photometry in Rust
    ╲╲  ╱╱
      ╲╱
```

```text
     .---.               _     _       _
   .'  *  '.   ___  ___ | |___| |_ ___(_)_ __
  /'.     .'\ / __|/ _ \| / __| __/ _ \ | '_ \
  \  '---'  / \__ \ (_) | \__ \ ||  __/ | | | |
   '._____.'  |___/\___/|_|___/\__\___|_|_| |_|
```

```text
   ╱✦╲  solstein v0.1.0
   ╲─╱  wide-field survey photometry & time-domain tools
```

---

## 2. Repository Split & Target Crate Architecture

### Why move reusable tooling into its own repository
On `main` (`dff31fc`), the repository mixes small, reusable numerical tools with large personal research outputs:

| Directory | Tracked files | Disk size | Destination |
| --- | ---: | ---: | --- |
| `crates/` | 138 | **2.3 MB** | Move to **`solstein`** (core libraries, CLIs, viewer, Python wheels) |
| `findings/` | 429 | **50 MB** | Stay in `astro-research` (Skydex tables, animations, HTML pages) |
| `docs/` | 61 | **4.3 MB** | Tool/format/validation docs move to `solstein`; campaign logs stay in `astro-research` |
| `python/` | 97 | **1.1 MB** | Parity/benchmark suites move to `solstein`; one-off campaign pilots & site builders stay in `astro-research` |
| `scripts/` | 7 | <0.1 MB | Clean CI/release workflows in `solstein`; personal GCP Spot scripts stay in `astro-research` |

Splitting the repo drops a fresh developer clone from `>110 MB` (including `.git` history of findings assets) to a few megabytes and separates production numerical astronomy libraries from campaign notebooks and speculative pilots.

### Target `solstein-*` crate and package layout

| Current crate(s) | Target crate / package | Scope | Release tier |
| --- | --- | --- | --- |
| *(duplicated across crates)* | **`solstein-core`** | Shared barycentric time (with real IERS leap-second table), unified FITS/MEF/`.fits.fz`/WCS/ASDF readers, sky/Vincenty geometry, SIMD & sigma-clipping | Tier 1 |
| `photdata` | **`solstein-data`** | Common v2 / HATS Parquet tables, sky coverage & IVOA MOC export, empirical Bayesian cross-matching | Tier 1 |
| `gaiaphot` *(kernels)* | **`solstein-ts`** | Survey-agnostic time-series engines: exact/NUFFT/`wgpu` Lomb–Scargle, SIMD BLS & Fast Folding Algorithm, one-time events & vetting, finite-source & binary microlensing | Tier 1 |
| `gaiaphot` *(archive)* | **`solstein-gaia`** | Queue-free HTTP-range Gaia DR4/DR3 & ZTF bulk streaming clients | Tier 1 |
| `diffphot` | **`solstein-diff`** | Undersampled dither-phase DIA, streaming `build-ref`/`subtract`, Anderson–King ePSF, astrometric alignment, incremental `follow`/`join` | Tier 1 |
| `eventview` | **`solstein-view`** | Mmap-tiled GPU cutout/full-frame viewer, multi-band overlays, append-only `labels.jsonl` vetting | Tier 1 |
| `correlate` | **`solstein-link`** | Cross-epoch moving-object linking, curved orbits, multi-site parallax | Tier 1 / 2 |
| `followup`, `survey`, `changes` | **`solstein-followup`**, **`solstein-survey`** | HST/JWST archive lookup; generalized multi-survey section runner & secular-change pass | Tier 2 |
| `diffphot-py`, `gaiaphot-py`, `photdata-py` | **`solstein`** *(PyPI wheel)* | Unified `maturin` `abi3` Python package (`pip install solstein`) with `.pyi` stubs and optional Astropy/Arrow/HATS helpers | Tier 1 |

---

## 3. Licensing, Dependency Audit & Citation Plan

### License structure
- **Code (`solstein` repo):** Dual-licensed **`MIT OR Apache-2.0`** (standard crates.io convention and compatible with Astropy's `BSD-3-Clause`; `BSD-3-Clause` is an acceptable single-license alternative if Astropy-ecosystem uniformity is preferred).
- **Data, tables, and site (`astro-research` `findings/`):** **`CC-BY-4.0`**, preserving existing third-party notices:
  - [python/visuals/sky/LICENSE-d3-celestial](../python/visuals/sky/LICENSE-d3-celestial) (`BSD-3-Clause`, Olaf Frohn 2015).
  - [findings/README.md](../findings/README.md#sources-of-the-comparison) (Skydex `CC-BY-4.0` tables and third-party catalog credits).
- **Copyright clarity:** Git history has a single human copyright holder (`pie-tras`), so adding a FOSS license requires no external contributor relicensing sign-off.

### Transitive dependency SPDX audit (`main` @ `dff31fc`)
Audited via `cargo metadata --format-version=1` across all **598 external crates**:
- **0 crates** with missing license metadata.
- **0 pure GPL/AGPL/LGPL dependencies** (`self_cell@1.3.0` is `Apache-2.0 OR GPL-2.0-only`; `r-efi@7.2.0` is `MIT OR Apache-2.0 OR LGPL-2.1-or-later`—both usable under permissive terms).
- **Notable items to track (not blockers):**
  - `colored@2.2.0` (`MPL-2.0`): **dev-dependency only** (`eventview` → `egui_kittest` → `dify` → `colored`); does not ship in release builds.
  - `epaint_default_fonts@0.38.1` (`(MIT OR Apache-2.0) AND OFL-1.1 AND Ubuntu-font-1.0`): GUI binary (`eventview`) only; include font license notices in binary release archives.
  - `aws-lc-sys@0.48.0` / `aws-lc-rs@1.20.0` (via `ureq` → `rustls`): legally permissive, but compiles C/ASM—verify cross-compilation ergonomics for `manylinux`/macOS/Windows wheels (or evaluate pure-Rust/ring alternatives if needed).
- Add `cargo-deny` (`deny.toml`) to CI in `solstein` to enforce license allowlists automatically.

### Academic credit and governance files
Include at the root of `solstein` before the first tagged release:
- `LICENSE-MIT`, `LICENSE-APACHE` (or `LICENSE`), `CITATION.cff`, `CONTRIBUTING.md`, `CHANGELOG.md`, `SECURITY.md`, and `CODE_OF_CONDUCT.md`.
- Enable Zenodo GitHub integration on tagged releases for citable DOIs, register on **ASCL**, and prepare a **JOSS** paper once Tier-1 Python wheels and Rust crate APIs stabilize.

---

## 4. Pre-Release & Spin-Out Engineering Checklist

Compiled from the 2 January 2027 codebase audit and fresh-context cross-check of merged PRs `#87`–`#92` and open PRs `#77`, `#93`, and `#94`.

### Phase 0 — Immediate hygiene & P0 fixes (can start before spin-out)
- [ ] **Cherry-pick `lens::magnification(0.0, rho, gamma)` `NaN` fix** (`crates/gaiaphot/src/lens.rs:141`, change `if u < rho` to `if u > 0.0 && u < rho`) out of conflicting, on-hold PR `#77`; currently live on `main` and reachable via `crates/gaiaphot/src/lens_events.rs:1168`.
- [ ] **Fix the sole workspace rustdoc error** under `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps`: ambiguous intra-doc link in `crates/changes/src/eclipses.rs:131`.
- [ ] **Add `"lz4"` to `mods` in `scripts/ci.sh:135`** before merging PR `#93` (which adds `python/test_diffphot_real_stars.py` importing `lz4.block`).
- [ ] **Re-enable `push` and `pull_request` CI triggers** in `.github/workflows/ci.yml` once Actions quota is available (and enable on day 1 in `solstein`).
- [ ] **Refresh stale docs** (`README.md`, `docs/architecture.md`, `docs/audit.md`, `docs/topology.md`, `docs/roman-bulge.md`, and remove the external `claude.ai` artifact link in `docs/science.md:116`).

### Phase 1 — Core correctness, API hygiene & crate decoupling (at spin-out)
- [ ] **Workspace manifests & build hygiene:**
  - Add `[workspace.package]` (`license`, `repository`, `homepage`, `readme`, `keywords`, `categories`, explicit `rust-version = "1.87"` for edition 2024 + `is_multiple_of`), `[workspace.dependencies]`, and `[profile.release]` (`lto = "thin"`, etc.).
  - Version all internal path dependencies so `cargo package` / `cargo publish` succeed; add crate-level `README.md` files and runnable `# Examples` doctests.
  - Gate `clap` behind a `cli` feature (`required-features = ["cli"]` on `[[bin]]`) and move `mimalloc` (`crates/diffphot/Cargo.toml:16`) behind a binary-only feature so library and Python consumers do not compile C `libmimalloc-sys`.
  - Stop `survey` (`crates/survey/Cargo.toml:14`) from forcing `gaiaphot/gpu` (`wgpu`) across workspace builds; fix `crates/survey/build.rs:17` (`cargo:rerun-if-changed=../`).
- [ ] **Extract `solstein-core` to break cross-crate coupling and duplication:**
  - Unify duplicated `diffphot/src/time.rs` and `photdata/src/time.rs` with a real **IERS leap-second table (1972–present)** instead of hardcoded `TT_UTC = 69.184` (currently wrong by 1–10+ s pre-2017, removing `followup/src/hubble.rs`'s `leap()` workaround and `followup -> diffphot` dependency).
  - Unify diverging FITS readers (`diffphot/src/fits.rs` and `eventview/src/fits.rs`), sky separation (`gaiaphot/src/catalog.rs` and `photdata/src/sky.rs`), and SIMD/clip helpers (removing `diffphot -> gaiaphot` coupling).
- [ ] **Library error contracts & safe defaults:**
  - Adopt `thiserror` typed error enums in public library APIs (replacing mixed `anyhow`, `Result<_, String>`, and `assert!` panics); add `#[non_exhaustive]` on public option structs.
  - Change `bls::Config` defaults (`crates/gaiaphot/src/bls.rs:25-30`) to science-safe `keep_last_bin: true, wrap: true` with an explicit opt-in `astropy_compat` mode for parity tests.
  - Replace process-global state (`BYTES`, `OnceLock` rate limiter, global `ureq::Agent`, fixed 24-thread `io_pool`) in `gaiaphot/src/remote.rs` with a configurable client struct.
- [ ] **Verified bugs & caveats from PRs `#77` and `#88`–`#93`:**
  - `lens_events` (PR `#88`/`#92`): handle Gaia `cell_position` fallback when `Table::Sources` is absent (currently assigns identical 51″ HEALPix centers so `sep == 0 < 3"` drops all same-cell neighbors); stop `save_with` (`lens_events.rs:218`) from overwriting `opt.only_events`; guard against unsorted `source_id` rows; expose `VetOptions` on CLI and report `d.rejected`; stream `lens-events` and multi-band `microlens` to remove the RAM wall.
  - `diffphot --phot psf` (PR `#90`/PR `#93`): diagnose and fix the unexplained **3.7% frame-to-frame flux jitter** vs 1.2% aperture scatter; wire `PsfGrid::build_from_frames` into `streaming.rs:508` (currently uses single-plane `build_single`); prevent `FEW_ANNULUS` (`psf.rs:1593`) from turning an entire crowded cluster to `NaN`.
  - `diffphot` & `photdata` safety traps: guard `fetch.rs:147` IRSA date slicing; add a lockfile to `diffphot follow` and merge events/cutouts in `follow::join`; fix `output.rs:104` / `pipeline.rs:1499` `position_id` rounding & dedup; fix `photdata/src/sky.rs:6-45` (`NaN`/`|dec|>90`/`n<4`/`order>29`) and `photdata/src/store.rs:62-107,146` (unsorted `only` IDs, nullable keys, temp-file `sync_all`).
  - `eventview` (PR `#91`): add `flux_err <= 0` / `mean == 0` guards in `Stored::moving_curve`, add `labels.jsonl` export/write-back into `Table::Events`, and index store files to avoid scanning 33k Parquet footers on click at Gaia scale.
  - Rebase and generalize PR `#77` (`anomalous_lens`): stream inputs, integrate PR `#88` vetting, make `color()` cadence configurable beyond Gaia's `0.02 d` and compatible with `difference_flux`, and regression-test multi-horn caustics against PR `#92`'s `brightens` prefilter.

### Phase 2 — Low-friction startup & Python/CLI packaging
- [ ] **Zero-compiler Python wheels (`pip install solstein`):**
  - Replace `./setup-python` `.so` copying with `pyproject.toml` + `maturin` (`abi3-py39` / `abi3-py310` wheels for Linux `manylinux`, macOS `arm64`/`x86_64`, Windows).
  - Release the GIL (`py.detach`) on every parallel call; reuse Rayon's global pool (remove per-call `ThreadPoolBuilder` churn and `.unwrap()` panics); fix `diffphot-py` FFI panic vectors (`cell == 0`, `degree > 5`, `nx == 0`, unchecked shapes).
  - Auto-coerce non-contiguous slices and big-endian FITS arrays (`>f4`, `f64`) cleanly; accept 4D `build_epsf` grids in `psf_photometry`; return typed objects/dicts with native integer/bool dtypes (stop casting bitmasks/IDs to `float64`); ship `.pyi` type stubs; expose `correlate`, `lens_events`, `align`, and `photdata::Store` / Bayesian `matching`.
- [ ] **Prebuilt CLI binaries & coherent UX:**
  - Publish Linux/macOS/Windows binaries on GitHub Releases (`cargo-dist`, optional Homebrew / `uvx`), keeping `wgpu` optional so headless HPC/SLURM clusters install cleanly without Vulkan drivers.
  - Add CLI subcommands for `bls` and `ffa` (plus transit detrending for TESS/Kepler/Roman); harmonize `--region`/`--circle` and `--max-*` cap conventions.
- [ ] **Under-2-minute offline quickstart:**
  - Ship a `<5 MB` bundled/synthetic demo dataset (or `--demo` mode across `solstein-diff`, `solstein-data`, `solstein-ts`, `solstein-view`) so newcomers can run the full image → table → period/event → viewer loop locally without 14–47 GB downloads.

### Phase 3 — Astronomy community interop & publication
- [ ] **Telescope format breadth:**
  - FITS: MEF extension selection (`EXTNAME`/index), tile-compressed `.fits.fz` (RICE/GZIP—ZTF, DECam, Rubin, Pan-STARRS, TESS FFIs), `.fits.gz`, `BITPIX=8/64`, `BSCALE`/`BZERO`, `CONTINUE`/`HIERARCH`.
  - WCS: `PC`+`CDELT` headers (JWST, HST drizzle, TESS, Rubin, Astropy default), rotated `CD` matrices without `CD1_1`, swapped axes, and non-TAN projections (`SIN`, `ZEA`, `ZPN`).
  - ASDF: stop hardcoding `roman.err` as `float16` (`frame.rs:94`) or byte-width as 2-or-4 (`asdf.rs:177`); add `zlib`/`bzp2` block decompression for `romanisim`/OpenUniverse/`romancal` compatibility; allow direct ASDF viewing in `solstein-view`.
- [ ] **Ecosystem bridges:**
  - Optional Python facade accepting/returning `astropy.units.Quantity`, `Time`, `SkyCoord`, `Table`, `NDData`, and `lightkurve.LightCurve`.
  - Zero-copy **Arrow PyCapsule (`__arrow_c_stream__`)** interchange via `pyo3-arrow` for `pyarrow`, `polars`, and `lsdb`.
  - **HATS / `lsdb`** catalog read/write adapter (`_healpix_29`, `properties`, `partition_info.csv`) and **IVOA MOC** export from `solstein-data` NUNIQ coverage cells.
- [ ] **Publication & citations:** Mint Zenodo DOI, register on ASCL, and submit JOSS paper with the 4-level validation matrix prominently documented.
