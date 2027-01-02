# Codebase Audit

Baseline audits live below in reverse chronological order: a **2 January 2027 status update (`dff31fc`)**, the archived **1 January 2027 distributed audit (`54c0be7`)**, and the archived **December 2026 baseline audit (`1378d26`)** + its 29 December review. See [roadmap/README.md](roadmap/README.md) for the active 3-phase execution plan.

---

## Status update (2 January 2027, commit `dff31fc`)

Updates the 1 January 2027 snapshot after PRs #87–#92 merged onto `main`:

- **Current size (`dff31fc`):** `40,073` Rust LOC across 11 crates (`123` `.rs` files, `209` `#[test]` functions, `2` `#[ignore]` in `eventview`) + `13,307` Python LOC across `76` `.py` files in `python/` (`57` top-level), plus `7` files in `scripts/`.
- **Resolved since `54c0be7`:**
  - **PR #87 (CI, link checks, post-run tests, and PR #79 follow-ups):** `scripts/ci.sh` now sets `PYTHONSAFEPATH=1` (`-P`) and asserts PyO3 imports come from `$TMP_PY`, checks relative links across `findings/**/*.md`, adds `pyyaml`/`numba`/`h5py` to `python/requirements-ci.txt`, adds `--synthetic` mode to `ztf_validate.py`, wires `scripts/test_gcp_gaia_run.sh`, `scripts/test_gcp_auto_restart.py`, and all offline `python/test_*.py` suites, adds offline fixture tests for `bright_stars.py` and `quiet_dips.py`, and fixes the PR #79 follow-ups (`precovery.py` null-sky `won[1]` guard + `joint_memo` search parameters and LF line endings on `findings/rxl0158/*.csv`).
  - **PR #88 (`lens_events` vetting):** Added section-wide peak-coincidence (`coincident_peak`), neighbor-correlation (`correlated_neighbor`), and out-of-event baseline checks (`periodic_baseline`, `active_baseline`) to `crates/gaiaphot/src/lens_events.rs`.
  - **PR #89 (`diffphot` alignment & follow):** Added per-exposure 6-parameter affine star-offset alignment (`crates/diffphot/src/align.rs`) and incremental `diffphot follow` / `diffphot join` (`crates/diffphot/src/follow.rs`).
  - **PR #90 (`diffphot` forced ePSF):** Added spatially varying Anderson–King ePSF construction and crowded-field simultaneous forced photometry (`crates/diffphot/src/psf.rs`, `--phot psf` in `build-ref`/`subtract`) with `py.detach` in `diffphot-py::{psf_photometry, build_epsf}`.
  - **PR #91 (`eventview`):** Added `labels.jsonl` interactive human vetting (`crates/eventview/src/labels.rs`), multi-band TDB light curves (`stored.rs`), `>20k` filtering/caps (`--limit`/`--include-rejected`), `P1.3.3` fixes, and off-scale edge arrows.
  - **PR #92 (`gaiaphot microlens`):** Added the `--only-events` brightening pre-filter and chunked (~1 GB) single-band reads.
- **Skydex & `findings/` counts (`dff31fc`):** `findings/skydex/` holds **92 files** (**5 live primary entries + 2 live follow-ups**, `rxl0182` and `e1-rxl0158`). `findings/ranked.csv` has **746 rows** (`232` XMM-LSS = `7` known + `215` published + `9` posted by us + `1` unlisted after `RXL0158` reclassified to `published`), and `findings/unlisted.csv` has **84 rows**.
- **Still open:**
  - **CI & repo:** `.github/workflows/ci.yml` `push`/`pull_request` triggers remain paused; no repository `LICENSE` file yet.
  - **Rust & Python:** Remaining Phase 1–3 items tracked in [roadmap/README.md](roadmap/README.md).
  - **Live GCP Spot Gaia run:** Operational watch items in §4 below and [gcp-gaia.md](gcp-gaia.md#operational-watch-list-during-a-multi-day-spot-run).
  - **`findings/` cross-consistency backlog:** Code/CSV/Skydex items 1–3 and 6 in §5 below remain open (`findings/README.md` visuals links, `31 December` date, and the 4 close pairs in items 4–5 were addressed on 2 January 2027).

---

## Scientific accuracy re-audit (2 January 2027, commit `dff31fc`)

Six-track read-only re-audit of all published findings, Skydex entries, follow-ups, pilots, stop/park gates, and external Dec 2026–Jan 2 2027 updates on `main` (`dff31fc`, after PRs #87–#92 merged):

- **Rust verification (PASS):** `cargo clippy --workspace --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord` and workspace CPU/window tests passed (`changes` 10/10, `correlate` 9/9 + 2/2 + 3/3, `diffphot` 44/44, `eventview` 29/29 + 4/4 + 6/6 [2 ignored], `followup` 6/6, `gaiaphot` 51/51 `--lib` [3 filtered] / 50/50 `--tests` [4 filtered] + 2/2 bin, `photdata` 14/14, `survey` 11/11 `--lib` [1 filtered] / 10/10 `--tests` [2 filtered] + 12/12 `restart`; `ls_gpu` and `process_with_gpu_matches_cpu_including_fakes` skipped).
- **Python CI (`scripts/ci.sh --python-only`, PASS in 152 s):** `validate.py`, `photdata_validate.py`, `diffphot_validate.py`, `ztf_validate.py`, `lens_validate.py`, `test_visuals.py`, `test_gcp_auto_restart.py`, and 65/69 unit tests passed (`4` skipped in `test_collapse_bursts.py` because `lalsuite` is absent from `python/requirements-ci.txt`).
- **Resolved since 1 Jan 2027:** PR #79 follow-ups are already fixed on `main` (`python/precovery.py` `won[1] is not None` guards + `joint_memo` search parameters; `findings/rxl0158/orbit.csv` is LF). `test_precovery.py` passes 15/15 (invoke with `PYTHONSAFEPATH=1 PYTHONPATH=python python python/test_precovery.py`). All 7 local Skydex `.md` files and 44 bundled code/CSV files match `dexes-org/skydex` byte-for-byte.
- **Tracked in companion PRs (non-hunk file overlap with PR #77 noted below; zero overlap with PRs #93 and #94):**
  - PR [#95](https://github.com/pie-tras/astro-research/pull/95) (`fix/findings-consistency-and-rank`): reconciles `Roman J052252.04-691941.0` (`21.8% -> 26.2%`) and `J052231.96-692414.2` (`36.3% -> 36.2%`), ingests the 25 WFI06/WFI08 slow brightenings (`771` / `106` rows), retains multi-visit notes on the 25 WFI01 overlaps, deduplicates `; held back:` on 8 rows, downgrades `Roman J052220.68-692258.3` to `weak`, notes `1×` formal short-arc distance errors on the 8 posted/unlisted movers without orbits, and refreshes `findings/README.md` (including XMM-LSS post-31-Dec `7 + 215 + 9 + 1` vs `4 + 218 + 9 + 1` when counting `@OortCloudd`'s 3 MPC-pending `candidate` TNOs as `published`). Fresh-context review: `PASS WITH MINOR NOTES`; polish commit `cf5aace` pushed.
  - This docs PR (`docs/audit-science-accuracy-refresh`): fixes scientific notation, amplitude-injection caveats, `arXiv:2612.34368` `WFI06 47526` exact match, `O4c`/`GWTC-6.0`, Gaia DR4 known issues, Roman GBTDS Nov 2026 specs, and post-PR #87–#92 refresh across `docs/`. Fresh-context review: `PASS WITH MINOR NOTES`; review notes applied in follow-up commit.
  - PR [#97](https://github.com/pie-tras/astro-research/pull/97) (`fix/offline-python-safety-and-ci`): `quiet_dips.py` finite-time/`np.any(near)` guards + tests, `research_archive_uncertainty.py` `PYTHONSAFEPATH=1` import, `collapse_bursts.py` `CAT1`/`CAT2`/HW-injection masking + context manager, and decoupling non-merger `test_collapse_bursts.py` tests from `lalsimulation`. Fresh-context review: `PASS WITH MINOR NOTES`; review notes applied in follow-up commit.
- **Open-PR coordination / deferred items (no conflicting edits made):**
  - **PR #77** (`docs/microlensing.md`, held until GCP Spot Gaia DR4 finishes): non-hunk file overlap only — this PR edits lines 61 and 125–126 while PR #77 edits line 131.
  - **PR #93** (`docs/roman-bulge.md`): line 92 says `"19 to 26% too much"` while its new Gaussian table row reports `1.17` (`+17%`); also note `diffphot follow` currently hardcodes `PhotMode::Aperture` and PR #88 vetting is live.
  - **PR #94** (`python/visuals/**`, `findings/visuals/**`): `roman-lmc-eighteen.json` `"lead"` (`160845902047755` vs Skydex `161224702051250`), `roman-lmc-nineteen/README.md:206` (`"five of those eight"` vs 6 with `r09 >= 0.85`, 5 with `Δχ²_09 >= 40.4`), `roman-xmm-lss-*.json` (`7+215+9+1` / `4+218+9+1` split, `11 -> 10`, `RXL0204` `37.1 -> 37.2 au`, `unlisted-orbits.csv` `years` `842 -> 841` and `1246 -> 1245`, and heliocentric-scene vs barycentric-table clarification).
- **Coordinated `dexes-org/skydex` follow-up PRs (held pending user confirmation):** DECam Franco+23 (`0/18`) in `roman-lmc-wfi01-faint-eclipsing-binaries`, `RXL0204` `37.1 -> 37.2 au` in `roman-xmm-lss-nine-distant.md`, `20/21` test-orbit vs `19/21` final-orbit nuance in `e1-rxl0158-13-year-orbit.md`, `diff_dr` `0.25–0.40 px` in `roman-lmc-wfi13-wfi04-faint-eclipsing-binaries.md`, `wfi06-wfi08/verify.py:94` quiet-star `/ spread` scaling, and CRLF->LF in 3 followup CSVs (`e1-rxl0158-13-year-orbit/{orbit,january}.csv`, `rxl0182-12-year-orbit/orbit.csv`).

---

## Full-project audit (1 January 2027, commit `54c0be7`)

> *Historical snapshot at `54c0be7`.* Counts below are for that commit; see the 2 January 2027 status update above for what PRs #87–#92 resolved.

Distributed audit across codebase/CI, live GCP Spot VM Gaia runner, project plans/roadmap, science tracks, Skydex/findings consistency, and open PRs #77–#79 on `main` (`54c0be7`). PRs #79, #80 and #83 merged shortly after; what changed is noted in place.

### 1. Workspace & live verification snapshot (`54c0be7`)

- **Size:** `31,240` Rust LOC across 11 crates (`119` `.rs` files, `154` `#[test]` functions) + `11,763` Python LOC across `69` `.py` files in `python/`, and `7` files in `scripts/`.
- **`cargo clippy --workspace --all-targets -- -D warnings -A clippy::neg_cmp_op_on_partial_ord`:** **PASS** (`0` warnings).
- **Rust tests (CPU):** **PASS** across `changes`, `correlate`, `diffphot` (`29/29`), `eventview` (`17/17`), `followup` (`6/6`), `photdata` (`14/14`), `gaiaphot` (`36/36` CPU), and `survey` (`11/11` CPU unit tests; `12` more in `tests/restart.rs`). The 3 `wgpu` shader tests (`ls_gpu` × 2, `survey::steps::process_with_gpu_matches_cpu_including_fakes`) require `mesa-vulkan-drivers` in headless containers.
- **`scripts/test_gcp_gaia_run.sh`:** **PASS** (`140 / 140`, `1` `PyYAML` skip in `test_gcp_auto_restart.py`).

### 2. A reported failure of `python/diffphot_validate.py --synthetic`

This check failed in the audit's environment. **It passes on `main` with a freshly built library**, with its own random seed and with six others (1 January 2027). So the third point below, an old library in `python/`, is the likely cause. The first two are real differences between the Rust and Python code, but they are not shown to cause a failure, so `phase.rs` needs no change for this.

1. **Algorithmic divergence (`fast_exit` skips trimmed-seed rescue in Rust, not Python):** [`fit_pixel_core`](../crates/diffphot/src/phase.rs) (`lines 409–432`) returns immediately after round 0 when all finite frames lie within `4.5 * floor`, **bypassing** PR #52's trimmed-seed rescue block (`lines 440–509`). [python/diffphot_validate.py](../python/diffphot_validate.py) (`lines 165–177`) has no `fast_exit` guard and still enters rescue whenever `1.4826 * mad_std > 1.5`.
2. **`f32`/FMA vs `f64`/SVD hard-gate branching:** Rust casts fitted coefficients to `f32` in `predict_body` (`phase.rs:246-253`) before evaluating boolean clipping/rescue thresholds, whereas NumPy runs SVD least-squares and all gates in `f64`, which could in principle cause jumps on boundary pixels against a `2e-4` tolerance (not observed in fresh-build checks).
3. **`sys.path[0]` stale `.so` shadowing:** [setup-python](../setup-python) (`lines 48–51`) copies `.so` libraries directly into `python/`, which Python inserts at `sys.path[0]` *ahead* of `$TMP_PY` in [scripts/ci.sh](../scripts/ci.sh) (`lines 136–152`) because `PYTHONSAFEPATH=1` (`python -P`) is not set.

### 3. CI, dependency & Python layer gaps

- **GH Actions triggers paused:** `push` and `pull_request` remain commented out in [.github/workflows/ci.yml](../.github/workflows/ci.yml) while Actions minutes are exhausted. Local `scripts/ci.sh` exits `0` when Python packages are missing unless `--require-python` is passed, and its import check (`line 111`) omits `pandas`, `matplotlib`, `PIL`, and `pyarrow` needed by `test_visuals.py`.
- **10 existing offline test suites are not wired into `scripts/ci.sh`:**
  - `scripts/test_gcp_gaia_run.sh` (17 sandboxed runner suites)
  - `scripts/test_gcp_auto_restart.py` *(requires `pyyaml`, missing from both `requirements.txt` and `requirements-ci.txt`)*
  - `python/test_precovery.py` *(requires `numba`, missing from `requirements-ci.txt`)*
  - `python/test_vim_calibrate.py` (`numpy` + `astropy`)
  - `python/test_research_vast.py` (`numpy` + `astropy`)
  - `python/test_research_vast_r1b.py` (`numpy` + `scipy` + `astropy`)
  - `python/test_collapse_pilot.py` *(requires `h5py`, missing from both `requirements.txt` and `requirements-ci.txt`)*
  - `python/test_collapse_signals.py` (`numpy`)
  - `python/test_research_collapse_transfer_toy.py` (stdlib only)
  - `python/ztf_validate.py` (`heliocentric_to_tdb`/`utc` + `read_ztf` lack a `--synthetic` mode)
- **Untested critical GCP post-run helpers:** [python/bright_stars.py](../python/bright_stars.py) (manually duplicates `vet::Limits` constants) and [python/quiet_dips.py](../python/quiet_dips.py) run automatically at `rc == 0` on the Spot VM without offline fixture tests.
- **Namespace & link-check scope:** `scripts/ci.sh` checks only `README.md` and `docs/**/*.md` (skipping `findings/**/*.md`); top-level `python/` holds 51 ungrouped core, production, and one-off pilot scripts without version pins.

### 4. Live GCP Spot Gaia DR4 operational risks

Key failure modes to monitor during the multi-day Spot run (full recovery commands in [gcp-gaia.md](gcp-gaia.md#operational-watch-list-during-a-multi-day-spot-run)):

- **HIGH:** Boot-time 4 s `machine::download_speed` probe + non-resetting `/mnt/gaia/.runner-failures` can hit `MAX_RETRIES=5` across preemptions, write `.runner-halt`, and trigger `guestTerminate` (stopping `auto-restart` permanently).
- **MEDIUM:** Default `--threads` uses `14` of `16` vCPUs; fixed `192h` `--termination-time` counts stopped/preempted wall time; prolonged Spot stockouts can age out of `zoneOperations`; `800 GiB` disk headroom against extrapolated `~630 GB` store + `run-100pct.tar` + `20 GB` stop floor.
- **LOW-MEDIUM:** 3-hour `gcloud storage rsync -r` over `~201,000` files on `pd-standard`, and remembering `auto-restart off` before post-completion export.

### 5. Science scorecard, Skydex inventory & `findings/` backlog

- **Skydex inventory (`findings/skydex/`, `77` files, `0` leftover drafts):** **5 live primary entries** + **1 live follow-up** (`125` unique `posted by us` candidates + `3` `(known)` JWST stars = `128` rows; `ranked.csv` has `746` rows and `unlisted.csv` has `85` rows on `main`, `100%` synced with `findings/rank.py`):
  - `roman-xmm-lss-nine-distant` (`9` movers, `2026-12-29`) + `#followup-rxl0182-12-year-orbit` (`2026-12-31`, `verify.py` passing)
  - `roman-lmc-nineteen-variable-stars` (`16` unlisted + `3` `(known)` JWST Wang+25, `2026-12-30`)
  - `roman-lmc-wfi01-faint-eclipsing-binaries` (`18` 3-visit EBs, `2026-12-30`)
  - `roman-lmc-wfi13-wfi04-faint-eclipsing-binaries` (`42` 3-visit EBs, `2026-12-30`)
  - `roman-lmc-wfi06-wfi08-faint-eclipsing-binaries` (`40` 3-visit EBs, `2026-12-31`)
- **Disciplined nulls / stops:** `0` unexplained vanished stars and `0` strong stopped eclipses in 1% Gaia; `84%` (`21/25`) of well-measured northern Gaia 1–2 visit dips repeat in ZTF; `98.8%` (`723/732`) of deep per-CCD dips are cosmic-ray background oversubtraction; `N = 0` high-amplitude short FFP brightenings in `1,754` Roman star-years; `0` Gaia+ground FFP parallax overlaps; Radio `R1b-cat` stopped at optical timing gate (`0` eligible targets); `V4` blind lens trails and `V5` event-seeded periods rejected; gravitational collapse parked, with no candidate among [nine unexplained LIGO bursts](collapse-bursts.md) (see [naked-singularities.md](naked-singularities.md)).
- **`findings/` cross-consistency cleanups (PR #79 has merged, so these can start; check each first):**
  1. Ingest the `22` unlisted slow brightenings in [findings/roman_lmc_wfi06_wfi08_brightenings.csv](../findings/roman_lmc_wfi06_wfi08_brightenings.csv) into [findings/rank.py](../findings/rank.py) (currently excluded from the `746` / `85` totals).
  2. Reconcile the XMM-LSS `known` vs `published` split (`7 + 214` in `ranked.csv` / `findings/README.md` vs `4 + 217` in `python/visuals/specs/roman-xmm-lss-*.json` on `@OortCloudd`'s 3 MPC-reported TNOs).
  3. Update WFI01 Skydex `.md` and `known_check_summary.csv` to record the DECam Franco+23 check (`0/18` matches, already logged in `roman-lmc-eighteen.json`), and align the `"lead"` star between `roman-lmc-eighteen.json` and the Skydex post.
  4. In `findings/README.md`, link all 7 rendered visuals pages (currently 3 of 7) and add `31 December` to the `status = "posted by us"` definition.
  5. Document 4 sub-`0.25"` duplicate/blend pairs in `ranked.csv`: `RLMC-161098982044117`/`8922044118` (`0.052"`), `RLMC-161107602054293`/`7742054290` (`0.124"`), `RLMC-161380282051325`/`161380402051326` (`0.103"`), and `Roman J052131.51-692917.1`/`.54-692917.2` (`0.219"`).
  6. Fix `Roman J052220.68-692258.3` being rated `good` despite failing 3rd visit (`r09 = 0.22`), deduplicate repeated `; held back:` prefixes on 8 WFI13/04 rows in `rank.py`, and retain multi-visit notes on the 25 WFI01 overlap rows.
- **PR notes (written at `54c0be7`):**
  - **PR #77 (`anomalous_lens`):** Isolated offline post-run screen (`~4–5 ms/star`, `5.7×` gain on real MOA-II `2L1S` binaries, fixes `u == 0.0` `NaN` in `lens.rs`); safely held until the GCP Gaia DR4 run finishes.
  - **PR #78 (`NSI` indirect triggers):** Not pursued; reasons in PR #81.
  - **PR #79 (`RXL0158` 13.3-yr orbit + `precovery.py joint`):** Science verified (`6.28` vs `0/1,000` shifted skies on held-out `2013–2023`, `a = 45.608 ± 0.004 au`). Merged since, with these small points still open: guard `if won[1] is not None:` on null real-sky `joint()` runs, include `--most`/`--spacing`/`--floor` in the `memo` resume-cache filename in `python/precovery.py`, and convert CRLF endings in `findings/rxl0158/orbit.csv`. The follow-up is [live on Skydex](https://skydex.org/roman-1400-xmm-lss-tnos#followup-e1-rxl0158-13-year-orbit).

---

## Review of this audit (29 December 2026)

The audit was checked against the code, the saved runs, a fresh run on 130 Roman images, a real Roman file, one Gaia
DR4 file and the Roman documentation. It found real faults, and those marked **fixed** are fixed with this review. Some
of its claims are wrong, among them two of its three headline Roman limits. The text below is corrected where it would
mislead; its severities are the audit's own.

### Real, and fixed

| Fault | What was measured | Fix |
| --- | --- | --- |
| Transit search loses long dips at phase zero (copied from astropy) | At 8 times the shortest duration, 13% of phases lose over 5% of the signal-to-noise; the worst keeps 67% | `wrap` option, about 3% slower. The default stays bit-identical to astropy, so set `wrap` and `keep_last_bin` for science |
| Slow variables were found, then dropped | 258 more events in the Roman LMC run (916 instead of 658). They pass the shape test, so the audit's `0/0` explanation is wrong: only the demand for single-image detections dropped them | They no longer need single-image detections. They rank last, so raise `--max-events` to see them. How many are real is not known |
| Hot pixels pass as stars when the sky is not subtracted | 6% of the stars in the ecliptic field, 1.9% in the LMC | Tested above the sky |
| ZTF distortion missing from saved images | Positions off by 0.28 arcsec (median) to 1.03 arcsec (corners), a pixel | TPV terms are written |
| ZTF download uses one folder for all fields | The archive has folders 000, 001, 700 and 908 | Folder from the field number; rows without seeing or flags are skipped |
| `gaiaphot events --band bp` confirms BP with BP | By reading | A band no longer checks itself. `survey` searches G, so it was never affected |
| Lomb-Scargle infinite or NaN on an even cadence or a perfect sine | Test fails without the fix | Zero where the power is undefined |
| `eventview --store` fails on stars from `survey` | `survey` writes no `sources` table | Relative to the star's own median |
| `Wcs::to_pixel` accepts the opposite side of the sky | Test | No pixel is given |
| Smaller ones | | AVX2 checked at run time; difference planes mapped after they are written; infinite errors kept out of the reference; diagonal dithers; barycentric frame checked; the Gaia epoch test (off by a day); the viewer test that timed out in debug builds |

### Wrong or overstated

| Claim | What is true |
| --- | --- |
| Open files run out at 250 to 340 images | A mapped file is closed at once, so none stay open (now tested). The limit is the kernel's 65,530 maps, about 16,000 images. The disk and memory limits are real |
| Roman rolls about 1 degree a day in the bulge survey | The orientation is [fixed within a season](https://roman-docs.stsci.edu/roman-community-defined-surveys/galactic-bulge-time-domain-survey) and turns by 180 degrees between spring and autumn. One reference can serve a season; several are needed only to join seasons |
| Half precision adds 500 to 1,000 ppm, more than a small planet | At most 488 ppm and typically 200 ppm in one pixel, independent between pixels, so tens of ppm in an aperture. The errors are half precision in the file already |
| Roman times may be off by 500 s | The files give `ICRS/BCRS`, one astronomical unit from the barycentre. Times are right |
| Missing flags `CHARGELOSS`, `OPEN`, `ADJ_OPEN`, `RC` | These are JWST flags; Roman has none of them (`roman_datamodels` 1.2.0) |
| The pixel area map `roman.area` is ignored | The files have no such array. The area can be computed from the WCS; it affects absolute fluxes, not changes |
| `star_like` rejects sharp Roman stars | In F146 nearly all real stars have 10 to 50% of the light in the brightest pixel, far below the 65% limit. Bluer filters are not tested |
| `transit_acq_flags` is corrupted by conversion | The column is int32 in DR4, with values near 8,400 |
| Null `g_n_obs` and zero errors break the filter | Neither occurs in 2.15 million transits of one DR4 file |
| 35% chance of an identifier collision | Right for 2.8 billion hashes, but no table has that many: about 0.6% for all Gaia events |
| `position_id` collisions in crowded fields | Needs two stars within a third of a pixel; the closest pair found is 1.2 pixels apart |
| One moving track off the image stops the run | The cut-out covers all epochs, including those on the image |
| `events.rs` loses precision; `clip.rs` diverges | About 1e-4 even after a million-sigma first point; impossible for limits above 1.41 sigma (3 is used) |
| AVX2 and mapping faults are critical | Neither could give a wrong result on Linux and existing processors. Fixed as good practice |

### Added by this review

* The artificial dips in `survey` skip the filter, and `[checks]` limits passing events only from above. Since PR 16
  `survey status` also warns when too few pass, so a filter that rejects everything shows up there.
* Shares of different sizes can run together in one directory and repeat work. The results are the same either way.
* The transit search's log-likelihood leaves out a factor, as astropy's does, which favours long dips. Use `snr`.
* PRs 11 and 12 are merged, so nothing in the roadmap waits for them.
* Nothing found here makes the results of a Gaia run wrong.

---

## 1. Executive Summary

> *Archived December 2026 baseline (`1378d26`, ~17,200 LOC across 8 crates).* Many items below have since been fixed or replaced; see the 2 January 2027 update and the 29 December review above.

The repository starts from a strong low-level engineering base: runtime AVX-512/AVX2+FMA dispatch (`gaiaphot::simd`), a custom Kaiser–Bessel Type-1 NUFFT for Lomb–Scargle (up to 263x faster than default `astropy`), exact circular aperture overlap, Bramich spatially varying DIA, direct HTTP range-request Parquet streaming, a tiled `wgpu`/`egui` viewer (`eventview`), and a crash-resumable survey runner (`survey`). Every numeric kernel passes Level-1 arithmetic parity against `astropy`/`photutils`/`numpy`.

Three structural gaps separate the current codebase from a Roman-scale multi-phenomenon discovery suite (exoplanets, TNOs/KBOs, free-floating planets / microlensing, and general variability):

1. **Roman Space Telescope scale & geometry blockers:** `diffphot` rejects any Roman frame rolled by more than ~10 arcsec (`pipeline.rs:201`), so the spring and autumn seasons, 180 deg apart, need separate references; requires 842 GB of `f16` scratch per SCA per 8,400-exposure bulge season (rounding each pixel by at most 488 ppm); materializes 161 GB of light curves in RAM and ~100 GB in a single Arrow `RecordBatch`; and loses ~20% of Roman star measurements to single masked pixels touching circular apertures.
2. **Verified correctness and soundness defects:** BLS misses transits longer than `d_min` wrapping around phase 0 (`bls.rs:158-176`); `simd.rs` enables `avx2` in `#[target_feature]` without checking `is_x86_feature_detected!("avx2")`; `diffphot` opens `.diff` scratch files under concurrent `MAP_PRIVATE` + `MAP_SHARED` mappings (`pipeline.rs:208-222`), silently strips ZTF TPV WCS distortion on FITS export (`wcs.rs:113-143`), converges to antipodal coordinates in `Wcs::to_pixel` (`wcs.rs:41-46, 223-241`), and effectively kills its own autocorrelation slow-variable finder (`pipeline.rs:745-775, 888-897`); `gaiaphot events --band bp` self-vets BP against itself; `survey` has a concurrent `--part` temp-file race; and `eventview` permanently leaks memory-mapped FITS VMAs.
3. **Science engine gaps beyond PRs #11 and #12:** Dense Roman-like BLS is currently only 1.0x `astropy` on 1 core with no detrending/systematics removal, limb-darkened TLS, or transit vetting; PR #11's microlensing fitter needs cross-star simultaneous-brightening rejection, slow-variable rejection, binary-lens/parallax support, and prevention of reference self-subtraction in `diffphot`; and faint sub-threshold TNO discovery needs GPU/SIMD shift-and-stack plus curved barycentric/heliocentric orbit linking with measured astrometric centroids.

---

## 2. Workspace Inventory & Verification Status

| Crate | Approx. LOC | Role | Unit/Integration Tests | Clippy Warnings | Maturity |
| --- | ---: | --- | --- | ---: | --- |
| `crates/diffphot` | 3,470 | Roman ASDF & ZTF FITS differencing, aperture photometry, detection, tracklet linking | 10 pass (0 in 8 files incl. `pipeline.rs`) | 12 lib / 13 test | Small-field prototype; not Roman-season scalable |
| `crates/gaiaphot` | 3,140 | Gaia DR3/DR4 HTTP-range Parquet streaming; BLS, GLS/NUFFT, one-time events & vetting | 18 pass (0 in 6 files incl. `bls.rs`) | 29 | Strong kernels; Gaia-coupled; dense BLS needs overhaul |
| `crates/photdata` | 2,160 | Format v2 Arrow/Parquet schema, sky/HEALPix math, coverage, Bayesian star matching | 11 pass (1 buggy epoch test) | 4 | Clean schema foundation; flat layout; Gaia-anchor only |
| `crates/survey` | 1,530 | Resumable section-by-section run manager with synthetic injection self-checks | 13 pass (5 unit + 8 restart) | 2 test | Solid single-node crash recovery; hardcoded to Gaia DR4 |
| `crates/eventview` | 2,520 | `wgpu`/`egui` tiled viewer for cutouts, full frames, rings & light curves | 14 pass, **1 fail**, 1 ignored | 0 | Fast tiled UI; locked to `diffphot` v1 (extended in PR #12) |
| `crates/*-py` | 460 | PyO3 0.30 / NumPy bindings (`diffphot-py`, `gaiaphot-py`, `photdata-py`) | 0 | 2 | Manual `.so` copy; no GIL release, packaging, or Arrow bridge |
| `python/*.py` | 1,290 | Level 1–4 parity, benchmark, recovery & vetting scripts | — | — | Good methodology; requires external downloads; no CI |

### Live Diagnostic Run (`1378d26` / `e9243f7`)

- **`cargo test --workspace --no-fail-fast`**: 66 passed, **1 failed**, 1 ignored, 0 doc-tests.
  - Failure: `crates/eventview/tests/window.rs::keys_table_and_whole_frame` panicked at `window.rs:25:5: images never arrived`. Pressing `F` requests full 4088x4088 synthetic mipmap pyramids; in unoptimized debug builds on software rendering, CPU pyramid construction exceeds `settle()`'s hardcoded 12 s wall-clock loop (`600 * 20 ms`).
- **`cargo clippy --workspace --all-targets`**: 0 errors, ~49 warnings (`excessive_precision` in `simd.rs`, `neg_cmp_op_on_partial_ord`, `chunks_exact_to_as_chunks`, `collapsible_if`, `too_many_arguments`, `ptr_arg`).
- **Build & CI:** No `.github/workflows` CI, no `LICENSE`, no `[workspace.dependencies]` or `[profile.release]` tuning in root `Cargo.toml`, `clap` compiled unconditionally into library crates, and `crates/survey/build.rs:17` emits `cargo:rerun-if-changed=../` (rebuilding `survey` on any workspace edit).

---

## 3. Verified Bugs, Edge Cases & Soundness Risks

### 3.1 `crates/diffphot` & `crates/diffphot-py`

| Severity | Issue | Location | Details |
| --- | --- | --- | --- |
| Critical | POSIX/Rust `mmap` aliasing hazard on `.diff` | `crates/diffphot/src/pipeline.rs:208-222, 255-264` | Opens `{i:05}.diff` via `MAP_PRIVATE` (`Plane::open`) before opening the same file via `MAP_SHARED` (`MmapMut::map_mut`) to write residuals. Visibility of `MAP_SHARED` writes in an existing `MAP_PRIVATE` map is POSIX-unspecified and violates Rust aliasing guarantees. |
| Critical | TPV WCS distortion silently stripped on FITS export | `crates/diffphot/src/wcs.rs:113-143` | `Tan::cards` writes only `Distortion::Sip`. ZTF `Distortion::Tpv` is written as plain `RA---TAN`, corrupting corner astrometry in all ZTF `reference.fits`, `frames/`, and `cutouts/`. |
| Critical | Antipodal false convergence in `Wcs::to_pixel` | `crates/diffphot/src/wcs.rs:41-46, 223-241` | `project()` never checks `d = s*s0 + c*c0*ca > 0`. A point 180 deg opposite `start` produces `(0, 0)`, so Newton iteration immediately returns `Some(start)`. |
| Critical | `f16` scratch quantization overflows & adds ~500–1,000 ppm noise | `crates/diffphot/src/pipeline.rs:71-103, 209, 240` | IEEE binary16 overflows at `65,504` (`-> Inf`), underflows small sigmas to `0.0` (masking pixels), and injects 10-bit quantization error *before* `phase::Fit`, exceeding small-planet transit depths. |
| High | Lag-1 autocorrelation slow-variable finder is dead code | `crates/diffphot/src/pipeline.rs:745, 775, 888, 897, 1018-1046` | `group()` adds slow variables too faint for single frames; `keep_star_shaped` zeros weights for `|z| <= 2` (`0/0 = NaN` -> dropped), and `measure_and_save` filters all non-moving events by `min_detections` single epochs at `>= 5.5 sigma`. |
| High | Roman metadata, DQ flags, ephemeris frame & PAM omissions | `crates/diffphot/src/frame.rs:34, 50-65, 81, 84` | Never checks `ephemeris_reference_frame` (geocentric vs barycentric = ~500 s BJD error); ignores Pixel Area Map (`roman.area`, 1–10% flux variation); hardcodes `roman.err` as `float16`; omits `NONLINEAR`, `UNRELIABLE_SLOPE`, `UNRELIABLE_ERROR`, `AD_FLOOR`, `CHARGELOSS`, `OPEN`, `ADJ_OPEN`, `RC`, `DROPOUT`, `OUTLIER`, `NO_FLAT_FIELD`, `NO_SAT_CHECK`, `REFERENCE_PIXEL` from `ROMAN_BAD`; lets `±Inf` pixels/sigmas poison `phase::Fit` floor (`pipeline.rs:249-250`). |
| High | `star_like` & `keep_star_shaped` fail on undersampled Roman stars | `crates/diffphot/src/pipeline.rs:548-566, 748-775, 792` | `top < 0.65 * sum` rejects sharp centered blue Roman PSFs (`F062`/`F087`/`F106`/`F146`); line 792 runs on sky-unsubtracted Roman `reference.data` (letting hot pixels pass); `keep_star_shaped` stacks Roman `diff` frames without aligning sub-pixel `offset` and corrupts constant subtraction at masked pixels. |
| High | ZTF fetch fails on fields >= 1000 & nullable IRSA rows | `crates/diffphot/src/fetch.rs:92, 107, 114` | Hardcodes `/000/field{field:06}` instead of `field / 1000` (404 on fields 1000–1895); fails entire fetch on any `null` IRSA CSV field; unchecked date slice `&d[..4]`. |
| High | Crowded-field `position_id` collisions corrupt `source_id` links | `crates/diffphot/src/output.rs:59-61`, `pipeline.rs:1056-1060, 1113, 1148` | Truncates (not rounds) to `1e-5` deg (0.036", 0.33 Roman px); `save_stars` drops colliding stars while `save_events` maps `events.source_id` to the colliding ID (pointing faint-star events to brighter neighbors). |
| High | FFI panic vectors in `diffphot-py` | `crates/diffphot-py/src/lib.rs:22-147` | Unchecked `degree > 5`, `r_ap <= 0`, `cell == 0`, zero dimensions, and mismatched array shapes panic across Python FFI. |
| Medium | Numerical & edge-case defects in DIA, phase, WCS, ASDF, FITS & time | `kernel.rs:62-105, 252, 268`, `phase.rs:29-38, 97-105`, `asdf.rs:136-181, 251-286`, `time.rs:9-45`, `pipeline.rs:280, 441, 519, 700, 832, 1198` | Expanded `y^T y - 2 y^T D k + k^T D^T D k` from `f32` dots can produce negative chi-squared; unregularized 732-parameter kernel allows as few as 18 stamps and ignores ref noise/scale<=0; `phase::auto_degree` fails on diagonal dithers and Gram downdating loses SPD when >50% frames clip; `asdf.rs` lacks `zlib`/`blsc`, streamed blocks, non-`[-1,1]` polynomial domains, and non-square `Poly2`; `time.rs` hardcodes `TT_UTC = 69.184` and field-center-only BJD; `typical_pointing` hardcodes `4087.0`; `find` fails to reject `NaN`-noise frames; ZTF `f.sigma` resampled with Lanczos-3; `save_events` bails whole run if one moving track extrapolates off-image; `/tmp/diffphot-<pid>` leaked on Ctrl-C/panic. |

### 3.2 `crates/gaiaphot` & `crates/gaiaphot-py`

| Severity | Issue | Location | Details |
| --- | --- | --- | --- |
| Critical | BLS phase-wrap blind spot for every duration `d > d_min` | `crates/gaiaphot/src/bls.rs:155-225, 292-301` | Pads only `1..=oversample` bins (`d_min`), not `(d_max / bin).round()`, leaving up to ~36% of phases untested for longer durations wrapping across phase 0. Also inherits astropy's biased `0.5 * iv * depth^2` log-likelihood (omitting `w_out / (w_in + w_out)`), accepts `NaN` in `durations`, and allows `1e9` bins = 16 GB/thread OOM. |
| Critical | Missing `avx2` runtime guard in `dispatch!` | `crates/gaiaphot/src/simd.rs:19-31` | `avx512` enables `#[target_feature(enable = "...avx2,fma")]` but omits `is_x86_feature_detected!("avx2")`, violating Rust's explicit target-feature safety contract. Also `exp_small` wraps exponent bits to `-inf`/`NaN` for `|x| >= 709`. |
| High | `gaiaphot events --band bp/rp` self-vets against itself | `crates/gaiaphot/src/main.rs:244, 295, 313-319` | Always loads `bp_flux`/`rp_flux` as auxiliary color bands regardless of `--band`, so `--band bp` confirms every BP glitch against itself. |
| High | `events.rs` zero-baseline, `outside_chi2` cancellation & NaN-bridging | `crates/gaiaphot/src/events.rs:114-158` | `height / (level + zero)` produces `±Inf`/`NaN` or flips sign when baseline <= 0 (difference-imaging flux); anchoring prefix sums at `flux[0]` causes catastrophic cancellation in `outside_chi2`; `Event.width` spans raw indices across skipped NaNs (bridging months/years in a `max_width = 2` search); strong spikes emit opposite-sign echo events in adjacent local-background windows. |
| High | Lomb–Scargle `NaN`/`+Inf` on clean sines, Nyquist aliases & `n = 0` | `crates/gaiaphot/src/ls.rs:24-32, 86-91, 195-220, 243-254`, `nufft.rs:106-111` | NUFFT rounding `z = 1 + 1e-12` causes `fap_baluev` to return `NaN` (also breaks for `n <= 3`); singular denominator at regular-cadence Nyquist aliases (Roman 12.1 min) yields `+Inf` picked by `best_peak`; `power_par` lacks `grid.n == 0` guard and passes `n = 0` to `Nufft::run`; `turns` silently corrupts for `|f * t| >= 2^51`. |
| High | Remote Parquet, catalog & CCD data integrity bugs | `crates/gaiaphot/src/remote.rs:25-39, 66-104, 246-248`, `catalog.rs:171-172, 207-221, 247-257`, `ccd.rs:31-40, 80-97` | `remote::select` silently drops non-null pages lacking min/max stats; `get_range` rejects HTTP 200 on small files, bypasses rate limiter, and has no retry jitter or `Retry-After`; `in_cone` reads NULL `(ra, dec)` as `(0, 0)`; `dr4_ccd_events` splits stars straddling Parquet row groups; `ccd::fixed` ignores inner list nulls (NULL CCD flags read as `0` = good). |
| Medium | Vetting, clipping, mag, summary & PyO3 bugs | `vet.rs:68-207, 442`, `clip.rs:49-55`, `mag.rs:33-52`, `lightcurve.rs:62-92`, `gaiaphot-py/src/lib.rs:40, 161-197` | `vet` misses `e > 0 && e.is_finite()` in `excursion`/`outliers`, maps null `g_n_obs` -> `0` disabling `FEW_CCDS`, and hardcodes Gaia `MOMENTS = [2s, 10s]` (breaks on staring exposures); `clip` diverges from astropy when an iteration clips all points; `mag` drops subnormals and `flux_to_mag_par` lacks length check; `lightcurve` yields `+inf` `mean_mag_err` for `n == 0`; `gaiaphot-py` lacks length/arg validation (FFI panics), calls `vet::judge` twice, and omits `episode`. |

### 3.3 `crates/photdata`, `crates/survey`, `crates/eventview` & `crates/photdata-py`

| Severity | Issue | Location | Details |
| --- | --- | --- | --- |
| Critical | Concurrent `--part` temp-file collision & broken lock isolation | `crates/survey/src/store.rs:46`, `crates/survey/src/main.rs:130-154, 180-188` | All `--part k/N` workers write `bands/gaia_dr4/all.parquet` via the same `.all.parquet.part` temp path (race -> `ENOENT`/corruption). Lock `.lock-{part+1}-of-{parts}` allows overlapping partitions (`1/2` vs `1/4`). `survey refresh` is unlocked. |
| High | Bitmask corruption via `f64 as i32` in `survey` | `crates/survey/src/steps.rs:97-100` | Converts `transit_acq_flags` to `f64` then casts `x as i32`; bits >= 31 saturate to `i32::MAX` (`0x7FFF_FFFF`), corrupting `window_kind` (`flags & 0x70`). |
| High | `Store::light_curves(..., relative=true)` broken & `Store::read` filtering bugs | `crates/photdata/src/store.rs:70-107, 142-153, 210-221`, `gaia.rs:80` | `light_curves` assumes 1:1 section filename parity with `sources/` (broken for `survey` outputs) and turns all Gaia BP/RP curves into `NaN` (`gaia::sources` only writes `band = "G"`). `Store::read` misfilters unsorted `only` IDs, errors on nullable key columns (`Events.source_id`, `Detections.event_id`), and leaks unrequested key column. `Store::write` lacks `sync_all()` and thread-safe temp naming. |
| High | Hard panics on NaN/out-of-range coordinates & list-null corruption | `crates/photdata/src/sky.rs:6-45, 83-87`, `column.rs:97, 107`, `schema.rs:187-197`, `gaia.rs:42-44` | `healpix29` panics on `NaN` or `|dec| > 90`; `from_nuniq` underflows for `n < 4`; `in_cells` underflows for `order > 29`; `f64_rows`/`i64_rows` ignore inner list null bitmaps; `Table::check` skips `List(Float64)` finiteness. |
| High | 63-bit FNV-1a ID collision probability (~35% at 2.8B rows) | `crates/photdata/src/id.rs:4-26` | At Gaia/Roman billion-row scale, 63-bit hashes have high birthday collision probability and weak avalanche; `id::event` is sensitive to sub-mas / sub-ms jitter. |
| High | Multi-epoch search, uniform crowding & duplicate anchors in `matching.rs` | `crates/photdata/src/matching.rs:256-322, 342-476` | Searches radius at `mid` epoch *before* propagating to `other.epoch[b]` (missing high-PM stars) without post-propagation cutoff; ignores flux/color priors, parallax, and spatial crowding gradients; single rigid `frame_offset`; duplicates `relation = "anchor"` rows across multiple `objects/all/*.parquet` files. |
| High | Unbounded mmap VMA leak & rendering/FITS edge cases in `eventview` | `crates/eventview/src/image.rs:40-45`, `frames.rs:80-85`, `gpu.rs:130-145`, `fits.rs:76-99, 128`, `run.rs:202-244`, `panels.rs:69-84, 206-212` | `Pixels::Mapped` reports `0` resident bytes so `Frames::begin` never evicts mapped FITS files (`vm.max_map_count` exhaustion). `gpu.rs` divides by 0 on collapsed panels and reallocates uniform buffers per repaint; `fits.rs` fails on 90-deg rotated headers omitting `CD1_1` and lacks ASDF / `.fits.fz` / non-float32 FITS; `Runs::epochs` does not sort by `mjd`; `shared_limits` latches permanently to the first loaded epoch. |
| Medium | `survey` crash atomicity, self-check blind spot & `photdata` converter bugs | `survey/src/run.rs:141-158, 191-287`, `steps.rs:200-254`, `tables.rs:114-156`, `config.rs:59-67`, `photdata/src/time.rs:25-27`, `diffphot.rs:167-257` | Non-atomic multi-file `--redo` before manifest update; `fakes()` never exercises `vet()`; `ureq` 600 s timeout stalls Ctrl-C; `Config::parse` allows `nan`/`inf`; `photdata::time` test `gaia_epoch` is off by 1 day (`2191.0 - 0.5` vs `+ 0.5`, masked by `0.003` yr tolerance); `diffphot::import` drops stationary detection fluxes and masked moving epochs, and writes duplicate `bands` files. |

---

## 4. Roman-Scale Performance & Scalability Walls

One 72-day Roman Galactic Bulge Time Domain Survey (GBTDS) season generates **~8,400 exposures x 18 SCAs = ~151,000 images (~31 TB of L2 pixel data per 18-SCA field; ~190 TB across all 6 fields, ~1.4 TB/day overall)** and **~300k–500k stars per SCA**.

1. **`diffphot` FD, Scratch Disk & RAM Blowups:**
   - **Map ceiling (`pipeline.rs:209, 219-222`):** `4 * N` live mmaps against `vm.max_map_count = 65,530`, so about 16,000 exposures. No file descriptors are held.
   - **Page-cache thrashing (`pipeline.rs:236-262`):** Row-major pass across `3 * N` scratch files (`842 GB/SCA`) causes 4,088 random-I/O sweeps over disk once working set exceeds RAM; per-thread scratch alone uses `412 MB/thread` at `N = 8,400` (~26 GB on 64 cores).
   - **Light-curve & Parquet RAM spikes (`pipeline.rs:579-604`, `output.rs:45-56`):** `light_curves()` holds `by_epoch` + transposed `out` simultaneously (**161 GB** for 300k stars x 8,400 epochs); `output::table()` builds all 2.52B rows of `flux.parquet` as a single Arrow `RecordBatch` (~100 GB).
   - **Moving-object cutout explosion (`pipeline.rs:1186-1219`):** Full-track bounding box across all epochs allocates ~10–20 GB RAM/disk for a single fast mover.
   - **Linker & compute bottlenecks:** `events::moving` (`events.rs:119-150`) is single-threaded with `O(reach^2)` HashMap scans across cadence gaps (millions of lookups/hit on multi-day gaps); `asdf::Tf::eval` heap-allocates `Vec<f64>` per transform node; `resample::sample_body` and `phase::predict_body` ignore their `FMA` generic; `linalg` lacks `dispatch!`.
2. **Dense BLS & Time-Series Bottlenecks:**
   - **Dense BLS (`bls.rs`) matches `astropy` only 1.0x on 1 core** (152 ms/star for 5k epochs x 5k periods): ~85–90% is spent in non-vectorizable AoS scatter-add binning + redundant astropy-rounding `near()` checks + `s.bits` updates even in dense mode, followed by 3 unfused passes (`differences`, `objective`, `.position`) with 5 `f64` divisions + `sqrt` per bin.
   - **Lomb–Scargle (`ls.rs`, `nufft.rs`):** Per-star `Prepared` + `fine_table` allocations (~8B allocs across Gaia DR4); 3 separate 56-term x 16-pt Kaiser–Bessel spreads (`wy` and `w` could share one spread); `power_par` caps NUFFT parallelism at 3 threads.
   - **`events.rs` & `catalog.rs`:** `O(N * max_width)` boxcar blows up on 12.1-min Roman cadence (120–1,000 points per multi-day event) with `O(K^2)` overlap filtering; `catalog::overlap` linearly scans `KeyRanges` (1.67B comparisons for 50k IDs across 33,470 Gaia files).
3. **Storage & Orchestration Ceiling (`photdata`, `survey`):**
   - Flat `<table>/<dataset>/<section>.parquet` layout with no HATS/HEALPix manifest index, no S3/GCS backend, no range-interval or Page-Index pruning in `photdata`, `Float64` fluxes in `Measurements`, and all-in-RAM `coverage::exposures`.
   - `survey` is local-only, Gaia-only, uses unbalanced static modulo `--part k/N` sharding, and performs `O(5N)` metadata checks on startup.
4. **Python Binding Bottlenecks (`*-py`):**
   - None of the 3 PyO3 crates release the GIL (`py.detach`) during Rayon work; `diffphot-py` and `gaiaphot-py::single_events` spawn and destroy an OS Rayon thread pool on every call; no `maturin`/`pyproject.toml` packaging or zero-copy Arrow C Data Interface.

---

## 5. Science Readiness Matrix (Accounting for PRs #11 & #12)

| Domain | At `1378d26` | PRs #11 & #12 (merged) | Remaining Gaps for Roman-Scale Science |
| --- | --- | --- | --- |
| **Roman Image Photometry** | ASDF+gWCS reader, fixed-roll dither-phase reference, circular aperture photometry | — | Multi-season (180 deg roll) subtraction (ZOGY / roll-binned / ePSF), streaming reference-then-subtract, crowded-field forced ePSF photometry (recovers ~20% masked-pixel loss), 18-SCA + pixel area from the WCS + full DQ + Gaia astrometric registration. |
| **Exoplanet Transits** | Fast sparse BLS (`gaiaphot::bls`), GLS (`ls.rs`) | JWST transit-depth follow-up validation (PR #12 `followup`) | Fix BLS phase-wrap bug; 15–50x faster dense BLS + Fast Folding Algorithm (FFA); detrending (biweight/SG, PCA/CBV/SysRem, 1D GP); limb-darkened TLS; red-noise SDE/FAP; transit vetting (odd/even, secondary, V-vs-U, centroid shift); CLI + TESS/Kepler benchmark harness. |
| **FFPs & Microlensing** | Boxcar one-time events (`gaiaphot::events`), Gaia color vetting (`vet.rs`) | `gaiaphot microlens` PSPL/FSPL + flare fitter (PR #11); `correlate lenses` two-site mass/distance on sims (PR #12) | Cross-star simultaneous-brightening rejection (318/812 MOA artifacts passed in PR #11); slow-variable rejection (47/196 `v` objects passed); prevent `phase::Fit` self-subtraction; multi-band achromaticity & blending; binary-lens (`2L1S`) anomaly detector; real Gaia/Roman ephemerides (`obs_x/y/z`) for two-site parallax; sub-mas astrometric microlensing centroids. |
| **TNOs / KBOs / Moving Objects** | Single-frame bright-hit linear pixel linker (`diffphot::events::moving`), Gaia per-CCD search | `correlate orbits` / `track` curved linking & known-body dip stacking (PR #12) | **GPU (`wgpu` / RTX 3080) shift-and-stack (KBMOD-style)** for sub-threshold faint TNOs (25–28 mag); multi-SCA / multi-season curved linking with real measured per-epoch centroids + covariances; trailed-source pill apertures; Roman L1 ramp-group read-by-read photometry for sub-second occultations; integrate `pixel_check.py` + bad-CCD exclusion into `ccd-events`. |
| **Cross-Survey Fusion & Vetting** | Bayesian Gaia-to-X matching (`photdata::matching`), `eventview` v1 | `eventview --store` & linked-events view, Hubble/JWST `followup` (PR #12) | Non-Gaia anchors (Roman F146 <-> F087/F213/Rubin for the 90–99% of stars fainter than G~21); color/magnitude priors & spatially varying crowding; automated cross-filter registration (manual in PR #12); interactive vetting write-back & ASDF/remote cutout viewing in `eventview`. |

---

## 6. Code Duplication, Dependencies & Test Coverage

- **Cross-crate duplication:** Two divergent FITS readers (`diffphot/src/fits.rs` vs `eventview/src/fits.rs`), 4x Arrow/Parquet column & ZSTD-3 writer helpers (`photdata`, `diffphot`, `eventview`, `survey`), 3x spherical geometry/projection (`photdata`, `gaiaphot`, `diffphot`), 3x SplitMix64 PRNG, 2x `clip.rs`, 2x FNV-1a, 2x `EPOCH_MJD`, and 6+ inconsistent `median` helpers.
- **Crate coupling:** `gaiaphot` mixes telescope-agnostic time-series/SIMD kernels with Gaia CDN/CCD/vetting code; `diffphot/src/pipeline.rs` (`1,221` LOC at `1378d26`; now `1,650` LOC) bundles 10 distinct responsibilities in one file.
- **Test blind spots:** At `1378d26`, 14 modules had zero Rust unit tests (`bls.rs`, `clip.rs`, `mag.rs`, `lightcurve.rs`, `remote.rs`, `pipeline.rs`, `asdf.rs`, `frame.rs`, `fits.rs`, `fetch.rs`, `resample.rs`, `output.rs`, `photdata/src/coverage.rs`, and all three `*-py` crates). By `dff31fc`, `bls.rs`, `pipeline.rs`, and `output.rs` have unit tests (`209` `#[test]` functions workspace-wide), while the remaining modules still rely on Python parity or integration checks.
