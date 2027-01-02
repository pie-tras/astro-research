# Roman Bulge Variable Star and Mover Vetting

[`python/bulge_vet.py`](../python/bulge_vet.py) screens Roman Galactic Bulge candidates against known variable star catalogs and same-run moving objects, addressing the catalog cross-match gap noted in [roman-bulge.md](roman-bulge.md).

## Subcommands

### `fetch` — whole-catalog downloads

Following the privacy rule in [`python/roman_movers.py`](../python/roman_movers.py), `fetch` downloads **only whole public catalogs** and caches them locally. Individual candidate coordinates or sky positions are never sent to external services.

Supported sources (`--source`):

| Source | Endpoint / table | Cached path |
| --- | --- | --- |
| `ogle` (default) | OGLE-IV Galactic Bulge `ident.dat` + optional companion `.dat` files from `https://ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/<col>/` (`--ogle-collections`, default `rrlyr,ecl,lpv,cep,dsct`) | `<out>/ogle/<col>/ident.dat` |
| `vsx` | CDS VizieR whole-table TSV for `B/vsx/vsx` (override with `--vsx-source` or `--vsx-url`) | `<out>/vsx/vsx.tsv` |
| `vivace` | CDS VizieR whole-table TSV (`--vivace-source`, default `J/MNRAS/509/2566`, or `--vivace-url` if the mirror ID differs) | `<out>/vivace/vivace.tsv` |
| `all` | Runs `ogle`, `vsx`, and `vivace` | All paths above |

Existing files are reused unless `--force` is passed. Downloads are written to `.part` files and atomically renamed upon completion.

Citations:
- OGLE-IV Collection of Variable Stars: Soszyński et al. (2014–2023), University of Warsaw Astronomical Observatory.
- VIVACE (VVV/VIRAC2 variable stars): Molnar et al. (2022), MNRAS 509, 2566 (arXiv:2110.15371).
- AAVSO International Variable Star Index (VSX): Watson, Henden & Price (2006–), CDS `B/vsx`.

### `vet` — offline candidate cross-matching

Accepts:
- `lenses.parquet` from `gaiaphot microlens` (`source_id`, `t0`, optional `te` in days; coordinates joined from `<run>/sources.parquet` when `--run DIR` is given).
- `events.parquet` from `diffphot` ([diffphot-format.md](diffphot-format.md); uses `ra`, `dec`, and maps `peak_epoch` via `<run>/images.parquet`).
- `photdata` `Events` tables ([photometry-format.md](photometry-format.md); uses `ra`, `dec`, and `time_peak`).
- Generic CSV/TSV/Parquet tables with `--time-column` or scalar `--candidate-epoch` fallback.

#### Supported catalog formats (`--catalog PATH[:FORMAT[:LABEL]]`)

Format is auto-detected if omitted (`auto`):

- `ogle`: OGLE-IV Bulge `ident.dat` with sexagesimal (`HH:MM:SS.ss ±DD:MM:SS.s`) or decimal-degree coordinates. Extracts `name`, `ra`, `dec`, `var_type` (falling back to the `OGLE-BLG-<TYPE>-` prefix), and optional `period_d` from inline columns or companion files (`rrlyr.dat`, `ecl.dat`, `lpv.dat`, `cep.dat`, `dsct.dat`, etc.) in the same directory. Ignores blank and comment lines.
- `vvv` / `vivace` / `vsx` / `generic`: CSV, TSV (including VizieR `asu-tsv` with `#` comments, unit rows, and dashed separator lines), Parquet, or FITS tables (optionally `.gz` for text). Case-insensitive column aliases resolve `name`/`id`/`source_id`/`star_id`, `ra`/`raj2000`/`_raj2000`, `dec`/`dej2000`/`_dej2000`, `type`/`var_type`/`class`/`classification`, `period`/`period_d`/`p`, optional proper motions (`pm_ra`/`pmra`, `pm_dec`/`pmDE`, mas/yr) and `ref_epoch`/`epoch` (Julian year), plus magnitude (`mag`/`ks_mag`/`i_mag`/`mean_mag`). Sexagesimal coordinate strings are supported in text tables.

Labels default to `ogle`/`vvv`/`vivace`/`vsx`, or the filename stem for `generic`. Empty catalogs and zero-mover runs are handled cleanly.

## Matching Rules

1. **Known variable stars (exact unit-sphere match):**
   - When `--target-epoch YEAR` (Julian year, e.g. `2027.2`) is set, catalog rows with finite `pm_ra` ($\mu_\alpha^* = \mu_\alpha \cos\delta$, mas/yr), `pm_dec` (mas/yr), and `ref_epoch` (Julian year) are propagated via a normalized spherical tangent step before indexing.
   - Candidates and catalog entries are indexed as 3D unit vectors with `scipy.spatial.cKDTree`, using chord distance $2 \sin(\theta / 2)$ for RA = 0/360 wraparound and pole-safe matching within `--var-radius-arcsec` (default `1.0"`).
   - Across all catalogs, the closest match is recorded (ties broken deterministically by catalog label, then star name).

2. **Same-run moving objects (spatial + temporal coincidence):**
   - Loads `kind == "moving"` rows from `<run>/events.parquet` together with `<run>/event_epochs.parquet` (dropping off-image bit 4 and rejected-frame bit 8; preferring `detected == True` rows when present so tracks do not over-extrapolate). Standalone `--movers PATH` tables (`event_id`/`mover_id`, `ra`, `dec`, `time`/`mjd_utc`) are also accepted.
   - Timestamps are normalized onto Gaia-epoch days (`JD - 2455197.5` = `MJD - 55197.0`), auto-detecting Gaia-epoch days vs MJD vs JD (override with `--time-scale`). Barycentric `time` (TDB) is preferred over `mjd_utc` whenever both exist (their ~69 s offset is ~0.0008 d).
   - For each candidate with a timestamp `t_cand`:
     - Computes `pad = max(--mover-time-pad-days, 2 * te_days)` when positive `te` (days, as written by `gaiaphot microlens`) is present, otherwise `pad = --mover-time-pad-days` (default `0.5` d).
     - Linearly interpolates each mover's track on the unit sphere (slerp) across `[t_min, t_max]`, clamping to endpoints only within `[t_min - pad, t_max + pad]`; never matches outside that window.
     - Also checks individual moving detections within `--mover-dt-days` (default `0.5` d).
     - Flags `moving_object` only when both spatial separation $\le$ `--mover-radius-arcsec` (default `1.5"`) and time coincidence hold.
   - Candidates without timestamps are skipped for mover matching (with a warning to stderr); no time coincidence is fabricated.
   - When vetting `diffphot` `events.parquet` against its own run, `moving` rows naturally match their own track and are flagged `moving_object`.

## Output Schema

All original candidate columns are preserved, and 10 columns are appended (missing values are true Parquet nulls, or empty/NaN in CSV/TSV):

| Column | Type | Meaning |
| --- | --- | --- |
| `known_var_name` | string, null | Matched catalog star name or ID |
| `known_var_catalog` | string, null | Catalog label of closest match |
| `known_var_type` | string, null | Variable type / class |
| `known_var_period_d` | float64, null | Period in days, if available |
| `known_var_sep_arcsec` | float64, null | Exact angular separation in arcsec |
| `mover_event_id` | string, null | Matched moving-object `event_id` |
| `mover_sep_arcsec` | float64, null | Separation from interpolated track or detection, arcsec |
| `mover_dt_days` | float64, null | `0.0` inside interpolated track span, else time offset in days |
| `bulge_vet_status` | string | `pass`, `known_variable`, `moving_object`, or `known_variable+moving_object` |
| `bulge_vet_reasons` | string, null | Comma-separated match tags (null when `pass`) |

## Examples

```sh
# 1. Cache whole OGLE-IV bulge catalogs locally (no candidate data leaves disk).
python python/bulge_vet.py fetch --out data/catalogs --source ogle

# 2. Vet gaiaphot microlens output against OGLE, VIVACE, and same-run movers.
python python/bulge_vet.py vet \
  --candidates lenses.parquet \
  --run data/runs/bulge \
  --catalog data/catalogs/ogle/rrlyr/ident.dat:ogle:ogle_rrlyr \
  --catalog data/catalogs/ogle/ecl/ident.dat:ogle:ogle_ecl \
  --catalog data/catalogs/vivace/vivace.tsv:vivace \
  --target-epoch 2027.2 \
  --var-radius-arcsec 1.0 \
  --mover-radius-arcsec 1.5 \
  --mover-dt-days 0.5 \
  --out data/runs/bulge/lenses_vetted.parquet \
  --summary-json data/runs/bulge/lenses_vetted_summary.json

# 3. Vet diffphot events.parquet or photdata Events with an extra mover list (e.g. slow-movers.md).
python python/bulge_vet.py vet \
  --candidates data/runs/bulge/events.parquet \
  --run data/runs/bulge \
  --movers data/movers/detections.csv \
  --catalog data/catalogs/vsx/vsx.tsv:vsx \
  --out data/runs/bulge/events_vetted.csv
```

See also [slow-movers.md](slow-movers.md) and the offline tests in [`python/test_bulge_vet.py`](../python/test_bulge_vet.py).
