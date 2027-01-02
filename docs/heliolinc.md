# HelioLinC Linking & ADES 2022 Export

`correlate` implements Holman et al. (2018) heliocentric curved-orbit tracklet linking
([`heliolinc.rs`](../crates/correlate/src/heliolinc.rs)) alongside MPC ADES 2022 export
and known-body cross-matching ([`ades.rs`](../crates/correlate/src/ades.rs)).

For the legacy Bernstein–Khushalani linker and cross-survey workflow, see
[correlation.md](correlation.md) and [slow-movers.md](slow-movers.md). For table definitions,
see [photometry-format.md](photometry-format.md).

## Algorithm (`heliolinc`)

1. **Tracklet construction (`build_tracklets`)**
   - Pairs sightings separated by `min_dt..=max_dt` days (default `0.005..=0.5`, spanning
     multiple Roman SCAs within a night or visit) with sky angular speeds in
     `min_rate_arcsec_hr..=max_rate_arcsec_hr` (default `0.2..=15.0` arcsec/hr, covering
     ~25–200 au TNOs and centaurs).
   - Computes angular positions and velocities on a local gnomonic `Plane` so RA=0/360
     wrapping and polar declinations are handled cleanly without singularities.
   - Optionally merges collinear multi-point short arcs within `max_dt` using weighted
     tangent-plane linear regression.
   - Estimates observer velocity `v_observer` via finite difference across tracklet endpoints.

2. **Heliocentric projection (`project_tracklet`)**
   - Evaluates a grid of `(r_au, r_dot_au_day)` hypotheses in parallel using Rayon.
   - Solves the exact outward observer-to-object range Δ > 0 from
     `‖r_obs + Δ ρ̂‖² = r²`.
   - Applies light-travel time correction `t_emit = t_obs - Δ · LIGHT`.
   - Solves the range rate `Δ̇` from the radial-velocity constraint `r · v = r ṙ`
     (including the light-time rate factor `1 - Δ̇ · LIGHT` to match `Orbit::seen_from`).
   - Propagates the 3D barycentric state `(r, v)` from `t_emit` to a common reference
     epoch `t_ref` via the universal-variable Kepler solver (`Orbit::at`).

3. **3D clustering, orbit fitting, and covariance (`link_heliolinc`)**
   - Clusters projected tracklets at `t_ref` using 3D spatial cell hashing
     (`cluster_radius_au`) and 3D velocity consistency (`cluster_vel_au_day`), requiring at
     least `min_tracklets` distinct epochs (separated by `min_epoch_gap_days`) and
     `min_detections` unique detections.
   - Seeds a full 6-parameter Keplerian orbit from the componentwise median state of the
     cluster, runs a robust Cauchy-weighted Levenberg–Marquardt pass, prunes outliers beyond
     `outlier_sigma`, refits with exact `sigma_mas`-weighted least squares (`Orbit::at` +
     light-time correction), and attempts one member-growing pass across all sightings.
   - Inverts the un-damped normal matrix `Jᵀ W J` via diagonally scaled Cholesky
     decomposition to obtain the symmetric positive-definite `6×6` covariance matrix packed
     as row-major upper triangular `cov_upper: [f64; 21]` for `[rx, ry, rz, vx, vy, vz]`
     (`au²`, `au²/day`, `au²/day²`). Singular or non-PD candidates are dropped cleanly.
   - Deduplicates overlapping clusters keeping highest member count, then lowest `chi2_red`.

## MPC ADES 2022 Export & Known-Body Matching (`ades`)

- **`tdb_to_iso_utc`**: Converts TDB days since JD 2455197.5 (MJD 55197.0) to ISO 8601 UTC
  (`YYYY-MM-DDTHH:MM:SS.sssZ`), applying the periodic `TDB - TT` term, exact
  `TT - TAI = 32.184 s`, and IERS leap seconds from 1972 through 2027+ (including positive
  leap seconds rendered as `:60.sssZ`).
- **`format_xml`**: Writes a report in the layout of the center's submission schema
  (`submit.xsd`): a head (`obsContext`) with observatory, submitter, observers, measurers and
  telescope, then the observations (`obsData`). Checked with the center's own `valsubmit`.
- **`format_psv` / `parse_psv`**: The same report as pipe-separated values, and back.
- **Telescope position**: the stores count from the barycentre of the solar system, but the center
  accepts only positions from the centre of the Earth (`sys = ICRF_KM`, `ctr = 399`).
  `correlate::observer::earth` (JPL Horizons, 2014 to 2035) gives the difference.
- **Filters**: the center's band codes have at most 3 characters and none is for Roman's filters, so
  the filter's name goes into `remarks`. The command writes no magnitudes.
- Both refuse names, bands and positions that the center would refuse.
- **`match_known_bodies`**: Propagates each `KnownBody` orbit to `cluster.orbit.time` and
  computes exact great-circle sky separation from the Solar System Barycenter, returning the
  closest match within `max_sep_arcsec`.

## CLI Usage

```sh
# Run HelioLinC on unlinked detections in the common store
correlate --store data/store heliolinc \
  --dataset roman_1083 \
  --circle 303.18 -19.97 0.5 \
  --near 25 --far 150 \
  --min-tracklets 3 --min-detections 6

# Export a stored link's member observations as ADES 2022 PSV or XML
correlate --store data/store ades --link <LINK_ID> --format xml --trk-sub TRK0001 \
  --submitter "I. Surname" --observers "I. Surname" --measurers "I. Surname" --catalog Gaia3
```

The `ades` command writes a draft to the screen and sends nothing. For Roman the observatory code
(289) and the telescope are filled in; for others give `--stn` and `--telescope`. Names left out
read `FILL IN`.

Limits of `heliolinc`: it does not estimate how many links chance would make (`expected_false` is
empty, unlike for `orbits`), so check its links against images or shuffled data. Many images in one
night make it slow, because every pair of them is tried. Data shorter than
`(min_tracklets - 1) * 0.5` days can give no link, and the command says so at once.

`correlate heliolinc` writes rows to `links` (with `hypothesis = "moving_object"` and
`params` JSON containing `"method": "heliolinc"`, `cov_upper`, `arc_days`, `rms_mas`,
`chi2`, `chi2_red`, `n_tracklets`, `a_au`, `e`, `tilt_deg`, and seed hypothesis) and
`link_members` (preserving observed `ra`/`dec` and inverse-variance `weight` in
`arcsec⁻²` so `correlate ades` exports actual astrometry and per-axis uncertainties).

## Verification

- **Real data**: the 2,960 measurements of 232 slow movers found in Roman program 1400 (five nights in December 2026), given
  without saying which belong together, and without false detections added. 152 of the bodies were seen twice within half a
  day on three occasions, which the default settings need. 151 of them were linked, and no link mixed two bodies. It took 5
  minutes on 4 cores.
- Unit tests in [`heliolinc.rs`](../crates/correlate/src/heliolinc.rs) verify exact
  `project_tracklet` round-trip recovery for a curved 45 au orbit under L2 parallax, RA=0/360
  and polar tracklet building, and 3-point collinear merging.
- Unit tests in [`ades.rs`](../crates/correlate/src/ades.rs) verify `tdb_to_iso_utc`
  (including the 2016 leap second), `format_psv` ↔ `parse_psv` round-trips with and without
  `observer_km`, XML layout and escaping, refusal of invalid reports, and `match_known_bodies` hit/miss checks.
- Integration test [`tests/heliolinc.rs`](../crates/correlate/tests/heliolinc.rs) simulates
  5 TNOs spanning 35–95 au over a 30-day Roman L2 survey (6 nights, 2 detections/night,
  400 random noise detections/night) and verifies 5/5 recovery, 0 false clusters,
  `< 20 mas` RMS, symmetric positive-definite `6×6` covariance, known-body matching, and
  ADES PSV round-trip.
