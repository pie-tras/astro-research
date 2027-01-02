# Common photometry tables, format version 2

One layout for every telescope. Detection, vetting, matching, correlation and the viewer read these tables, never a
telescope's own files. The crate `photdata` holds the schema, the readers and writers, and the converters.

Version 1, the [`diffphot` run directory](diffphot-format.md), stays as it is: it holds the images of one field.
`photdata import-diffphot` turns a run into these tables, and events keep a pointer back to its cutouts.

## Directory

    store/
      <table>/<dataset>/<section>.parquet

* `<dataset>`: lower case letters, digits and `_`, such as `gaia_dr4`, `roman_1018`, `ztf_dr24`, `hst`, `jwst`.
* `<section>`: the piece of work that wrote the file, such as a Gaia region or one Roman detector and filter. Letters,
  digits, `_`, `-` and `.`. The run manager picks it. Redoing a section replaces its files and touches no others.
* A table is every `.parquet` file below its directory. Files whose names start with `.` or `_` are ignored. Write to such a name, then rename.
* `objects`, `links` and `link_members` span datasets, so they use `all` as the dataset.

| Table | One row per | Sorted by |
| --- | --- | --- |
| `bands` | Filter of a dataset | band |
| `exposures` | Look at the sky: where, when, how deep | healpix29 |
| `sources` | Star or galaxy, in one dataset and filter | healpix29 |
| `measurements` | Source, filter and time | source_id, band, time |
| `detections` | Detection in one image, linked to anything or not | healpix29 |
| `events` | Event found by a search | healpix29 |
| `objects` | Source that belongs to a physical object | object_id |
| `links` | Group of related events | link_id |
| `link_members` | Event or measurement in such a group | link_id, time |

## Rules for every table

* **Missing is null**, never NaN, 0 or -1. Columns marked "yes" below may be null. All others must be filled.
* **Extra columns are allowed.** Readers ask for columns by name and ignore the rest. Renaming, retyping or removing a column
  needs a new format version. Adding one does not.
* **Time** is `time`, or starts with `time_`: barycentric TDB, in days since JD 2455197.5 (MJD 55197.0). Gaia's own times are TCB, 18 to 21 s later over
  its mission, and are converted. `mjd_utc` is the plain time at the telescope.
* **Flux** is in µJy, in the band it was measured in. Nothing is converted between bands. `bands.ujy_per_native` gives the native
  flux back by division.
* **Positions** are ICRS degrees. `healpix29` is the nested HEALPix pixel of order 29. Shift it right by
  `2 * (29 - k)` bits for the pixel of order k. It is what files are sorted and searched by.
* **Identifiers.** `source_id` is the native one and only means something together with `dataset`. `event_id`, `exposure_id`, `object_id` and
  `link_id` are unique on their own: the 64-bit FNV-1a hash of a text, with the top bit cleared. The texts are given below. The same input gives the same identifier in every run.
* **File metadata**: `format_version` (`2`), `table`, `dataset`, `section`, `software` (name and version), and
  optionally `inputs` (files and versions, comma-separated) and `settings` (JSON).

## bands

| column | type | null | meaning |
| --- | --- | --- | --- |
| dataset, band | string | | such as `gaia_dr4`, `G` |
| wavelength_nm | float64 | yes | about the middle of the filter |
| native_unit | string | | such as `e-/s` |
| ujy_per_native | float64 | yes | factor already applied to every flux |
| scale_error | float64 | yes | relative uncertainty of that factor, common to all fluxes |

## exposures

The record of where and when we looked, so that "not seen" can be told apart from "not observed".

| column | type | null | meaning |
| --- | --- | --- | --- |
| exposure_id | int64 | | hash of `dataset\|name` |
| dataset, band | string | | |
| name | string | | file name, or for Gaia the cell and time of the pass |
| instrument | string | yes | with detector, such as `Roman WFI01` |
| healpix29 | int64 | | of the centre |
| ra, dec | float64 | | centre |
| time | float64 | | middle, barycentric for the centre: when the light would have reached the solar system's barycentre |
| mjd_utc | float64 | yes | middle, at the telescope |
| exposure_s | float64 | yes | |
| corners | list of float64 | yes | ra, dec, ra, dec... of the outline, in order around it |
| cells | list of int64 | | HEALPix cells that together cover the outline, as NUNIQ numbers (`4 * 4^order + pixel`), the MOC standard |
| depth | float64 | yes | flux of a 5 sigma point source |
| used | bool | | false if it was rejected; then it covers nothing |
| obs_x, obs_y, obs_z | float64 | yes | barycentric position of the telescope at the middle, au, ICRS axes |
| input_version | string | yes | version of the calibration |

* `cells` is a quick first test. Where `corners` is filled, it decides.
* **Gaia scans**, so it has no images. One row is one pass over one order-8 cell (14 arcmin), taken from the times
  of its stars. It means that some star in the cell was measured then, not that every star was.

## sources

| column | type | null | meaning |
| --- | --- | --- | --- |
| dataset | string | | |
| source_id | int64 | | |
| healpix29 | int64 | | |
| ra, dec | float64 | | at `epoch` |
| epoch | float64 | | Julian year of the position, such as 2017.5 |
| ra_err, dec_err | float64 | yes | mas, `ra_err` along the sky |
| pm_ra, pm_dec | float64 | yes | mas per year, `pm_ra` along the sky |
| pm_ra_err, pm_dec_err | float64 | yes | |
| parallax, parallax_err | float64 | yes | mas |
| band | string | | |
| ref_flux, ref_flux_err | float64 | yes | constant or reference brightness. Null if it has none, such as a transient |

## measurements

| column | type | null | meaning |
| --- | --- | --- | --- |
| dataset | string | | |
| source_id | int64 | | |
| band | string | | |
| time | float64 | | |
| flux, flux_err | float64 | yes | total flux. From difference images: reference plus difference |
| flag | int32 | | 0 is good. The bits 1, 2, 4 and 8 are those of [version 1](diffphot-format.md#event_epochsparquet). 16: flagged by the survey itself |
| exposure_id | int64 | yes | null for Gaia |

* A transient has no reference, so its flux is the difference alone. It gets a row in `sources` too.
* The relative flux is `flux / sources.ref_flux`. `photdata` reads the light curves of a short list of sources without scanning the file, in either form.
* **Do not copy all of Gaia here.** That would be about a terabyte. `photdata::gaia` presents Gaia's own files in this shape as they stream past,
  and only stars with an event are saved.

## detections

For things that move or were seen once, which have no fixed source.

| column | type | null | meaning |
| --- | --- | --- | --- |
| dataset, band | string | | |
| exposure_id | int64 | | |
| healpix29 | int64 | | |
| ra, dec | float64 | | |
| ra_err, dec_err | float64 | yes | mas, `ra_err` along the sky |
| time | float64 | | |
| mjd_utc | float64 | yes | |
| flux, flux_err | float64 | yes | difference flux |
| snr | float64 | | negative if it got fainter |
| event_id | int64 | yes | event it was linked to |
| forced | bool | | true if measured at a predicted place and not found on its own |
| flag | int32 | | as in `measurements` |

The light curve of a `moving` event is its rows here.

## events

| column | type | null | meaning |
| --- | --- | --- | --- |
| event_id | int64 | | hash of `dataset\|search\|band\|where\|ms`: `where` is the source_id, or healpix29 without one; `ms` is `time_peak` in whole milliseconds |
| dataset, band | string | | |
| search | string | | what found it: `box`, `ccd`, `period`, `microlensing`, `diffphot`... |
| kind | string | | `dip`, `brightening`, `periodic`, `microlensing`, `variable`, `transient` or `moving` |
| source_id | int64 | yes | |
| healpix29 | int64 | | |
| ra, dec | float64 | | for `moving`, at `time_peak` |
| ra_err, dec_err | float64 | yes | mas, `ra_err` along the sky. About 15,000 if the position is only that of the cell in a Gaia source_id |
| time_start, time_peak, time_end | float64 | | first point, strongest point and last point |
| duration | float64 | yes | days, where the search estimates one. `time_end - time_start` is 0 for a single point |
| n_points | int32 | | points in the event |
| snr | float64 | | positive |
| baseline | float64 | yes | flux outside the event |
| amplitude, amplitude_err | float64 | yes | change of flux, negative for a dip |
| rate_ra, rate_dec | float64 | yes | motion in arcsec per hour, `rate_ra` along the sky |
| params | string | yes | JSON with what only this search knows, such as `{"period": 3.2}` |
| vet_status | string | yes | null: not checked. `pass`; `reject`; `unconfirmed` if nothing speaks against it but nothing independent supports it; or `known` for a catalogued object |
| vet_reasons | string | yes | short names, comma-separated |
| vet_score | float64 | yes | probability that it is real, 0 to 1 |
| run_path | string | yes | `diffphot` run directory with its images, relative to the store or absolute |
| native_id | string | yes | event identifier in that run |

* Vet a section before its events are saved. To vet again, write the section's file again. Rejected events may be kept; readers must look at `vet_status`.
* Gaia's light curve files hold no positions. `photdata::gaia::cell_position` gives one good to half an arcminute from the source_id, and
  the exact one can be looked up later for the few events that survive.

## objects

| column | type | null | meaning |
| --- | --- | --- | --- |
| object_id | int64 | | hash of `dataset\|source_id` of its anchor |
| dataset | string | | |
| source_id | int64 | | |
| band | string | | |
| relation | string | | `anchor`, `match`, or `blend`: also inside the anchor's light, but not the best match |
| separation | float64 | yes | arcsec from the anchor, moved to this source's epoch. Null for the anchor |
| probability | float64 | | that this source is the anchor's star |

Sources without a match have no rows. The anchor is the Gaia source wherever there is one.

## links and link_members

Written by `correlate`.

| links | type | null | meaning |
| --- | --- | --- | --- |
| link_id | int64 | | hash of `hypothesis\|` and sorted member keys: event IDs for `same_object`, `two_site_lens`, and `orbits --from dips`; hashed `exposure_id\|ra\|dec` (`:.6`) keys for `orbits --from detections\|moving`; or `occultation_track\|dataset\|name` for `correlate track` |
| hypothesis | string | | `same_object`, `two_site_lens`, `occultation_track`, `moving_object` |
| n_members | int32 | | |
| score | float64 | yes | |
| expected_false | float64 | yes | chance groups this good expected in the whole search |
| orbit_time | float64 | yes | time of the orbit below |
| orbit_x, orbit_y, orbit_z | float64 | yes | au, barycentric, ICRS axes |
| orbit_vx, orbit_vy, orbit_vz | float64 | yes | au per day |
| params | string | yes | JSON |

| link_members | type | null | meaning |
| --- | --- | --- | --- |
| link_id | int64 | | |
| event_id | int64 | yes | the event, or else the next three |
| dataset | string | yes | |
| source_id, exposure_id | int64 | yes | |
| time | float64 | | |
| ra, dec | float64 | yes | predicted place |
| residual | float64 | yes | mas |
| weight | float64 | yes | |

## Other tables and sidecars

A crate may add its own directory to the store, such as one summary row per star (`stars/` from `survey`) or the run manager's manifest. It should
follow the rules above and carry `dataset` in the file metadata at least, and `source_id` where there is one, so that it can be joined. A table of billions of rows should use float32 for everything but times and positions.

`eventview --store` also appends interactive human vetting verdicts and notes to `<store>/labels.jsonl` (or the path given by `--labels`).

## Additional datasets (implemented and planned)

### Implemented

| Dataset | How it fits |
| --- | --- |
| Hubble (`hst`), by [`followup`](followup.md) | `sources` and `measurements`, one band per filter; the visit is the exposure |
| JWST time series (`jwst`), by [`followup`](followup.md) | One source, many `measurements`; one exposure per integration |
| ZTF light curves (`ztf_dr24`), by `photdata import-ztf` ([ztf.md](ztf.md)) | Bands `g`, `r` and `i`; one section per file. Extra columns: `n_points`, `n_good` in `sources`, `catflags`, `clrcoeff` in `measurements`, `n_stars` in `exposures` |

### Planned

| Dataset | How it fits |
| --- | --- |
| Hubble and JWST images | As Roman, through `diffphot`, once it reads them |
| TESS, Kepler | `measurements`; one exposure per detector and cadence is too many, so one row per quarter or sector and detector |
