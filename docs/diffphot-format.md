# diffphot run directory, format version 1

One run covers one field, one detector and one filter. Everything is Parquet or FITS. Paths inside tables are relative
to the run directory.

    run/
      images.parquet          one row per exposure (epoch)
      events.parquet          one row per detected event
      event_epochs.parquet    forced photometry of every event at every epoch: the event light curves
      sources.parquet         one row per measured reference star
      flux.parquet            relative flux of every star at every epoch, in the layout gaiaphot reads
      reference.fits          full reference frame, float32, with WCS
      cutouts/<event_id>.fits image cubes for one event
      detections.parquet      every detection in a single image, linked to an event or not
      frames/                 optional full difference and science frames, float32
      labels.jsonl            optional human vetting labels appended by eventview

## Conventions

* Pixels are 0-based with integer values at pixel centres (numpy and photutils; FITS and DS9 positions are 1 larger).
  `x` is the FITS NAXIS1 direction. All x and y are in the reference frame, unless the column says otherwise.
* FITS images are uncompressed big-endian float32, with NaN for masked pixels. The WCS is TAN-SIP. Read
  the SIP terms too: without them the corners of a Roman frame are several pixels off. North and east follow from the
  CD matrix. `reference.fits` has the image in the primary HDU.
* Roman images are placed on the reference grid by whole pixels, never resampled, so a star sits up to half a pixel away
  from its reference position. The offset is measured from the stars and changes slightly over the field; the WCS of saved
  frames has its value in the middle. The x and y in `event_epochs` include that offset. ZTF images are resampled, so there it is
  zero.
* `time` is barycentric (TDB) days since JD 2455197.5, the same epoch as Gaia (which uses TCB, 20 s different).
  It is computed once per
  image, for the centre of the field. `mjd_utc` is the plain mid-exposure time.
* Every Parquet file has `format_version`, `dataset`, `instrument`, `filter`, `flux_unit` and `pixel_scale_arcsec` in its
  key-value metadata. Runs from `build-ref`/`subtract` also record `phot_mode` (`aperture` or `psf`), `stars_detected`,
  `stars_measured`, and `stars_dropped`.
* Fluxes are the sum over the aperture minus the annulus background. `flux_unit` is `uJy`. With `--phot psf` (supported on
  `build-ref` and `subtract`, not `run` or `follow`), fluxes in `sources.parquet` and `flux.parquet` are fitted simultaneously
  with the empirical ePSF instead, while `event_epochs.parquet` remains circular-aperture photometry.

## images.parquet

| column | type | meaning |
| --- | --- | --- |
| epoch | int32 | index of the exposure, 0 upwards in time order |
| name | string | file name in the archive |
| time, mjd_utc | float64 | mid-exposure |
| exposure_s | float64 | |
| fwhm_px | float64 | measured on the image (null for Roman images) |
| used | bool | false if the frame was rejected; then it has no photometry |
| science_path, diff_path | string, null | full frames, when saved |
| noise | float64 | scatter of the difference image after the matched filter, divided by its expected error; about 1 |
| throughput | float64 | brightness of the image relative to the others, already divided out of the fluxes |
| obs_x, obs_y, obs_z | float64 | barycentric position of the telescope, au, ICRS axes. For ground images, the Earth's centre |
| corners | list of float64 | RA and Dec of the image's corners, in order around it. With `--region`, of the region |
| input_version | string, null | version of the calibration that made the image |

`obs_x` to `input_version`, `ra` and `dec` in `event_epochs.parquet`, and `detections.parquet` are missing from runs made before 29 December 2026.

## events.parquet

| column | type | meaning |
| --- | --- | --- |
| event_id | int64 | code of the position in steps of 1e-5 degrees, so it is the same in every run that puts the event there |
| kind | string | `variable` (on a star found in the reference), `transient` (no such star; it may still be a variable too faint or crowded to be found there), `moving` |
| ra, dec | float64 | ICRS degrees; for `moving`, at the brightest detection |
| x, y | float64 | reference pixel of the same position |
| snr | float64 | largest `abs(flux) / flux_err` of the light curve; rows are sorted by it |
| n_detections | int32 | epochs with `detected` set; may be below `--min-detections` for a `variable` found by its slow drift |
| peak_epoch | int32 | epoch of the strongest detection; for `moving`, the epoch of ra and dec |
| ref_flux, ref_flux_err | float64, null | flux in the reference |
| rate_x, rate_y | float64, null | motion in pixels per hour, `moving` only |
| source_id | int64, null | matching row of sources.parquet |
| cutout_path | string | the cube below |

## event_epochs.parquet

Sorted by event_id, then epoch.

| column | type | meaning |
| --- | --- | --- |
| event_id, epoch | int64, int32 | |
| time, mjd_utc | float64 | |
| x, y | float64 | position measured, reference pixels; changes per epoch for `moving` |
| r_ap, r_in, r_out | float64 | aperture radius, inner and outer annulus radius, pixels |
| flux, flux_err | float64 | difference flux (science minus reference) |
| rel_flux, rel_flux_err | float64, null | (reference + difference) / reference; null when there is no reference flux |
| detected | bool | flag is 0 and `abs(flux) / flux_err` is at least the threshold of the run |
| flag | int32 | 0 good; 1 masked pixels in the aperture; 2 too few annulus pixels; 4 off the image; 8 frame rejected |
| plane | int32, null | plane of the cutout cubes, 0-based; null when there is none |
| ra, dec | float64 | ICRS degrees of the position measured |

## detections.parquet

epoch, x, y (as in `event_epochs`), ra, dec, and snr, which is negative where the image got fainter. These come from the search of
each image, before forced photometry, and include artefacts.

## cutouts/<event_id>.fits

HDU 0 has no data. The image extensions are named, and each carries a WCS for its first two axes:

* `REF` 2-D (ny, nx), the reference
* `SCI` 3-D (plane, ny, nx), the science image on the reference grid
* `DIFF` 3-D (plane, ny, nx), science minus reference

Header keywords `X0` and `Y0` give the reference-frame pixel of cutout pixel (0, 0), so a position in the cutout is
`x - X0`, `y - Y0`. For short `moving` tracks the box covers the whole track; when a moving track spans more than
128 pixels, `SCI` and `DIFF` store epoch-centered stamps (`41 x 41` by default) with header keyword `PERPLANE = T`,
`X0`/`Y0` set to the peak epoch, and a 2-D float32 `OFFSETS` extension of shape `(n_planes, 2)` in NumPy/Astropy axis order (`NAXIS1 = 2`, `NAXIS2 = n_planes`) giving `(X0, Y0)` for
each plane.

## sources.parquet and flux.parquet

`sources`: source_id (int64), ra, dec, x, y, ref_flux, ref_flux_err, r_ap, r_in, r_out.

`flux`: source_id, epoch, g_obs_time (= `time`), g_flux, g_flux_error, flag. `g_flux` is the relative flux, 1.0 meaning
equal to the reference. The `g_` names are the slot gaiaphot reads, not the Gaia G band. Bad points have null flux. Run

    gaiaphot lightcurves flux.parquet --zero-point 0 --out summary.csv

and magnitudes come out relative to the reference.

`photdata import-diffphot` turns a run into the [common tables](photometry-format.md) shared by all telescopes.
