# Science methods and validation

## How we decide something is correct

There are four levels. Passing one says nothing about the next.

| Level | Question | How | State |
| --- | --- | --- | --- |
| 1. Arithmetic | Do we compute what we claim? | Same arrays through our code and astropy, photutils or numpy | Done for every kernel |
| 2. Recovery | Would we find a real signal? | Put in fakes, count what comes back | Images and one-time dips. Not done for periods or transits |
| 3. Known objects | Do we find what is known? | Compare with published objects | A few cases |
| 4. False alarms | How much of what we find is wrong? | Data that should hold nothing, inspection | One pilot. No full-survey rate |

astropy settles level 1 only. A search can match it to the last digit and still report mostly
artifacts. New kernels must pass level 1 and a benchmark before merging. A new search should also
pass level 2 before a large run, and levels 3 and 4 before its events are called discoveries.

Level 1 results and timings are in the [main README](../README.md#correctness).

## Magnitudes and clipping

`m = zp - 2.5 log10(flux)`, with first-order error `1.0857 err / flux`. This error is poor for faint
stars, and fluxes at or below zero have no magnitude and are dropped, which makes faint stars look
too bright on average. Search in flux when faint stars matter.

The DR4 zero points were recovered from the release itself, by comparing its fluxes and magnitudes.
Clipping removes points beyond 3 standard deviations of the median, up to five times. Real short
events are clipped too, so clipped values must not feed an event search.

## Period search

Generalised Lomb-Scargle ([Zechmeister and Kürster 2009](https://arxiv.org/abs/0901.2573)): a sine
plus a constant, weighted by the errors, at evenly spaced frequencies. Sums are exact below 90
points and use a non-uniform FFT above, accurate to about 1e-11.

Limits:

* **One sine.** Eclipses and transits spread their signal over harmonics, and the strongest peak is
  often half the true period.
* **The false-alarm probability is for one star with correct, independent errors.** Over 2.8 billion stars,
  a cut at 0.001 would pass 2.8 million by chance alone.
* **The errors are not correct.** In two DR4 files, 9% and 12% of stars with five or more points passed that cut, far above
  0.1%. Some are real variables. Of those below 1e-6, 32% and 83% had periods longer than 20
  days, which suggests trends or instrument effects. We have not separated the two.
* **Gaia makes false periods.** Its scan direction changes the measured flux of close pairs and
  galaxies ([Holl et al. 2023](https://arxiv.org/abs/2212.11971)). DR4 has a `SpuriousSignal` table
  for filtering these; we do not use it yet.

## The same star in two catalogues

`photdata match` moves each Gaia star to the date of the other catalogue with its proper motion, takes out the
offset between the two frames, and gives each pair within 1.5 arcsec the probability that it is one star. That compares how many pairs there
are at each separation with how many chance would give, separately for bright and faint stars. Both come from the data,
so no error bars are needed. Matches need a probability of 0.5. Other stars within 0.6 arcsec are kept as `blend`.

Checks on Gaia DR4 and Roman program 1018 in the Large Magellanic Cloud, 0.25 Roman stars per square arcsec:

| Check | Wrong matches |
| --- | --- |
| Sum of the probabilities | 1.1% |
| Matching a sky shifted by 6 arcsec, where every match is wrong | 1.0% |
| Brightness, which the matching does not use: pairs outside the usual G - F146 range | 0.1% within 0.03 arcsec, 1 to 4% from 0.03 to 0.2, 11% from 0.2 to 0.3, about half beyond |

In a simulation at 0.15 stars per square arcsec, 99.6% of 12,056 common stars were matched correctly, and 0.3% of all matches were wrong.

Limits:

* Beyond 0.3 arcsec (68 matches here) half are wrong. Add a limit on `separation` where that matters.
* Parallax is ignored. It moves the nearest stars by up to 0.8 arcsec.
* Stars without a known proper motion are taken as fixed.
* The offset is one shift for the whole field, not a rotation or a stretch.

## Magnitudes from different places

The common tables use the official DR4 conversion to µJy
([table 5.1](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu5pho/cu5pho_sec_photProc/cu5pho_sssec_extPhotCal.html)).
The same page says that the archive's own magnitudes, which `gaiaphot` reproduces, are 0.0036 (G) and 0.0060 (BP) too bright.

## Transit search

Box least squares: a flat star with a box-shaped dip, at each trial period, duration and phase. By
default it copies two astropy faults. It ignores points in the last phase bin, which `keep_last_bin` turns off, and
it sees only part of a long transit that crosses phase zero, which `wrap` turns off. **A science run should set both.** Slow changes of the star must be removed
before the search, and nothing here does that yet.

## Difference images (`diffphot`)

* **Roman:** each pixel's brightness is fitted against the sub-pixel shift between exposures. Images are not
  resampled, because Roman's pixels are too coarse for its stars. The positions in the image headers are off by up
  to 0.2 pixels, so the shift is measured from the stars ([why it matters](roman-bulge.md#the-repair-where-each-image-points)).
  `diffphot follow` (PR #89) measures new exposures as they arrive (currently aperture mode only), and `--phot psf` (PR #90) fits an empirical ePSF in crowded fields.
  **Stay on L2 single exposures:** negative or near-zero L3 coadd weights can produce spurious `>1–2 mag` brightenings with clean flags (`romancal` issue 2635; `dexes-org/skydex#5884`).
* **ZTF:** the reference is blurred to match each image and subtracted.
* **Recovery:** 82% or more of artificial Roman stars above 0.26 µJy, with fluxes 1 to 5% low.
* **Known objects:** five moving objects match known asteroids, and the outburst AT2019qiz
  appears at the right time. In program 1400 (XMM-LSS), 232 slow movers are tracked ([slow-movers.md](slow-movers.md)), with 3 solved 12–13 year DECam orbits (`RXL0158`, `RXL0182`, `RXL0204`; [precovery.md](precovery.md)).
* **Watch for:** paired positive and negative residuals on bright stars, which pass as variables.

## One-time events

Compares each short run of points with its surroundings. It finds that something happened, not what. In a pilot on
330 million Gaia per-CCD fluxes, dips were equally common near the ecliptic and far from it, so there is
no TNO signal. Of 732 deep dips checked against raw pixels, 723 showed no matching loss of starlight; those
inspected were cosmic rays disturbing the background estimate.

## Rules for the next methods

| Target | Signal | What must be ruled out |
| --- | --- | --- |
| Exoplanet transit | Repeated flat dip | Eclipsing binaries, blended neighbours, starspots |
| Free-floating planet | One symmetric brightening, hours to days | Stellar flares, which rise fast and fade slowly; repeating variables |
| TNO by its own light | Slow motion over nights | Subtraction residuals, known objects, chance links |
| TNO by occultation | One dip under a few seconds, partly filled by the TNO's own light | Cosmic rays, background errors, glitches on one detector |

* A microlensing fit must allow for the size of the source star, since an Earth-mass lens can be
  smaller on the sky than the star it magnifies.
* A free-floating planet at interstellar distance brightens a star and does not dim it. See the
  [detection study](https://claude.ai/artifact/DD9u832MKeX6Da5NhHqZ2k).
* Count the trials. Report how many false events are expected over the whole search, not the significance
  of one event.
* Set thresholds on a pilot sample, then freeze them.
* Keep the null results, with the recovery rate and the data covered. They are what an upper limit is made of.

## Data credits

Publications must acknowledge ESA/Gaia/DPAC, and STScI/MAST for Roman, Hubble and JWST. Check each
archive's current wording before submitting.
