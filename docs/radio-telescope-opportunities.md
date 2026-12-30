# Radio astronomy: archive opportunities, sensitivity and discovery strategy

Study date: 30 December 2026. **Research proposal, not a new search or implementation.** This expands D9 in [dataset-opportunities.md](dataset-opportunities.md) and X8 in [discovery-techniques.md](discovery-techniques.md). The priorities below are proposed, not measured yields. Public documentation, release papers and archive entry points were checked; no science data have been processed yet.

## 1. Decision

Radio provides three substantially different observables: broadband emission (source classification), time-dependent intensity and polarization (stellar activity, compact objects, transients), and high-resolution time-frequency spectra (coherent bursts, pulsars and narrowband technosignatures). They are not interchangeable. For this repository, the best immediate investment is **small, catalogue-first radio follow-up and a radio-first stellar variability pilot**, not a new full-sky visibilities pipeline.

| Rank | Opportunity | Why now | First product |
| --- | --- | --- | --- |
| R0 — first | Radio coverage and counterpart evidence | Cheap; helps distinguish AGN, active stars, YSOs, compact binaries and chance blends; immediate Roman/Gaia context | Matched catalogue rows, local footprint/noise, explicit ambiguous/unobserved states |
| R1 — first new discovery experiment | Nearby stellar radio variability, conditioned on independent optical activity or phase | VAST has real multi-epoch curves with forced measurements; Gaia/ZTF/TESS supply stellar parameters and optical timing | Reproduce known radio variability, then test independent optical-conditioned detection against radio-only |
| R2 — conditional | Periodic coherent radio transients / unusual binaries | New astrophysics with independent radio pulsation and optical ephemeris checks; needs suitable dynamic spectra | A few published long-period transient controls |
| R3 — conditional, distinct branch | Narrowband SETI in public Breakthrough Listen (BL) data | Direct modality for radio technosignatures, unlike optical anomalies or broadband radio flux | Coverage/sensitivity ledger, known injected signal and RFI control; then targeted scanning |
| R4 — targeted only | Radio/mm astrometry, TNO thermal emission, microlensing | Useful if a specific candidate has adequate flux, geometry and coverage; usually poor for blind discovery | Per-object feasibility, no broad search |

The [findings](../findings/README.md) snapshot on main contains 678 candidates mostly from Roman, including faint LMC variables and XMM-LSS movers, and no stored Gaia lensing/event candidates. Radio will not generally validate the faint LMC light curves or a faint mover. The upcoming Gaia candidate list, nearby active stars, persistent/rare outbursts and suspected AGN/compact binaries are better targets. The existence of a radio counterpart is not itself an anomaly or proof of a planet, lens, or technology.

## 2. What data exist

Representative **named releases**, not promises of uniform sensitivity or complete archives. An RMS is the typical local image noise, not catalogue completeness or a burst detection limit. Use actual coverage, exposure, flags, observing frequency and local noise per target.

### 2.1 Processed data: most useful to this project

| Survey / facility | Frequency, resolution, sensitivity, coverage / cadence | Public products and path | Utility |
| --- | --- | --- | --- |
| VLA Sky Survey (VLASS) [1,2] | 2–4 GHz, 2.5 arcsec, design 120 µJy/beam/epoch; dec > −40°, three epochs spaced ~32 months | NRAO [product guide](https://science.nrao.edu/vlass/vlass-data/basic-data-products), [CADC VLASS](https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/vlass/) epoch FITS, RMS and spectral index products where available; linked component lists. Quick Look is fast but less reliable (~15% flux uncertainty and ~0.5 arcsec position for early QL); do not assume all SE products exist. NRAO recommends CADC rather than the unmaintained CIRADA cutout service. | R0 north/equatorial radio source/morphology, long-term transients, nearby stars. Not a high-cadence curve. LMC outside footprint. |
| ASKAP VAST Extragalactic DR1 [3,4] | 888 MHz, 12–20 arcsec, median 0.24 mJy/beam; 12,300 deg², June 2023–May 2025, 10–12 min exposures, ~10–11 visits/field | [CSIRO light-curve database](https://doi.org/10.25919/nh9d-t846): source and measurement Parquet, image CSV, source FITS cutout cubes; [post-processed images/catalogues](https://data.csiro.au/collection/csiro:72199). | R1 best starting light-curve data, R0 radio context within footprint. Extragalactic DR1 is not the Galactic pilot or a guarantee of LMC coverage. |
| ASKAP RACS low / mid / high [5] | First low-band catalogue 887.5 MHz, common 25 arcsec, ~2.1M entries, dec −80° to +30°, excluding Galactic plane region; first catalogue completeness differs from later releases | [CASDA](https://data.csiro.au/), [RACS project](https://research.csiro.au/racs/), catalogue and continuum FITS; query release-specific sky masks / beam. | R0 southern sky flux/morphology baseline, cross-band index (non-simultaneous), not a uniformly sampled curve. |
| ASKAP EMU LMC [6] | 888 MHz, 13.9 × 12.1 arcsec, 58 µJy/beam median, 120 deg², 54,612 entries; Gold list complete at 0.5 mJy | [VizieR J/MNRAS/506/3540](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/MNRAS/506/3540?format=html), ASKAP images / associated ATCA measurements | R0 direct Roman 1018/1006 field context: AGN, H II regions, SNRs, PNe, X-ray binaries; crowded beam makes a stellar identification difficult. |
| MeerKAT MIGHTEE continuum DR1 [7] | ~1.2–1.3 GHz, ~5 arcsec or 7–9 arcsec maps, central RMS ~1.2–3.6 µJy/beam across release, ~20 deg² (14.4 deg² XMM-LSS), ~144k lower-resolution sources | [IDIA gateway](https://gateway.idia.ac.za/pages/mightee-the-continuum-survey-data-release-1/) FITS / catalogues; match actual radio tiles and epoch | R0 especially valuable deep XMM-LSS background-source / AGN context for Roman; this is not a solar-system moving-object survey. Tiny area compared with VLASS/RACS. |
| LOFAR LoTSS DR3 [8] | 120–168 MHz, 88% northern-sky coverage, 13.67M sources, 6 arcsec (9 arcsec below dec +10°); 6 arcsec maps median 92 µJy/beam | [LoTSS DR3](https://lofar-surveys.org/dr3.html) catalogues and Stokes I mosaics (6/20 arcsec products); use available high-frequency counterparts / polarization products separately | R0 steep-spectrum AGN/pulsar context, some nearby radio stars. Deep mosaics average away short flares. DR3 raw observing data totaled 18.6 PB and took ~20M core hours to image: do not repeat that processing. |
| MWA GLEAM-X DR2 [9] | 72–231 MHz, 20 bands, 12,892 deg², 170–231 MHz mosaic ~1.5 mJy/beam median; large beams | [VizieR / PASA datastores and AAO Data Central/SkyView](https://arxiv.org/abs/2406.06921) catalogues/spectral fits/mosaics | R0 low-frequency spectrum of bright sources, R2 select actual exposure time series (not the mosaic) if available. |
| Historical FIRST/NVSS and SUMSS | GHz continuum, different decades, resolutions, flux scales and sky coverage | [NRAO product guide](https://science.nrao.edu/vlass/vlass-data/basic-data-products) links SkyView/FIRST; original catalogs via CDS | R0 long-baseline bright transient context. A source resolved out by one array is not a disappearance. |
| Sydney Radio Star Catalogue (SRSC) [10] | Heterogeneous observations; confirmed radio stars and stellar binaries, not a completeness-limited survey | [CSV, cone, separate star/measurement tables](https://radiostars.org/data/) | Positive controls, known-source veto, training labels (not unbiased incidence estimates). Cite individual radio detections too. |

VAST is unusually compatible with current Parquet tools. The DR1 paper reports 548,113 sources, 6,449,202 measurements and 2,945 image records. Its vetted variable sample already includes 40 stars (10 new as radio detections), 27 pulsars, 44 AGN and a few other sources [3]. This is evidence that a radio survey finds real things, **not** a new discovery forecast for us. Catalogue joins: `measurement.source → source.source`, `measurement.image_id → image.image_id`. The published files are `VAST_Extragal_DR1_measurement_df.parquet`, `VAST_Extragal_DR1_source_df.parquet`, and `VAST_Extragal_DR1_image_df.csv`. Keep `flux_peak` (mJy/beam), `flux_int` (mJy), errors, `forced`, fit flags, beam, time and image ID distinct. The [release notebook](https://github.com/IrisdeRuiter/VAST_Extragalactic_DR1) and [VAST Tools](https://vast-survey.org/vast-tools/components/source/) are precedents/reference implementations. The catalogue is detection-selected: forced measurements fill in some missed epochs of catalogued sources, but do **not** provide a complete optical-position radio light curve for all Gaia stars. For never-detected stars, use an available image-based forced fit or record that measurement as unavailable, not zero.

### 2.2 Specialized data: separate observing modes

| Facility/product | Public entry / data | Use and cost |
| --- | --- | --- |
| Breakthrough Listen GBT, Parkes/Murriyang, MeerKAT and others [11,12] | [Search archive](https://seti.berkeley.edu/opendata), [DR2](https://seti.berkeley.edu/bldr2/), [1327-star event tables](https://seti.berkeley.edu/listen2019/opendata.html), SIGPROC filterbank/HDF5 spectra, selected raw voltages and hit tables | R3 direct narrowband; high-resolution spectra often GB per file. Existing hit tables are cheap for triage but censor unreported signals and cannot certify a null. |
| CHIME/FRB [13] | 400–800 MHz transit instrument, [Catalog 2](https://chime-frb.ca/catalogs/catalog2?view=one-off), JSON/CSV and [CANFAR release](https://doi.org/10.11570/25.0066) | R2 burst catalogues, dispersion measure, localization, repeaters; useful for radio-first astrophysical follow-up, not a uniform optical stellar survey. Localization varies; only use precise localizations for hosts. Not all raw data are retained/public. |
| Parkes pulsar archive, ATNF catalogues [14] | [Parkes pulsar data](https://atoa.atnf.csiro.au/parkesdata.jsp), [ATNF archives](https://www.csiro.au/en/about/facilities-collections/ATNF/ATNF-data-archives), selected projects; PSRFITS/other time series and known pulsar parameters | R2 periodicity controls, dedispersion/pulse searches. FAST/other pulsar surveys and new SKA data are dataset-specific, not assumed open raw-data feeds. |
| MeerKAT ThunderKAT/TRAPUM + MeerLICHT [15] | [Coordination programme](https://science.uct.ac.za/meerlicht/meerlicht/link-meerkat); [SARAO archive](https://archive.sarao.ac.za/), project-specific releases | R1/R2 especially interesting if *actual simultaneous* optical and radio products are public; access, products and overlap must be established first. SARAO [requires an account](https://skaafrica.atlassian.net/wiki/spaces/ESDKB/pages/333676627), and its [service desk](https://skaafrica.atlassian.net/servicedesk/customer/portal/1) reports significant staging and transfer delays as of December 2026. |
| VLA/VLBA/GBT pointed data [16] | [NRAO archive](https://data.nrao.edu), [science-ready products](https://science.nrao.edu/srdp/home), calibrated images/cubes where available, otherwise visibilities | R4 astrometry, targeted images; pointed coverage/duration/array configuration vary. VLBI can resolve some radio components at mas scales, unlike VLASS/ASKAP. |
| ALMA mm/submm [17] | [ALMA Science Archive](https://almascience.hq.eso.org/aq/), released science-ready FITS, spectra/cubes, calibrated/raw measurement sets | R4 cold dust, TNO thermal emission, circumstellar disks and selected stellar targets. Small frequency-dependent fields, not wide-field synoptic coverage. Molecular and HI lines/masers are natural narrow spectral features; ordinary line cubes are not a sub-Hz technosignature survey. |

Do not infer the availability of a new observing facility or all of its raw data from a press release. User accounts, proprietary periods, cutout availability, request limits and usable observing modes are specific to the product. Raw interferometric visibilities require flagging, calibration, imaging/deconvolution and typically much more transfer/CPU; they are outside the pilot. The only reason to request them later is a concrete feasible test not possible with released images/curves.

**Access check:** in this environment the VAST DOI and BL search page returned HTML landing pages; the VizieR/CdS LMC catalogue query returned a "Page unavailable" HTML response, not a table. These are only endpoint probes, not validated catalogue queries or data downloads. Published release metadata, field/timing checks and data ingestion still need a real pilot from a network-enabled worker; the V1a archive access issue does not justify assuming any radio archive works.

## 3. What can radio see? Quantitative feasibility

The following are arithmetic estimates, not measurements. For an unresolved continuum source, use 5 × local thermal RMS as an illustrative threshold; completeness, gain errors, confusion, duty cycle and trials can raise it. Luminosities below are *isotropic-equivalent spectral luminosities*, not total powers.

### 3.1 Nearby stars versus LMC stars

Lν = 4π d² Sν, with 1 Jy = 10⁻²⁶ W m⁻² Hz⁻¹.

| Distance | VLASS 5 × 120 µJy, Lν (erg s⁻¹ Hz⁻¹) |
| --- | ---: |
| 10 pc | 7.18e13 |
| 50 pc | 1.79e15 |
| 100 pc | 7.18e15 |
| 500 pc | 1.79e17 |
| 50 kpc (hypothetical; outside VLASS LMC footprint) | 1.79e21 |

VAST needs ~1.44e16 erg s⁻¹ Hz⁻¹ at 100 pc for its nominal 1.2 mJy threshold. The EMU LMC median 5σ of 0.29 mJy implies 8.67e20 erg s⁻¹ Hz⁻¹ at 50 kpc; Gold completeness 0.5 mJy is brighter still. A source measuring 1 mJy at 10 pc with unchanged luminosity would be only 0.00004 µJy at 50 kpc. This does not preclude very luminous LMC radio transients (e.g. X-ray binaries), but it makes ordinary faint eclipsing systems poor individual targets. Their radio nondetections say little about their optical variability. Strong coherent flares are not isotropic; do not use these estimates as universal intrinsic luminosities.

Cadence matters independently of sensitivity. With 11 uniformly placed, instantaneous visits over two years, an isolated, fixed 1-hour optical event has only ~6.3e−4 probability of coinciding with one visit (ignoring overlap duration). For a 1-hour event recurring every day, independent uniform phases would instead give 1−(23/24)^11 ≈ 37% chance of sampling it at least once. Real cadence can alias badly; actual overlap and integration must replace these examples. In VAST a one-minute flare wholly inside a 12-min exposure contributes only ~1/12 of its peak flux to the average. VLASS and continuum mosaics are worse for precise optical/radio timing. Radio and optical flares do not always coincide: a dedicated EV Lac study found plausible radio responses to four of nine optical flares with suitable coverage [18].

### 3.2 Position, confusion and apparent associations

For locally uniform component density ρ per square arcsec, the accidental neighbour probability within radius r is 1−exp(−πr²ρ). Prefer local estimates, elliptical covariance and image morphology; populations are clustered, so analytic values are only a scale check.

- EMU LMC catalogue mean 54,612/120 ≈ 455 sources/deg² gives a ~0.28% chance of a radio catalogue component within 5 arcsec of a random optical position. This is *not* the probability that a given close match is true.
- Reverse the matching: the project's illustrative Roman density of 0.25 stars/arcsec² implies ~19.6 optical stars in a 5-arcsec circle around a radio source, and ~48 per Gaussian EMU restoring-beam area (π bmaj bmin / 4 ln 2). Radio centroid precision may be much better than beam FWHM for bright point sources, but in dense fields many plausible optical hosts remain.
- MIGHTEE's ~144k sources over ~20 deg² implies ~0.70% accidental radio neighbours within 2 arcsec under the same uniform approximation; local density and multi-component galaxies matter.
- VLASS 2.5 arcsec, EMU 13 arcsec and LoTSS 6 arcsec beams cannot directly resolve V1a's tens-of-mas blend localization. Only existing high-resolution VLBI/other suitable imaging may test a radio-emitting offset component, and its radio centroid can differ physically from the optical component.

For nearby stars propagate Gaia position + proper motion + parallax (and binary orbit if known) to each radio epoch with uncertainty, not a fixed J2000 radius. Catalogue release IDs and the DR3↔DR4 crosswalk matter. Match all alternatives using source class, radio morphology and local surface density; calibrate with offset/position-scrambled sources that preserve crowding, sensitivity and sky selection. A nearby unrelated radio galaxy or displaced jet lobe is not stellar emission. When ambiguous retain all plausible associations and abstain.

### 3.3 Why direct searches for Roman TNOs and free-floating planets are low priority

For a spherical unresolved blackbody of diameter D, temperature T, geocentric/observer distance Δ and unit emissivity, Sν = Bν(T) π (D/2Δ)². At Δ = 42 au, T = 40 K (illustrative, not fitted), Planck-law estimates are:

| Diameter (km) | 0.888 GHz (µJy) | 3 GHz (µJy) | 230 GHz (µJy) |
| ---: | ---: | ---: | ---: |
| 50 | 0.000048 | 0.00055 | 2.81 |
| 100 | 0.000193 | 0.00220 | 11.23 |
| 200 | 0.000771 | 0.00879 | 44.92 |

A 50-km body's 230-GHz 5σ test would need RMS ≤0.56 µJy under this idealization, even before emissivity, thermal model and motion uncertainty. Targeted ALMA thermal diameters are established [17]; not a wide-field blind discovery path. Require an orbit posterior intersecting actual good primary-beam coverage at observer time, suitable sensitivity, smear tolerance and conventional moving-source photometry before any retrieval. A static radio counterpart near a Roman mover's position normally means background context, not confirmation.

Radio occultation is also not simply optical occultation with different flux units. Using Fresnel scale sqrt(λΔ/2) at 42 au gives ~1,030 km at 888 MHz, 560 km at 3 GHz and 64 km at 230 GHz, versus ~1–2 km at optical/near-IR wavelengths. Typical 20–200 km bodies are deep in diffraction at GHz frequencies; finite angular source size, scattering, bandwidth/time averaging and sparse bright background radio sources further constrain detectability. No radio shadow likelihood without a wave-optics and crossing-rate calculation. This does not rule out targeted diffraction experiments with suitable data.

Ordinary gravitational lensing in geometric optics is achromatic for a common unresolved co-spatial source. Most optical bulge microlensing sources are faint at radio frequencies, emitting regions differ, and plasma lensing/scintillation masquerade as radio variability. For a point lens the wave parameter w = 8πGMν/c³ is ~0.37 at 1 GHz for one Earth mass (~1.1 at 3 GHz), so geometric optics cannot simply be assumed for radio FFPs. Wave-optics pulsar/FRB lensing and plasma wakes are real distinct research ideas [19,20], but require source populations, raw/channel-resolved spectra or timing, propagation models, and an independent rate calculation. Radio survey maps cannot replace optical space/ground parallax. For an independently predicted lens on a bright compact radio source, calculate angular size, Einstein radius, timescale and resolution; otherwise defer.

### 3.4 Direct radio planet emission

Electron cyclotron maser emission at the fundamental has ν_c ≃ 2.8 MHz × B(G), requiring ~35.7 G at 100 MHz and ~317 G at 888 MHz. Many plausible planetary fields therefore favor low frequencies (possibly inaccessible below the terrestrial ionospheric cutoff); flux, beaming, harmonics and duty cycle are uncertain. Magnetic stellar emission can resemble planet-induced emission. LOFAR reobserved the tentative τ Boo signal without recovering it [21]; no claim that a generic radio excess gives an exoplanet. For optically selected systems, compare phase predictions to repeated polarized dynamic spectra with stellar rotation, orbital phase, and instrumental alternatives. A proven transit still needs conventional photometric/RV/astrometric validation.

## 4. Research hypotheses beyond a catalogue match

### R1 — Optical-conditioned radio variability and forced flux

There is already a substantial literature on Gaia/radio crossmatching and stellar radio transient discovery, including a VLASS–Gaia population study [22], SRSC and VAST's own variability/star selection. Simply crossmatching Gaia DR4 to radio is not novel. The proposed experiment asks whether **independently measured optical state/ephemeris predicts radio measurements better than radio-only variability and generic stellar priors**, and whether that improves recovery under the same false-flag and byte constraints. This is motivated by current repeated-flare/brief-event research, not a claimed new physical mechanism.

1. Choose nearby stars by independently measured optical variability (e.g. outburst, active binary period, recurring flare or eclipsing system) *before viewing radio data*. Include matched inactivity controls (distance, colour, optical magnitude, sky position/coverage, crowding, proper motion). Do not require a detected radio counterpart for the optically selected sample. Separately choose previously published radio-star positives to validate the mechanics, with withheld controls not used for tuning.
2. Get radio exposure metadata and choose requests using the [V2 archive planner](cross-survey-hypotheses.md#3-v2-select-archive-observations-by-model-disagreement): whole extracted curves cheaply if available, cutout forced fits only if they can distinguish hypotheses. Score overlap using exposure duration and predictive optical ephemeris and phase uncertainty, not a nominal phase of an uncertain alias. Include a constant/no-coupling and nonperiodic/outlier hypothesis.
3. For unresolved sources fit a restoring-beam template at the propagated optical position in radio images with a local background, signed flux and noise covariance. Include known neighbours if identifiable; reject high residual/extended/blended or poor beam fits. Primary-beam correction changes noise; use local empirical blank positions and stable comparison sources. Forced radio flux at negative S/N is still a measurement. Treat missing coverage separately. Do not use integrated and peak flux as independent observations.
4. Fit a radio-only baseline (constant, published variability metrics η/reduced χ² and modulation V, and an appropriate stochastic/flare model) and an optically conditioned model. For a pre-specified optical activity function a(t) normalized to 0/1, let g_i = exposure-average of a(t−τ) over radio integration i, with timing uncertainty integrated out. For phase models replace a by a predetermined phase window or template; allow a signed effect if testing enhancement and suppression, account for both. For example:

```text
y_i = b_source + c_field,epoch + A_source g_i + noise_i
T = (g' C^-1 M y) / sqrt(g' C^-1 M g)
```

Here M residualizes source baseline and any preidentified nuisance regressors in the C⁻¹ metric, C includes measurement and correlated gain uncertainties, and field calibration is inferred from comparison sources rather than freely fitted per target. This is a weighted matched filter, not a new physical discovery statistic. If g is flat or aliased with gain/coverage, abstain. For population stacking use a hierarchical amplitude/luminosity distribution or pre-specified standardized contrasts with source-level weights; do not stack heterogeneous mJy values as if all distances/noise were identical. A positive stack is population evidence, not proof of any constituent.

5. Freeze event/lag windows, phase aliases, source strata and threshold on development controls. For noncontemporaneous observations a persistent activity association may be possible but event response is not measurable; do not retroactively choose a favourable lag. VAST DR1 ends May 2025, while our Roman commissioning data are from 2026; they do **not** provide event coincidence. Check actual Gaia epoch times and ZTF/TESS coverage. Sparse VAST visits may be more useful for state/phase or long outbursts than isolated short flares.
6. Compare to radio-only η/V and blind flare searches at matched trial counts and empirical false-flag rate; compare optical-only ranking at the same follow-up budget. Use phase/time-offset nulls within source/epoch blocks, sky offsets, blanks, and whole-field/source held-out tests. Inject signed beam-shaped radio signals or simulated flux variations into noise/real forced measurements with exposure dilution; validate recovery with conventional independent beam photometry and published curves. A positive candidate must predict an effect in unused image/epoch/band or a repeat with adequate phase and sensitivity. Simultaneous multi-band or independent telescope photometry may validate the repeat; static radio presence alone does not validate an optical flare or transit.

**Optional stronger extension:** optical-event-conditioned *subthreshold radio stack* across exposure-aligned sources or repeated events. Compare matched on/off-event forced flux to locally matched control stamps; test exposure/beam/brightness weighting, not just detection-list stacking. This could find a weak systematic population response even where no individual radio epoch passes the catalogue threshold. Known multiwavelength flare campaigns and stacking exist; novelty, if any, would be the selection/censoring/coverage-aware integration with our all-sky candidate workflow, and must be established before claiming a new method. Optical and radio duty cycles can be independent; retain true nulls.

### R2 — Phase-guided coherent radio transient search

There is a compelling example: GLEAM-X J0704−37 is a ~2.9-hour coherent radio transient found in archival MWA data with an optical counterpart [23]. Other long-period sources were recovered in decades of archival observations [24]. Some may be magnetic compact binaries or neutron-star systems. This is closer to our hours-scale optical periodicity and compact-object search than a general FRB hunt. Optical clocks (orbital, rotation, eclipse) could reduce the set of candidate radio pulse windows, but the link between optical and radio clocks need not hold.

Test on published long-period radio examples or radio binaries with optical ephemerides before looking at unknown Gaia objects. For each radio observation use channelized data with time resolution shorter than pulse width, DM coverage, beam info and Stokes products. Use an exposure-window function to count trials and predicted coverage; compare a phase-limited fold/box pulse search to a blind period/DM search on the same data. Include DMs and harmonic/subharmonic aliases, different pulse widths, spectral structure and phase evolution. Dedisperse via standard software (e.g. PRESTO/DSPSR or a reference direct sum; Δt ≃ 4.15 ms × DM × (ν_low,GHz⁻²−ν_high,GHz⁻²)), fold at known periods, and verify pulse shape and recurrence in independent visits. RFI, sidelobes, scintillation, pulsars and eclipsing pulsars can mimic novelty. Do not call a period based on widely spaced broadband images a coherent pulse detection.

R2 stops at controls unless the necessary short-time products really exist, known pulse detections can be reproduced and the optical prior materially reduces trials/cost at matched recovery. A CHIME catalogue-only association may identify a known transient, not search unreported bursts.

### R3 — High-resolution narrowband technosignatures: what is actually testable

BL filterbanks provide intensity versus frequency/time, not a conventional broadband variable-star curve. A representative GBT high-resolution product has 2.79-Hz channels and 18.25-s samples [12,25]; a 300-s scan over 187.5 MHz at 32 bits per Stokes-I cell has an illustrative uncompressed shape of ~67M channels × 17 samples, ~4.57 GB. Six scans of this size are ~27 GB before wider receiver coverage. Actual partitions, compression and products vary; inspect manifest and header before retrieval. Local HDF5 slicing is not evidence of network range efficiency. No bulk BL download.

For an unresolved steady signal within one channel and effective receiver SEFD = 10 Jy, n_pol = 2, duration 300 s, channel Δν = 2.79 Hz, SNR threshold 10, ideal radiometer-equation S_min = threshold × SEFD / sqrt(n_pol t Δν) ≈ 2.44 Jy, and EIRP_min = 4πd² S_min Δν × 10⁻²⁶ W (on beam centre; ideal line, no losses).

| Distance | Ideal EIRP threshold (W) |
| --- | ---: |
| 10 pc | 8.16e10 |
| 50 pc | 2.04e12 |
| 100 pc | 8.16e12 |
| 500 pc | 2.04e14 |
| 50 kpc | 2.04e18 |

Use actual SEFD/beam gain and injection-calibrated threshold per scan; this is an illustrative assumption, not BL measured sensitivity. EIRP is directional isotropic-equivalent *transmitted* power, not necessarily actual transmitter power. Non-detection excludes only a specified signal population, frequency, drift, duration, duty cycle, bandwidth, beam response and time. Broad radio intensity maps cannot approach this narrow-line sensitivity or demonstrate a transmitter; an astrophysical maser/pulsar or RFI may be narrow/coherent.

A linear track follows ν(t) ≈ ν₀ + ν̇(t−t₀) for short scans; ν̇/ν ≈ −a_rad/c with a defined positive receding radial acceleration. Approximate drift grid step Δν/T ~0.0093 Hz/s for this scan, but within-sample smearing becomes significant above Δν/Δt ≈ 0.153 Hz/s. The actual dedoppler sensitivity depends on discretization and integration; use injections, including off-grid/subchannel and intermittent signals, rather than relying on reported SNR. Some published work warns of turboSETI sensitivity miscalibration and drift-dependent loss [26]. The project should reuse [blimpy](https://github.com/UCBerkeleySETI/blimpy), [turboSETI](https://github.com/UCBerkeleySETI/turbo_seti), and compare against a small direct-sum reference, not start by optimizing Rust de-Doppler.

Prior work already searches secondary Gaia stars in BL beams [27], transit-selected systems including serendipitous observing during transit [28], deep-learning and statistical anomaly methods [29,30]. BLC1 demonstrated that apparently on-target drifting signals can come from local interference [31]. Do not claim a new method merely for crossmatching or for a new RFI classifier.

Proposed targeted study: use independent optical/IR evidence (recurrent anomalies, transit ephemeris or well-characterized unusual stars) **only to choose archival requests and pre-register windows**. Build a frequency-dependent beam×time×sensitivity ledger covering all plausible Gaia sources and all available ON/OFF or simultaneous reference beams; prefer scans that distinguish candidate hypotheses at fixed bytes (V2). If there is a physically motivated optical phase hypothesis, reserve separate on-phase and off-phase observations to test it; arbitrary optical dips impose no transmitter frequency or duty cycle. Run the conventional drift search over full chosen subbands, with non-phase-restricted control runs for completeness. Require conventional independent localization/on-off and recurrence verification and inspect waterfall data across the wider band and unrelated pointings/times, not a single "interesting" snippet.

Subtract only the predicted observer Doppler correction in an explicitly chosen topocentric/barycentric frame for comparison of repeated observations; unknown emitter motion and clock drift remain. Compare to Earth-fixed RFI tracks, instrumental combs/harmonics, satellites, shared-band interference and local oscillator effects, not merely nonzero drift. For multibeam on/off comparisons model response and overlapping beams; off-source detection can be genuine in sidelobes or shared beams. A single-dish beam is usually arcminutes wide, containing many stars: an on-target line is not proof of association with its named optical target. Independent geographically separated observation and spatial localization are required for a persuasive candidate; undiscovered interference and nonrepeating signals remain unconfirmed. R3 is a pilot, not a commitment to a SETI survey.

## 5. Pilot plan and stop rules

All milestones start with metadata and release versions. New discovery searches follow [science.md](science.md) levels 1–4; no classification or detection purity claims from toy arithmetic. Caps below are **proposed review decisions**; stop instead of increasing them without approval. Network waits excluded from CPU caps. Declare no access or no coverage explicitly.

| Package | Bounded work | Pass / stop | Cost cap |
| --- | --- | --- | --- |
| R0a — archive proof | Retrieve catalogue schema/manifest and a handful of rows; verify known positive and blank coverage for VLASS, EMU LMC, MIGHTEE XMM-LSS; VAST source/image manifest and sample curve. Log real paths, request costs, product/epoch masks. | At least one viable northern/nearby-star and one relevant southern/field product; otherwise report blocked or drop unusable archives. Successful HTTP response alone is insufficient. | ≤20 requests, ≤100 MB total, ≤2 CPU min |
| R0b — candidate context | Up to 100 predetermined candidates (LMC/AGN-like variables, XMM-LSS context, future nearby Gaia leads) plus ~30 known/shifted controls; query and fit at most 20 ambiguous cutouts. | Recover known associations where covered; report coverage, match multiplicity, astrometric offset and local density; compare offset contamination and image-level fits. No threshold tuning on candidates. If few physically plausible matches, stop at catalogue context. | ≤500 MB, ≤10 CPU min |
| R1a — reproduction | ≤30 known radio sources (including VAST variable stars, constant/AGN/pulsar controls) with released source/measurement/image rows; 20 blank/shifted or matched controls; compare η/V, beam-fit forced flux and uncertainty with VAST/independent Python reference. Use whole curves first. | Same definitions and flags, arithmetic agreement to stated numerical tolerance (e.g. relative 1e−6 for same float arrays and η/V away from zero); flux fits agree within combined measurement noise; reproduce qualitative classification and flag disagreement. Report failures incl. insufficient data. | ≤1 GB, ≤10 CPU min; if actual Parquet transfer exceeds cap, server-side subset if supported or abort |
| R1b — optical-conditioned pilot | ≤50 nearby optical targets and 50 matched optical controls selected without radio information; actual time overlap or predictable recurring phase required. Development/held-out split by star and field, independent from radio-positive calibration controls. ≤20 new cutouts. Inject 200–1000 signals/nulls over amplitudes/durations; compare radio-only, optical-only, optical-conditioned at same request budget. | Predeclare masks, windows and operating point; no more false flags than strongest baseline on held-out controls, recover ≥10% more injected positives **relative** at that operating point, or show strictly lower cost at matched recall. Require ≥10 eligible targets with nondegenerate temporal coverage before interpreting any association. Small samples cannot establish survey-scale purity; include confidence intervals and abstention. A real candidate needs independent held-out measurement. No improvement or insufficient overlap → stop. | ≤1 GB, ≤10 CPU min |
| R2 — pulse proof | Up to 2 published LPT/other periodic radio controls and 2 known non-LPT/RFI controls, one short processed spectrum/series each; direct dedispersion/folding parity and synthetic pulse injections. | Reproduce published period/DM (where reported and measurable) within uncertainties, recover withheld pulses and compare phase-limited vs blind cost/recall at matched false rate. If products absent or cadence too coarse, defer. | ≤500 MB, ≤5 CPU min |
| R3a — metadata and synthetic only | BL coverage for ≤50 bright nearby targets and a few published controls; manifest beam, band, time, quality and expected threshold. Synthetic waterfalls (e.g. 64 × 8192 bins) injected with drift, RFI, intermittent signals; direct sum vs existing package. Search existing hit tables if within cap. | Arithmetic and sensitivity parity on the defined range; quantify missed signals and control false alerts. No access or no useful paired cadence → stop. | ≤100 MB, ≤5 CPU min |
| R3b — real cadence, later approval | One complete narrowband ON/OFF cadence or a verified frequency subset including both ON/OFF and neighbouring spectrum; published injection/test dataset and documented RFI controls first. | No claim from preselected hits alone; compare conventional search, independent verification and repeatability. If archive serves only GB-scale whole files beyond cap, abstain or propose separate approval. | ≤2 GB total, ≤10 CPU min |
| R4 — feasibility only | ≤5 high-priority candidates with actual orbit/astrometric posterior or radio-emitting star, compare archive footprints, source flux and resolution. | Require useful predicted detection and specific independent verification; otherwise no raw downloads. | Metadata only, ≤100 MB, ≤2 CPU min |

For R1/R2/R3, publish denominator and selection function: target list size, covered/usable exposures, predicted phase coverage, bytes, thresholds, independent control counts, injection distributions and results by signal strength. A missing/flagged exposure is not a useful negative. For zero false alarms in N independent controls the approximate 95% upper bound is 3/N (not zero); correlated fields reduce effective N. A 50-star zero-flag pilot cannot validate a 2-billion-star search. Scale only after larger independent null tests justify the search-wide trial count and human review burden.

### Data model and implementation boundary

Reuse `photdata` sky joins, proper-motion/time conversion and candidate provenance where correct; use Python/Arrow for the first experiments and existing radio FITS/analysis libraries. Do not modify active Rust schemas or launch compute-intensive pipelines until evidence justifies it. A radio continuum input could eventually become common signed flux densities in µJy, but only for genuinely comparable measurements; keep survey-qualified sidecar tables first:

- **Exposure:** archive/release, obs/image ID, footprint/primary beam and response, pointing/frame, native start/end/mid times and scale, effective frequency/bandpass, beam axes/PA, integration, local noise/calibration version, coverage/quality flags, file URI/bytes/hash, observatory.
- **Measurement:** release-qualified optical source and radio component identities, epoch position/covariance, Stokes parameter and convention, signed native flux/units and uncertainty, peak vs integrated, forced/detected/missing/upper-limit status, local RMS, fit residual and neighbouring components, association probability and alternative matches, evidence image/curve path.
- **Spectrum:** separate frequency-time schema, topocentric/barycentric frame, channel centre/spacing/order, effective sampling/exposure, units/gain/SEFD, polarization, flagged channels/times, beam/cadence/ON/OFF and observatory. Never flatten to a single per-transit flux and discard frequency/DM/drift metadata.
- **Verification:** discovery/holdout ancestry, match alternatives, hypothesis & frozen trials, independent verification method, retrieval failures and coverage-aware nulls. Keep realness vs novelty separate as in findings.

Radio images have correlated pixels on the synthesized beam, negative sidelobes, calibration/deconvolution artifacts, direction-dependent gain, and varying uv-coverage. Standard optical aperture or ZTF subtraction noise assumptions are not directly transferable. Use fitted Gaussian/restoring-beam photometry, local correlated errors, common resolution/uv constraints if comparing morphology, and conventional source finders (e.g. PyBDSF/Aegean/Selavy) for independent arithmetic. Continuum spectral index α = ln(S₂/S₁)/ln(ν₂/ν₁) assumes same emission component, compatible resolutions and comparable flux states; non-simultaneous observations may fake extreme α. Stokes V/I is useful for coherent stellar sources and pulsars but needs instrumental leakage, noise propagation, sign convention and RFI checks. In particular, require an independent time/frequency pulse or polarization confirmation, not just a polarization outlier. Respect archive citation, terms, quotas and release-specific acknowledgement; record derived product credit.

## 6. Reviewer decisions

1. Approve R0a first, and R1a in parallel once VAST products are shown accessible? R0b can start with the existing candidate list; R1b must await actual temporal/phase coverage and frozen controls.
2. Prioritize radio-star/active binary classification versus long-period coherent transients after R1a? These are complementary, but R2 requires different data and expertise.
3. Keep R3 a separate, initially metadata/synthetic workstream, as X8 specifies? Its nulls are meaningful only with full sensitivity and interference verification.
4. Do we have a radio-domain collaborator or access to independent telescope observations? For any unusual candidate, absence of a practical independent verification path is a stop condition.
5. Accept R4 as per-target only? It is not a competing Roman mover or FFP pipeline.

## Sources and reproducibility entry points

References are links to primary releases/papers or software/official documentation, consulted for this study. Survey values above apply to the specified release, not forecasts.

1. [NRAO VLASS description and specifications](https://science.nrao.edu/science/surveys/vlass/vlass).
2. [NRAO VLASS basic data products and recommended cutout access](https://science.nrao.edu/vlass/vlass-data/basic-data-products).
3. de Ruiter et al. (2026), [VAST Extragalactic DR1](https://arxiv.org/abs/2602.22739), [paper and appendix B table definitions](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/askap-variables-and-slow-transients-vast-extragalactic-survey-data-release-1/ADD22F4548783DE344ED8F5C19642418).
4. [VAST data tables and FITS cutouts](https://doi.org/10.25919/nh9d-t846), [corrected images](https://data.csiro.au/collection/csiro:72199), [forced measurement methodology](https://vast-survey.org/vast-pipeline/dev/design/monitor/).
5. Hale et al. (2021), [RACS first source catalogue](https://arxiv.org/abs/2109.00956).
6. Pennock et al. (2021), [EMU LMC](https://arxiv.org/abs/2106.12013), [CDS release description](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/MNRAS/506/3540?format=html).
7. Hale et al., [MIGHTEE DR1](https://arxiv.org/abs/2411.04958), [release gateway](https://gateway.idia.ac.za/pages/mightee-the-continuum-survey-data-release-1/).
8. [LoTSS DR3 official release and statistics](https://lofar-surveys.org/dr3.html).
9. Ross et al., [GLEAM-X DR2](https://arxiv.org/abs/2406.06921).
10. Driessen et al., [Sydney Radio Star Catalogue and original references](https://radiostars.org/data/).
11. [BL open archive](https://seti.berkeley.edu/opendata) and [DR2](https://seti.berkeley.edu/bldr2/).
12. Price et al. (2020), [1327-star analysis event tables and data](https://seti.berkeley.edu/listen2019/opendata.html); [paper](https://doi.org/10.3847/1538-3881/ab65f1).
13. CHIME/FRB collaboration, [Catalog 2 paper](https://arxiv.org/abs/2601.09399) and [release](https://chime-frb.ca/catalogs/catalog2?view=one-off).
14. Manchester et al., [ATNF Pulsar Catalogue](https://arxiv.org/abs/astro-ph/0412641); [ATNF archives](https://www.csiro.au/en/about/facilities-collections/ATNF/ATNF-data-archives).
15. [MeerLICHT–MeerKAT observing coordination](https://science.uct.ac.za/meerlicht/meerlicht/link-meerkat).
16. [NRAO public archive description](https://science.nrao.edu/facilities/vlba/data-archive), [science-ready products](https://science.nrao.edu/srdp/home).
17. Lellouch et al. (2017), [thermal mm emission from TNOs and Centaurs](https://arxiv.org/abs/1709.06747); [ALMA archive](https://almascience.hq.eso.org/aq/).
18. Osten et al. (2026), [Radio and Optical Flares on EV Lac](https://doi.org/10.3847/1538-4357/ae1a74).
19. [Wave effects in microlensing of pulsars and FRBs](https://academic.oup.com/mnras/article/497/4/4956/5881315).
20. [Detecting dark objects with plasma microlensing gravitational wakes](https://doi.org/10.3847/1538-4357/ad96b1).
21. Turner et al. (2024), [follow-up LOFAR observations of τ Boo](https://arxiv.org/abs/2403.16392).
22. [Demography of stellar radio population within 500 pc: VLASS–Gaia DR3 study](https://doi.org/10.3847/1538-3881/ad84e7).
23. Hurley-Walker et al. (2024), [2.9-hour periodic radio transient with optical counterpart](https://doi.org/10.3847/2041-8213/ad890e).
24. [Long-period transient active for three decades](https://arxiv.org/abs/2503.08036).
25. [BL WOW! Signal follow-up, high spectral resolution data description](https://seti.berkeley.edu/wow/).
26. [BL Galactic Center search for scintillated technosignatures, sensitivity caveats](https://doi.org/10.3847/1538-3881/ad7e18).
27. Wlodarczyk-Sroka et al. (2020), [additional Gaia stars in BL beams](https://arxiv.org/abs/2006.09756).
28. [BL search of transiting TESS targets of interest](https://doi.org/10.3847/1538-3881/ac46c9).
29. Ma et al. (2023), [deep-learning search of 820 stars](https://www.nature.com/articles/s41550-022-01872-z).
30. [Statistical technosignature search of the BL GBT archive](https://doi.org/10.3847/1538-3881/adbc5e).
31. Sheikh et al. (2021), [BLC1 verification framework](https://www.nature.com/articles/s41550-021-01508-8).

The estimates in §3 were evaluated with Python standard-library math (SI units, pc = 3.08567758149e16 m, au = 149597870700 m); no telescope data or external software were needed. They are deliberately optimistic illustrations. No new production code or archive science-validation results are included in this PR.
