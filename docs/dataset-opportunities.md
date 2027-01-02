# Astronomical dataset opportunities and archive strategy

**Research note · 2026-12-29 · proposed for review**

Baseline: [main at 76ad7614](https://github.com/pie-tras/astro-research/tree/76ad7614a9d38da6bebdd54d0086755d8de852af). Companion to [PR #30: discovery techniques](https://github.com/pie-tras/astro-research/pull/30) and [PR #31: rare Gaia events](https://github.com/pie-tras/astro-research/pull/31) (both merged since). This note is about **data products**, not another detector architecture plan. It inventories the products the repository actually consumes, identifies underused products from the same missions, and recommends new surveys for independent discovery and validation. Public documentation and published release papers were checked; no archive credentials, API queries, downloads, throughput measurements or candidate searches were performed for the first draft. A review on the same day probed some archives; its results are marked as such. Release and access status must be reconfirmed before execution.

**Update (2027-01-02):** PRs #29 (streaming Roman `diffphot`), #31 (rare Gaia events / `quiet_dips`), and #35 (`changes`) have merged, ZTF DR24 bulk Parquet ingestion ([ztf.md](ztf.md)), DECam multi-year orbit precovery ([precovery.md](precovery.md)), Radio R0a/R1a pilots and stopped R1b-cat ([radio-telescope-opportunities.md](radio-telescope-opportunities.md)), and the Roman bulge rehearsal (`align.rs`, `follow`/`join`, `--phot psf`, [roman-bulge.md](roman-bulge.md)) have landed, the 19–23-catalogue LMC audits (including OGLE-III/IV and VMC DR7) are complete across 5 detectors (`WFI01`, `WFI13`, `WFI04`, `WFI06`, `WFI08`), and [findings/](../findings/README.md) tracks 746 ranked candidates (`84` unlisted; `125` unique posted on Skydex across 5 entries plus `RXL0182`'s 12.4-yr and `RXL0158`'s 13.3-yr orbit follow-ups). Historical 29 December 2026 baseline text below is preserved.

## 1. Recommended decisions

Keep Gaia and Roman as the main discovery programmes. Expand around them rather than abandoning the current survey. The best next integrations are:

1. **ZTF source light curves, TESS/Kepler public light curves and ASAS-SN Sky Patrol:** run existing Rust kernels against already extracted measurements; download images only when they add evidence.
2. **VIRAC2 (VVV/VVVX), OGLE and VMC:** obtain long near-IR/optical baselines in the exact crowded fields relevant to Roman. Finish the existing LMC candidate catalogue checks first; the OGLE lists are reachable.
3. **Gaia DR4 spectra, epoch astrometry, radial velocities and quality tables:** the newly released data are not just a photometric survey. Use the Gaia source identifiers already in our store.
4. **WISE/NEOWISE, unTimely and SPHEREx DR1:** build an infrared time-domain and spectral channel for natural unusual objects and technosignature-compatible excesses. SPHEREx spectral images are particularly interesting as a recent public release.
5. **NOIRLab Source Catalog DR2 and archive precovery:** test the successful Roman catalogue-first moving-object method on independent deep optical detections.
6. **Rubin alerts and Prompt Products Database, Euclid calibrated frames and existing ground-based microlensing archives:** independent measurements, with careful attention to release and observer-geometry constraints.

Do not indiscriminately ingest entire archives. A data source is valuable only if its observation window, sensitivity, selection function and access conditions support a specific discovery question. High data volume alone is not a proxy for untapped scientific value.

## 2. Baseline inventory

Status below describes the pinned main tree and documented experiments, not the current status of any collaborator's local runs.

| Dataset/product | Status in repository | Current use and limitation |
| --- | --- | --- |
| Gaia DR4 source and epoch G/BP/RP photometry | Core / scalable | `gaiaphot`, `survey`; direct Parquet range reads, summaries, events and vetting. Full run progress was not inspected. See [run-manager.md](run-manager.md). |
| Gaia DR3 catalogue, DR3/DR4 neighbourhood and variable classes | Used | Source selection and catalogue/known-object checks; identifiers differ across releases. |
| Gaia DR4 per-CCD photometry and EpochImageGoldenSample | Pilot | Occultation search and raw-window checks in `python/pixel_check.py`; false dips dominate. Not a viable blind subsecond discovery channel by itself. |
| Roman WFI L2 ASDF, commissioning programs 1018 / 1083 / 1400 | Core / pilot | `diffphot` image subtraction, LMC variables, ecliptic movers. 1400 source-catalogue linking in `python/roman_movers.py`; sparse per-detector overlap limits existing image pipeline. |
| Roman source lists and MAST observation metadata | Core / pilot | Catalogue-first TNO detection and injection study. [slow-movers.md](slow-movers.md) documents 20,778 images' catalogues at 65 GB downloaded versus much larger images. |
| ZTF calibrated science/reference FITS | Pilot | `diffphot` fetcher and AT2019qiz test. The bulk Parquet light curves are read by `photdata import-ztf`, tested on 10,000 stars: [ztf.md](ztf.md). |
| HST ACS/WFC3 per-visit catalogues | Follow-up | `followup` index, cone extraction and period checks; visits combine exposures, suppressing within-visit variability. |
| JWST time-series light curves | Follow-up | `followup` archive products; wavelength-summed, some without published errors; not an all-sky survey. Image catalogues and full spectra not used here. |
| TESS selected active-star light curves | Benchmark | `python/lens_known.py tess` validates flare/lens models. General bulk TESS ingestion is planned rather than demonstrated. |
| MOA-II nine-year survey | Benchmark | Published events and rejected objects in three fields, `python/lens_known.py moa`; not blind coverage of all stars. |
| OGLE / KMTNet event lists and selected curves | Targeted analysis | `python/event_lists.py` cross-telescope Gaia lens study. Full survey photometry not ingested; OGLE redistribution requires attention. |
| ROME/REA | Pilot | `python/two_telescopes.py`, `rome_tables.py`; blind Gaia overlap test, 20 fields, null short-lens result. |
| JPL Horizons, MPC orbit lists, Skydex | Reference | Ephemerides, known-body/novelty checks; not independent photometry or proof of novelty. |
| NASA Exoplanet Archive | Reference / benchmark | Known planet depths and MOA contributed data. |
| OGLE variable stars / VMC | *(Done since 29 Dec; see Update above)* | At `76ad7614`, [findings/README.md](../findings/README.md) had 148 unchecked Roman LMC leads (42 matching OGLE-IV within 0.5" in review); OGLE-III/IV and VMC DR7 checks have since been completed across all 5 LMC detectors. |
| Kepler/K2, Rubin, Roman ramps, broader HST/JWST | Planned or discussed | See [plans.md](plans.md), [roadmap](roadmap/README.md) and [two-telescopes.md](two-telescopes.md). Do not count planned access as completed ingestion. |

PR #28 (faster BLS/FFA) and PR #29 (streaming Roman processing) have both merged since `76ad7614`. Audit evidence: [README](../README.md), [follow-up](followup.md), [microlensing](microlensing.md), [two telescopes](two-telescopes.md), [fetch.rs](../crates/diffphot/src/fetch.rs), [lens_known.py](../python/lens_known.py), and [event_lists.py](../python/event_lists.py).

## 3. Prioritized catalogue of opportunities

**P0** = unblock current candidate validation; **P1** = immediate bounded discovery/validation pilot; **P2** = targeted follow-up or after first adapters; **P3** = specialized/high-cost or access-dependent. Proposed scale is a pilot cap, not a measured resource requirement.

### 3.1 Optical time-domain products: reuse current kernels

| Dataset and access | Observational leverage | Research use / limitations | Priority and pilot |
| --- | --- | --- | --- |
| [ZTF IRSA](https://irsa.ipac.caltech.edu/Missions/ztf.html): public release light curves, individual detections, image cutouts, forced photometry | Northern optical sky, irregular multi-year sampling; g/r/i availability varies | Long dimming, CVs, AGN/TDEs, microlensing, pre/post Gaia events. Catalogue curves are detection-selected and not complete non-detections. Forced-photometry service has registration and workload constraints. | P1: 10k Gaia-matched curves across quiet/crowded fields, read from a few bulk Parquet files; 100 forced-photometry positions as needed. |
| [TESS MAST](https://archive.stsci.edu/missions-and-data/tess/), [TESS-SPOC FFI products](https://archive.stsci.edu/hlsp/tess-spoc), [QLP](https://tess.mit.edu/qlp/) | Near all-sky, sector blocks of roughly 27 days, repeated coverage near poles; selected 20-s/2-min targets and mission-dependent FFI cadence (30/10/approximately 3.3 min) | Short flares, exocomets, self-lensing, eclipses, transits, pulsations. Large pixels/blending and sector discontinuities; PDC/detrended products can suppress real long changes. | P1: 1–2 sectors, 10k selected stars, SAP and PDCSAP; pixel files only for candidates. |
| [Kepler MAST bulk](https://archive.stsci.edu/missions-and-data/kepler/kepler-bulk-downloads) and [K2 resources](https://exoplanetarchive.ipac.caltech.edu/docs/K2Mission.html) | Kepler multi-year fixed field, 29.4-min standard / selected 58.85-s cadence; K2 campaigns along ecliptic | Gold-standard dense light-curve benchmark; rare periodic/aperiodic events, unusual dips, K2 solar-system trails and microlensing. Many existing searches; demonstrate incremental novelty. K2 pointing systematics are important. | P1: 2k benchmark targets including known positives, false positives and quiet stars. |
| [ASAS-SN Sky Patrol](https://asas-sn.github.io/skypatrol/) | Bright targets over both hemispheres; multi-year V/g coverage, nightly-ish when observed | Independent confirmation of large-amplitude Gaia/ZTF/Roman events, long-period variables, bright outbursts. Source confusion, saturation, camera-dependent offsets. Target catalogue is not blind sky completeness. | P1: 1k matched bright candidates and controls. |
| [ATLAS forced photometry](https://fallingstar-data.com/forcedphot/) / [project](https://atlas.ifa.hawaii.edu/) | Broad-sky cyan/orange difference photometry, variable cadence, historical observations | Targeted precursor, disappearance and transient follow-up; use signed flux/error, flags and real upper limits. Account registration, queue and quotas; unsuitable as default all-sky bulk API. | P2: 100 candidates with usable expected depth. |
| [Rubin public alerts and brokers](https://rubinobservatory.org/for-scientists/data-products/alerts-and-brokers), [Prompt Products Database](https://rubinobservatory.org/for-scientists/data-products/recent-data-releases) | New time-domain coverage in southern sky; difference detections with historical context | Real-time interesting-event filtering, moving-object precovery and transient classification. Alert threshold means quiet/low-amplitude sources are incomplete; no alert is not a non-detection. | P1: a small fixed window from the Prompt Products Database; one broker and one science filter for live alerts. |

ZTF is the cheapest obvious extension: the mission is already supported at image level, and IRSA offers [all DR24 light curves as Parquet](https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/), one file per field, chip, quadrant and filter. That is 187,936 files and about 8.3 TB, with 1.45 billion r-band curves of 20 or more points, so it could run in sections like the 3.9 TB of Gaia. Prefer it to the single-position service, which gave no answer within 60 seconds in one try during the review. TESS is the best dense-cadence complement to the sparse Gaia scanning law. Both permit comparison of existing kernels with archived known-object lists. A shared FITS-light-curve adapter should handle TESS and Kepler, but preserve mission-specific flags, time zero points, apertures, SAP versus corrected flux and sector/quarter normalization.

Rubin access is a distinct issue: official [recent data releases](https://rubinobs.org/for-scientists/data-products/recent-data-releases) and [data policy](https://rubinobservatory.org/for-scientists/data-policy) distinguish public alerts and MPC data from controlled image/catalogue access. The policy counts the Prompt Products Database (listed from 30 November 2026) as public, including its light curves; it has not been queried here. Data Preview 2 (15 December 2026) is limited to data-rights holders for two years. Do not assume a public archive of all images or that this project's contributors hold data rights. Use the public database and brokers first; if the project obtains access, document authorized analyses and redistribution restrictions separately.

### 3.2 The infrared time domain and spectra: highest-value new modality

| Dataset and access | Product / coverage | Research opportunity and important caveats | Priority |
| --- | --- | --- | --- |
| [VIRAC2 / ESO](https://www.eso.org/sci/publications/announcements/sciann17684.html), [release paper](https://arxiv.org/abs/2501.06295) | 545 million sources, near-IR ZYJHKs astrometry and time series from 2010–2019 over approximately 560 square degrees of southern bulge/plane | Roman bulge historical baseline; heavily reddened variables, eruptive YSOs, high proper motion and cool dwarfs, long-duration changes, crowded-field counterpart vetting. Cadence is heterogeneous and heavily Ks weighted; not 12-minute continuous data. | P1 |
| [OGLE variable-star collection](https://ogledb.astrouw.edu.pl/~ogle/OCVS/), [OGLE-IV LMC lists](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/) and [VMC final release](https://www.eso.org/sci/publications/announcements/sciann17752.html) | Optical VI and near-IR Magellanic Cloud source, variability, multi-epoch and proper-motion catalogues | Close existing Roman LMC checks; recover periods and known variables, extincted systems, compare optical vs IR variability. Review publication/redistribution terms and alternate official mirrors. | P0 |
| [NEOWISE final release](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/) | W1 3.4 and W2 4.6 micron single-exposure images and source tables, 2013–2024 reactivation plus earlier WISE phases in separate products | Long-term MIR fading/brightening, dust evolution, obscured transients, cool moving objects, IR counterpart tests. Typical half-year revisit groups, not continuous monitoring. Mission ended 2024; no new observations assumed. | P1 |
| [unTimely time-domain catalogue](https://www.ipac.caltech.edu/doi/irsa/10.26131/IRSA580) | W1/W2 epochal coadd source detections (2010–2020 published catalogue), deeper than individual exposures | Faint MIR motion and variability; useful catalogue-first analogue to Roman mover work. Coadds average short variability; recover actual epoch times and footprints. Not independent of WISE exposures used to build it. | P1/P2 |
| AllWISE and 2MASS via [IRSA](https://irsa.ipac.caltech.edu/) | AllWISE W1–W4, near-IR JHKs from 2MASS, largely static catalogues | Baseline for optical–IR SEDs and warm/cool excess; W3/W4 important for longer-wavelength heat but NEOWISE does not provide new W3/W4. Broad beams, epoch offsets, upper limits and blends dominate contamination. | P1 |
| [SPHEREx DR1](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html), [access guide](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-access/) | Public DR1 spectral images and all-sky cube, 0.75–5 micron across 102 nominal spectral bands; deeper polar fields | Resolve broadband colour degeneracy, molecular/ice/dust features, unusual stellar spectra, cool-object and AGN characterization. Cube is coadded and not a time series. Image-level forced spectrophotometry needed for time variation; coarse spatial resolution and non-simultaneous channel sampling can distort spectra of variables. | P1 targeted |
| [Spitzer Kepler Survey and contributed data](https://exoplanetarchive.ipac.caltech.edu/docs/contributed_data.html) | Higher-resolution 3.6/4.5 micron imaging of the original Kepler field; other programme-specific Spitzer archival observations | Independent counterpart resolution for WISE excess in Kepler field; historical IR baseline, selected lens observations. Not uniform all-sky coverage. | P2 |

**Why VIRAC2 and SPHEREx deserve special attention:** VIRAC2 already supplies PSF-derived photometric and astrometric time series, precisely the costly products we are building for Roman. The archive also includes observation metadata, allowing completeness analysis. SPHEREx DR1 is a recently documented release that adds low-resolution infrared spectroscopy over a very broad footprint. The [official release timeline](https://irsa.ipac.caltech.edu/spherex-archive-documentation/spherex-data-releases/) plans the first high-reliability source catalogue for August 2027; do not design a current pipeline around its assumed availability. Start with coordinate-selected spectral images or cube cutouts and the official forced spectrophotometry tool.

**Proposed first experiments:**

- VIRAC2: one Roman bulge footprint intersection; cap at 10k sources initially. Retain proper motions, epoch astrometry, flags and Ks errors. Quantify crossmatch reliability, known variable recovery and extra detections not seen by Gaia due to extinction.
- VMC/OGLE: all 300 saved LMC candidates plus matched control stars; compare positions, periods and aliases, then re-evaluate the corrected slow-variable output. A catalogue match by position alone is not class confirmation.
- IR programme: 10k nearby Gaia sources, selected by explicit quality and sky criteria; obtain 2MASS/AllWISE photometry, NEOWISE or unTimely epochs, then SPHEREx spectra for 100 selected sources and controls. Use source-level SEDs and time-series evidence separately. A waste-heat-compatible excess is not proof of technology; dust, background galaxies, blending and extinction must be modeled. Check publication novelty against earlier WISE searches.
- SPHEREx pilot: 50 known ordinary photospheres, 25 dusty objects and 25 spectral/SED anomalies (proposed quotas); test recovered features and aperture/centroid consistency. Record actual per-band acquisition epochs. Use W3/W4 and other longer-wavelength observations for cooler thermal components outside the SPHEREx wavelength range.

### 3.3 Unused products from Gaia DR4 and external spectroscopy

The [Gaia DR4 documentation](https://gea.esac.esa.int/archive/documentation/GDR4/) and [DataLink product guide](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_archive/sec_cu9arch_intro/ssec_cu9arch_DataLink.html) describe mean/epoch BP/RP and RVS spectra, epoch astrometry, raw epoch images, crowded-field images and posterior samples. [Gaia@AIP](https://gaia.aip.de/cms/data/gdr4/) is a documented mirror; verify product parity and file availability before using it as a fallback. DR4 covers 2014–January 2020, not the full mission through 2025.

| Product | Science payoff | Initial access / test |
| --- | --- | --- |
| Gaia DR4 `SpuriousSignal`, `all_source_flags`, variable and astrophysical classifications | Systematics rejection and novelty checks for the full Gaia run | P0/P1: inspect schema and join a small candidate subset; benchmark throughput and vetting loss. No blanket rejection solely by class. |
| Mean/epoch Gaia XP and RVS spectra | Rare stellar spectra, emission/absorption anomalies, colour changes during dips, spectroscopic binaries | P1: select by source flags and fetch via bulk/DataLink. [Epoch XP schema](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_xp_epoch_spectrum.html). Use coefficient covariance or documented spectral errors; mean and epoch products are not independent data. |
| Gaia NSS, epoch RV, astrometry and scan geometry | Dormant compact companions, acceleration, astrometric microlensing, blending/scan-angle checks | P1: known binaries and rare-event controls. Keep orbit covariance, photocentre-vs-barycentre ambiguity, scan-angle and sampling; do not infer dark mass from RUWE alone. |
| Gaia crowded-field images, source environment and epoch image products | Investigate raw CCD false dips, blends and circumstellar structure, evaluate densely sampled fields | P2: event-driven inspection; products have specific availability and quality masks, not a general Gaia image archive. |
| [DESI DR1](https://data.desi.lbl.gov/doc/releases/dr1/), [SPARCL and access options](https://data.desi.lbl.gov/doc/access/) | Optical spectra for more than 18 million unique targets; lines, redshift, RV, stellar/AGN discrimination | P1/P2: crossmatch 100 Gaia XP or IR anomalies and matched controls; fetch individual spectra with inverse variance, mask, resolution and target-selection metadata. Not an unbiased stellar sample. |
| SDSS, LAMOST and other public spectra through [SPARCL](https://sparcl.datalab.noirlab.edu/) or native release archives | Independent optical spectrum and sometimes repeat visits; peculiar-star, compact-binary and AGN vetting | P2: verify supported survey/release combinations and access at native archives; do not assume that SPARCL hosts every LAMOST release. |

Do not bulk mirror every Gaia DR4 table. The current survey streams several TB; add candidate-targeted retrieval and per-section joins only after measuring the new columns' cost. Preserve release-qualified identifiers, solution IDs, covariance and original flags. Independent spectra are more valuable for confirmation than just a different transformation of the same Gaia observations.

### 3.4 Deep optical archives, movers and disappearance searches

| Dataset / access | Useful products | Candidate science / constraints | Priority |
| --- | --- | --- | --- |
| [NOIRLab Source Catalog DR2](https://datalab.noirlab.edu/data/nsc), [release paper](https://doi.org/10.3847/1538-3881/abd6e1) | ~3.9 billion objects / 68 billion individual measurements over ~35,000 square degrees, typical depth around 23 mag, heterogeneous public imaging | Search transient/unmatched detections, unusual optical variables, movers, rare high-proper-motion objects. Source associations may fragment movers or merge blends. Access tables in bounded spatial/time partitions. | P1 |
| [CADC Solar System Object Image Search](https://cadc.hia.nrc.ca/en/ssois/documentation.html) | Multi-observatory archival image footprints and known-object ephemeris search, including CFHT, Subaru, DECam, Pan-STARRS, HST and other instruments | Independent precovery and orbit refinement. For new tracks supply permissible ephemeris/measurement inputs only; short-arc orbit uncertainty can be very large, especially decades earlier. An image footprint hit is not an object detection. | P1 |
| [Pan-STARRS DR2 detection tables](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812394/PS1%2BDatabase%2Bobject%2Band%2Bdetection%2Btables) | Individual optical detections, stacked sources and image metadata | Historical baseline, counterpart checks, long-term disappearance, movers and high-proper-motion stars. Irregular cadence and depth; static stack absence is not evidence. | P2 |
| [Subaru HSC PDR3](https://hsc-release.mtk.nao.ac.jp/doc/index.php/available-data__pdr3/), [access](https://hsc-release.mtk.nao.ac.jp/doc/index.php/data-access__pdr3/) | Deep multi-band images, catalogues, per-visit products where released | Deep independent image checks for faint Roman movers, high-resolution galaxy/star association and faint disappearances; field-limited, archive registration/product restrictions. | P2 |
| [Euclid releases](https://www.cosmos.esa.int/web/euclid/timeline): [Q1](https://irsa.ipac.caltech.edu/data/Euclid/docs/overview_q1.html), Q2 (24 June 2026), [DR1-Foundation](https://arxiv.org/abs/2611.16510) (12 November 2026); [data products](https://irsa.ipac.caltech.edu/euclid-archive-documentation/data-products/) | Q1 ~35 TB; DR1-Foundation about 2,000 square degrees, 1.7 PB and over 120,000 calibrated frames, with spectra and catalogues; VIS/NISP calibrated exposures and deep-field coverage at nominal wide depth | High-resolution optical/NIR counterparts, independent mover observations and infrared-excess contamination rejection. Not a continuous high-cadence time series; field/date overlap must be established. Full DR1 is planned for June 2027. | P2 |
| Digitized Sky Survey (DSS) and historical photographic plate archives; [MAST DSS](https://archive.stsci.edu/dss/) | Decades-long optical baseline | Disappearances, brightening and proper-motion work. Plate artifacts, passband differences and heterogeneous limits require image-level verification. | P2/P3 |

NSC is an especially strong match for existing engineering. The project already demonstrated a large reduction in Roman L2 source-list rows before orbit linking; apply a comparable catalogue-first approach to NSC measurement/exposure tables where suitable. **Do not download 68 billion measurements for the first test.** Choose a repeated field/ecliptic strip and retrieve a bounded time and sky interval, then obtain calibrated parent images only for candidate tracks. Check whether the public products retain unmatched detections required for blind mover work. For very faint Roman candidates, older ground-based images may be too shallow even when the footprint overlaps.

Precovery pilot: choose known Roman movers and a few strong unlisted tracks from the findings inventory. Freeze an orbit posterior using only discovery data, generate uncertainty regions at independent archival epochs, and query SSOIS or native image services. Blind-test on known objects and off-track controls first. Record both predicted position and expected apparent brightness (with uncertainty). A meaningful null requires useful image depth and positional coverage; mere lack of a catalogue match cannot rule out an orbit.

### 3.5 Microlensing: prioritize simultaneous coverage over archive size

The current [two-telescope study](two-telescopes.md) demonstrates the central problem: Gaia rarely sampled the short ground-based events, and independent observer displacement can make a very short event visible at one observatory only. Larger archival catalogues alone do not solve this.

- **K2 Campaign 9:** the [ExoFOP contributed archive](https://exoplanet.ipac.caltech.edu/docs/exofop_k2c9.html) is documented as a 570 MB package of event data, models and images from the Earth–K2 campaign. Use known joint events to validate `correlate lenses` on *real* parallax measurements. Access corresponding superstamp or published photometry if needed. Do not restrict the initial benchmark to FFPs; long-duration known events are valuable for geometry and time-system checks.
- **Spitzer microlensing:** [NASA Exoplanet Archive microlensing resources](https://exoplanet.ipac.caltech.edu/docs/microlensing.html) and [IRSA Spitzer data](https://irsa.ipac.caltech.edu/Missions/spitzer.html). Select documented events with ground curves and spacecraft ephemerides. The large Earth–spacecraft baseline suits certain stellar/planetary events, not necessarily short low-mass FFPs.
- **MOA, OGLE, KMTNet:** already used in subsets. Obtain published expanded event/photometry resources and permission where applicable rather than claiming a new blind search over data not provided. For Roman coordinated observations, start from the actual ground observing footprint, cadence and seasonal overlap. Roman and ground observer positions must be evaluated at exposure epochs.
- **UKIRT microlensing survey, 2015–2019:** 100.5 million near-infrared bulge light curves (263 GB) in the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/docs/UKIRTMission.html). They overlap Gaia DR4's dates. Not used yet.
- **VIRAC2/VVV and ROME/REA:** long baselines help constrain blending, variable contaminants and recurring activity. Their historical observations are not simultaneous with the future Roman bulge seasons.
- **Euclid/Roman:** investigate any real overlapping public pointings rather than assuming coordinated observations or a specific baseline. Establish coverage and ephemerides before estimating parallax yield.

P1 benchmark: 10–20 well-sampled published joint events spanning lens timescales, with independent observers and source measurements; report parameter agreement, model degeneracies, blending and time conversion. The goal is to validate the geometry/likelihood against real data before relying on short-event mass estimates. A null on simultaneous observations is only useful if expected sensitivity and effective observing time are known.

### 3.6 Multiwavelength context and specialized technosignature archives

| Dataset / access | Application | Priority |
| --- | --- | --- |
| [eROSITA public archive](https://heasarc.gsfc.nasa.gov/docs/srg/erosita/archive/), XMM/Chandra public source catalogues through their archives | X-ray counterpart and accretion/active-star/AGN tests; event lists for selected sources. Use survey-specific footprint, exposure and selection; public eROSITA data are not uniform full-mission full-sky data. | P2 |
| [VLASS](https://science.nrao.edu/vlass) | GHz continuum imaging and multi-epoch radio context for AGNs, dusty-background contaminants and radio transients. Broad continuum is not a narrowband SETI search. See the [radio archive study](radio-telescope-opportunities.md#2-what-data-exist) for VLASS, VAST (nearby-star variability), EMU and MIGHTEE, with bounded R0/R1 pilots. | P2 |
| GALEX UV catalogue and archived imaging via [MAST](https://archive.stsci.edu/) | Hot companions, white dwarfs, activity and AGN context; footprint and saturation/limiting depth matter. | P2 |
| [Breakthrough Listen open data](https://seti.berkeley.edu/opendata), [release/software guide](https://seti.berkeley.edu/bldr2/) | Public radio dynamic spectra and selected optical observations; actual narrowband technosignature search products. Large files, RFI, cadence and pointing constraints; require a dedicated frequency-time data path. See [R3 in the radio study](radio-telescope-opportunities.md#r3--high-resolution-narrowband-technosignatures-what-is-actually-testable), deferred pending suitable targets. | P3 |
| [Fermi public data](https://fermi.gsfc.nasa.gov/ssc/data/access/) and GCN alerts | GRB, magnetar and high-energy transient coincidence; use alert localizations, not forced precise point matches. | P3 |
| [HST/JWST MAST](https://archive.stsci.edu/) full calibrated images/spectra; current followup reads only some archive products | Higher-resolution counterpart and spectral validation for small shortlists, time-series spectroscopy, independent non-detections. Heterogeneous pointed observations and differing proprietary/public dates. | P2 extension |

These should initially be contextual or targeted follow-up rather than new full-sky processing programmes. For technosignatures, start with optical/IR crossmatches and spectrophotometry, then select genuinely useful targets for radio archival tests. Broadband excess, an unusual spectral shape, or a radio continuum counterpart alone does not establish a technological origin.

## 4. Dataset-to-science matrix

D = potential primary discovery data, V = verification/context/benchmark, — = not a natural first choice. D does not imply unsurveyed territory or discovery probability.

| Dataset family | TNO/movers | Microlensing/FFP | Planet/transit | Rare stellar/AGN events | Tech-compatible anomalies |
| --- | --- | --- | --- | --- | --- |
| Gaia epoch + spectra/astrometry | V | D/V (sparse) | V | D | D/V |
| Roman L2/source lists | D | D (bulge) | D | D | V |
| ZTF/ATLAS/ASAS-SN | D/V (moving products differ) | D/V | V | D | D/V (dimming) |
| TESS/Kepler/K2 | V/D (selected images) | D/V (K2 C9) | D | D | D (dips) |
| VIRAC2/VMC/OGLE/KMTNet/MOA | V | D/V (ground lens surveys) | V | D | V |
| WISE/unTimely/2MASS | D/V | V | V | D | D (thermal excess) |
| SPHEREx/Gaia XP/DESI | V | V | V | D | D/V (spectral/SED) |
| NSC/PS1/HSC/Euclid | D/V | V | — | D/V | V |
| Rubin brokers | D | D/V | V | D | V |
| High-energy, radio, HST/JWST | V | V | V | D/V | D/V (radio narrowband only with suitable data) |

## 5. Proposed work packages, bounded pilots and go/no-go gates

| ID | Dataset package | First result | Owner/dependency | Initial cap |
| --- | --- | --- | --- | --- |
| D0 | OGLE + VMC | Verified Roman LMC candidate crossmatch, period/colour checks, unresolved list | *(Done across all 5 LMC detectors; see [roman-lmc-search.md](roman-lmc-search.md) and [roman-lmc-multi-sca.md](roman-lmc-multi-sca.md))* | All saved candidates + matched controls |
| D1 | ZTF LC + ASAS-SN | Historical validation and detector comparison of Gaia events | ZTF: done, see [ztf.md](ztf.md). ASAS-SN: not started | 10k ZTF curves; 1k bright ASAS-SN |
| D2 | TESS + Kepler | Transit/flare/asymmetric-dip recovery benchmark | FITS adapter, cadence/quality handling | 10k TESS, 2k Kepler |
| D3 | Gaia extra products | XP/NSS/RV/scan-angle candidate features | Source flag/data product mapping | 1k sources first, then expand |
| D4 | VIRAC2 | Roman bulge IR crossmatch, variability and extinction-aware control sample | ESO table access, proper motion | 10k sources in one footprint |
| D5 | WISE + 2MASS + SPHEREx | SED and MIR variability pilot with independent contamination controls | SED and spectral adapters | 10k catalogue targets; 100 spectral targets |
| D6 | NSC + SSOIS | Catalogue-first mover benchmark and precovery | Exposure mapping, orbit posterior | One repeated field, up to 1M measurement rows initially |
| D7 | K2 C9 / Spitzer / ground | Real multi-observer lens validation | Published curves, ephemerides | 10–20 published events |
| D8 | Rubin Prompt Products Database + broker | Replayable filter for selected event classes | Database access test, broker API, alert policy | 10k alerts, or narrower fixed window |
| D9 | Euclid/HSC/high-energy/radio | Independent shortlist checks | Per-target footprint/access | 100 targets; radio only a few observing cadences |

D0 is immediate because the project has existing candidates and an unresolved catalogue comparison. D1/D2/D3/D4/D5 are independent pilots; two or three can proceed without changing the running Gaia configuration. D6 and D7 build directly on existing correlation methods. D8 can use the public database and broker products without requesting Rubin image access. D9 is conditional on evidence from preceding work.

**Pilot acceptance:** choose a fixed sample with known positives, realistic matched negatives and independent holdouts; count acquisition failures, unique sources, usable epochs, matched counterparts and ambiguous matches; measure actual bytes transferred, runtime, memory and manual-review burden; report added recovery or scientific evidence compared with current data at matched false-alert rate. A source should not be promoted to routine use if access is unsustainable, metadata are inadequate, or the marginal benefit is negligible. Exact thresholds need agreement after measuring baseline performance.

## 6. Data access and common evidence requirements

**Reachable from the project's cloud sessions** (one try per link during the review, 29 December 2026): IRSA (ZTF, NEOWISE, SPHEREx, Euclid, Spitzer), ESA's Gaia archive, Gaia@AIP, the NASA Exoplanet Archive, HEASARC, Fermi and OGLE's main site. **Not reachable:** ESO (VIRAC2, VMC), NOIRLab, DESI, archive.stsci.edu (TESS, Kepler), ASAS-SN, ATLAS, CADC, HSC, NRAO and Breakthrough Listen, mostly because that environment's network list leaves them out. This says nothing about the archives themselves; other environments differ.

Use a catalogue-first, progressively deeper workflow:

```text
archive metadata + footprints
  -> bounded catalogue / light-curve query
  -> provenance-preserving normalized tables
  -> existing or experimental detector
  -> candidate-only forced photometry / cutouts / spectra
  -> independent survey validation
  -> novelty + selection-function assessment
```

Suggested integration: prototype Python adapters under `python/` for new archives (Astropy, Astroquery, PyVO, archive SDKs), then add stable Rust readers only where profiling warrants it. Keep `photdata` as common source/measurement/exposure/coverage backbone and `survey` as resumable orchestration; avoid changing the Gaia manifest schema until adapters pass validation. Add separate optional Parquet evidence tables for static SED photometry, spectra, orbital solutions and time-frequency data instead of flattening them into ordinary time series.

Each archive adapter should record:

- Archive, mission/instrument, release, observation and native source IDs; query, retrieval timestamp, product version/checksum, public-access policy and required acknowledgement.
- Native position and epoch/frame, proper motion and covariance, match alternatives, aperture/PSF and crowding context. Propagate proper motion before crossmatching; estimate local chance association. Never silently adopt the nearest neighbour for a confused beam.
- Original observation timestamps, time scale, exposure midpoints and duration, barycentric correction status, observer/observatory ID and ephemeris provenance. TESS/Kepler BJD offsets, ground MJD/HJD, Gaia TCB and Roman observer times must not be mixed without transformation.
- Native photometric system, bandpass, flux/error, flags, masks, saturation, calibration version and quality cuts. Preserve negative difference flux and flux uncertainty. Do not force AB/Vega or difference/absolute flux into one interpretation.
- Coverage footprint and per-epoch sensitivity where known, distinguishing not observed, unusable, nondetection, and detected. Catalogue-only curves often lack nondetections. Record whether upper limits are measured or inferred.
- Independence of observations and processing. ZTF broker and IRSA products, WISE and unTimely, TESS-SPOC and QLP, Roman source lists and images, and Gaia epoch and mean products can share underlying photons.
- Document license, embargo, authentication, quotas, bulk access and redistribution conditions. Do not put credentials, restricted data or large science files into Git.

For scale, prefer server-side spatial/column pruning via TAP/ADQL/SQL, documented bulk data and cloud-hosted public files over millions of cone queries. Reuse a local content-addressed cache and partition manifest; cap concurrency and honour service guidance. Use cloud-near-data compute only after small benchmarks, with explicit budget approval. Do not assume every service supports Parquet HTTP range reads or that public access implies free unlimited bulk compute. The proposed caps above are guardrails; measure bytes/row, epochs/source and actual query times on a small slice before estimating whole-survey cost.

A generic source-position join is insufficient for movers: retain per-epoch sky position, exposure footprint, time and covariance. Spectral measurements require wavelength, response, resolution, covariance and units. Alert packets need immutable event IDs and update/retraction semantics. No silent schema conversion should discard data that the proposed science requires.

## 7. Publication and novelty implications

Promising combinations (hypotheses, not claims of untouched science):

- **Gaia DR4 XP + DESI + SPHEREx:** independent classification of unusual stars using a recent release combination, with controlled completeness; compare against existing Gaia outlier classifications.
- **Roman + VIRAC2 + OGLE/VMC:** long-baseline near-IR/optical stellar characterization and selection effects in crowded fields. Recover known variables before claiming new classes.
- **Gaia + ZTF + ASAS-SN + WISE:** persistent dimming versus dusty or recurrent alternatives; potentially a systematic population study or upper limit rather than individual unexplained signals.
- **Roman + NSC + CADC precovery:** independent long-arc constraints on strong mover candidates where depth permits, or an efficient detection/recovery benchmark.
- **K2/Spitzer + ground + future Roman:** real-data validation of observer-aware lens fitting, followed by calibrated new short-event searches where simultaneity exists.
- **IR excess + SPHEREx + high-resolution images:** reduce the contamination rate in a defined thermal-excess sample; compare to Project Hephaistos and other published work before choosing a novel population.

For all: a newly released catalogue is not itself an original scientific contribution. Freeze the selection, compare published searches, validate instrument effects, keep null findings, and estimate survey completeness/false-alert rates. An independent measurement or a rigorous statistical constraint is more valuable than a large unvetted anomaly list.

## 8. Reviewer decisions

1. *(Done: OGLE-III/IV and VMC DR7 matches are recorded in `findings/`.)* Who records the OGLE and VMC matches in `findings/`, with periods and classes compared?
2. Do we want the first additional wide discovery run to use ZTF, TESS or VIRAC2? Recommendation: ZTF for breadth, TESS for short phenomena, VIRAC2 for Roman synergy.
3. Are there Rubin data rights or cloud computing allocations available? If not, keep to public alerts, the Prompt Products Database and documented archive access.
4. Which pipeline owns spectral and SED data? Recommend sidecars first, shared schemas after the pilot.
5. What transfer and storage cap should each contributor use? No bulk download until measured pilot and approval.
6. Can someone own archive compliance and crossmatch review, including acknowledgements and failed queries?
7. Which newly public data have a demonstrable gap in the literature, rather than merely novelty to this repository?

## Source notes

Direct archive/documentation and release-paper links are embedded at the relevant datasets. Particularly important independently documented scales are VIRAC2 (545 million sources), NSC DR2 (68 billion measurements), Euclid Q1 (approximately 35 TB) and DR1-Foundation (1.7 PB), DESI DR1 (over 18 million targets), SPHEREx DR1 (0.75–5 micron, 102 nominal bands), and the Gaia DR4 DataLink products. These are release descriptions, not measured accessible subset sizes or estimates of candidate yield. Other archive families are included as proposed follow-up sources; specific supported products, quotas, latest release identifiers and actual query availability must be verified in their initial integration pilot.
