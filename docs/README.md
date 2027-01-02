# Documentation

Benchmark and validation tables stay in the [main README](../README.md), next to the commands that reproduce them. The canonical per-stage status table lives in [architecture.md](architecture.md#what-exists) (last checked **2 January 2027**).

## Overview, usage, and operations

| File | What it answers |
| --- | --- |
| [topology.md](topology.md) | What is in the repository, and how do the crates, modules, and scripts depend on each other? |
| [usage.md](usage.md) | How do I build, run, validate, and read the output of each tool? |
| [run-manager.md](run-manager.md) | How do I search all of Gaia, alone or with others? |
| [gcp-gaia.md](gcp-gaia.md) | How do I run the full 4.7 TB Gaia DR4 search on a Google Cloud Spot VM under AI Ultra credits? |
| [visuals.md](visuals.md) | How do I make the animations, sky maps, orbit-error graphs, and flow charts of a finding? |

## Architecture, plans, audit, and roadmap

| File | What it answers |
| --- | --- |
| [architecture.md](architecture.md) | Where is the design going, what exists today (canonical stage table), and what remains? |
| [plans.md](plans.md) | How large are the full datasets, where do we run them, and what is the near-term schedule? |
| [solstein-foss-plan.md](solstein-foss-plan.md) | Planned FOSS spin-out (`solstein`): naming rationale, `solstein-*` crate layout, license audit, and pre-release checklist |
| [audit.md](audit.md) | Codebase and project audit (2 January 2027 current status, 1 January 2027 full audit, and archived December 2026 baseline) |
| [roadmap/README.md](roadmap/README.md) | 3-phase engineering roadmap overview and hardware strategy |
| [roadmap/phase-1-foundation.md](roadmap/phase-1-foundation.md) | Phase 1: correctness, CI, Python packaging, and workspace cleanup |
| [roadmap/phase-2-roman-scale.md](roadmap/phase-2-roman-scale.md) | Phase 2: Roman-scale streaming `diffphot`, forced ePSF, HATS `photdata`, cloud `survey`, and `eventview` |
| [roadmap/phase-3-science-engines.md](roadmap/phase-3-science-engines.md) | Phase 3: exoplanet transit, FFP/microlensing, TNO shift-and-stack, and multi-band variability engines |

## Data formats

| File | What it answers |
| --- | --- |
| [photometry-format.md](photometry-format.md) | What are the common v2 Parquet tables that every telescope's data is converted into? |
| [photdata-index.md](photdata-index.md) | How does the index let a search skip files, and when is it out of date? |
| [diffphot-format.md](diffphot-format.md) | What files and FITS cutouts does `diffphot` write? |

## Science methods and survey guides

| File | What it answers |
| --- | --- |
| [science.md](science.md) | What are the 4 validation levels, what does each method compute, and where does it stop being valid? |
| [event-filter.md](event-filter.md) | Which one-time events are rejected, why, and how well does vetting work? |
| [microlensing.md](microlensing.md) | How are microlensing events told apart from flares, how does `lens-events` vet them, and what fails? |
| [correlation.md](correlation.md) | How are events of one object linked across exposures and surveys, what works, and what did it find? |
| [changes.md](changes.md) | How do I search all of Gaia for changing eclipses, vanished stars, and lasting changes? |
| [rare-events.md](rare-events.md) | Which rare events can Gaia still show, and who has searched for them already? |
| [two-telescopes.md](two-telescopes.md) | Did Gaia and a ground survey catch the same free-floating planet, and which pairs could? |
| [slow-movers.md](slow-movers.md) | How do we find distant solar-system bodies in Roman's source lists, and which are missed? |
| [precovery.md](precovery.md) | How do we find a Roman mover in years of older DECam images to solve its orbit? |
| [roman-bulge.md](roman-bulge.md) | Are `diffphot` and the lens searches ready for Roman's bulge season, and what is still missing? |
| [bulge-vetting.md](bulge-vetting.md) | How do I compare Roman bulge candidates with known variable stars and moving objects? |
| [detrending.md](detrending.md) | How are slow drifts taken out of a light curve before a transit search? |
| [ztf.md](ztf.md) | How do I search ZTF's DR24 light curves, how far can they be trusted, and what did the pilot find? |
| [followup.md](followup.md) | What did Hubble and JWST measure at a place, and how far can it be trusted? |

## Findings and search reports

| File | What it answers |
| --- | --- |
| [../findings/](../findings/README.md) | Which candidates have we found, how strong is each, and who else has listed it? |
| [roman-lmc-search.md](roman-lmc-search.md) | What did the 350,491-star Roman 1018/1006 `WFI01` LMC search, prior-art audit, and three-visit check find? |
| [roman-lmc-multi-sca.md](roman-lmc-multi-sca.md) | What did the multi-SCA Roman 1018/1006 `WFI13`/`WFI04` search (674,494 stars), 23-source audit, and three-visit check find? |
| [roman-lmc-wfi06-wfi08-brightenings.md](roman-lmc-wfi06-wfi08-brightenings.md) | What did the Roman 1018 `WFI06`/`WFI08` short-brightening search (15.4M star-hours), Nov 17 check, attenuation calibration, and EB harvest find? |

## Research opportunities, bounded gates, and parked tracks

| File | What it answers |
| --- | --- |
| [dataset-opportunities.md](dataset-opportunities.md) | Which other archives are worth using, how do we reach them, and in what order? |
| [discovery-techniques.md](discovery-techniques.md) | Which additional discovery methods are worth testing, in what order, and how will we validate them? |
| [cross-survey-hypotheses.md](cross-survey-hypotheses.md) | Can combined observables predict independent verification targets? Proposals V1–V5 and their outcomes. |
| [v1a-calibration.md](v1a-calibration.md) | **V1a:** Can Gaia DR4 native along-scan astrometry reproduce published VIMF blend offsets without false positives on chromatic pulsators? |
| [cross-survey-gates.md](cross-survey-gates.md) | **V2–V5 (consolidated):** Bounded offline gates for archive cutout selection (V2, parked), TNO shadow rates (V3, held), blind lens trails (V4, stopped), and seeded periods (V5, rejected). |
| [radio-telescope-opportunities.md](radio-telescope-opportunities.md) | Which public radio datasets are useful for our searches, and what bounded pilots were designed? |
| [radio-r0a-r1a-pilots.md](radio-r0a-r1a-pilots.md) | **R0a/R1a:** Live VAST archive proof, catalogue variability parity, and cutout cube reproduction. |
| [radio-r1b-cat-feasibility.md](radio-r1b-cat-feasibility.md) | **R1b-cat (stopped):** Frozen nearby radio-star cohort, optical timing coverage, synthetic GLS validation, and stop decision. |
| [naked-singularities.md](naked-singularities.md) | **Parked:** Could a visible vacuum gravitational collapse be observed, with which data and filters, and what reopens it? |
| [collapse-bursts.md](collapse-bursts.md) | **Parked:** Do nine published unexplained LIGO bursts look like collapse shapes? No. |
| [visible-vacuum-collapse-observation.md](visible-vacuum-collapse-observation.md) | **Parked:** Detailed mathematical reading (Papers I–VI), waveform gate (`NS0a`), indirect-trigger stop (`NSI0a`), and data contract. |
