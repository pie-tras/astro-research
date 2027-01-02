# Documentation

| File | What it answers |
| --- | --- |
| [topology.md](topology.md) | What is in the repository, and how do the parts depend on each other? |
| [usage.md](usage.md) | How do I build it, run it and read the output? |
| [run-manager.md](run-manager.md) | How do I search all of Gaia, alone or with others? |
| [gcp-gaia.md](gcp-gaia.md) | How do I run the full 4.7 TB Gaia DR4 search on a Google Cloud Spot VM under AI Ultra credits? |
| [architecture.md](architecture.md) | Where is the design going, how much of it exists, and what is missing? |
| [photometry-format.md](photometry-format.md) | What are the tables that every telescope's data is turned into? |
| [correlation.md](correlation.md) | How are events of one object linked, what works, and what did it find? |
| [slow-movers.md](slow-movers.md) | How do we find distant solar system bodies in Roman's source lists, and which are missed? |
| [precovery.md](precovery.md) | How do we find such a body in years of older images, and so get its orbit? |
| [visuals.md](visuals.md) | How do I make the animations, sky maps and flow chart of a finding? |
| [ztf.md](ztf.md) | How do I search ZTF's seven years of light curves, how far can they be trusted, and what did the pilot find? |
| [followup.md](followup.md) | What did Hubble and JWST measure at a place, and how far can it be trusted? |
| [dataset-opportunities.md](dataset-opportunities.md) | Which other archives are worth using, how do we reach them, and in what order? |
| [radio-telescope-opportunities.md](radio-telescope-opportunities.md) | Which public radio datasets are useful for our searches, and what small experiments should we test? |
| [radio-r0a-r1a-pilots.md](radio-r0a-r1a-pilots.md) | Live radio archive proof, VAST variability and forced-flux reproduction; remaining access/science gates. |
| [radio-r1b-cat-feasibility.md](radio-r1b-cat-feasibility.md) | Frozen radio-star cohort, direct optical timing coverage, synthetic GLS validation and R1b-cat stop decision. |
| [visible-vacuum-collapse-observation.md](visible-vacuum-collapse-observation.md) | What is still missing before anyone could search for a visible vacuum collapse, and how would a fair search work? |
| [plans.md](plans.md) | How large are the full datasets, what would running them take, and in what order do we build? |
| [science.md](science.md) | What does each method compute, how was it checked, and where does it stop being valid? |
| [discovery-techniques.md](discovery-techniques.md) | Which additional discovery methods are worth testing, in what order, and how will we validate them? |
| [cross-survey-hypotheses.md](cross-survey-hypotheses.md) | Can combined observables predict independent verification targets? Research hypotheses and a bounded synthetic test. |
| [v1a-calibration.md](v1a-calibration.md) | Can Gaia DR4's native along-scan astrometry reproduce published VIMF blend offsets without false positives on chromatic pulsators? |
| [v2-archive-selection.md](v2-archive-selection.md) | When does value-of-information archive cutout selection beat deepest-first under period uncertainty, and why is it parked? |
| [v3-v4-geometry-gates.md](v3-v4-geometry-gates.md) | Why are joint TNO occultation-shadow likelihoods held and blind Gaia astrometric lens-trail searches stopped at Gate 0? |
| [v5-seeded-periods.md](v5-seeded-periods.md) | Why does seeding period searches from >3σ dip pairs lose weak periodic dippers compared with full-grid BLS/FFA? |
| [microlensing.md](microlensing.md) | How are microlensing events told apart from flares, and how often does it go wrong? |
| [roman-bulge.md](roman-bulge.md) | Are the tools ready for Roman's bulge season, and what is missing? |
| [two-telescopes.md](two-telescopes.md) | Did Gaia and a survey on the ground catch the same free-floating planet, and which pairs could? |
| [rare-events.md](rare-events.md) | Which rare events can Gaia still show, and who has searched for them already? |
| [naked-singularities.md](naked-singularities.md) | Could a naked singularity be observed, with which data and filters, and when do we stop? |
| [collapse-bursts.md](collapse-bursts.md) | Do LIGO's unexplained bursts look like such a collapse? No |
| [changes.md](changes.md) | How do I search all of Gaia for changing eclipses, vanished stars and lasting changes? |
| [diffphot-format.md](diffphot-format.md) | What files does `diffphot` write? |
| [event-filter.md](event-filter.md) | Which one-time events are rejected, why, and how well does that work? |
| [roman-lmc-search.md](roman-lmc-search.md) | What did the upgraded 350,491-star Roman 1018/1006 LMC search, 18-catalogue audit, and three-visit check find? |
| [roman-lmc-multi-sca.md](roman-lmc-multi-sca.md) | What did the multi-SCA Roman 1018/1006 search across WFI13 and WFI04 (674,494 stars), 23-source audit, and three-visit check find? |
| [roman-lmc-wfi06-wfi08-brightenings.md](roman-lmc-wfi06-wfi08-brightenings.md) | What did the Roman 1018 WFI06 & WFI08 short-brightening search (15.4M star-hours), Nov 17 direct-image double-check, real-image attenuation calibration, and bonus EB harvest find? |
| [../findings/](../findings/README.md) | Which candidates have we found, how strong is each, and who else has listed it? |
| [audit.md](audit.md) | Codebase and project audit (incl. 1 Jan 2027 full-project audit of code, CI, GCP Spot runner, science scorecard, and Skydex/findings consistency) |
| [roadmap/README.md](roadmap/README.md) | Detailed 3-phase engineering plan (foundation fixes, Roman scale, exoplanet/FFP/TNO science engines) |
| [solstein-foss-plan.md](solstein-foss-plan.md) | Planned FOSS spin-out (`solstein`): naming rationale, `solstein-*` crate layout, license audit, and pre-release checklist |

Benchmark and validation tables stay in the [main README](../README.md), next to the commands that
reproduce them.

Parts of the design are labelled **Exists** (merged), **Partial** or **Planned** (does not exist).

Status was last checked on 1 January 2027. When a pull request merges, update the stage table in
[architecture.md](architecture.md#what-exists).
