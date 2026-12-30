# Potential findings

**Everything here is a candidate, not a confirmed discovery.** The list holds the 554 candidates our searches have saved, checked on 29–30 December 2026 against
what others had published by then. Most were already listed by someone else.

| File | What it holds |
| --- | --- |
| [ranked.csv](ranked.csv) | All 554, strongest evidence first, with position, both ratings, other people's names for it and the reasons |
| [unlisted.csv](unlisted.csv) | The 47 that no checked list contains and we have not posted: two XMM-LSS movers (RXL0158 and RXL0214) and 45 legacy Roman 1018 LMC variable leads |
| [roman_lmc_wfi01_two_visit.csv](roman_lmc_wfi01_two_visit.csv) | The 84 two-visit periodic variables from the upgraded 350,491-star Roman 1018 WFI01 search, cross-matched against 18 external catalogues/public lists and Roman Program 1006 eight-filter data: **37 truly unlisted** everywhere, **23 pure-F146 three-visit gold** faint eclipsing binaries ([report](../docs/roman-lmc-search.md)) |
| [skydex/](skydex/findings/) | Our posted XMM-LSS mover entry ([roman-xmm-lss-nine-distant.md](skydex/findings/roman-xmm-lss-nine-distant.md), live at [skydex.org/roman-xmm-lss-nine-distant](https://skydex.org/roman-xmm-lss-nine-distant)) and our staged, validator-checked draft for the 23 three-visit faint LMC eclipsing binaries ([roman-lmc-wfi01-faint-eclipsing-binaries.md](skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md)). Changes go to Skydex by pull request, so keep both in sync |
| [visuals/](visuals) | Our own page for each finding, with moving images, maps and how it was found: [the 11 movers](visuals/roman-xmm-lss-unlisted/README.md), [four known objects seen again](visuals/roman-xmm-lss-known/README.md) with their orbits, and [a variable star](visuals/roman-lmc-variable/README.md). Made by [python/visuals](../docs/visuals.md) |
| [rank.py](rank.py), [input/](input) | The rules as code, and the measurements they use. `python3 findings/rank.py` rewrites both lists |

## What came out

| Search | Candidates | Known before | Published by others | In no list before we posted | Unvetted list / not checked |
| --- | --- | --- | --- | --- | --- |
| Distant movers, Roman program 1400 (XMM-LSS) | 232 | 7 | 214 | **11** | 0 |
| Distant movers, Roman program 1083 (ecliptic) | 4 | 0 | 4 | 0 | 0 |
| Asteroids in the same ecliptic images | 13 | 5 | 8 | 0 | 0 |
| Variable stars and brief events, Roman program 1018 (LMC) | 300 | 121 | 129 | **45** | 5 |
| Variables, ZTF field 354 | 5 | 1 | 0 | 0 | 4 |

* **Nine of the 11 XMM-LSS movers are on Skydex as candidates.** They also show in images that the search did not use. RXL0158 has no such image outside
  F213, and for RXL0214 the test settles nothing, so those two are not posted.
* **The 300 legacy LMC variable leads are now checked against 18 external catalogues and public Roman/JWST lists** (strict `<= 0.5"` counterpart match, plus
  period-confirmed `RLMC-161012782054292` = `OGLE-LMC-ECL-48481` at `0.596"`): OGLE-IV/III, ESO VMC DR7, Gaia DR3/DR4, AAVSO VSX, SIMBAD, MACHO, EROS-2, NED,
  JWST NIRCam LMC periodic variables (Wang et al. 2025, `J/ApJS/279/56`), live Skydex, and public Roman LMC variable lists on Zenodo, Hugging Face, and GitHub.
  121 match prior known catalogues (including 13 JWST Wang et al. 2025 variables, `LMC-160930382053599` = `OGLE-LMC-ECL-13722`, and the split pair
  `161380402051326`/`161380282051325` = `OGLE-LMC-ECL-14154`), 129 match prior Roman publications/lists, 5 remain in unvetted Skydex lists only, and 45 remain
  unlisted legacy leads. This table still holds only the 300 legacy events from before `diffphot`'s unbounded-star and slow-variable upgrades; see
  [roman-lmc-search.md](../docs/roman-lmc-search.md) for the full 350,491-star re-run, 18-catalogue audit, and three-visit confirmation with Roman Program 1006.
* **No Gaia or lensing candidates.** The Gaia pilots saved rates, not events, and the full Gaia search has not run.

## Two ratings, kept apart

One score would hide the difference between "surely there" and "nobody has seen it". `real` sorts the list; `status` never raises it.

| `real` | Distant movers | Variable stars |
| --- | --- | --- |
| confirmed | A known object, or found by another telescope where the path leads | Not used: we compared places, not periods |
| strong | Mover grade A, or grade B that others also linked | Known or vetted by others, and coherent here |
| good | Grade B, or a weaker one that others also linked | Coherence 0.8 or more, not from three points or a straight drift |
| fair | Grade C, or a clear source with a short record | Coherence 0.5 or more, or listed by others |
| weak | The rest | The rest |

**What raises a mover:** showing up in images that the search did not use lifts it one step. **What would lower it:** being absent from
clean images that should show it.

* **Mover grades** (set with the [search](../docs/slow-movers.md)). C: 3 or more UTC days and 3 or more days of arc. B: also 8 or more detections, seen in half of the
  images outside F213, stacked signal-to-noise of 5 and chi-squared per degree of freedom under 4. A: also 10 detections, seen in 60%, and F146 26.6 or brighter. D: the rest.
  A short record gives D even when the source is plain to see.
* **"Others linked it" is not independent data.** They used the same images with other software. It rules out our mistakes, not a fault in the images.
* **Coherence** is how well every second brightness predicts the ones between. For 1,500 ordinary stars of the same field it was above 0.5 for 1.7%. Slow
  instrument effects can pass it, so it does not prove that a star varies.
* The 13 asteroids and four ecliptic movers were rated by hand. Those four have one night of data each.

| `status` | Meaning |
| --- | --- |
| known | In a catalogue, or an orbit was published before Roman took the images |
| published | Another person listed it from the same or later images |
| unvetted list | Only in a list whose author did not vet it |
| not checked | The main catalogues could not be reached |
| unlisted | Not in the checked catalogues or public lists (for movers: JPL, MPC orbits/tracklets, and MPChecker for the nine posted; for LMC variables: OGLE-IV/III, ESO VMC DR7, Gaia DR3/DR4, AAVSO VSX, SIMBAD, MACHO, EROS-2, NED, JWST Wang et al. 2025, Skydex, and public Zenodo/Hugging Face/GitHub Roman LMC lists). **Not the same as new** |
| posted by us | Unlisted until we posted it on Skydex on 29 December 2026 |

## Before anything is published

1. Repeat the comparison the same day. Skydex kept gaining entries for this field between 24 and 30 December.
2. Post what is unlisted only, and credit the earlier entries. Matches belong in a follow-up to the original entry, if anywhere.
3. Skydex and the Minor Planet Center are separate. A Skydex entry is a public, permanent time stamp. The center credits the earliest
   observation reported to it, and since 11 December 2026 takes measurements from public archives only from people it has verified. Its rules do not mention outside
   postings, so a Skydex entry alone should not be counted on for credit there.

## Sources of the comparison

The Skydex repository on 30 December 2026 (tables CC BY 4.0). For program 1400: `roman-1400-xmm-lss-tnos` by @lbillings-pixel and its follow-ups by @guillochon and
@VictorLiwentao, `sfjc-roman-xmm-lss-tnos` by @sfjc, `98au-object` by @WoshuaJolk, `roman-1400-j0225409m044643` by @obergnick, and `xmm35b`, `xmm38a` and
`xmm40d` by @OortCloudd. For program 1083: entries by @Belzedar94, @twobitapps and @lbillings-pixel, and R. Pinho's list as quoted in them. For the LMC: OGLE-IV
and OGLE-III variable-star catalogues (eclipsing binaries, RR Lyrae, Cepheids, delta Scuti, LPVs, anomalous/Type II Cepheids, heartbeat stars, CVs), ESO VMC DR7
(`varCat_V3` plus typed RR Lyrae, Cepheid, AGB and QSO tables; Muraveva et al. `J/MNRAS/443/432`), Gaia DR3 (`I/358/vclassre`, `I/358/veb`, `I/357/tbooc`,
`I/355/gaiadr3`), Gaia DR4 TAP (partial box/cone coverage), AAVSO VSX (live API and VizieR `B/vsx/vsx`), SIMBAD (IDIA TAP mirror), MACHO (`II/247/machovar`),
EROS-2 (`J/A+A/536/A60`, `J/A+A/566/A43`), NED (`NEDTAP.objdir`), JWST NIRCam LMC periodic variables (Wang et al. 2025, `J/ApJS/279/56`, ApJS 279, 56), Skydex
(`roman-lmc-short-period-variable-candidates` by @pmcao and colleagues, `roman-lmc-three-visits` by @palvimaki, `roman-lmc-rr-lyrae-eight-filter-pl`,
`roman-lmc-short-brightening-event-search`, `roman-lmc-wfi01-shallow-dips` by @rubind, and individual `roman-lmc-j052*` entries), and public Roman LMC variable
lists on Zenodo (Cao et al. `25146633`/`25148215`; Prashanth BN `25322565`, `25406915`, `25474319`, `25249155`, `25276047`; Nicholas Hernandez `25522371` /
`nichher/roman-lmc-eclipses`; N. M. Kamat `25114896`), Hugging Face (`vishnu597/roman-wfi-lmc-timeseries-variables`), and GitHub (`scope-ml/roman`, checked for
positional overlap only; no rows or labels redistributed). The match per mover is in [input/published_matches.csv](input/published_matches.csv).
