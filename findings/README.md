# Potential findings

**Everything here is a candidate, not a confirmed discovery.** The list holds the 771 candidates our searches have saved, checked on 29–31 December 2026 against
what others had published by then. Most were already listed by someone else.

| File | What it holds |
| --- | --- |
| [ranked.csv](ranked.csv) | All 771, strongest evidence first, with position, both ratings, other people's names for it and the reasons |
| [unlisted.csv](unlisted.csv) | The 106 that no list contains and we have not posted: the mover RXL0214, 83 variable-star/transient candidates in the LMC (82 variable, 1 transient), and 22 localized slow brightening candidates on WFI06 and WFI08 (not shown to be one-time) |
| [roman_lmc_wfi01_two_visit.csv](roman_lmc_wfi01_two_visit.csv) | The 84 variable stars from the search of all 350,491 stars in one detector (Roman program 1018), each seen again on another night: 48 in other people's lists, 25 posted by us in two entries, 11 in no list ([report](../docs/roman-lmc-search.md)) |
| [roman_lmc_wfi13_wfi04_three_visit.csv](roman_lmc_wfi13_wfi04_three_visit.csv) | The 65 unlisted eclipsing binary candidates, checked by eye, from searching all 674,494 stars in WFI13 and WFI04 (Roman programs 1018 and 1006): 42 posted on Skydex, 23 held back ([report](../docs/roman-lmc-multi-sca.md)) |
| [roman_lmc_wfi06_wfi08_brightenings.csv](roman_lmc_wfi06_wfi08_brightenings.csv) | The 22 visually checked unlisted localized slow brightening candidates (not shown to be one-time: 5 quiet during the other visit, 14 Nov 29–30 single-visit, 3 Nov 17 direct-image) plus 3 of 8 `wfi06` Skydex `slow-events.csv` positive controls surviving our full shortlist (`N = 0` high-amplitude short FFP candidates across 15.4M star-hours; [report](../docs/roman-lmc-wfi06-wfi08-brightenings.md)) |
| [roman_lmc_wfi06_wfi08_two_visit_ebs.csv](roman_lmc_wfi06_wfi08_two_visit_ebs.csv) | Bonus harvest of 68 unlisted, deduplicated, jointly-fitted two-visit eclipsing binary candidates (`37` on WFI06, `31` on WFI08; Nov 17 correlation `r17_oos = 0.817–0.986`, with the shape from Nov 29–30 alone but the period chosen using both dates, `F146 = 21.74–24.94` AB, cycle aliases listed; orbital period likely `2×` listed dip period for `57/68` below `4.9 h`; periods replaced by the three-visit table below; [report](../docs/roman-lmc-wfi06-wfi08-brightenings.md)) |
| [roman_lmc_wfi06_wfi08_three_visit.csv](roman_lmc_wfi06_wfi08_three_visit.csv) | The same 68, checked in a third visit (Roman program 1006): 40 hold up and are [posted on Skydex](https://skydex.org/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries), 28 are held back, with the reason ([report](../docs/roman-lmc-wfi06-wfi08-brightenings.md)) |
| [skydex/](skydex/findings) | Our Skydex entries as posted: [nine movers](skydex/findings/roman-xmm-lss-nine-distant.md), 29 December 2026, [live](https://skydex.org/roman-xmm-lss-nine-distant), and [16 variable stars, and 3 known ones](skydex/findings/roman-lmc-nineteen-variable-stars.md), 30 December 2026 UTC, [live](https://skydex.org/roman-lmc-nineteen-variable-stars). And [18 more, seen in three visits](skydex/findings/roman-lmc-wfi01-faint-eclipsing-binaries.md), the same day, [live](https://skydex.org/roman-lmc-wfi01-faint-eclipsing-binaries), and [42 more on WFI13 and WFI04](skydex/findings/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries.md), also the same day, [live](https://skydex.org/roman-lmc-wfi13-wfi04-faint-eclipsing-binaries). Then [40 more on WFI06 and WFI08](skydex/findings/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries.md), 31 December 2026 UTC, [live](https://skydex.org/roman-lmc-wfi06-wfi08-faint-eclipsing-binaries). The orbit of [RXL0182](skydex/findings/followups/roman-xmm-lss-nine-distant/rxl0182-12-year-orbit.md) is a follow-up to the first, 31 December 2026 UTC, [live](https://skydex.org/roman-xmm-lss-nine-distant#followup-rxl0182-12-year-orbit). The orbit of [RXL0158](skydex/findings/followups/roman-1400-xmm-lss-tnos/e1-rxl0158-13-year-orbit.md) is a follow-up to the entry of @lbillings-pixel, 1 January 2027 UTC, [live](https://skydex.org/roman-1400-xmm-lss-tnos#followup-e1-rxl0158-13-year-orbit). Changes go to Skydex by pull request, so change both |
| [visuals/](visuals) | Our own page for each finding, with moving images, maps and how it was found. **[See them live](https://pie-tras.github.io/astro-research/findings/visuals/)**, or read them here: [the 11 movers](visuals/roman-xmm-lss-unlisted/README.md), [four known objects seen again](visuals/roman-xmm-lss-known/README.md) with their orbits, [a variable star](visuals/roman-lmc-variable/README.md), [19 variable stars](visuals/roman-lmc-nineteen/README.md), [18 faint eclipsing binaries](visuals/roman-lmc-eighteen/README.md), [42 on WFI13 and WFI04](visuals/roman-lmc-fortytwo/README.md), and [40 on WFI06 and WFI08](visuals/roman-lmc-forty/README.md). Made by [python/visuals](../docs/visuals.md) |
| [rank.py](rank.py), [input/](input) | The rules as code, and the measurements they use. `python3 findings/rank.py` rewrites both lists, and [match_ogle.py](match_ogle.py) repeats the comparison with OGLE |

## What came out

| Search | Candidates | Known before | Published by others | In no list before we posted | Open: unvetted lists, or not fully checked |
| --- | --- | --- | --- | --- | --- |
| Distant movers, Roman program 1400 (XMM-LSS) | 232 | 7 | 215 | **10** | 0 |
| Distant movers, Roman program 1083 (ecliptic) | 4 | 0 | 4 | 0 | 0 |
| Asteroids in the same ecliptic images | 13 | 5 | 8 | 0 | 0 |
| Variable stars and brief events, Roman program 1018 (LMC) | 300 | 121 | 101 | **38** | 40 |
| Variable stars, all stars of one detector, programs 1018 and 1006 (LMC) | 59 | 13 | 1 | **28** | 17 |
| Eclipsing binary candidates, all stars of WFI13 and WFI04; stars in other lists left out | 65 | 0 | 0 | **65** | 0 |
| Eclipsing binary candidates, all stars of WFI06 and WFI08; stars in other lists left out | 68 | 0 | 0 | **68** | 0 |
| Localized slow brightening candidates, WFI06 and WFI08 (not shown one-time) | 25 | 0 | 3 | **22** | 0 |
| Outburst and variables, ZTF field 354 | 5 | 1 | 0 | 0 | 4 |

* **Nine of the 10 still-unlisted XMM-LSS movers are on Skydex as candidates** (a tenth, RXL0214, has no confirming off-search image and was not posted; an eleventh originally unlisted mover, RXL0158, was independently listed on 31 December as R1400-E1 and therefore now counts in the `215` published column, matching [ranked.csv](ranked.csv)). For all 232 XMM-LSS movers, `distance_err_au` in `ranked.csv` is the `1×` formal short-arc uncertainty (`3×` is recommended empirically from `distance_check.csv`, while solved 12–13 year orbit distances appear in `evidence`).
* **RXL0158 has an orbit too.** Public DECam images show it back to 2013 ([rule and results](rxl0158/rule.md)): 45.6 au on average, between 38.9 and 52.3 au, tilted by 23 degrees.
  @lbillings-pixel found the same body independently and [listed it on Skydex](https://skydex.org/roman-1400-xmm-lss-tnos#followup-edge-of-field) on December 31, 2026 as R1400-E1, without an orbit. So it counts as published, and our orbit is [a follow-up to their entry](https://skydex.org/roman-1400-xmm-lss-tnos#followup-e1-rxl0158-13-year-orbit).
* **Two of those nine (three of the 11 including RXL0158) now have orbits.** We found RXL0182 in public DECam images back to 2014 ([how](../docs/precovery.md)). It circles the barycenter at 89.2 au on average, between 37.9 and 140 au.
  Devanshi Singh (@devanshi-s04) [did the same for RXL0204](https://skydex.org/roman-xmm-lss-nine-distant#followup-rxl0204-12-year-orbit), with public Rubin alerts and DECam images: 115.8 au, between 35.6 and 196 au. Our own search for RXL0204 had found nothing.
* **The variable stars are leads, not finds.** 78 are open: 40 are only in lists that nobody has vetted, and 38 are in no list we know of: 16 rated strong, 12 good, 2 fair and 8 weak. We posted the 16 on Skydex as candidates, with three more that turned out to be known.
  Gaia DR4 marks 7 of the 40 as variable without naming a type. It does so for a third of the stars of their brightness here, so that says little.
  Another list, 4,076 stars by vishnu597 on Hugging Face, has 170 of our 300, and only 3 that no other list had: RLMC-160777322053368, RLMC-161338902053284 and RLMC-161239822050635.
  The list holds only the 300 strongest events, from the version of `diffphot` before its fix for slow variables.
* **JWST knew 13 of the variable stars that OGLE and Gaia do not name.** [Wang et al. (2025)](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/279/56) list 304 periodic stars in part of this field, 25 of them among our 300. We compared with it only after posting, so three stars of our Skydex entry were not new.
* **OGLE already knew 43 more of them.** 42 lie within 0.5 arcsec of a star in OGLE's lists; by chance 0.2 would. The other, RLMC-161012782054292, is 0.6 arcsec away and was matched visually (`other_periods_as_good = 0.125` in `input/ogle_matches.csv`). For 16 the period is short enough to test
  in our 21 hours of images, and 15 follow OGLE's period. The other 26 match in position only. Four pairs in `ranked.csv` lie within 0.25 arcsec and are likely duplicate/blended detections: `RLMC-161098982044117`/`161098922044118` (`0.052"`), `RLMC-161380282051325`/`161380402051326` (`0.103"`, OGLE-LMC-ECL-14154), `RLMC-161107602054293`/`161107742054290` (`0.124"`), and `Roman J052131.51-692917.1`/`J052131.54-692917.2` (`0.219"`).
* **We compared the 300 with 18 catalogs and public lists.** They are named below. The Hubble Catalog of Variables (Bonanos et al. 2019, `J/A+A/630/A92`) was added later: it has 21 of the 300, all of them already known or published. The comparison, a new search of 350,491 stars and a check in three visits
  are in [roman-lmc-search.md](../docs/roman-lmc-search.md). That new search found 84 variables. 25 of them are also among the 300 (their multi-visit notes are appended to those rows in `ranked.csv`), and the other 59 have their own line in the table above.
* **18 of those 59 are on Skydex too.** Each repeats on 17 November and on 9 and 10 November 2026, the second time on other detectors. The 10 others in no list repeat on 17 November, but did not pass the stricter test on the third visit.
* **40 of the 68 on WFI06 and WFI08 are on Skydex.** Each repeats in all three visits. The other 28 are held back, most because the third visit saw no dip or did not settle the period, or because a bright star is close. In two of them the light change comes from a neighbor star.
* **42 of the 65 on WFI13 and WFI04 are on Skydex.** The other 23 are held back: the match with one visit is weaker, the period is less certain, the change is less well centered on the star, or a listed star is close. One of them, Roman J052220.68-692258.3, fails to repeat in the third visit (`r09 = 0.22`, `Δχ² = -8.2`) and is rated `weak`.
* **Most of the open leads do vary.** We measured all 300 again in 130 images of the same night that the search did not use ([repeat_lmc.py](repeat_lmc.py)).
  Of the 25 best leads that were in no list before we read the one on Hugging Face, 23 change in the same way there, and by the same amount. None of the 25 turned out to be an artifact: in the images each change is a point, centered on the star.
  RLMC-161216822050645 has few good images, so `input/lmc_repeat.csv` leaves `repeat_corr` and `period_hours` blank (11 unused images); separate inspection suggested a period of 3.6 hours. RLMC-160766302047095 sits beside a saturated star and could not be measured again.
  RLMC-160777322053368 is 0.53 arcsec from a known RR Lyrae star, with weak folded signal (`fold_explains = 0.31`, vs `0.97` on the actual star `RLMC-160776442053376`).
* **12 of the 13 weak leads in the 300-lead set do not repeat in unused images** and are probably artifacts (the 13th, `RLMC-160736762052033`, had too few good points to test). They stay in the list, rated weak. RLMC-161282302054041 was weak as well, but repeats, and looks like two stars that eclipse each other every 11.5 hours.
* **VMC, the infrared survey of this field, settles nothing.** None of the open leads is within 0.5 arcsec of one of its variable stars, but it has only 7 of the 121 known ones:
  most of these stars are too faint or too crowded for it. The lists of others who searched the same Roman images say more. They hold 32 of the 85 leads that OGLE left in no list.
* **No Gaia or lensing candidates yet.** The Gaia pilots saved rates, not events, and the full Gaia DR4 run on GCP is still in progress.

## Two ratings, kept apart

One score would hide the difference between "surely there" and "nobody has seen it". `real` sorts the list; `status` never raises it.

| `real` | Distant movers | Variable stars and slow brightenings |
| --- | --- | --- |
| confirmed | A known object, or found by another telescope where the path leads | Not used: for most stars we compared places, not periods |
| strong | Mover grade A, or grade B that others also linked | Known, or vetted by others and coherent here, or good and repeats in unused images. From the search of all stars: seen in all three visits and past the stricter test, or in a catalog or vetted list |
| good | Grade B, or a weaker one that others also linked | Coherence 0.8 or more, not from three points or a straight drift. From the search of all stars: seen in two visits, or in three on WFI13/WFI04 and held back (still repeating); WFI06/WFI08 and WFI01 non-gold rows are unchanged |
| fair | Grade C, or a clear source with a short record | Coherence 0.5 or more, or listed by others, or the change comes from a close neighbor, or a localized slow brightening not shown to be one-time |
| weak | The rest | The rest, including WFI13/WFI04 3-visit held-back stars that fail to repeat (`r09 < 0.3` or `Δχ²_09 < 0`); WFI06/WFI08 and WFI01 non-gold rows are unchanged |

**What raises a mover:** showing up in images that the search did not use lifts it one step. **What would lower it:** being absent from
clean images that should show it.

**The same holds for a variable star:** a correlation of 0.8 or more between its brightness in the unused images and in ours lifts it one step, and under 0.3 makes it weak.
Of 5,233 ordinary stars, 0.5% reach 0.8, and some of those may really vary. The unused images are from the same night and detector, so an instrument effect
that lasts for hours could repeat too. Periods in `evidence` come from 21 hours of images and a search up to 12 hours, and can be off by a factor of two.

* **Mover grades** (set with the [search](../docs/slow-movers.md)). C: 3 or more UTC days and 3 or more days of arc. B: also 8 or more detections, seen in half of the
  images outside F213, stacked signal-to-noise of 5 and chi-squared per degree of freedom under 4. A: also 10 detections, seen in 60%, and F146 26.6 or brighter. D: the rest.
  A short record gives D even when the source is plain to see.
* **"Others linked it" is not independent data.** They used the same images with other software. It rules out our mistakes, not a fault in the images.
* **Coherence** is how well every second brightness predicts the ones between. For 1,500 ordinary stars of the same field it was above 0.5 for 1.7%. Slow
  instrument effects can pass it, so it does not prove that a star varies.
* The 13 asteroids and four ecliptic movers were rated by hand. Those four have one night of data each.

| `status` | Meaning |
| --- | --- |
| known | In a catalog, or an orbit was published before Roman took the images |
| published | Another person listed it from the same or later images |
| unvetted list | Only in a list that was not vetted, or that rejected it |
| not checked | In no list we could read, but one that matters could not be reached: Gaia for the ZTF stars |
| unlisted | Not in Skydex, JPL's distant orbits, or the Minor Planet Center's orbits and isolated tracklets (nine also passed MPChecker, which covers all asteroids). For the LMC stars: in none of the lists named below. **Not the same as new** |
| posted by us | Unlisted until we posted it on Skydex, on 29 December (movers) or 30–31 December 2026 UTC (LMC stars) |

## Before anything is published

1. Repeat the comparison the same day. Skydex kept gaining entries for this field between 24 and 30 December.
2. Post what is unlisted only, and credit the earlier entries. Matches belong in a follow-up to the original entry, if anywhere.
3. Skydex and the Minor Planet Center are separate. A Skydex entry is a public, permanent time stamp. The center credits the earliest
   observation reported to it, and since 11 December 2026 takes measurements from public archives only from people it has verified. Its rules do not mention outside
   postings, so a Skydex entry alone should not be counted on for credit there.

## Sources of the comparison

The Skydex repository on 30–31 December 2026 (with RXL0158 follow-up 1 January 2027 UTC; tables CC BY 4.0). For program 1400: `roman-1400-xmm-lss-tnos` by @lbillings-pixel and its follow-ups by @guillochon and
@VictorLiwentao, `sfjc-roman-xmm-lss-tnos` by @sfjc, `98au-object` by @WoshuaJolk, `roman-1400-j0225409m044643` by @obergnick, and `xmm35b`, `xmm38a` and
`xmm40d` by @OortCloudd. For program 1083: entries by @Belzedar94, @twobitapps and @lbillings-pixel, and R. Pinho's list as quoted in them. For the LMC: mainly
`roman-lmc-short-period-variable-candidates` by @pmcao and colleagues, Gaia DR4 (its variability flag, within 0.1 arcsec), and the variable star lists of [OGLE-IV](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/) and
OGLE-III (Soszynski and colleagues), compared by [match_ogle.py](match_ogle.py) with the result in [input/ogle_matches.csv](input/ogle_matches.csv).
Also for the LMC: the JWST periodic variables of Wang and colleagues (2025, ApJS 279, 56), within 0.3 arcsec; the follow-up `independent-lists-compared` by @praz88 and the newest versions of its star lists on [Zenodo](https://doi.org/10.5281/zenodo.25661008),
the eclipsing candidates of [N. Hernandez](https://doi.org/10.5281/zenodo.25522371), the labels of [scope-ml](https://github.com/scope-ml/roman) (Agrawal and colleagues, in preparation; preliminary, given by an AI from plots),
[vishnu597's candidates](https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables) from the same images (rough classes, not vetted one by one),
and the variable star tables of VMC data release 7 in the ESO archive. These were matched within 0.3 arcsec, VMC within 0.5.
More catalogs for the LMC, matched within 0.5 arcsec: ESO VMC DR7 (`varCat_V3` plus typed RR Lyrae, Cepheid, AGB and QSO tables; Muraveva et al. `J/MNRAS/443/432`), Gaia DR3 (`I/358/vclassre`,
`I/358/veb`, `I/357/tbooc`, `I/355/gaiadr3`), AAVSO VSX (live API and VizieR `B/vsx/vsx`), SIMBAD (IDIA TAP mirror), MACHO (`II/247/machovar`), EROS-2 (`J/A+A/536/A60`, `J/A+A/566/A43`) and NED (`NEDTAP.objdir`).
More public lists: on Skydex `roman-lmc-three-visits` by @palvimaki, `roman-lmc-rr-lyrae-eight-filter-pl`, `roman-lmc-short-brightening-event-search`, `roman-lmc-wfi01-shallow-dips` by @rubind and the
individual `roman-lmc-j052*` entries; on Zenodo Cao et al. (`25146633`, `25148215`), Prashanth BN (`25322565`, `25406915`, `25474319`, `25249155`, `25276047`) and N. M. Kamat (`25114896`); on GitHub `nichher/roman-lmc-eclipses`.

The match per mover is in [input/published_matches.csv](input/published_matches.csv).
