# Filtering false one-time events

`gaiaphot events` reports about 2,200 events per million Gaia measurements, nearly all false. The filter
(`gaiaphot::vet`) judges each one and gives it a status and reasons. It deletes nothing.

| `vet_status` | Meaning | Share of events, 10 test files |
| --- | --- | --- |
| `pass` | BP or RP, measured by other detectors, changed as well | 0.4% |
| `unconfirmed` | Nothing speaks against it, but BP and RP are missing or too noisy, mostly in faint stars, or it came in an episode, or it may come from a bright star | 10.8% |
| `reject` | At least one of the reasons below | 88.7% |

| Reason | Rejects | Meaning |
| --- | --- | --- |
| `busy_star` | yes | More than one other point, and more than 2% of them, is over 5 errors from the median. Often a **real variable star**, just not a one-time event |
| `usual_range` | yes | Less than 5 errors from the star's median over the whole light curve. Includes false neighbours of a deep event |
| `not_in_colour` | yes | BP and RP changed by less than 40% of the change in G, by 3 errors |
| `colour_excess` | yes | RP changed by over 1.5 times G, and BP too or missing: light of a neighbour |
| `shared_moment` | yes | Too many other stars had the same kind of event within 2 or 10 seconds |
| `bright_star` | yes | A star brighter than G = 12.4 was read out in the same detector row within 9 ms. Dips over 10% are not affected |
| `other_window` | yes | The pixels were read out in another way than usual for this star |
| `few_ccds`, `few_points` | yes | Under 5 CCDs in the flux; under 8 other points |
| `no_colour`, `colour_unclear` | no | Why an event is unconfirmed |
| `episode` | no, but it cannot pass | At least twice as many stars as expected had such events within half an hour or a day |
| `maybe_bright_star` | no, but it cannot pass | Looks like a dip caused by a bright star, but none was found in this input |
| `one_visit` | no | Seen in one visit only. See the limits below |

Every reason that applies is listed, so `vet_reasons == "busy_star"` finds events of variable stars that pass everything else.

## Use

`gaiaphot events` adds the two columns by itself. It needs `bp_flux`, `rp_flux`, their errors, `g_n_obs`,
`transit_acq_flags` and `transit_id`, which `gaiaphot epochs` downloads by default. Without BP and RP nothing can pass.

From Rust, call `vet::measure` on the output of `events::find`, then `vet::judge`. Neither reads files.
All thresholds are in `vet::Limits`. `vet::VERSION` rises when results change. Search and filter take about 0.25 s
per Gaia file on 4 cores.

## Bright stars read out at the same moment

A star of G = 8 to 12 disturbs every other star read out in the same detector row within a few milliseconds, wherever it is
across the row and in either field of view. Median change of stars of G = 13 to 16 next to a bright star of G = 8 to 11.5, in 21 files:

| Time between the two | G, every row | BP and RP, row 1 | row 4 | row 5 | row 6 | row 7 |
| --- | --- | --- | --- | --- | --- | --- |
| 0 to 3 ms | -2.2% | 0 | 0 | 0 | 0 | 0 |
| 3 to 8 ms | -2.7% | +5% | 0 | -0.5% | -1.3% | -2% |
| 9 to 15 ms | -0.3% | +5% | 0 | -0.6% | -1.7% | -1.7% |
| 16 to 25 ms | 0 | 0 | 0 | 0 | 0 | 0 |

So a star dims by about 3% once, in G everywhere, and in rows 5 to 7 in BP and RP too, which fooled the colour test. This was more than half
of all passing dips in the first 21% of Gaia. The likely cause is that Gaia shortens the exposure of the whole detector for a moment to
protect it from the bright star. We have not found that written down for these stars.

* In Gaia's per-CCD fluxes, 5,700 of 9,135 such dips have a bright star within 10 ms in the same view, against about 20 of as many ordinary points.
* For 6 `maybe_bright_star` dips we looked into the other field of view, 106.5 degrees away: 4 have a bright star there, where chance gives 0.01.
* Brightenings of faint stars happen as well, within 3 ms, probably light along the bright star's spikes. They were 11% of passing brightenings.

**Two steps.** One input holds one piece of sky, so the bright star is often missing from it. A dip that looks right (rows 5 to 7, G = 13 to 16.2,
2 to 5.5% deep, one visit, and in row 5 weaker in BP and RP) is then `unconfirmed` with the reason `maybe_bright_star`. After a full `survey` run,
`python/bright_stars.py` looks through the bright stars of all sections and says which events to reject and which to let pass.
In a trial on 29 neighbouring sections it found the bright star for 27 of 250 such dips. The other field of view was not part of that trial.

**What it costs,** from 10,033 artificial dips of 2 to 5.5% in stars of G = 13 to 16, on files not used to set this up:

| | Share |
| --- | --- |
| Rejected for `bright_star` alone | 0.3% |
| Unconfirmed instead of passed, for `maybe_bright_star` alone | 6.7%, until the second step |

Few of the dips that `maybe_bright_star` keeps from passing can be true: there are 55 in rows 5 to 7, where rows 1 to 4 have 6 passing dips of that kind.
The passing dips that are left are spread evenly over the seven rows (18, 28, 17, 17, 16, 12, 18).

## Tests

Thresholds were set on 5 files. A second set of 8 files then showed that passing brightenings bunch in time, so the
`episode` test was added, again set on the first 5. The bright-star test was set on those 21 files. The numbers here are from 10 further files
(0.76 million stars, 37.5 million measurements), with nothing changed afterwards. `python/vet_check.py` repeats them.

**What remains:** 11.2 passing events per million measurements, against 2,660 before the filter. Without the bright-star test it would be 17.3.
Passing dips fell from 293 to 126, passing brightenings from 356 to 292.

**By chance:** with BP and RP taken from a random other visit of the same star, 2.7 per million still pass. So about one
passing event in four is a coincidence. This is a lower limit on false events, since it misses faults that affect all bands together.

**Artificial events** put into the real light curves. Found by the search, and of those: pass / unconfirmed / rejected, in %.

| Event | G 10 to 16 | G 16 to 18 | G 18 to 19 | G 19 to 20.8 |
| --- | --- | --- | --- | --- |
| Dip 3.5%, 7 hours | 88: 59 / 26 / 15 | 50: 11 / 76 / 13 | 6: 0 / 73 / 27 | 0: 0 / 0 / 100 |
| Dip 5%, 7 hours | 90: 65 / 22 / 14 | 74: 20 / 70 / 10 | 24: 0 / 88 / 12 | 1: 0 / 50 / 50 |
| Dip 20%, 7 hours | 97: 82 / 5 / 13 | 96: 66 / 22 / 12 | 95: 29 / 58 / 13 | 51: 1 / 82 / 16 |
| Dip 50%, 7 hours | 98: 81 / 4 / 14 | 98: 82 / 6 / 12 | 98: 69 / 18 / 13 | 91: 19 / 70 / 12 |
| Dip 50%, 30 days | 99: 80 / 10 / 10 | 100: 80 / 7 / 12 | 96: 67 / 23 / 10 | 88: 22 / 66 / 12 |
| Flare 50% | 99: 76 / 8 / 15 | 97: 55 / 23 / 22 | 97: 26 / 58 / 16 | 76: 10 / 77 / 13 |
| Flare 200% | 100: 69 / 11 / 20 | 100: 72 / 15 / 14 | 99: 64 / 20 / 16 | 97: 37 / 47 / 16 |
| Microlensing x2.2, 1 day | 100: 77 / 4 / 19 | 99: 77 / 8 / 15 | 99: 71 / 16 / 13 | 98: 43 / 43 / 15 |
| Microlensing x2.2, 10 days | 100: 80 / 6 / 13 | 99: 78 / 9 / 13 | 98: 68 / 16 / 15 | 96: 40 / 46 / 14 |
| Microlensing x2.2, 40 days | 100: 78 / 4 / 18 | 99: 77 / 6 / 18 | 100: 71 / 17 / 13 | 94: 44 / 41 / 15 |
| Microlensing x5, 10 days | 100: 78 / 5 / 17 | 100: 80 / 7 / 13 | 100: 76 / 10 / 14 | 98: 55 / 26 / 19 |

Each entry rests on up to 400 events, so it is good to 2 or 3 points.

Over all 15,147 found, 14.5% are wrongly rejected, 0.2 points of that by the bright-star test. In the 8 files used before it was 9.8%: it depends on the piece of sky. The artificial events change BP and RP as described, so blended stars, where they
change less, will do worse.

**Events that Gaia published**, in a random sample of its variability tables, measured with version 2 of the filter:

* Microlensing: of 78 found by the search, 50 pass, 18 are unconfirmed and 10 are rejected, 9 of them as `busy_star`.
* Flares: of 83 found, 25 pass, 11 are unconfirmed and 47 are rejected, all as `busy_star`. Flaring stars flare again.
  A flare search should accept that reason. `survey` saves the light curves of stars rejected for it alone.

In the second set, 15% of passing dips are stars that Gaia classes as eclipsing binaries, against 1% of unconfirmed and 3% of rejected ones.

## Limits

* **A pass means that the star's window really got brighter or darker, not why.** Gaia looks in two directions at once, so another star's
  light sometimes falls into the window. In the second set of files this made G drop while BP and RP rose in 199 clean events. Those
  are rejected, but the same light can also raise all three. It lasts one visit: treat a brightening marked `one_visit` with care.
  61% of passing brightenings are.
* **Episodes are only partly removed.** Within a day, passing brightenings of different stars came in 5.1 times more pairs than chance in the second set. With the
  `episode` test it is 1.8 times there and 1.3 times in the third set. They recur every 6 hours, Gaia's rotation, for about a day. That
  fits light from the other viewing direction, but we have not proven it.
* Nothing looks for brightenings shared over weeks, as ground-based surveys can have. In the second set, brightenings of two or more
  visits within 10 or 30 days came in at most 1.2 times more pairs than chance.
* The filter compares stars of one input, so give it a whole Gaia file. With a few stars, `shared_moment` and `episode` do nothing.
* Stars fainter than about G = 19 mostly stay unconfirmed. Do not merge them with `pass`.
* Microlensing and flares are not told apart here.
* Thresholds are for Gaia's `--gap 4000 --side 6`. Other settings are untested.

## Per-CCD dips

The published 4.4 s fluxes contain false dips where cosmic rays raised the background estimate. `python/pixel_check.py`
sums the raw pixels instead and compares each CCD with the median of the star's others in the same transit, after removing the usual
differences between CCDs. A dip is confirmed if the light fell by at least half as much as published.

In AF4 to AF8, on 10 files not used to set this up (1.65 million fluxes, G = 13 to 16):

| Depth | Published dips | Confirmed |
| --- | --- | --- |
| 3 to 5% | 703 | 6 |
| 5 to 10% | 781 | 3 |
| Over 10% | 384 | 0 |

| Artificial dip | Confirmed, G 13 to 14 | G 14 to 15 | G 15 to 16 |
| --- | --- | --- | --- |
| 3% | 93% | 88% | 80% |
| 5% | 96% | 93% | 83% |
| 10% | 100% | 98% | 90% |
| 20% | 100% | 99% | 96% |
| 50% | 100% | 100% | 99% |

* The first pilot also required a steady background. That removed almost nothing more and cost up to 13 more of every 100 artificial 5% dips, so it is gone.
* AF2, AF3 and AF9 are unreliable: 47 of 792 false dips of 5% or more passed there.
* What passes, about 2 per million fluxes, is still over 1,000 times the rate expected from distant asteroids. Gaia alone cannot find them.
* This is a script, not part of `ccd-events`. It downloads about 100 MB of images for each 60,000 transits.
* Brightenings are not covered: a cosmic ray raises the raw light as well.

## Image events

`python/diffphot_residuals.py` looks for stars subtracted slightly off their place, which leave a bright and a dark blob side by side.
In the saved runs it flags 1 of 300 events in the Roman Large Magellanic Cloud field and 1 of 5 in the ZTF field, that one a 3%
change of a bright star. The other 299 Roman events all have under 0.42 of opposite light, against a limit of 0.5. Only the strongest
300 of 658 Roman events were saved, so weaker ones are untested, and how many real events it would lose has not been measured.
