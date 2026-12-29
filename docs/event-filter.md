# Filtering false one-time events

`gaiaphot events` reports about 2,200 events per million Gaia measurements, nearly all false. The filter
(`gaiaphot::vet`) judges each one and gives it a status and reasons. It deletes nothing.

| `vet_status` | Meaning | Share of events, 8 test files |
| --- | --- | --- |
| `pass` | BP or RP, measured by other detectors, changed as well | 0.7% |
| `unconfirmed` | Nothing speaks against it, but BP and RP are missing or too noisy, mostly in faint stars, or it came in an episode | 10.0% |
| `reject` | At least one of the reasons below | 89.3% |

| Reason | Rejects | Meaning |
| --- | --- | --- |
| `busy_star` | yes | More than one other point, and more than 2% of them, is over 5 errors from the median. Often a **real variable star**, just not a one-time event |
| `usual_range` | yes | Less than 5 errors from the star's median over the whole light curve. Includes false neighbours of a deep event |
| `not_in_colour` | yes | BP and RP changed by less than 40% of the change in G, by 3 errors |
| `colour_excess` | yes | RP changed by over 1.5 times G, and BP too or missing: light of a neighbour |
| `shared_moment` | yes | Too many other stars had the same kind of event within 2 or 10 seconds |
| `other_window` | yes | The pixels were read out in another way than usual for this star |
| `few_ccds`, `few_points` | yes | Under 5 CCDs in the flux; under 8 other points |
| `no_colour`, `colour_unclear` | no | Why an event is unconfirmed |
| `episode` | no, but it cannot pass | At least twice as many stars as expected had such events within half an hour or a day |
| `one_visit` | no | Seen in one visit only. See the limits below |

Every reason that applies is listed, so `vet_reasons == "busy_star"` finds events of variable stars that pass everything else.

## Use

`gaiaphot events` adds the two columns by itself. It needs `bp_flux`, `rp_flux`, their errors, `g_n_obs` and
`transit_acq_flags`, which `gaiaphot epochs` downloads by default. Without BP and RP nothing can pass.

From Rust, call `vet::measure` on the output of `events::find`, then `vet::judge`. Neither reads files.
All thresholds are in `vet::Limits`. `vet::VERSION` rises when results change. Search and filter take about 0.25 s
per Gaia file on 4 cores.

## Tests

Thresholds were set on 5 files. A second set of 8 files then showed that passing brightenings bunch in time, so the
`episode` test was added, again set on the first 5. The numbers here are from a third set of 8 files (0.79 million stars, 30.0 million
measurements), with nothing changed afterwards. `python/vet_check.py` repeats them.

**What remains:** 16.2 passing events per million measurements, against 2,259 before. Half are dips.

**By chance:** with BP and RP taken from a random other visit of the same star, 2.5 per million still pass. So about one
passing event in six is a coincidence. This is a lower limit on false events, since it misses faults that affect all bands together.

**Artificial events** put into the real light curves. Found by the search, and of those: pass / unconfirmed / rejected, in %.

| Event | G 10 to 16 | G 16 to 18 | G 18 to 19 | G 19 to 20.8 |
| --- | --- | --- | --- | --- |
| Dip 5%, 7 hours | 90: 74 / 16 / 11 | 73: 19 / 73 / 9 | 23: 0 / 86 / 14 | 1: 0 / 50 / 50 |
| Dip 20%, 7 hours | 95: 83 / 7 / 10 | 97: 71 / 17 / 11 | 93: 29 / 65 / 5 | 55: 1 / 88 / 11 |
| Dip 50%, 7 hours | 99: 78 / 11 / 11 | 98: 85 / 6 / 9 | 98: 79 / 14 / 7 | 92: 20 / 73 / 7 |
| Dip 50%, 30 days | 99: 81 / 8 / 12 | 98: 80 / 9 / 11 | 98: 77 / 15 / 8 | 92: 28 / 66 / 6 |
| Flare 50% | 97: 74 / 14 / 12 | 97: 63 / 27 / 10 | 95: 31 / 57 / 12 | 78: 13 / 81 / 6 |
| Flare 200% | 99: 76 / 11 / 13 | 100: 78 / 11 / 11 | 99: 71 / 18 / 11 | 99: 39 / 52 / 9 |
| Microlensing x2.2, 1 day | 100: 77 / 10 / 13 | 99: 81 / 6 / 13 | 99: 75 / 15 / 10 | 99: 42 / 51 / 7 |
| Microlensing x2.2, 10 days | 100: 77 / 10 / 14 | 100: 81 / 9 / 10 | 99: 69 / 23 / 8 | 97: 43 / 51 / 7 |
| Microlensing x2.2, 40 days | 100: 82 / 3 / 14 | 98: 80 / 6 / 14 | 99: 80 / 12 / 8 | 99: 57 / 38 / 5 |
| Microlensing x5, 10 days | 100: 83 / 6 / 11 | 100: 82 / 9 / 9 | 100: 78 / 14 / 8 | 98: 65 / 27 / 8 |

Each entry rests on up to 320 events, so it is good to 2 or 3 points.

Over all 11,690 found, 9.8% are wrongly rejected. The artificial events change BP and RP as described, so blended stars, where they
change less, will do worse.

**Events that Gaia published**, in a random sample of its variability tables:

* Microlensing: of 78 found by the search, 50 pass, 18 are unconfirmed and 10 are rejected, 9 of them as `busy_star`.
* Flares: of 83 found, 25 pass, 11 are unconfirmed and 47 are rejected, all as `busy_star`. Flaring stars flare again.
  A flare search should accept that reason.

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
