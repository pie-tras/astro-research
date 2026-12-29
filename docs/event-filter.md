# Filtering false one-time events

`gaiaphot events` reports about 2,200 events per million Gaia measurements, nearly all false. The filter
(`gaiaphot::vet`) judges each one and gives it a status and reasons. It deletes nothing.

| `vet_status` | Meaning | Share of events, 8 test files |
| --- | --- | --- |
| `pass` | BP or RP, measured by other detectors, changed as well | 1.0% |
| `unconfirmed` | Nothing speaks against it, but BP and RP are missing or too noisy, mostly faint stars | 8.5% |
| `reject` | At least one of the reasons below | 90.5% |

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
| `one_visit` | no | Seen in one visit only. See the limits below |

Every reason that applies is listed, so `vet_reasons == "busy_star"` finds events of variable stars that pass everything else.

## Use

`gaiaphot events` adds the two columns by itself. It needs `bp_flux`, `rp_flux`, their errors, `g_n_obs` and
`transit_acq_flags`, which `gaiaphot epochs` downloads by default. Without BP and RP nothing can pass.

From Rust, call `vet::measure` on the output of `events::find`, then `vet::judge`. Neither reads files.
All thresholds are in `vet::Limits`. `vet::VERSION` rises when results change. Search and filter take about 0.25 s
per Gaia file on 4 cores.

## Tests

Thresholds were set on 5 files. The numbers here are from 8 other files in other parts of the sky
(1.06 million stars, 29.5 million measurements), with nothing changed afterwards. `python/vet_check.py` repeats them.

**What remains:** 21.8 passing events per million measurements, against 2,217 before.

**By chance:** with BP and RP taken from a random other visit of the same star, 2.5 per million still pass. So about one
passing event in nine is a coincidence. This is a lower limit on false events, since it misses faults that affect all bands together.

**Artificial events** put into the real light curves. Found by the search, and of those: pass / unconfirmed / rejected, in %.

| Event | G 10 to 16 | G 16 to 18 | G 18 to 19 | G 19 to 20.8 |
| --- | --- | --- | --- | --- |
| Dip 5%, 7 hours | 91: 79 / 12 / 9 | 76: 19 / 71 / 10 | 24: 0 / 83 / 17 | 1: 0 / 33 / 67 |
| Dip 20%, 7 hours | 96: 84 / 6 / 9 | 96: 76 / 14 / 10 | 94: 29 / 63 / 8 | 56: 1 / 91 / 8 |
| Dip 50%, 7 hours | 98: 84 / 6 / 10 | 98: 84 / 7 / 9 | 98: 80 / 13 / 7 | 91: 21 / 75 / 4 |
| Dip 50%, 30 days | 98: 87 / 4 / 10 | 98: 87 / 5 / 8 | 97: 83 / 10 / 6 | 91: 25 / 70 / 5 |
| Flare 50% | 98: 79 / 10 / 12 | 97: 67 / 23 / 10 | 96: 36 / 56 / 9 | 82: 9 / 85 / 6 |
| Flare 200% | 99: 81 / 8 / 11 | 100: 78 / 12 / 10 | 99: 74 / 17 / 9 | 99: 43 / 48 / 9 |
| Microlensing x2.2, 1 day | 99: 86 / 4 / 10 | 99: 83 / 8 / 10 | 100: 77 / 16 / 7 | 98: 48 / 46 / 6 |
| Microlensing x2.2, 10 days | 99: 86 / 4 / 11 | 99: 83 / 8 / 9 | 99: 76 / 16 / 7 | 97: 49 / 44 / 6 |
| Microlensing x2.2, 40 days | 99: 86 / 2 / 12 | 99: 83 / 4 / 12 | 99: 81 / 10 / 8 | 98: 54 / 40 / 5 |
| Microlensing x5, 10 days | 100: 85 / 4 / 11 | 100: 86 / 5 / 9 | 100: 83 / 9 / 8 | 100: 67 / 25 / 7 |

Over all 87,765 found, 8.7% are wrongly rejected. The artificial events change BP and RP as described, so blended stars, where they
change less, will do worse.

**Events that Gaia published**, in a random sample of its variability tables:

* Microlensing: of 78 found by the search, 51 pass, 17 are unconfirmed and 10 are rejected, 9 of them as `busy_star`.
* Flares: of 83 found, 25 pass, 11 are unconfirmed and 47 are rejected, all as `busy_star`. Flaring stars flare again.
  A flare search should accept that reason.

Among passing dips, 15% are stars that Gaia classes as eclipsing binaries, against 1% of unconfirmed and 3% of rejected ones.

## Limits

* **A pass means that the star's window really got brighter or darker, not why.** Gaia looks in two directions at once, so another star's
  light sometimes falls into the window. In the test files this made G drop while BP and RP rose in 199 clean events. Those
  are rejected, but the same light can also raise all three. It lasts one visit: treat a brightening marked `one_visit` with care.
  79% of passing brightenings are.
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
