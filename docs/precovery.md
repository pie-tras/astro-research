# Movers in older images

Roman sees a distant body for a few days. That fixes its distance, not its orbit. If an image from years ago shows it too, the orbit is settled. Our bodies are too faint for single images of the
ground-based archives, so `python/precovery.py` adds many images along each orbit that is still possible, and `python/decam_relay.py` fetches those images.

It gave RXL0182 an arc of 12.4 years from public DECam images: [follow-up on Skydex](https://skydex.org/roman-xmm-lss-nine-distant#followup-rxl0182-12-year-orbit). And RXL0158 one of 13.3 years: [follow-up on Skydex](https://skydex.org/roman-1400-xmm-lss-tnos#followup-e1-rxl0158-13-year-orbit).

## How to use it

The commands are at the top of `precovery.py`. From positions to a verdict:

| Step | What it does | RXL0182, 4 cores |
| --- | --- | --- |
| `start` | Reads the positions, prints how widely the possible orbits spread in earlier years | seconds |
| `paths` | Writes where the possible orbits were. `decam_relay.py paths.json.gz` in Google Cloud Shell copies every public g, r, i and z image of 30 s or more on them | 2 GB copied |
| `fetch`, `stars` | Gets the images from the bucket; Gaia DR3 and DES DR2 around them | 2 minutes |
| `calibrate` | Makes a map per image: how many sigma a star at each place would have. Places and brightness come from the Gaia stars in the image | 5 minutes for 304 images |
| `search 2025` | Tries every possible orbit on one season, then the same on 40 shifted skies, then on artificial bodies | 1 minute |
| `fit 2025` | Fits one orbit to the positions and those images | half a minute |
| `test 2024` | Freezes the fit, doubles its errors, and scores images it has not seen against 1,000 shifted skies | half a minute |

Then repeat `fit` and `test` with older seasons. For images before the first set, run `paths --frozen` with the fitted orbit; its narrow path needs far fewer images (40 for 2014 to 2018).

`decam_relay.py` is needed because NOIRLab's archive drops connections from our cloud sessions. On a computer that it answers, the images can be fetched there and put in `WORK/img` with the
relay's table beside them.

### When one season is not enough

A body fainter than about r 25, or one with an arc of only two days, can need two seasons at once. RXL0158 (r 25.5, two days) was found this way from 1,175 images:

```
python precovery.py WORK start POSITIONS.csv --object RXL0158 --mag 25.46 --pixel 0.4 --still
python precovery.py WORK joint 2025 2024 --blind --threshold 4 --most 2000 --controls 10 --plants 10   # settings, without the real sky
python precovery.py WORK joint 2025 2024 --threshold 4 --most 2000                                     # the search itself
python precovery.py WORK fit 2025 2024
```

* `joint` scores every path in the first season and follows the good ones into the second. Every finished sky is written down, so a run that is cut off goes on where it stopped. 100 shifted skies took 45 minutes on 4 cores.
* `--pixel 0.4` needs less than half the memory. With more than about 500 images a season the finer maps do not fit in 16 GB.
* `--still` also masks what other nights show at the same place. DES DR2 lacks many faint stars and galaxies. On shifted skies this cut the scores above 4 in one season from 735 to 50 per million, for 2% of the signal.
* `decam_relay.py --keep 0.95` leaves out the shallowest exposures of each year, which together hold 5% of the information. That was a third of the images here.
* Cloud Shell stops when nobody types for a while. Run the same line again; it skips what is there. 40 images took about 6 minutes.

## Which body to try

* `--mag` is the expected r magnitude, about F106 + 0.4 for distant bodies. One DECam season of about 100 exposures found nearly all artificial bodies of r 24.9 and some of 25.2.
* Start with the season closest to Roman's. The spread of the orbits grows from arcminutes after one year to degrees after ten. A search over a wide spread tries more paths, so luck scores higher.
* Look on Skydex first, under `findings/followups/`. RXL0204 already has [an orbit by Devanshi Singh](https://skydex.org/roman-xmm-lss-nine-distant#followup-rxl0204-12-year-orbit).

| Body | State on 31 December 2026 |
| --- | --- |
| RXL0182 | Orbit, posted |
| RXL0204 | Orbit by @devanshi-s04. Our own search missed it: too few of our images covered its path |
| RXL0158 | Orbit, from two seasons searched together: [rule and results](../findings/rxl0158/rule.md) |
| RXL0181, RXL0214 | On the edge for DECam. Subaru's camera would do better |
| RXL0200, RXL0201, RXL0217, RXL0224, RXL0226, RXL0230 | Too faint for DECam |

## What counts as found

1. **Write the rule before looking.** Which images, how many shifted skies may do as well, and what a failure means. `test` allows 1 in 1,000.
2. **A search proves nothing alone.** It picks the best of about two million paths. Shifted skies show how high luck gets; the best real path is blanked in them.
3. **Test on images that played no part.** The fit is frozen first. `test` refuses seasons that the fit has used.
4. **Plant artificial bodies.** If they are not found either, a miss says nothing.
5. **No night counts for more than 3.5 sigma,** so one star left on the path cannot make a detection.
6. **Report failures.** RXL0182 failed its first test.

## How it was checked

* **Orbits.** For four known bodies cut down to a few days, the place that JPL gives for earlier years lay within about 2 sigma of the spread (once 3.2).
* **The whole chain, a second time.** The result on Skydex came from working scripts. This tool started from the eight published positions and gave:

| | Posted | This tool |
| --- | --- | --- |
| Search of 2025: score, best shifted sky of 40 | 9.03, 7.21 | 8.98, 7.01 |
| Test on 2024: score, shifted skies as high | 4.91, 3 of 1,000 | 5.05, 7 of 1,000 |
| Test on 2014 to 2018: score, best shifted sky of 1,000 | 7.94, 5.70 | 7.79, 6.17 |
| Semi-major axis | 89.16 au | 89.16 au |

  These are the same images, so this checks the code and not the finding. On 2024 both miss the limit of 1. The scores move by a few tenths with the random draw of orbits from the fit: too few
  can step over the body, so `test` draws 20,000. The posted test drew 4,000; with that many the tool scores 7.76, and 5.45 for the best shifted sky.
* **Artificial bodies**, at the brightness of RXL0182 and 0.3 magnitudes fainter: the search of 2025 finds 10 and 2 of 10, the test on 2024 passes 20 and 1 of 40, the test on 2014 to 2018 passes 33 and 12 of 40.
  So the miss in 2024 was as likely as not.
* `python python/test_precovery.py` tests the orbits, the scores, the artificial bodies and the relay offline; it runs as part of `./scripts/ci.sh` (with `numba` in `python/requirements-ci.txt`).

## Limits

* Two-body motion about the barycentre. The pull of single planets is left out, so the formal errors of the orbit are too small.
* Outside the DES footprint no catalogue masks the stars; `stars` says so.
* `search` takes one season at a time, `joint` two.
* The z band is calibrated with a guess. Gaia's G needs an offset for every band, measured here from 5,519 stars.
* Places come from sums guided by the orbit. Do not send them to the Minor Planet Center as measured positions.

## Traps

* **Roman is not at the Earth.** It is about 0.01 au away, which moves a body at 40 au by 50 arcsec. The table of positions needs the telescope's place.
* **Heliocentric is not barycentric.** For RXL0182 the semi-major axis is 89.85 au from the Sun and 89.16 au from the barycentre. We quote the second.
* Images are shallower in practice than the archive's listings suggest. Trust the artificial bodies, not the exposure times.
* Two searches at once run out of memory on 16 GB.

## Credit

The approach follows others who did this first on Skydex, with bodies from the same field that @lbillings-pixel had found. James Guillochon (@guillochon)
[followed nine of them back 11 to 13 years](https://skydex.org/four-distant-worlds-roman-1400-orbits) by adding DECam images along the allowed paths, with 1,000 shifted skies, artificial bodies and frozen
orbits tested on older images. Wentao Li (@VictorLiwentao) recovered one of those nine in archive images first, and
[tested the orbit of 2025 VG39](https://skydex.org/roman-1400-xmm-lss-tnos#followup-vg39-decam-predictions) on images kept aside. Our code is our own; the rules are modelled on theirs. Devanshi Singh (@devanshi-s04) first narrowed the orbit of RXL0204 with public Rubin alerts, a step
worth copying for bodies brighter than about 24. The orbit parameters are those of Bernstein and Khushalani (2000, AJ 120, 3323). The images are from the Dark Energy Camera, by way of NOIRLab's archive.
