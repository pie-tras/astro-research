# Changing eclipses, vanished stars and lasting changes

`changes` searches all of Gaia DR4 for three things that the [full run](run-manager.md) does not look for or throws away. It is a separate program with its own
folder: it changes nothing in a run of `survey`, and its results do not depend on one.

```sh
cargo run --release -p changes -- run data/changes --sections 335   # 1% of the sky, about 15 GB
cargo run --release -p changes -- run data/changes                  # the rest
cargo run --release -p changes -- list data/changes --check         # tables, with the reason for each false one
```

Ctrl-C stops it safely, and the same command continues. `--max-mb-per-s` leaves some of the connection free, `--hours` stops after a time, `--threads` leaves some of
the processor free.

| | 1% of the sky | All of Gaia |
| --- | --- | --- |
| Download | 15 GB | 1.5 TB (nothing is kept) |
| Time at 74 MB/s | 3 to 4 minutes | 5 to 6 hours |
| Results on disk | 1.5 MB, plus ~0.2 GB on disk for Gaia's eclipsing-pair table (0.4 GB download) | about 0.4 GB |

The download sets the time: the computation takes 0.1 s per file on 4 cores. Do not run it at the same time as `survey full`, since both need the connection.

## What it looks for

**1. Eclipses that change** (`changed_eclipses.csv`). Gaia's table of 2.4 million eclipsing pairs gives the shape of each light curve. We fit the depth of that shape to the first and the second
half of the mission. A change counts if

* it is larger than the errors, which include 10% for the shape itself, for every shift in time that the points allow (requiring at least 24 good points, depth ≥ 0.05, and significance ≥ 5.5 for *strong* or 4.0 for *weak*). A slightly wrong period looks like a shallower eclipse;
* it also shows without the shape: a point nearer to the middle of the eclipse is brighter than a point of the other half farther out, with `misfit <= 0.3 * (large - small)` (`eclipses.rs`). *Strong* needs two such points and a third less depth, *weak* one and a fifth.

**2. Stars that vanish or appear** (`vanished.csv`). Stars brighter than G = 19 are compared with about 25 neighbours. When over 70% of these are seen, Gaia looked at the place. The star must be
seen in 80% of such passes and in at least 8 visits, and then be missed in at least 10 passes over 200 days or more. Novae and supernovae are marked as `outburst`.

**3. Lasting changes** (`steps.csv`). The star is steady to 0.05 mag, changes by 0.3 mag or more, and does not come back. Brighter than G = 18.5 before or after.

`--check` looks around each candidate of 2 and 3 in Gaia's catalogue, and writes the ordinary reason in the column `explanation`:

| Reason | What happens |
| --- | --- |
| Same star as another entry | Gaia gave the star a second number and changed from one to the other |
| Neighbour | A star up to 1.5 mag fainter (4× fainter) or brighter within 3 arcsec, or >2.0 mag brighter within 5 arcsec (`check.rs:52`). The two are mixed up |
| Number not in the catalogue | The light curve was published, but the number was given up |
| Position still measured | Only the brightness is missing |

## Result for 1% of the sky

335 files, the same as `./survey test`: 27.3 million stars.

| | Tested | Found | After the check |
| --- | --- | --- | --- |
| Changed eclipses | 17,836 of 23,440 pairs | 0 strong, 2 weak | The two weak ones are changes of 0.07 and 0.15 mag at G = 17.6 and 19.7. Not convincing |
| Vanished or appeared | 5.8 million stars | 56, and 3 outbursts | **0** without an ordinary reason |
| Lasting changes | All to G = 18.5 | 17 | **8** |

The 8 lasting changes are real but of known kinds. Four are faint and show no motion or distance, so they are probably quasars. Three brightened by about 0.35 mag within
months and then faded slowly, which hot stars with a disc (Be stars) do; two of them are [already listed](https://skydex.org/hot-stars-redder-when-brighter-gaia-dr4). One faded slowly by 0.3 mag. All three outbursts
are already listed on Skydex as supernovae or other transients. **Nothing here is ready to publish.**

**How good is the test?** Each run makes fake events and counts how many it finds:

| Fake | Found |
| --- | --- |
| Eclipses taken out of the second half | 80% |
| Eclipses of the second half halved | 46% |
| Star removed for the last 20 to 70% of the mission | 89% |

**What it means:** at 95% confidence, fewer than about 400 of the 1.8 million pairs that can be tested in the whole sky stopped eclipsing between the halves. A full run finds them if there are a few.
For vanished stars, fewer than roughly 1.4 in a million did so in 5.5 years among stars without a close neighbour (`3 / (5.8M × 0.89 × 0.41)` after accounting for the 59% crowded-field neighbour exclusion; `~0.6` in a million before that factor).

## Other surveys

`changes tables --dataset ztf_dr24` runs the same three searches on the [common tables](photometry-format.md). Lasting changes are judged on monthly medians, and the column `filters` tells how
many filters show a change. Trust only those in two. Results for ZTF: [ztf.md](ztf.md).

## Limits

* **Crowded fields:** around our candidates 59% of all stars have a neighbour that would explain them away, since most candidates lie towards the centre of the Milky Way. A star that truly vanished there is
  not dropped, but it is marked as explained.
* **The known case is not found.** Gaia DR4 5879312016358491776 changes its eclipses in TESS data. A first version of the test flagged it, but with a small shift in time Gaia's 12 points agree with
  no change. Of 74 such pairs from TESS, 18 can be tested here, and none is flagged: most eclipses are too short for Gaia.
* A pair whose eclipses stopped before Gaia, or that Gaia's table does not list, is not tested.
* Stars that change while they vary all the time are left out of the lasting changes.
* Compare a candidate with ZTF, TESS or images before calling it real, and with [Skydex](https://skydex.org) before calling it new.
