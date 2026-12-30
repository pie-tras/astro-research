# ZTF light curves

ZTF is a survey telescope in California that has photographed the northern sky since March 2018. Its data release 24 has light curves in three
filters (g, r, i), here up to October 2025. IRSA publishes them as [187,936 Parquet files](https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/), 8.3 TB in all,
one per field, chip, quarter chip and filter. `photdata` turns these files into the [common tables](photometry-format.md), so our searches run on them as on Gaia.

**Why it helps:** Gaia sees a star several dozen times in 5.5 years. ZTF sees it several hundred times in 7.5 years, so it can tell whether a dip that Gaia caught once repeats.

```sh
cargo build --release
alias gaiaphot=target/release/gaiaphot photdata=target/release/photdata changes=target/release/changes

gaiaphot ztf --tiles 600/1/1 --bands g,r --out data/ztf             # field/chip/quarter, 20 to 300 MB per filter
photdata import-ztf data/ztf/*.parquet                              # one section per file, such as f000600-c01-q1-r
photdata check

M=data/store/measurements/ztf_dr24/f000600-c01-q1-r.parquet
gaiaphot lightcurves $M --band r --out data/periods.csv             # periods
gaiaphot events $M --band r --out data/events.csv                   # dips and brightenings
gaiaphot microlens $M --bands r--out data/lens.csv                  # lensing
changes tables --dataset ztf_dr24 --out data/ztf-changes            # changed eclipses, vanished stars, lasting changes
```

To match the stars to Gaia, import Gaia's stars for the same place (`photdata import-gaia`), then `photdata match --dataset ztf_dr24`. The search for changed eclipses needs
this match. `import-ztf --stars list.parquet` saves the light curves of chosen stars only.

## Is it right, and is it fast?

`python/ztf_validate.py` compares the reader with pyarrow and astropy. This is field 600, chip 1, quarter 1, r: 32,781 stars and 4.9 million points.

| Compared | Largest difference |
| --- | --- |
| Star numbers, positions, flags | None |
| Flux and its error | 4e-15 of the value |
| Barycentric time, against astropy | 0.013 s |
| All times in the file | 0.008 s |

| Task | pyarrow and astropy | photdata | |
| --- | --- | --- | --- |
| Read, convert flux and times | 2.22 s | 0.17 s | **13 times faster** |

pyarrow needs 0.08 s of its 2.22 s for reading alone. astropy converts one time per image here, not one per point, which would take it 57 s.

The images are not listed in the files. The reader recovers them from the times of the stars: 1,325 in the file above, as many as its best covered star has points.

## Pilot: 10,000 stars

30 December 2026, in a cloud session. 19 tiles in g and r (38 files, 4.1 GB) took 5 minutes to download. Two tiles gave no stars, one because half its images were cloudy and one because it has too few.
The stars are matched to Gaia: 7,973 random ones, 1,704 that Gaia lists as eclipsing pairs, 305 with Gaia events and 18 of our Gaia candidates. The tiles were chosen because they contain such candidates,
so these are not average numbers for the sky.

| Search | Time, 18,755 light curves, 4 cores | Result |
| --- | --- | --- |
| Dips and brightenings | 1.5 s | 3,280 in r and 1,385 in g. Only 69 stars show one in both filters at once, mostly known eclipsing pairs |
| Periods | 88 s | Of 1,708 Gaia pairs, 997 are found in r, 832 of them at Gaia's period or a simple multiple |
| Lensing | 38 s | 20 single-filter candidates, **none in both filters** |
| Changes | 19 s | **0** lasting changes, **0** vanished stars, 5 changed eclipses in one filter only, so none confirmed |

**Nothing here is new enough to publish.** The useful result is about dips from Gaia.

### Four Gaia dips are ordinary eclipsing pairs

16 of our 258 [Gaia dip candidates](rare-events.md) lie in the pilot tiles. `python/ztf_dips.py` looks for a period in ZTF alone, and then tests whether both of Gaia's dips fall into an eclipse.
For a wrong period that happens to fewer than 1 star in 100.

| Gaia DR4 | Period | Faint nights in ZTF that it explains |
| --- | --- | --- |
| 3354511570054883200 | 6.2485 days | 18 of 19 |
| 3449184645105760000 | 11.845 days, or half that | 24 of 27 |
| 1815826586942050688 | 13.143 days | 10 of 11 |
| 3443678978068838656 | 18.215 days, the least certain | 8 of 9 |

![Light curves of the four stars, folded with their periods. The points of Gaia fall into the eclipses that ZTF sees.](assets/ztf-gaia-dips.png)

Take these four off the list of candidates. Gaia's own table of pairs has two of them, with wrong periods (0.4386 days for 1815826586942050688 and 3.226 days for 3449184645105760000).
A fifth star, 1902478960884785280, dims repeatedly in ZTF, but no period explains both telescopes. The other 11 have too few faint nights in ZTF to tell: a rare or shallow dip can be missed.

```sh
python python/ztf_dips.py dips.csv --store data/store --curves gaia-lightcurves.parquet --plot dips.png
```

### What would we miss?

| Fake event | Found |
| --- | --- |
| Dip of 10% for 20 to 60 days, r = 12 to 17 | 93% in r, 67 to 74% in both filters |
| The same, r = 17 to 18 | 84% in r, 47% in both |
| The same, r = 18 to 19 | 54% in r, 8% in both |
| Eclipses that stop | 832 of 2,119 (39%) |
| Eclipses that halve | 435 of 2,119 (21%) |
| Star that vanishes | 901 of 1,025 (88%) |
| Lasting fade of 0.5 mag | 449 of 1,075 (42%) |

The dip numbers count only dips with at least five red points. **That is 42% of them**: most stars cannot be seen for months each year, and bad weather takes more.

## Traps

* **Require both filters.** They are separate images, so chance errors rarely agree. Bad nights still make many stars in one tile brighten or dim together.
* **The false-event filter does not work here.** `gaiaphot events` rejects or doubts every ZTF event, since the filter tests Gaia's BP and RP. It has not been changed.
* **Periods near one day or a simple fraction of it are mostly false**, because ZTF looks only at night. 81 of 94 random stars with the same period in both filters are of this kind.
* **No point does not mean faint.** ZTF lists detections only. `changes` counts a star as missing only when its neighbours were seen in the same image.
* **Chip edges:** ZTF's pointing moved slightly in 2018 and 2019. Stars within 90 arcsec of the edge are left out of the search for vanished stars. Without this rule, 17 false ones appeared.
* **Colour:** magnitudes are not corrected for the colour of the star. Very red stars scatter less with the correction (0.016 instead of 0.021 mag). The factor is saved as `clrcoeff`.
* **Crowded fields:** ZTF's pixels are 1 arcsec, so it merges stars that Gaia separates. Up to 3% of the matches with Gaia are wrong there.
* **Times:** the files give heliocentric UTC, not barycentric time. The difference is up to 80 s, and the reader converts it.

## How long would all of it take?

Estimated from the pilot, not tried. IRSA sent 14 MB/s over 8 connections, so 8.3 TB takes about 7 days. Computing is not the limit: reading a file takes under a second. Run it on a cloud machine, not over a
home connection, and only g and r. Better first step: the Gaia dip candidates that ZTF can see, about 147 of 258. That needs a few hundred files, some tens of GB.
