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
gaiaphot microlens $M --bands r --out data/lens.csv                  # lensing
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
| Periods | 88 s | Of 1,708 Gaia pairs (note: line 49 lists 1,704; difference not reconciled from local artifacts), 997 are found in r, 832 of them at Gaia's period or a simple multiple |
| Lensing | 38 s | 20 single-filter candidates, **none in both filters** |
| Changes | 19 s | **0** lasting changes, **0** vanished stars, 5 changed eclipses in one filter only, so none confirmed |

**Nothing here is new enough to publish.** The most useful result is about [dips from Gaia](#do-the-gaia-dips-repeat).

*(A separate image-subtraction check on ZTF field 354 — listed in [findings/ranked.csv](../findings/ranked.csv) — recovered the known TDE outburst `AT2019qiz` [`ZTF-1`] plus four low-significance variable candidates [`ZTF-2`–`ZTF-5`] that remain `not checked` because Gaia and IRSA did not answer.)*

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

## Do the Gaia dips repeat?

We have 258 stars that Gaia saw dim once ([how they were found](rare-events.md)). On 30 December 2026 all that ZTF can see were checked: 159 lie north of -31 degrees with a catalogue entry, and 129 of these have a ZTF light curve.

| Result | Stars |
| --- | --- |
| Ordinary eclipsing pair | **22** |
| Dims again, period not settled | 9 |
| Fades irregularly | 5 |
| Steady since, so still a one-time dip | **2**, one of them with little data |
| Cannot tell | 121: 70 are too faint or crowded for so shallow a dip, 51 have too few nights |

**The best one-time dip belongs to a star that is already known.** Gaia DR4 2162674848567999872 (G = 13.1) lost 12% of its light for 112 to 198 days in late 2016, and has been steady to about 1% in 7.5 years of ZTF.
Hα surveys listed it as an emission-line star in 1973 (UHA 104) and 1997 (HBHA 4204-25). [Vioque et al. 2020](https://doi.org/10.1051/0004-6361/202037731) list it as a young or Be star, and ASAS-SN as a slow variable. We found no report of the 2016 dip itself.

The dip most likely comes from material around the star, not from something passing in front of it:

* Gaia DR4 gives 21,000 K and emission lines: Be star 59%, young Herbig star 39%. The star has much hot dust.
* NEOWISE saw it brighten in the infrared from 2014 on, before the dip. It was brightest during the dip, about 8% above its level of 2014 to 2015.
* When the disc of a Be star is seen edge-on, new material can [dim the visible light and brighten the infrared](https://arxiv.org/abs/1310.3962). A spectrum could test this.

![Visible light of the star dips by 12% in late 2016 while its infrared light is at its brightest.](assets/ztf-best-star-infrared.png)

![Three light curves over eleven years: one star dimmed once and stayed steady, one faded almost completely twice, one fades irregularly.](assets/ztf-long-dips.png)

**The eclipsing pairs.** For 14 stars the period comes from ZTF alone, and Gaia's two dips both fall where the folded light curve is faint. Random times would give 0.1 such stars. The other 8 are marked *: their eclipses are clear in the
folded curve, but the automatic test missed them, mostly because a Gaia time falls on the edge of an eclipse.

| Gaia DR4 | Period, days | Gaia DR4 | Period, days |
| --- | --- | --- | --- |
| 4195014615230674560 * | 1.0080 | 2085701539882527232 * | 10.0447 |
| 6874536787265208576 | 1.1958 | 2026576955696513408 | 11.1436 |
| 4085165359142115072 | 1.6403 | 3449184645105760000 | 11.8443, or half |
| 2183804781980284800 | 2.2412 | 1815826586942050688 | 13.1427 |
| 228342627786505728 | 2.5285 | 2064076177686425472 | 13.6606 |
| 2082580133755457280 * | 4.3096 | 4103896093842820864 * | 13.7204 |
| 4090764557761168768 * | 5.9552 | 4295747197696924416 | 15.2829 |
| 3354511570054883200 | 6.2486 | 3443678978068838656 * | 18.2148 |
| 2130402189406571776 * | 7.5152 | 1837102579316165248 | 21.4847 |
| 4104043870707082496 * | 7.787 | 2055169068375387136 | 45.715 |
| 2160867698104296064 | 10.0117 | 234155917561107840 | 56.183 |

Two of them are in other surveys' lists with the same period: OGLE has 5.955224 days for 4090764557761168768, and Kepler 7.515132 days for 2130402189406571776. Gaia DR3 has 2.52801 days for 228342627786505728.
It disagrees on two others: 22.963 days for 4295747197696924416 and 30.76 days for 2085701539882527232.

**Stars that fade irregularly:** 6804398115891931648 lost over 95% of its light in 2016 and again in 2022. 2007422604125045632, 3106745012811882368 and 2018023064470208128 fade slowly every few years. 4109661795381819264 is a known red variable.
2007422604125045632 is a listed young star candidate (Vioque et al. 2020), and 3106745012811882368 a listed Hα source ([Witham et al. 2008](https://arxiv.org/abs/0712.0988)). Neither is in [VSX](https://vsx.aavso.org).

**None is ready to publish.** Before calling a star unlisted, search VizieR for all catalogues at its position, not only lists of variables. When the main site is down, the mirror `vizier.idia.ac.za` works. SIMBAD was offline on 30 and 31 December 2026.

**What this says about the search:** 25 stars are measured well enough by ZTF for a dip half as deep as Gaia's to stand out. Of these, 21 dim again. One of the rest, 535278239346789632, is a
[known pair](rare-events.md) that ZTF hit too rarely. So a one-time dip in Gaia alone is weak evidence: check it in a second survey first.

### Look up single stars

`python/ztf_stars.py` fetches the light curves of chosen stars without downloading whole files. It reads the list of stars in each file and then only the pages with their points: 5.4 GB instead of 127 GB here, in 8 minutes.
On 11 light curves in 6 files it gave exactly the points of the full files.

```sh
python python/ztf_stars.py stars.csv --out data/ztf-stars          # columns source_id, ra, dec
photdata import-ztf --no-images data/ztf-stars/*.parquet           # images cannot be recovered from a few stars
python python/ztf_dips.py dips.csv --store data/store --matches data/ztf-stars/matches.csv --curves gaia-lightcurves.parquet --plot dips.png
```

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
home connection, and only g and r.
For chosen stars, use `python/ztf_stars.py` instead: about 3 seconds and 40 MB per star.
