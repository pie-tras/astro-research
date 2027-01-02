# Do LIGO's unexplained bursts look like a collapse?

**No.** We compared nine published bursts from 2019 to 2023, which LIGO's own searches found but did not explain as mergers, with our six [reference signals](naked-singularities.md#reference-signals).

* **Seven fit an ordinary event better**: a plain pulse or a merger-like chirp.
* **One fits a collapse shape better** (April 30, 2019), but it is almost certainly a glitch: a nearly identical, louder pulse hit the same detector half a second earlier.
* **One is undecided** (August 30, 2023): our method sees it only weakly and no shape fits it well.

This is no evidence against visible collapses. It says that none of the bursts on record needs one, as far as our guessed shapes go.

## The bursts

Times are UTC. The searches are LIGO's [all-sky burst search of 2019-20](https://arxiv.org/abs/2107.03701), its [search for heavy mergers in the same years](https://arxiv.org/abs/2105.15120), and its [burst search of 2023-24](https://arxiv.org/abs/2507.12374). "Strength" is the signal-to-noise
ratio of our best fit. H, L and V are Hanford, Livingston and Virgo.

| Burst | What its finders say | Best ordinary event | Best collapse shape | Lead of the collapse shape | Weaker detector |
| --- | --- | --- | --- | ---: | --- |
| 2019-04-30 00:49:32 | Looks like a "blip" glitch | Pulse, 30.0 | `scalar`, 31.5 | **+92** | V 6.3 |
| 2019-08-04 08:35:43 | Near a series of blips | Merger-like, 13.3 | `scalar`, 11.3 | -48 | H 2.8, noise does that in 16% |
| 2019-09-24 23:26:54 | Probably scattered light | Merger-like, 13.2 | `slow-hole`, 11.1 | -52 | V 5.0 |
| 2019-09-28 02:11:45 | Looks like a "tomte" glitch | Pulse, 14.0 | `scalar-hole`, 13.3 | -17 | H 4.5 |
| 2019-12-23 01:41:59 | Probably a glitch | Pulse, 11.1 | `scalar-hole`, 10.9 | -6 | H 1.2, noise does that in 74% |
| 2019-12-25 21:57:15 | Probably a tomte | Pulse, 20.9 | `scalar-hole`, 20.4 | -20 | V 8.0 |
| 2020-01-14 02:08:18 | Probably a tomte | Merger-like, 12.2 | `scalar`, 12.1 | -4 | H 4.4 |
| 2020-02-14 22:45:26 | Probably scattered light | Pulse, 27.3 | `even`, 23.9 | -172 | H 1.8, noise does that in 24% |
| 2023-08-30 05:07:03 | Nothing more than expected by chance | Pulse, 6.8 | `even`, 6.8 | -1 | L 2.5, noise does that in 27% |

**Lead** is the squared strength of the best collapse shape minus that of the best ordinary event. For each burst, 200 copies of its best collapse fit were hidden in quiet parts of the same hour. In the seven cases with a clear answer, at most 1% of them gave a lead as low as the burst's.
For 2020-01-14 the margin is small, because its best ordinary event is almost as good: there the copies say more than the lead.

"Merger-like" does not mean a merger. Our list holds many lengths of chirp, and some imitate glitches well.

## April 30, 2019

![Left: three short pulses in Hanford within 0.8 s, almost nothing in Virgo. Right: the burst and the louder pulse before it have the same form](assets/collapse-burst-190430.png)

Alone, the numbers look interesting: `scalar` beats every ordinary event by 92. Four things speak against it:

1. **It has a twin.** Hanford saw two other pulses in the 0.8 s before. The larger one, used as a template, fits the burst almost as well as the best of thousands of shapes (30.0 against 30.7 in Hanford), stretched by only 5%.
2. **The twin is local.** It is twice as strong in Hanford, and Virgo does not see it (2.2, as in pure noise). A wave from the same source would have given Virgo about 13. Hanford's list of glitches includes it.
3. **The collapse shape does not fit either.** What it leaves over is 3.8 sigma more than noise. Real copies of it would lead by 150 to 250, not 92.
4. **Ordinary glitches can do this.** One tomte in Livingston, in the file around the merger GW200224, leads by 101 at the same strength.

Against a glitch speaks only that Virgo saw something at the right moment (6.3, never reached in 200 quiet stretches). The LIGO search puts such a coincidence at once in 12 years, and it searched many kinds of signal. Livingston was not observing.

## August 30, 2023

The published burst is near 930 Hz with a strength of 19. We recover 6.8, mostly in Hanford, and 3.5 sigma stay unexplained after the best fit. Our shapes are single short events, and this burst probably is not one. So the comparison says nothing here. LIGO's search expects one such burst by chance in 1.75 years of data.

## Can the method be trusted?

* **Six known mergers** (GW150914, GW190521, GW191109, GW200129, GW200224, GW231123) all fit an ordinary event better, with leads from -212 to -23.
* **Hidden signals:** of 200 copies of a collapse fit, 0 to 3% came out as low as the merger they were fitted to.
* **Known glitches:** of 772 entries on the [Gravity Spy list](https://doi.org/10.5281/zenodo.5649212) in the same files, 41 (5%) fit a collapse shape better; for tomtes 18 of 66. Another 32 loud blips from seven other Hanford files: 7 fit a collapse shape better, by 30 at most.
  **So a positive lead alone is never evidence.** It takes a second detector, a good fit and no twin nearby.

## Limits

* The six shapes are our guesses, not predictions. A real collapse could look different and be missed here.
* Each detector may have its own phase, which is more generous than a real wave allows. It makes every fit a little too good, ordinary or not.
* Only short signals from 20 to 1,500 Hz are tried, and no mix of two events.
* The list holds bursts that were published by name and whose data are public. GWTC-5.0 (O4b) and GWTC-6.0 (O4c) are now public as compact-binary catalogues, while no named unexplained-burst list for the runs after January 2024 was checked.
* For two bursts, louder glitches within 0.7 s drew the fit away. There, and for 2023-08-30, we set the time or the pitch to the published one.
* **Historical masking and library limits:** the reported runs used `DATA`-only masking before `collapse_bursts.py` added `CAT1`/`CAT2` and hardware-injection masking (`collapse_pilot.py` masks). The library is asymmetric (`4,530` ordinary vs `780` collapse templates), and quiet-stretch selection rejects `max(|v|) >= 5.5` before computing residual standard deviations (`usual.std()`).

## Repeat it

```sh
pip install numpy scipy h5py lalsuite
# Files of 4096 s at 4 kHz from gwosc.org, glitch lists from doi.org/10.5281/zenodo.5649212
python3 python/collapse_bursts.py 190430_004932 1240620590.35 H1=H.hdf5 V1=V.hdf5 --within 0.05 --twin 1240620589.796 --glitches H1_O3a.csv
python3 python/collapse_bursts.py 190804_083543 1248942961.25 H1=H.hdf5 L1=L.hdf5 --within 0.05
python3 python/collapse_bursts.py 190924_232654 1253402833.0 L1=L.hdf5 V1=V.hdf5
python3 python/collapse_bursts.py 190928_021145 1253671923.4 H1=H.hdf5 L1=L.hdf5
python3 python/collapse_bursts.py 191223_014159 1261100537.6 H1=H.hdf5 L1=L.hdf5
python3 python/collapse_bursts.py 191225_215715 1261346253.9 L1=L.hdf5 V1=V.hdf5
python3 python/collapse_bursts.py 200114_020818 1263002916.2 H1=H.hdf5 L1=L.hdf5
python3 python/collapse_bursts.py 200214_224526 1265755544.7 H1=H.hdf5 L1=L.hdf5
python3 python/collapse_bursts.py 230830_050703 1377407241.5 H1=H.hdf5 L1=L.hdf5 --within 0.5 --above 700
python3 python/collapse_glitches.py H1_O3a.csv H1=H-1240596480.hdf5     # start times of the seven files: 1238573056, 1238609920, 1240281088, 1240596480, 1241743360, 1243238400, 1243504640
python3 -m unittest discover -s python -p test_collapse_bursts.py        # no downloads
```

Each burst takes 1 to 4 minutes.
