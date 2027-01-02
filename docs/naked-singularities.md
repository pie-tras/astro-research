# Could we observe a naked singularity?

Written 1 January 2027, after OpenAI released [Vacuum gravitational collapse I](https://github.com/openai/math/blob/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf)
and five companion papers. We read the introductions and the sections on signals of papers I, II, V and VI, and the introductions and main theorems (`build/main.tex`) of papers III and IV for how incoming waves focus and stabilize the collapse. We did not read the proofs, about 3,500 pages in all.

The physics that is still missing, and the plan for getting it, are in [visible-vacuum-collapse-observation.md](visible-vacuum-collapse-observation.md) (PR 76).

**Short answer.** Not with Gaia, Roman or ZTF. The collapse in the paper is made of gravitational waves only, so there is nothing to photograph, and the papers
predict no flash: light from near the singularity arrives ever redder. The data that could show such an event is the public record of LIGO, Virgo and KAGRA.
Even there we lack a predicted signal shape (we made [six plausible ones](#reference-signals) to test with) and a reason for nature to make one. We tried a [pilot on four hours of that data](#pilot-on-real-ligo-data) — where a test for repeating bursts mostly
found fewer than a plain burst search — and compared [nine published unexplained bursts](collapse-bursts.md), leaving no candidate. **This line of work is parked** until someone publishes a usable waveform; nothing in the running Gaia search should change.

## What the paper claims

| Claim | What it means for us |
| --- | --- |
| Einstein's equations without matter allow collapses whose singularity is visible from far away | "Possible in the equations". The papers do not discuss whether or how often it happens in nature |
| It happens for an open set of starting conditions | Small changes do not spoil it, so it needs no infinitely exact tuning. It does not say that the set is large or that nature ever enters it |
| Incoming gravitational waves alone can cause it | In paper III very short waves from many directions act together like a gas of light and drive the collapse. In paper IV a second set of waves, with hardly any power, keeps it stable. Merging or scattering black holes send out lopsided, long waves instead. We know of no natural source |
| Every direction sees light from ever stronger curvature, until a last moment | After that moment the theory no longer predicts one future. So a lasting object is not predicted either |
| A stronger late wave forms a black hole, and above a second threshold it hides the singularity (paper VI) | Between the two thresholds the singularity stays visible, but the black hole never settles. In this family, an event that settles into an ordinary black hole is hidden, except exactly at the second threshold |

**How sure is it?** The papers are days old and not peer reviewed. OpenAI calls the collection raw research data and says results without a computer-checked proof could have issues.
For this family it lists a [computer-checked (Lean) proof](https://github.com/openai/math/blob/main/lean/docs/390.md) of the main statements. We have not run that check, and we found no independent expert review yet.
Nothing below depends on the proof being right, except the reason to look.

## What would arrive here

**From the papers**

* **Light is redshifted without limit.** In almost every direction, the ratio of received to emitted frequency falls about as fast as the time the emitter has left, up to slowly varying factors (paper I, theorem 9.1;
  paper V, corollary 4.9 has a similar limit). This concerns light rays sent by an imagined emitter. The papers say nothing about brightness or about the gravitational waves that reach us.
* **The collapse repeats at smaller and smaller scales.** In paper V each "echo" is a scaled-down copy of the one before. The scale factor is not given.
* **The predictable part ends.** There is a last moment in every direction, up to which the theory can say what arrives. That is not a prediction that a detector sees a signal cut off.

Papers I and V describe different collapses, so their results cannot simply be added together.

**Our guesses, not in the papers.** They only served to choose artificial signals for the pilot. A real waveform could look different.

* **Size sets the clock.** The natural unit of time is GM/c³, 5 microseconds for each solar mass. The real signal lasts some unknown multiple of it.
* **In most directions the pitch rises only slowly.** The redshift nearly cancels the shrinking scale. It cannot cancel it fully: with a last arrival at a finite time, the pitch has to grow without limit,
  but slower than an ordinary chirp. This holds for a source whose own pitch grows as its remaining time shrinks.
* **Each echo may be weaker by the scale factor.** If one echo shrinks lengths 3 times, the next would arrive about 3 times weaker, and a detector would see the first one or two.
  This assumes that wave height follows the size of the source.
* **Ringing proves little.** Objects without a horizon [can ring like a black hole at first](https://arxiv.org/abs/1608.08637), so the first ringing decides nothing. Settling fully into an ordinary black hole counts against a visible singularity: in paper VI the two
  go together only exactly at one threshold. That is shown for one family of waves, not in general.

So our working guess is a short burst that fades quickly, perhaps with one or two weaker copies. Short glitches in the detectors look alike. [Reference signals](#reference-signals) turns this into six concrete shapes.

## Which instrument, for which mass

`python3 python/collapse_reach.py` assumes that 1% of the mass leaves as waves, at 0.06 c³/GM (about the ringing pitch of a black hole). Both are guesses.
The reach uses the measured sensitivity of [LIGO's search for short bursts of any shape](https://arxiv.org/abs/2507.12374), for events
found half of the time. That sensitivity is for a smooth rotating burst with a false alarm less than once in 100 years, not for an echo train. Masses are as seen here, so a distant source is lighter by its redshift.

| Mass in Suns | GM/c³ | Pitch | Instrument | Reach or size |
| --- | --- | --- | --- | --- |
| 5 | 0.024 ms | 2,500 Hz | LIGO | 3 Mpc, our nearest neighbor galaxies |
| 14 | 0.07 ms | 850 Hz | LIGO | 40 Mpc |
| 50 | 0.26 ms | 235 Hz | LIGO | 550 Mpc |
| 250 | 1.3 ms | 48 Hz | LIGO | about 1,700 Mpc, ignoring cosmic expansion |
| 100,000 to 10 million | 0.5 to 50 s | 0.1 to 0.001 Hz | None today; LISA in the 2030s | |
| 1 to 10 billion | 1.4 to 14 h | Microhertz | Pulsar timing, through a lasting shift | Very roughly 5e-15 to 5e-14 at 100 Mpc, less if the waves leave evenly; [NANOGrav's limits](https://arxiv.org/abs/2502.18599) vary over the sky and stay above about 1e-14 |

With 0.01% radiated instead of 1%, every reach is 10 times shorter. Other guesses for the pitch (0.02 to 0.2) move the best mass from about 85 to 850 Suns.

**Already searched:** LIGO's 2023-24 search covered 16 to 4,096 Hz in 126 days of data and found nothing beyond known mergers of black holes. Such a search needs no exact signal shape,
so it would probably have noticed a strong event of this kind. Our chance lies in a test for a specific shape, not in repeating that search.

## What our present data and filters can do

| Dataset | Verdict |
| --- | --- |
| Gaia brightness | No. A collapse of 50 Suns is over in milliseconds; Gaia looks at a star for about 40 s, about once a month. Nothing makes the star itself change |
| Gaia positions | No. A passing wave shifts all stars in a pattern, but [simulations for DR4](https://arxiv.org/abs/2612.03621) put the reliable limit near 1e-11, hundreds of times above our largest case |
| Roman, ZTF | Only as follow-up. If gas surrounds the collapse it may glow, but the paper has no matter in it, so no brightness, color or duration is predicted |
| Event filter (`gaiaphot::vet`) | **Leave as it is.** No setting would help, and a change would outdate the finished parts of the Gaia run |
| Microlensing search | Not for this event. It is for a different idea: a naked singularity that stays. See below |

**Singularities that stay.** Older models describe lasting naked singularities. One [study](https://arxiv.org/abs/1206.3077) finds that they bend light differently from a black hole only
very close in, with images far too faint to measure. In ordinary microlensing they would look like any dark lens. Lenses with *negative* mass are different: they can cause
[a dip between two peaks](https://arxiv.org/abs/2510.05575). Our tables could be searched for that shape after the Gaia run, as a separate project. It would not test this paper.

## What we would need to add

**Data**, in this order:

| | Data | Why | Access from our cloud sessions |
| --- | --- | --- | --- |
| 1 | LIGO and Virgo strain, runs O1 to [O4b](https://gwosc.org/O4/O4b) and [O4c](https://arxiv.org/abs/2612.24172) (GWTC-5.0 and GWTC-6.0 public as of Dec 2026; IR1 starts 13 Jan 2027), with data-quality flags and the list of test signals put in on purpose | The only place where the signal itself could be | Works since 1 January 2027 |
| 2 | Catalog of known mergers | To remove them, and as test cases | Same site |
| 3 | Fermi gamma-ray triggers and GCN notices | A flash in the same second would make a candidate far stronger | Works |
| 4 | ZTF and Rubin alerts | To look for a glow in the days after a candidate | ZTF works |
| 5 | Pulsar timing limits | Only for a billion Suns and more. Use published limits | Not needed as data |

**Filters**, all new and separate from the Gaia filter:

1. **Two detectors agree:** same shape within 10 ms, the travel time of the wave between the LIGO sites. This is the strongest protection against glitches.
2. **Detector was healthy:** the quality flags are clean, and no test signal was running.
3. **Not a known kind:** a merger of black holes, a plain short pulse and common glitches each fit worse than the new shape.
4. **Echo test:** copies of the first burst at nearly the same pitch, each weaker by the same factor, with a spacing that shrinks slowly.
5. **False alarms counted:** shift one detector in time by more than 10 ms, many times, and repeat the search. That shows how often chance makes such a pair.

**Code:** a reader for strain files, noise whitening, and a matched filter for short trains. Also times to the millisecond and sky areas instead of points, because a burst is placed only to tens or
hundreds of square degrees. The results need their own tables, as PR 76 proposes: our `events` rows assume light from a
point on the sky, and a gravitational-wave burst has neither.

## Pilot on real LIGO data

`python/collapse_pilot.py` reads 4,096 s of both LIGO detectors and compares a plain search for short bursts with an echo test, which adds up copies that are each weaker
by the same factor. We used the files around four known mergers, one from 2015 and three from 2019-20.

**Known mergers:** searching half a second around the published times brings back all four within 0.05 s. GW150914 reaches Livingston 6.8 ms before Hanford; LIGO published 6.9 ms.

**Artificial echo trains** in the same noise: 150 for each entry, 70 to 600 Hz, gaps up to 150 ms that barely shrink. Both searches are set to one false alarm a day, counted in about 9 days of
time-shifted data for each file. Those days reuse the same hour of noise. Share found, plain / echo test, when the first burst has an SNR of 12 and of 15 in both detectors together:

| File around | Copies x 0.35, SNR 12 | Copies x 0.7, SNR 12 | Copies x 0.35, SNR 15 | Copies x 0.7, SNR 15 |
| --- | --- | --- | --- | --- |
| GW150914 | 98 / 84% | 97 / 100% | 99 / 98% | 100 / 100% |
| GW191109 | 82 / 0% | 79 / 31% | 100 / 60% | 97 / 97% |
| GW200129 | 73 / 0% | 70 / 41% | 100 / 72% | 99 / 98% |
| GW200224 | 82 / 0% | 86 / 31% | 99 / 52% | 99 / 99% |

* **As a search, the echo test is worse.** It needs a higher threshold, most likely because glitches often come in groups, which look like echoes. It won only with strong copies (x 0.7) in the 2015 file,
  for first bursts of SNR 9 to 12.
* **As a second look at a burst already found, it works well on clean signals.** At SNR 15 it recognizes at least 99% of trains with copies x 0.5 or x 0.7, and 69 to 87% with x 0.35. Of fresh single
  bursts, 0.6 to 1.7% are mistaken for a train (4 to 12 of about 700 in each file; the aim was 1%). **Not tested:** whether it mistakes real groups of glitches, or mergers, for trains.
  This holds only for copies that arrive clearly apart. It fails on most of the [reference signals](#reference-signals), whose echoes run into each other.
* **The gaps matter.** If each gap is 25% shorter than the one before (`--shrink 0.75`), a test that also tries shorter gaps finds 289 trains that the equal-gap test misses, and loses 17. With strong copies at SNR 12 it finds
  99, 46, 51 and 36% in the four files. In the three files from 2019-20 that is still less than the plain search (80, 71 and 85%).

**Limits**

* This is a provisional result. Four hours are a small sample of LIGO's glitches, and the echo shape is our guess. It does not rule out searches for other shapes, or better tests of this one.
* Both searches only ask for extra power in both detectors at nearly the same time and strength. They do not check that the waves agree in phase, as LIGO's own searches do. The artificial signals have a random delay and strength
  ratio, not those of a real place on the sky.
* The artificial trains have five bursts, and the echo test adds up three. All pitches share one threshold.
* Two protections (both detectors about equally loud, no copy louder than expected) were chosen after seeing the 2015 file, so only the other three files test them.
* Reviews of the first version found three faults: flagged data could count as an echo, a low-pitched burst could count as its own echo, and false alarms were counted inexactly. All are fixed and everything was run again.
  The echo search still loses, but the second look became much better (with copies x 0.5 at SNR 15, from 43-82% to at least 99%).
* LIGO's steady test signals (`NO_CW_HW_INJ` unset) run through 6 of the 8 files. We kept those data, because such signals are far too weak to look like a burst.

Input files with checksums: [collapse-pilot-files.json](collapse-pilot-files.json). Checks without downloads: `python3 -m unittest discover -s python -p test_collapse_pilot.py`.

```sh
pip install numpy h5py
python3 python/collapse_pilot.py H.hdf5 L.hdf5 --known 1126259462.4    # files: gwosc.org, event page, 4 kHz, 4096 s
```

## Reference signals

Nobody has calculated the gravitational waves of a visible collapse. These six shapes are **plausible, not predicted**, and we cannot say how likely each one is.
They are there to test searches and to compare with an unexplained burst.

![Six reference signals: two computed from a scalar field collapse, four built from echo and arrival rules](assets/collapse-signals.png)

| Shape | What is known | What we guessed |
| --- | --- | --- |
| `scalar`, `scalar-hole` | Computed by solving Einstein's equations with a scalar field, the textbook case of a collapse at the edge of a black hole | That gravitational waves look similar. This case is perfectly round, and a round collapse sends out no gravitational waves |
| `fast` | Simulations of collapsing gravitational waves shrink [1.6 to 1.8 times per echo](https://arxiv.org/abs/2305.17171), roughly and not in every case | One full, smooth wave per echo, as strong as the source is small, arriving at the rate it was sent |
| `slow` | Paper I: in most directions the gaps shrink more slowly than any power | The same echoes; the exact law, 1/(1 + age) |
| `even` | Paper VI, at the edge of being hidden: the time of arrival grows without end, like a logarithm | The same echoes |
| `slow-hole` | A black hole [rings at a known rate](https://arxiv.org/abs/gr-qc/9909058) | It forms after three echoes and rings at the pitch reached |

**Is the computed one right?** `python/collapse_scalar.py` gives an echo period of 3.445 (published: 3.44) and a scaling exponent of 0.371 (published: 0.374), and the wave carries away the mass that is lost to within 0.1%.
[Pürrer, Husa and Aichelburg](https://arxiv.org/abs/gr-qc/0411078) computed the same kind of far-away signal in 2004. At a pitch of 100 Hz it belongs to about 70 Suns.

**What they have in common.** The loudest swing comes near the start. Then the pitch rises while the strength falls. A merger does the opposite before its end: pitch and strength rise together.

**Can they be told from ordinary events?** Best agreement (1 is identical) in real LIGO noise, over pitches of 60 to 480 Hz, when the ordinary event may have any mass, pitch and length:

| Shape | Plain pulse | Ringing black hole | Merger, 60 to 120 Hz | Merger, 240 to 480 Hz |
| --- | --- | --- | --- | --- |
| `scalar` | 0.95 to 0.99 | 0.85 to 0.98 | 0.80 to 0.93 | 0.46 to 0.62 |
| `scalar-hole` | 0.99 | 0.90 to 0.98 | 0.83 to 0.96 | 0.46 to 0.63 |
| `fast` | 0.84 to 0.94 | 0.73 to 0.89 | 0.89 to 0.92 | 0.38 to 0.67 |
| `slow` | 0.83 to 0.92 | 0.72 to 0.88 | 0.90 to 0.93 | 0.39 to 0.67 |
| `even` | 0.94 to 0.95 | 0.98 to 0.99 | 0.76 to 0.86 | 0.31 to 0.57 |
| `slow-hole` | 0.84 to 0.92 | 0.73 to 0.88 | 0.90 to 0.95 | 0.39 to 0.67 |

* An agreement of 0.9 needs an SNR of about 9 to tell the two apart, 0.95 about 13, and 0.99 about 28.
* **`fast` and `slow` are the useful ones.** A burst of SNR 12 to 15 can show that it is not a plain pulse, a ringing black hole or a merger.
* **The computed shapes look like a plain pulse,** and so do many glitches. Only a very loud one would stand out.
* **The end hides in the noise.** `scalar` and `scalar-hole` agree to 0.99, and so do `fast`, `slow` and `slow-hole`. So even a clear detection would not show whether the singularity was visible or a black hole had closed over it.

**Would our searches find them?** We hid 150 of each in the same four files as above, at one false alarm a day.

* The plain burst search finds 96 to 100% at a total SNR of 15. At SNR 12 it finds 71 to 89% in the 2015 file and 17 to 49% in the other three.
* The echo test as a second look recognizes at most 5% at SNR 15, because the echoes touch. Only `even` does better, with 33 to 39%.
* So the search itself needs no new shape: a plain pulse catches most of each signal. The shapes matter afterwards, to ask whether an unexplained burst fits one of them better than an ordinary event.

**Limits.** The mergers compared have two black holes on circular orbits with spins along the orbit; tilted or stretched orbits can look different. We did not compare with real glitches. All shapes carry a single wave pattern on the sky.

```sh
python3 python/collapse_signals.py export slow --pitch 120 --out slow.csv    # any shape and pitch, 4096 Hz
python3 python/collapse_signals.py compare H.hdf5                            # the table; pip install h5py scipy lalsuite
python3 python/collapse_pilot.py H.hdf5 L.hdf5 --shapes                      # hide them in real noise
```

## Steps, and when to stop

| Step | Work | Stop if | State |
| --- | --- | --- | --- |
| 1 | Read the 32 s around one known merger (GW150914) from both detectors, whiten it and recover it at its published time | We cannot recover it | Done, recovered |
| 2 | Add artificial echo trains to real noise. Measure how often we find them and how often we mistake a merger or glitch for one | The echo test does no better than a plain burst search | Done. **As a search, this echo test does worse, so no large search.** As a second look it works only if the copies arrive clearly apart |
| 3 | Look at the published burst candidates and unexplained triggers, not at all data | None is left after the filters. This is the likely outcome, and still gives a limit | Done for [nine published bursts](collapse-bursts.md). **None is left:** seven fit an ordinary event better, one is almost certainly a glitch, one is too weak for our method |
| 4 | Search one full run | Step 2 shows no gain | Not justified |
| 5 | Compare a surviving candidate with Fermi, then ZTF and Rubin | | No candidate |

**No indirect search either.** [PR 78](https://github.com/pie-tras/astro-research/pull/78) proposed to look around encounters of three black holes, waves scattered by a nearby black hole, or gamma-ray and galaxy-core flares, without a known signal. We decided against it. None of these sources is known to send
short waves from many directions onto one point, as papers III and IV need. Without a source to aim at, such a search would repeat LIGO's own follow-up of gamma-ray bursts.

**Status (1 January 2027): parked.** Of [nine unexplained bursts](collapse-bursts.md) that LIGO published, none is left as a candidate. Even a surviving event would be "a burst we cannot explain", not a naked singularity. We reopen in two steps:

* **Someone publishes a usable signal shape:** add it to `collapse_signals.py`, and repeat step 2 and the comparison with the nine bursts. That is a small job. Earlier [simulations of collapsing gravitational waves](https://arxiv.org/abs/2305.17171) found approximate repetition for some starting conditions and not for others.
* **A search of a full LIGO run** needs more: the proofs checked by others, a signal calculated out to a distant observer, and a starting point that nature could reach.

For finding something rare, this ranks well below the active Gaia DR4 and Roman searches and the candidates in [rare-events.md](rare-events.md): those have known sources and data we already hold.
