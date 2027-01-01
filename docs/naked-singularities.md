# Could we observe a naked singularity?

Written 1 January 2027, after OpenAI released [Vacuum gravitational collapse I](https://github.com/openai/math/blob/main/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/paper.pdf)
and five companion papers. We read the introductions and the sections on signals of papers I, II, V and VI, not the 700 pages of proof.

**Short answer.** Not with Gaia, Roman or ZTF. The collapse in the paper is made of gravitational waves only, so there is nothing to photograph, and light
from near the singularity arrives ever redder and fainter instead of as a flash. The data that could show such an event is the public record of LIGO, Virgo and KAGRA.
Even there we lack a predicted signal shape and a reason for nature to make one. We tried a [pilot on four hours of that data](#pilot-on-real-ligo-data): a test for repeating bursts does not
find more than a plain burst search, so we advise against a large search until someone publishes a waveform. Nothing in the running Gaia search should change.

## What the paper claims

| Claim | What it means for us |
| --- | --- |
| Einstein's equations without matter allow collapses whose singularity is visible from far away | "Possible in the equations". The papers do not discuss whether or how often it happens in nature |
| It happens for an open set of starting conditions | Small changes do not spoil it, so it needs no infinitely exact tuning. It does not say that the set is large or that nature ever enters it |
| Incoming gravitational waves alone can cause it | The waves must converge from all sides onto a region about as small as a black hole of the same mass, in a special pattern. We know of no natural source: merging black holes send waves outward |
| Every direction sees light from ever stronger curvature, until a last moment | After that moment the theory no longer predicts one future. So a lasting object is not predicted either |
| A stronger late wave forms a black hole, in some cases with the singularity still visible (paper VI) | Some of these events would end like an ordinary black hole |

**How sure is it?** The papers are days old and not peer reviewed. OpenAI calls the collection raw research data and says results without a computer-checked proof could have issues.
For this family it lists a [computer-checked (Lean) proof](https://github.com/openai/math/blob/main/lean/docs/390.md) of the main statements. We have not run that check, and we found no independent expert review yet.
Nothing below depends on the proof being right, except the reason to look.

## What would arrive here

**From the papers**

* **The view fades.** In almost every direction, the received frequency of light falls about in proportion to the time the emitter has left (paper I, theorem 9.1; paper V, corollary 4.9 has a similar limit).
  Infinite curvature does not mean infinite brightness.
* **It repeats at smaller and smaller scales.** In paper V each "echo" is a scaled-down copy of the one before. The scale factor is not given.
* **It stops.** The signal has a last moment in every direction.

**Our estimates from that, not in the papers**

* **Size sets the clock.** The natural unit of time is GM/c³, 5 microseconds for each solar mass. The real signal lasts some unknown multiple of it.
* **The echoes do not become a rising chirp in most directions.** The redshift cancels the shrinking scale, so later echoes come at nearly the same pitch, with a spacing that shrinks only slowly.
  A search that assumes ever faster echoes would look for the wrong thing, except near one special direction.
* **Each echo is weaker by the scale factor.** If one echo shrinks lengths 3 times, the next arrives 3 times weaker. A detector would see the first one or two.
* **No final ringing** if no black hole forms. Ordinary mergers of black holes do end in ringing.

So the best description today is a short burst, perhaps with one or two weaker copies, then silence. That is vague, and short glitches in the detectors look alike.

## Which instrument, for which mass

`python python/collapse_reach.py` assumes that 1% of the mass leaves as waves, at 0.06 c³/GM (about the ringing pitch of a black hole). Both are guesses.
The reach uses the measured sensitivity of [LIGO's search for short bursts of any shape](https://arxiv.org/abs/2507.12374), for events found half of the time.

| Mass in Suns | GM/c³ | Pitch | Instrument | Reach or size |
| --- | --- | --- | --- | --- |
| 5 | 0.024 ms | 2,500 Hz | LIGO | 3 Mpc, our nearest neighbor galaxies |
| 14 | 0.07 ms | 850 Hz | LIGO | 40 Mpc |
| 50 | 0.26 ms | 235 Hz | LIGO | 550 Mpc |
| 250 | 1.3 ms | 48 Hz | LIGO | about 1,700 Mpc, ignoring cosmic expansion |
| 100,000 to 10 million | 0.5 to 50 s | 0.1 to 0.001 Hz | None today; LISA in the 2030s | |
| 1 to 10 billion | 1.4 to 14 h | Microhertz | Pulsar timing, through a lasting shift | At most 5e-15 to 5e-14 at 100 Mpc; [NANOGrav's limits](https://arxiv.org/abs/2502.18599) stay above about 1e-14 |

With 0.01% radiated instead of 1%, every reach is 10 times shorter. Other guesses for the pitch (0.02 to 0.2) move the best mass from about 85 to 850 Suns.

**Already searched:** LIGO's 2023-24 search covered 16 to 4,096 Hz in 126 days of data and found nothing beyond known mergers of black holes. Such a search needs no exact signal shape,
so it would have noticed a strong enough event of this kind. Our chance lies in a test for a specific shape, not in repeating that search.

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
| 1 | LIGO and Virgo strain, runs O1 to [O4b](https://gwosc.org/O4/O4b), with data-quality flags and the list of test signals put in on purpose | The only place where the signal itself could be | Works since 1 January 2027 |
| 2 | Catalog of known mergers | To remove them, and as test cases | Same site |
| 3 | Fermi gamma-ray triggers and GCN notices | A flash in the same second would make a candidate far stronger | Works |
| 4 | ZTF and Rubin alerts | To look for a glow in the days after a candidate | ZTF works |
| 5 | Pulsar timing limits | Only for a billion Suns and more. Use published limits | Not needed as data |

**Filters**, all new and separate from the Gaia filter:

1. **Two detectors agree:** same shape within 10 ms, the travel time of the wave between the LIGO sites. This is the strongest protection against glitches.
2. **Detector was healthy:** the quality flags are clean, and no test signal was running.
3. **Not a known kind:** a merger of black holes, a plain short pulse and common glitches each fit worse than the new shape.
4. **Echo test:** copies of the first burst at nearly the same pitch, each weaker by the same factor, with a spacing that shrinks slowly.
5. **Sudden end:** no ringing of a new black hole. This is supporting evidence only, because weak ringing hides in noise.
6. **False alarms counted:** shift one detector in time by more than 10 ms, many times, and repeat the search. That shows how often chance makes such a pair.

**Code:** a reader for strain files, noise whitening, and a matched filter for short trains. Also times to the millisecond and sky areas instead of points, because a burst is placed only to tens or
hundreds of square degrees. This belongs in a new crate that writes `events` rows, so that `correlate` can later compare them with other telescopes.

## Pilot on real LIGO data

`python/collapse_pilot.py` reads 4,096 s of both LIGO detectors and compares a plain search for short bursts with an echo test, which adds up copies that are each weaker
by the same factor. We used the files around four known mergers, one from 2015 and three from 2019-20.

**Known mergers:** all four come back within 0.05 s of their published times. GW150914 reaches Livingston 6.8 ms before Hanford; LIGO published 6.9 ms.

**Artificial echo trains** in the same noise: 150 for each entry, 70 to 600 Hz, copies 15 to 150 ms apart. Both searches are set to one false alarm a day, counted from about 9 days of
time-shifted data for each file. Share found, plain / echo test, when the first burst has an SNR of 12 and of 15 in both detectors together:

| File around | Copies x 0.35, SNR 12 | Copies x 0.7, SNR 12 | Copies x 0.35, SNR 15 | Copies x 0.7, SNR 15 |
| --- | --- | --- | --- | --- |
| GW150914 | 99 / 79% | 98 / 99% | 100 / 100% | 99 / 99% |
| GW191109 | 43 / 0% | 41 / 5% | 100 / 14% | 97 / 92% |
| GW200129 | 13 / 0% | 12 / 2% | 96 / 3% | 95 / 82% |
| GW200224 | 80 / 0% | 79 / 23% | 100 / 57% | 100 / 100% |

* **As a search, the echo test is worse.** Glitches often come in groups, which look like echoes, so it needs a higher threshold. It won only with strong copies (x 0.7) in the quietest file,
  for first bursts of SNR 8 to 12.
* **As a second look at a burst already found, it helps if the copies are strong.** At SNR 15 it tells a train from a single burst in 99 to 100% of cases for copies x 0.7, in 43 to 82% for x 0.5, and in 3 to 14%
  for x 0.35, with 1% of single bursts mistaken for a train.
* **Shrinking gaps change nothing.** With each gap 25% shorter than the one before (`--shrink 0.75`), and a search that allows for it, the results are about the same: strong copies at SNR 12 are
  found in 96 / 98, 33 / 6, 13 / 1 and 78 / 20%. The idea to test this came from PR 76.
* **Limits:** four hours are a small sample of LIGO's glitches. The echo shape is our guess. Two protections (both detectors about equally loud, no copy louder than expected) were added
  after seeing the 2015 file; the other three were run once, unchanged. A better test may exist, but the paper gives nothing to tune it on.

```sh
pip install numpy h5py
python python/collapse_pilot.py H.hdf5 L.hdf5 --known 1126259462.4 --slides 200 --trials 150    # files: gwosc.org, event page, 4 kHz, 4096 s
```

## Steps, and when to stop

| Step | Work | Stop if | State |
| --- | --- | --- | --- |
| 1 | Read the 32 s around one known merger (GW150914) from both detectors, whiten it and recover it at its published time | We cannot recover it | Done, recovered |
| 2 | Add artificial echo trains to real noise. Measure how often we find them and how often we mistake a merger or glitch for one | The echo test does no better than a plain burst search | Done. **It does no better, so we stop here** |
| 3 | Look at the published burst candidates and unexplained triggers, not at all data | None is left after the filters. This is the likely outcome, and still gives a limit | Not started |
| 4 | Search one full run | Step 2 shows no real gain | Not justified |
| 5 | Compare a surviving candidate with Fermi, then ZTF and Rubin | | No candidate |

Even a surviving event would be "a burst we cannot explain", not a naked singularity. That claim needs a predicted waveform, which means solving the collapse numerically out to a distant observer.
Earlier [simulations of collapsing gravitational waves](https://arxiv.org/abs/2305.17171) found approximate repetition for some starting conditions and not for others. If someone publishes a waveform, step 2 should be repeated with it.

For finding something rare, this ranks below the searches in [rare-events.md](rare-events.md): those have known sources and data we already hold.
