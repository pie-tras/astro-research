# Run manager

`survey` takes all Gaia DR4 light curves through every step, one file ("section") at a time. Stop it whenever you
like. The same command continues it.

```sh
cargo build --release
alias survey=target/release/survey

survey init data/gaia                    # writes run.toml and the list of 33,470 sections
survey run data/gaia --sections 335      # an even 1% sample of the sky
survey status data/gaia                  # progress, findings, disk use, time left
survey run data/gaia                     # everything that is left
```

Decide on the settings in `run.toml` with the 1%, then leave them alone.

## What it needs

| | With the period search | Without (`fmax = 0`) |
| --- | --- | --- |
| Computing, 4 cores | about 1 minute per section, 24 days | about 0.7 s per section, 6 hours |
| Downloading, 2 at a time | about 5 s per section, 24 hours; little of it is waited for | The same; it sets the pace |
| Memory | about 2 GB | about 3 GB |
| Results | about 420 GB | about 320 GB |

Measured on 29 December 2026, over a few sections with the period search and 40 without, and scaled to all of them. A home
connection may well be slower. All sections together are about 3.9 TB to download (56% of the files, from four of them), and the 1% sample is 39 GB. Over half of the results without periods are light curves of stars with an event that was not
rejected. No downloaded file is kept on disk.

## Fitting it to a computer

These options can differ on every start. They never change the results.

| Option | Default | Meaning |
| --- | --- | --- |
| `--threads` | all cores | Cores to compute with |
| `--downloads` | 2 | Sections downloaded at once. Each adds up to about 1 GB of memory (estimate) |
| `--max-mb-per-s` | none | Highest average download speed |
| `--hours`, `--sections` | none | Stop after this long, or this many |
| `--min-free-gb` | 20 | Stop when the disk has less than this left |
| `--max-output-gb` | none | Stop when the results take this much |
| `--part` | 1/1 | Do one share, such as `1/4` on the first of four machines |

To keep the computer pleasant to use, start it with `nice survey run ...` on Linux and macOS.

## When something goes wrong

| What happens | Result |
| --- | --- |
| Ctrl-C | The section being computed is finished first. A second Ctrl-C stops at once, also safely |
| Crash, power cut, forced stop | Only the sections in progress are lost |
| Sleep, or no internet connection | It waits and carries on by itself |
| Restart of the computer | Run the same command again. Have `cron` (`@reboot`), `launchd` or Task Scheduler do it to make that automatic |
| A file that cannot be read | Three attempts, then noted as failed. The next start tries it again, last |
| Ten failures in a row | The run stops |
| A result file is missing or has the wrong size | The next start makes it again |
| `run.toml` was changed | Finished sections are out of date, and nothing starts until you undo it or pass `--redo` |
| ESA replaces files | `survey refresh`, then `survey run --redo` repeats only those |

Exit codes: 0 all done, 1 error, 3 stopped early, 4 some sections failed, 130 stopped at once.

## Does it still work?

Some stars, one in 200 by default, are copied, given a fake dip or a fake period, and searched like the rest. The
copies are never saved. The run stops by itself if, over the last 20 sections, too few fakes are found,
there are too many events, or too many of them pass the filter. The limits are in `run.toml`.

In the measured sections it found 98.7% of fake dips (11 times the star's scatter deep) and 93.7% of fake periods
(sines with an amplitude of 4 times the scatter). These strong signals show that the search works. They do not say how
faint a signal can be found, and the fakes do not go through the event filter.

## Files

    run.toml                                 settings that decide the results
    plan.tsv                                 sections in working order
    manifest/<section>.json                  state, input, code version, counts, times, error
    store/events/gaia_dr4/<section>.parquet        every event, with the verdict of the filter and its reasons
    store/measurements/gaia_dr4/<section>.parquet  G, BP and RP light curves of stars with an event that was not rejected
    store/exposures/gaia_dr4/<section>.parquet     when each piece of sky was scanned
    store/bands/gaia_dr4/all.parquet               conversion factors
    store/stars/gaia_dr4/<section>.parquet         one row per star: magnitudes, scatter, best period

* All but `stars` are [common tables](photometry-format.md): fluxes in microjansky and times in TDB. `stars` has the columns of
  `gaiaphot lightcurves`, in 32 bits, with Vega magnitudes.
* The filter is described in [event-filter.md](event-filter.md). It was tested with the event settings in the default `run.toml` only. Over 24
  sections, 0.5% of events passed, 12.3% could not be confirmed and the rest were rejected. That would be about
  1.7 million passing events in all of Gaia, far too many to look at one by one.
* Stars whose G measurements all lack a time are left out. They were 0.1% of the one file checked.
* The order of sections jumps around the sky, so any first part of a run is a fair sample of all of it.

## Where the next steps go

| Step | Place |
| --- | --- |
| Rejecting false events | `gaiaphot::vet`, called by `vet` in `steps.rs` |
| Common tables | `tables.rs`, the only file that knows the layout |
| Another search | `process` in `steps.rs` |
| Correlation | Afterwards, over `store/events/`; `survey status` tells whether all sections are there |
| Cloud | A second `Store` in `store.rs`. Sections share no log or database, so machines do not get in each other's way |

Raise `RESULTS_VERSION`, `gaiaphot::vet::VERSION` or `tables::VERSION` when a change to the code changes results. That is what
makes old sections count as out of date.
