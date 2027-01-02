# Searching all of Gaia

`survey` searches all Gaia DR4 light curves for periods and one-time events, one file at a time. It needs Linux or
macOS, about 4 GB of memory and an internet connection.

```sh
git clone https://github.com/pie-tras/astro-research
cd astro-research
./survey test
```

The first start builds the program, which takes a few minutes, and offers to install Rust if it is missing. Then it checks the computer and the
connection, chooses settings, says how long an even 1% of the sky will take, and asks before it starts.

| Command | What it does |
| --- | --- |
| `./survey test` | Search 1% of the sky, to try out the computer and the settings |
| `./survey full` | Search the rest. Keeps what the test has done |
| `./survey status` | Progress, findings, time left and problems, ready to paste to others |
| `./survey combine FOLDER...` | Add the results that others computed |
| `./survey export` | Pack the parts worth sharing into one file, also from an unfinished run |

Press Ctrl-C whenever you like, and give the same command to continue. Results go to `data/gaia`, or to the one run folder that
is already in `data`; `--dir` chooses another.

Look at the settings in `run.toml` and the results of the test before the full run, and then leave the settings alone.

## What it needs

| | 1% test | Everything |
| --- | --- | --- |
| Computing, 4 threads of a cloud machine | 5 to 7 hours | about 24 days |
| Download | 47 GB | 4.7 TB |
| Disk | 7 GB | about 630 GB |

With `fmax = 0` in `run.toml` there is no period search. Computing then takes a few hours for everything, the download sets the pace, and the
results take about 530 GB. Measured on 29 December 2026 over a few files with the period search and 40 without, and scaled up. The
download and the disk space include what was added on 30 December, measured on 30 files without the period search: bright stars, and the
light curves of stars that vary often, about 210 GB. No downloaded
file is kept on disk.

To avoid residential data caps, see [gcp-gaia.md](gcp-gaia.md) for running on a Google Cloud Spot VM (free 4.7 TB ingress, ~$30-$40 total compute + disk).

## Options

None of these change the results, so they can differ on every start.

| Option | Default | Meaning |
| --- | --- | --- |
| `--threads` | all but about a sixth | Processor threads to use. Other programs go first in any case |
| `--downloads` | 1 to 3, by memory | Files downloaded at once. Each adds up to about 1 GB of memory (estimate) |
| `--max-mb-per-s` | none | Highest average download speed |
| `--hours` | none | Stop after this long |
| `--gpu` | `auto` | Use a hardware GPU (Vulkan/Metal/DX12) for the period search: `auto`, `on`, or `off`. Software renderers are skipped in `auto` mode. Top candidates are refined in `f64` on the CPU, so results match CPU runs |
| `--yes` | | Do not ask before starting |
| `--plain` | | One line per file instead of the live screen |

It stops by itself when less than 20 GB of disk space are left. Without a terminal, as under `cron` or in a script, it does not ask, and prints one line per file.

## Several people

Nobody needs a server or an account. Everyone takes a share, and one person adds the results together:

```sh
./survey full --share 1-7/10     # a fast computer: seven tenths
./survey full --share 8-10/10    # a slower one: the other three
./survey combine /path/to/copy/of/their/data/gaia
```

* The share is remembered in the folder. The shares of one group must have the same number after the slash, and not overlap.
* `combine` takes a copy of the other run folder, from a disk or a shared drive. A tenth of everything is about 63 GB. It adds only undamaged
  files made with the same settings and version, and says how many it left out.
* So everyone needs the same version of this repository and the same `run.toml`. The last line of `status` shows both. What must agree is the code after "settings".

## Sharing results

```sh
scripts/share_gaia.sh
```

This searches the finished files for [single dips](rare-events.md) with the strict and the gentle limits, and packs the results into one file, such as
`data/gaia-20pct.tar`. It works at any point of a run, only reads the run folder, and needs Python 3. Without the dip search it is `./survey export`.

| In the archive | Contents |
| --- | --- |
| `store/bands/gaia_dr4/all.parquet` | Band conversion factors |
| `store/events/` | Every event that passed the filter, and all events of the listed stars |
| `store/measurements/` | G, BP and RP light curves of the listed stars, and of 2,000 other stars with a passing event, picked evenly |
| `store/stars/` | Magnitudes, scatter and best frequency/LS power of every star with an event in the archive |
| `verdicts.tsv` | How many events the filter passed, could not confirm or rejected, by reason |
| `files.tsv` | Counts, self-check and code version of each finished file |
| `lists/` | The lists of stars that were given |
| `about.txt`, `run.toml` | The status, without the computer, and the settings |

* A list is any csv file with a column `source_id`: `./survey export my-stars.csv`. `--curves` changes the 2,000.
* Tools that read a run also read the unpacked archive, with `--store` pointing to its `store`. It is a selection, so `quiet_dips.py` finds less in it than in the whole run.
* A fifth of the sky gives about 70 MB, and about 2.5 GB with the light curves of every star with a passing event (`--curves 9999999`). Scaled up from 60 files.

## When something goes wrong

| What happens | Result |
| --- | --- |
| Ctrl-C | The current file is finished first. A second Ctrl-C stops at once, also safely |
| Crash, power cut, forced stop | Only the files in progress are lost |
| Sleep, or no internet connection | It waits and carries on by itself |
| Restart of the computer | Give the same command again. Have `cron` (`@reboot`) or `launchd` do it with `--yes` to make that automatic |
| A file that cannot be read | Three attempts, then noted as failed. The next start tries it again, last |
| Ten failures in a row, or strange results | It stops and says why |
| A result file is missing or has the wrong size | The next start makes it again |
| `run.toml` or the search itself was changed | It says how many finished files are out of date, and asks before replacing them |
| ESA replaces files | `./survey refresh FOLDER`, and the next start repeats only those |

Exit codes: 0 all done, 1 error, 3 stopped early, 4 some files failed, 5 results look strange, 130 stopped at once.

## For scripts

`survey init FOLDER` and `survey run FOLDER` ask nothing and choose nothing. `run` has more options, such as `--sections` for a number of files,
`--max-output-gb`, and `--redo` to replace results that are out of date. Folders are the same for all commands.

## Does it still work?

Some stars, one in 200 by default, are copied, given a fake dip or a fake period, and searched like the rest. The
copies are never saved. The run stops by itself if, over the last 20 files, too few fakes are found,
there are too many events, or too many of them pass the filter. The limits are in `run.toml`.

In the measured files it found 98.7% of fake dips (11 times the star's scatter deep) and 93.7% of fake periods
(sines with an amplitude of 4 times the scatter). These strong signals show that the search works. They do not say how
faint a signal can be found.

The fake dips are equally deep in G, BP and RP and go through the event filter as well. `status` says how many of those found the filter
wrongly rejected: 15% in the first 30 files of the plan. In faint stars many more cannot be confirmed.

## Files

    share.txt                                the share of this folder, if it has one
    run.toml                                 settings that decide the results
    plan.tsv                                 sections in working order
    manifest/<section>.json                  state, input, code version, counts, times, error
    store/events/gaia_dr4/<section>.parquet        every event, with the verdict of the filter and its reasons
    store/measurements/gaia_dr4/<section>.parquet  G, BP and RP light curves of stars with an event that was not rejected, or only as `busy_star`
    store/bright/gaia_dr4/<section>.parquet        when and in which detector row each star brighter than G = 12.4 was read out
    store/exposures/gaia_dr4/<section>.parquet     when each piece of sky was scanned
    store/bands/gaia_dr4/all.parquet               conversion factors
    store/stars/gaia_dr4/<section>.parquet         one row per star: magnitudes, scatter, best frequency

* All but `stars` and `bright` are [common tables](photometry-format.md): fluxes in microjansky and times in TDB. `stars` has the summary columns of
  `gaiaphot lightcurves` except `best_period` (`source_id` is 64-bit integer, `ls_fap` is 64-bit float, the remaining counts and floats are 32-bit), with Vega magnitudes.
* `events.transit_ids` and, for G, `measurements.transit_id` tell where on the detectors and when on board Gaia saw the star.
* After the run, `python python/bright_stars.py data/gaia -o bright-stars.csv` finishes one test of the filter, for which it needs the bright stars of
  [all sections](event-filter.md#bright-stars-read-out-at-the-same-moment).
* The filter is described in [event-filter.md](event-filter.md). It was tested with the event settings in the default `run.toml` only. Over 30
  sections, 0.3% of events passed, 11.1% could not be confirmed and the rest were rejected. At 10 per million measurements that would be about
  1.2 million passing events in all of Gaia, far too many to look at one by one.
* Stars whose G measurements all lack a time are left out. They were 0.1% of the one file checked.
* The order of sections jumps around the sky, so any first part of a run is a fair sample of all of it.

## Where the next steps go

| Step | Place |
| --- | --- |
| Rejecting false events | `gaiaphot::vet`, called by `judged` in `steps.rs` |
| Common tables | `tables.rs`, the only file that knows the layout |
| Another search | `process` in `steps.rs` |
| Correlation | Afterwards, over `store/events/`; `survey status` tells whether all sections are there |
| Cloud | A second `Store` in `store.rs`. Sections share no log or database, so machines do not get in each other's way |

Raise `RESULTS_VERSION`, `gaiaphot::vet::VERSION` or `tables::VERSION` when a change to the code changes results. That is what
makes old sections count as out of date.
