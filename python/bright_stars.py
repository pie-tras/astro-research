"""Finish the bright-star test of the event filter with the bright stars of all sections of a Gaia run.

    python bright_stars.py data/gaia -o bright-stars.csv

A star of G = 8 to 12 dims every star that is read out in the same detector row within milliseconds. `survey` looks for
one among the stars of the same section only. Bright stars of a neighbouring section, or of the other piece of sky that
Gaia sees at the same time, are in the `bright` tables of other sections. This compares the events that were not rejected
with all of them, and writes one line per event that changes:

    bright_star    a bright star was there: reject it
    cleared        it was marked maybe_bright_star and nothing else, and no section has a bright star there: pass

Only trust `cleared` when every section of the run is done.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

# Keep in step with vet::Limits.
REACH = int(9.0 / 0.2048)
DEEPEST = 0.1


def key(transit):
    """Detector row, then time on board in units of 0.2048 ms, in one sortable number."""
    return ((transit >> 12) & 7) << 42 | transit >> 17


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", type=Path, help="run folder of `survey`")
    p.add_argument("-o", "--out", type=Path, required=True)
    a = p.parse_args()
    files = lambda table: sorted((a.run / "store" / table / "gaia_dr4").glob("[!._]*.parquet"))
    bright = [pq.read_table(f)["transit_id"].to_numpy() for f in files("bright")]
    if not bright:
        sys.exit(f"{a.run} has no bright tables; they come with version 3 of the event filter")
    bright = np.concatenate(bright)
    bright = bright[np.argsort(key(bright), kind="stable")]
    keys = key(bright)

    def beside(t):
        """Whether another transit is close to each of `t`."""
        k = key(t)
        near = np.searchsorted(keys, k + REACH, side="right") - np.searchsorted(keys, k - REACH)
        return near > np.isin(t, bright)  # a bright star does not disturb itself

    seen, changed = Counter(), Counter()
    with open(a.out, "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["event_id", "source_id", "kind", "vet_status", "vet_reasons", "result"])
        for path in files("events"):
            t = pq.read_table(path, columns=["event_id", "source_id", "kind", "amplitude", "baseline", "transit_ids", "vet_status", "vet_reasons"],
                              filters=[("vet_status", "!=", "reject")]).combine_chunks()
            if not len(t):
                continue
            lists = t["transit_ids"].combine_chunks()
            points = np.diff(lists.offsets.to_numpy())
            hit = np.add.reduceat(beside(lists.flatten().to_numpy()).astype(int), np.r_[0, np.cumsum(points)[:-1]])
            change = t["amplitude"].to_numpy() / t["baseline"].to_numpy()
            rows = zip(*(t[c].to_pylist() for c in ("event_id", "source_id", "kind", "vet_status", "vet_reasons")), points, hit, change)
            for *row, n, h, c in rows:
                why = set((row[4] or "").split(",")) - {"", "one_visit"}
                seen[row[3]] += 1
                result = "bright_star" if h == n and c > -DEEPEST else "cleared" if why == {"maybe_bright_star"} else None
                if result:
                    changed[row[3], result] += 1
                    out.writerow([*row, result])
    print(f"{len(keys)} transits of bright stars in {len(files('bright'))} sections")
    for (status, result), n in sorted(changed.items()):
        print(f"{n} of {seen[status]} {status} events: {result}")


if __name__ == "__main__":
    main()
