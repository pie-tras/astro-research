"""How many artificial dips `quiet_dips.py` finds.

    python quiet_dips_check.py EpochPhotometry_*.parquet

Puts dips, equal in all colours, into real Gaia DR4 light curves, and runs the search and filter of `survey` and then `quiet_dips.examine`.
"""
import sys
from multiprocessing import Pool

import numpy as np

import gaiaphot
from quiet_dips import G_ZERO, examine
from vet_check import FLUXES, load, vetted

UJY = {"g": 0.187267, "bp": 0.269698, "rp": 0.322844}
DEPTHS, DAYS, MAGS = (0.1, 0.2, 0.3), (30, 60, 100, 200), ((10, 15), (15, 17), (17, 18), (18, 18.5))


def job(args):
    path, seed = args
    d, off = load(path)
    rng = np.random.default_rng(seed)
    med = np.array([np.nanmedian(d["g_flux"][a:b]) if b - a >= 20 else np.nan for a, b in zip(off[:-1], off[1:])])
    with np.errstate(all="ignore"):
        mag = G_ZERO - 2.5 * np.log10(med * UJY["g"])
    stars = [rng.permutation(np.flatnonzero((mag >= lo) & (mag < hi)))[:500] for lo, hi in MAGS]
    out = {}
    for depth in DEPTHS:
        for days in DAYS:
            e, at = {k: v.copy() for k, v in d.items()}, {}
            for i in np.concatenate(stars):
                a, b = off[i], off[i + 1]
                t = d["g_obs_time"][a:b]
                start = rng.uniform(1735, t[-1] - days)
                m = np.flatnonzero((t >= start) & (t <= start + days))
                for c in FLUXES[::2]:
                    e[c][a + m] *= 1 - depth
                at[i] = (start, start + days, len(m) > 0 and np.ptp(t[m]) > 1)
            v = vetted(e, off)
            star, status, height = v["star"].astype(int), v["status"].astype(int), v["height"]
            best = {}
            for j in np.flatnonzero((status < 2) & (height < 0)):
                if star[j] in at and (star[j] not in best or v["snr"][j] < v["snr"][best[star[j]]]):
                    best[star[j]] = j
            for n, ids in enumerate(stars):
                seen = kept = strong = 0
                for i in ids:
                    start, end, two = at[i]
                    seen += two
                    if i not in best or not two:
                        continue
                    a, b = off[i], off[i + 1]
                    curves = {q: (e["g_obs_time"][a:b], e[f"{p}_flux"][a:b] * UJY[p], e[f"{p}_flux_error"][a:b] * UJY[p]) for q, p in zip(("G", "BP", "RP"), UJY)}
                    when = e["g_obs_time"][int(v["start"][best[i]])]
                    row, _ = examine(curves, when)
                    if row and start - 1 <= row["first_low"] and row["last_low"] <= end + 1:
                        kept += 1
                        strong += row["grade"] == "strong"
                out[depth, days, n] = np.array([len(ids), seen, kept, strong])
    return out


if __name__ == "__main__":
    with Pool(4) as p:
        parts = p.map(job, [(f, i) for i, f in enumerate(sys.argv[1:])], 1)
    print("dip   days  " + "  ".join(f"G {lo}-{hi}".rjust(16) for lo, hi in MAGS) + "   (% of all / % of those with two visits in the dip / strong, % of all)")
    for depth in DEPTHS:
        for days in DAYS:
            s = [sum(p[depth, days, n] for p in parts) for n in range(len(MAGS))]
            print(f"{depth:4.0%} {days:5}  " + "  ".join(f"{100 * k / n:5.0f} /{100 * k / max(w, 1):4.0f} /{100 * g / n:4.0f}" for n, w, k, g in s))
