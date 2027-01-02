"""Find single dips of otherwise quiet stars in the results of a Gaia run.

    python quiet_dips.py ../data/gaia -o dips.csv

Reads the events and light curves that `survey` has saved and downloads nothing. It can run beside `survey`, since it only
takes finished files and writes nothing into the run folder.

A dip seen in two visits only is weak evidence: a pair of stars that eclipses every month or so can show two separate eclipses
in a row, and nothing else. `grade` is "strong" from three visits on.
"""
import argparse
import collections
import csv
import os
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq

BANDS = ("G", "BP", "RP")
G_ZERO = 25.6237152 + 2.5 * np.log10(0.187267)  # Vega magnitude of 1 microjansky

LIMITS = dict(
    max_mag=18.5,
    min_depth=0.08,  # part of the light lost
    max_days=200.0,  # from the first to the last low visit
    min_visits=2,  # low visits, each a day or more from the next
    min_outside=12,  # visits outside the dip
    quiet=8.0,  # depth over the scatter of the other visits
    max_strays=0.03,  # part of the other visits that rise by a third of the depth. None may fall that far: it would be an eclipse
    max_change=0.35,  # change between two points hours apart in one low visit, over the depth. Eclipses do that, dust does not
    max_drift=0.2,  # change of the usual flux from one third of the mission to another, over the depth
    min_colour=0.5,  # depth in BP and RP over the depth in G
    max_colour=1.8,
    first_day=1735.0,  # Gaia's first months hold false steps shared by many stars
)


def visits(t, f, e):
    """Join points less than half a day apart: time, flux and error of each visit."""
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    t, f, e = t[ok], f[ok], e[ok]
    if not len(t):
        return t, f, e
    order = np.argsort(t, kind="stable")
    t, f, e = t[order], f[order], e[order]
    start = np.r_[0, np.flatnonzero(np.diff(t) > 0.5) + 1]
    w = 1 / e**2
    total = np.add.reduceat(w, start)
    return np.add.reduceat(w * t, start) / total, np.add.reduceat(w * f, start) / total, total**-0.5


def spread(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def examine(curves, when, limits=LIMITS):
    """Look at the dip of one star around the time `when`. `curves` holds (time, flux, error) for G, BP and RP.

    Returns the numbers of the dip and None, or None and the first test that failed.
    """
    l = limits
    t, f, e = visits(*curves["G"])
    if len(t) < l["min_outside"] + l["min_visits"]:
        return None, "few visits"
    usual = np.median(f)
    if usual <= 0 or G_ZERO - 2.5 * np.log10(usual) > l["max_mag"]:
        return None, "faint"
    noise = np.hypot(max(spread(f), 0.002 * usual), e)
    low = usual - f > 3 * noise
    k = int(np.argmin(abs(t - when)))
    if not low[k]:
        return None, "not low"
    a = b = k
    while a > 0 and low[a - 1]:
        a -= 1
    while b + 1 < len(t) and low[b + 1]:
        b += 1
    inside = np.zeros(len(t), bool)
    inside[a : b + 1] = True
    if a == 0 or b == len(t) - 1:
        return None, "at the end"
    if b - a + 1 < l["min_visits"] or t[b] - t[a] < 1:
        return None, "one visit"
    if t[b] - t[a] > l["max_days"]:
        return None, "long"
    if t[a] < l["first_day"]:
        return None, "first months"
    out = ~inside
    if out.sum() < l["min_outside"]:
        return None, "few visits"
    usual = np.median(f[out])
    depth = 1 - np.average(f[inside], weights=e[inside] ** -2.0) / usual
    if depth < l["min_depth"]:
        return None, "shallow"
    scatter = spread(f[out]) / usual
    if depth < l["quiet"] * max(scatter, np.median(e) / usual):
        return None, "not quiet"
    # Single points, since an average over a visit can hide a short eclipse.
    gt, gf, ge = (np.asarray(x) for x in curves["G"])
    ok = np.isfinite(gt) & np.isfinite(gf) & np.isfinite(ge) & (ge > 0)
    tp, fp, ep = gt[ok], gf[ok], ge[ok]
    in_dip = (tp > t[a] - 0.5) & (tp < t[b] + 0.5)
    margin = np.maximum(depth / 3, 4 * np.hypot(ep / usual, scatter))
    if np.any((1 - fp / usual > margin) & ~in_dip):
        return None, "other dips"
    for k in range(a, b + 1):
        near = abs(tp - t[k]) < 0.5
        if np.any(near) and np.ptp(fp[near]) / usual > max(l["max_change"] * depth, 5 * np.hypot(np.median(ep[near]) / usual, scatter)):
            return None, "too fast"
    strays = np.mean(f[out] / usual - 1 > np.maximum(depth / 3, 5 * e[out] / usual))
    if strays > l["max_strays"]:
        return None, "other changes"
    thirds = [f[out][(t[out] >= x) & (t[out] < y)] for x, y in zip(*[np.linspace(t[0], t[-1] + 1, 4)[i:][:3] for i in (0, 1)])]
    level = [np.median(x) / usual for x in thirds if len(x) >= 3]
    drift = np.ptp(level) if level else 0.0
    if drift > l["max_drift"] * depth:
        return None, "drift"
    row = dict(grade="strong" if b - a >= 2 else "weak", g_mag=G_ZERO - 2.5 * np.log10(usual), depth=depth, scatter=scatter, visits=b - a + 1, first_low=t[a], last_low=t[b],
               days_low=t[b] - t[a], days_at_most=t[b + 1] - t[a - 1], other_visits=int(out.sum()), strays=strays, drift=drift)
    sure = 0
    for band in BANDS[1:]:
        tc, fc, ec = visits(*curves[band])
        m = (tc > t[a] - 0.5) & (tc < t[b] + 0.5)
        ratio = err = np.nan
        if m.any() and (~m).sum() >= 4 and (level_c := np.median(fc[~m])) > 0:
            w = ec[m] ** -2.0
            ratio = (1 - np.average(fc[m], weights=w) / level_c) / depth
            err = max(1, spread((fc[~m] - level_c) / ec[~m])) * w.sum() ** -0.5 / level_c / depth
            if ratio + 3 * err < l["min_colour"] or ratio - 3 * err > l["max_colour"]:
                return None, "colour"
            sure += ratio > 3 * err
        row[f"{band.lower()}_ratio"], row[f"{band.lower()}_ratio_err"] = ratio, err
    if not sure:
        return None, "no colour"
    return row, None


def section(args):
    path, limits = args
    e = pq.read_table(path, columns=["source_id", "kind", "time_peak", "snr", "vet_status", "vet_reasons"])
    e = e.filter(pc.and_(pc.equal(e["kind"], "dip"), pc.not_equal(e["vet_status"], "reject"))).sort_by([("snr", "descending")])
    count, rows, best = collections.Counter(), [], {}
    for r in e.to_pylist():
        best.setdefault(r["source_id"], r)
    m = pq.read_table(str(path).replace("/events/", "/measurements/"), columns=["source_id", "band", "time", "flux", "flux_err"])
    m = m.filter(pc.is_in(m["source_id"], pc.unique(e["source_id"])))
    ids = m["source_id"].to_numpy()
    band = m["band"].to_numpy(zero_copy_only=False)
    x = [m[c].to_numpy(zero_copy_only=False) for c in ("time", "flux", "flux_err")]
    order = np.argsort(ids, kind="stable")
    ids, band, x = ids[order], band[order], [c[order] for c in x]
    edges = np.r_[0, np.flatnonzero(np.diff(ids)) + 1, len(ids)] if len(ids) else np.zeros(1, int)
    for a, b in zip(edges[:-1], edges[1:]):
        event = best[int(ids[a])]
        curves = {}
        for name in BANDS:
            k = a + np.flatnonzero(band[a:b] == name)
            k = k[np.argsort(x[0][k])]
            curves[name] = tuple(c[k] for c in x)
        row, why = examine(curves, event["time_peak"], limits)
        count[why or "kept"] += 1
        if row:
            rows.append(dict(source_id=int(ids[a]), section=path.stem, **row, vet_status=event["vet_status"], vet_reasons=event["vet_reasons"] or ""))
    return rows, count


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", type=Path, help="run folder of `survey`, such as data/gaia")
    p.add_argument("-o", "--out", type=Path, default=Path("quiet_dips.csv"))
    p.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    for name, value in LIMITS.items():
        p.add_argument("--" + name.replace("_", "-"), type=type(value), default=value, help="default %(default)s")
    a = p.parse_args()
    limits = {k: getattr(a, k) for k in LIMITS}
    events = sorted((a.run / "store/events/gaia_dr4").glob("[!._]*.parquet"))
    done = [f for f in events if Path(str(f).replace("/events/", "/measurements/")).exists()]
    if not done:
        p.error(f"no finished sections with light curves in {a.run}")
    rows, count = [], collections.Counter()
    jobs = [(f, limits) for f in done]
    if a.threads <= 1:
        for r, c in map(section, jobs):
            rows += r
            count += c
    else:
        with Pool(a.threads) as pool:
            for r, c in pool.imap_unordered(section, jobs, chunksize=4):
                rows += r
                count += c
    rows.sort(key=lambda r: (r["grade"], -r["depth"] / max(r["scatter"], 1e-4)))
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys() if rows else ["source_id"])
        w.writeheader()
        w.writerows({k: round(v, 4) if isinstance(v, float) else v for k, v in r.items()} for r in rows)
    print(f"{len(done)} sections, {sum(count.values())} stars with a dip that the event filter did not reject")
    for why, n in count.most_common():
        print(f"{n:8} {why}")
    print(f"wrote {a.out}: {sum(r['grade'] == 'strong' for r in rows)} strong, {sum(r['grade'] == 'weak' for r in rows)} weak")


if __name__ == "__main__":
    main()
