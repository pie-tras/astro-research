"""Test the filter for one-time events on real Gaia DR4 light curves.

    python vet_check.py EpochPhotometry_*.parquet

1. How many events pass, stay unconfirmed or are rejected.
2. How many would pass by chance: every point gets the BP and RP of a random other visit of the same star.
3. How many artificial events, put into the same light curves, the search finds and the filter keeps.
"""
import multiprocessing as mp
import sys

import numpy as np
import pyarrow.parquet as pq

import gaiaphot

FLUXES = [f"{b}_flux{e}" for b in ("g", "bp", "rp") for e in ("", "_error")]
SEARCH = dict(gap=4000.0, max_width=3, side=6, threshold=7.0)
MAGS = ((10, 16), (16, 18), (18, 19), (19, 20.8))
STATUS = ("pass", "unconfirmed", "reject")


def load(path):
    """Light curves sorted by star and time, and the bounds of each star."""
    t = pq.read_table(path, columns=["source_id", "g_obs_time", "g_n_obs", "transit_acq_flags", "transit_id", *FLUXES])
    d = {c: t[c].to_numpy(zero_copy_only=False) for c in t.column_names}
    ok = np.isfinite(d["g_obs_time"])
    order = np.flatnonzero(ok)[np.lexsort((d["g_obs_time"][ok], d["source_id"][ok]))]
    d = {c: v[order] for c, v in d.items()}
    d.update({c: d[c].astype(float) for c in FLUXES})
    d.update({c: np.nan_to_num(d[c]).astype(np.int32) for c in ("g_n_obs", "transit_acq_flags")})
    sid = d["source_id"]
    off = np.array([0], dtype=np.int64) if len(sid) == 0 else np.r_[0, np.flatnonzero(np.diff(sid)) + 1, len(sid)].astype(np.int64)
    return d, off


def vetted(d, off):
    return gaiaphot.vetted_events(off, d["g_obs_time"], *(d[c] for c in FLUXES), d["g_n_obs"], d["transit_acq_flags"], d["transit_id"], **SEARCH)


def shuffled(d, off, rng):
    star = np.repeat(np.arange(len(off) - 1), np.diff(off))
    order = np.lexsort((rng.random(len(star)), star))
    return {c: v[order] if c in FLUXES[2:] else v for c, v in d.items()}


def box(height, days):
    return lambda t: (np.where(abs(t) <= days / 2, height, 0.0),) * 3


def lens(u0, days):
    def f(t):
        u = np.hypot(u0, t / days)
        return ((u * u + 2) / (u * np.sqrt(u * u + 4)) - 1,) * 3

    return f


def flare(height):
    """Sudden rise, 3 hour decay, 2.5 times stronger in BP and 0.45 times in RP."""

    def f(t):
        g = np.where(t >= 0, height * np.exp(-np.maximum(t, 0) / 0.12), 0.0)
        return g, 2.5 * g, 0.45 * g

    return f


FAKES = {
    "dip 3.5%, 7 h": box(-0.035, 0.3), "dip 5%, 7 h": box(-0.05, 0.3), "dip 20%, 7 h": box(-0.2, 0.3), "dip 50%, 7 h": box(-0.5, 0.3),
    "dip 50%, 30 d": box(-0.5, 30), "flare 50%": flare(0.5), "flare 200%": flare(2.0),
    "lens x2.2, 1 d": lens(0.5, 1), "lens x2.2, 10 d": lens(0.5, 10), "lens x2.2, 40 d": lens(0.5, 40),
    "lens x5, 10 d": lens(0.2, 10),
}


def recovery(d, off, seed):
    """One row per artificial event: kind, magnitude bin, status or -1 if not found."""
    t, n, rows = d["g_obs_time"], np.diff(off), []
    mean = np.add.reduceat(np.nan_to_num(d["g_flux"]), off[:-1]) / n
    mag = 25.6237 - 2.5 * np.log10(np.maximum(mean, 1e-3))
    for k, (name, shape) in enumerate(FAKES.items()):
        rng = np.random.default_rng([seed, k])
        x = {c: d[c].copy() for c in FLUXES[::2]}
        touched, chosen = np.zeros(len(t), bool), []
        for b, (lo, hi) in enumerate(MAGS):
            can = np.flatnonzero((n >= 12) & (mag >= lo) & (mag < hi))
            # few per file, so that they do not change its event rate much, which the filter uses
            for s in rng.choice(can, min(40, len(can)), replace=False):
                a, z = off[s], off[s + 1]
                dt = t[a:z] - t[rng.integers(a, z)] + (rng.uniform(0, 0.05) if "flare" in name else rng.uniform(-0.1, 0.1))
                change = shape(dt)
                for c, h in zip(x, change):
                    # extra light brings its own photon noise
                    extra = np.nan_to_num(d[c + "_error"][a:z]) * np.sqrt(np.maximum(h, 0)) * rng.normal(size=z - a)
                    x[c][a:z] = x[c][a:z] * (1 + h) + extra
                touched[a:z] = abs(change[0]) > 0.25 * abs(change[0]).max()
                chosen.append((s, b))
        e = vetted({**d, **x}, off)
        before = np.r_[0, np.cumsum(touched)]
        start = e["start"].astype(int)
        hit = (before[start + e["width"].astype(int)] > before[start]) & ((e["snr"] < 0) == ("dip" in name))
        best = {}
        for s, v in zip(e["star"][hit].astype(int), e["status"][hit].astype(int)):
            best[s] = min(v, best.get(s, 9))
        rows += [(k, b, best.get(s, -1)) for s, b in chosen]
    return rows


def one(job):
    seed, path = job
    d, off = load(path)
    real, chance = vetted(d, off), vetted(shuffled(d, off, np.random.default_rng(seed)), off)
    count = lambda e: np.array([[((e["status"] == k) & ((e["snr"] > 0) == up)).sum() for k in range(3)] for up in (0, 1)])
    return len(off) - 1, len(d["source_id"]), count(real), count(chance), recovery(d, off, seed)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("usage: python vet_check.py EpochPhotometry_*.parquet")
    with mp.get_context("spawn").Pool(4) as pool:
        out = pool.map(one, enumerate(sys.argv[1:]))
    stars, points = (sum(o[i] for o in out) for i in (0, 1))
    real, chance = (sum(o[i] for o in out) for i in (2, 3))
    print(f"{stars} stars, {points} measurements")
    for name, c in (("real data", real), ("BP and RP shuffled", chance)):
        for sign, row in zip(("dips", "brightenings"), c):
            print(f"  {name:<20}{sign:<14}" + "".join(f"{s} {v:<8}" for s, v in zip(STATUS, row)))
    if points > 0:
        print(f"  passing per million measurements: {real[:, 0].sum() / points * 1e6:.1f}, by chance {chance[:, 0].sum() / points * 1e6:.1f}")
    else:
        print("  passing per million measurements: n/a (0 measurements)")
    r = np.array(sum((o[4] for o in out), []), dtype=int).reshape(-1, 3)
    print("artificial events: found, and of those pass / unconfirmed / rejected, %")
    print(f"{'':<18}" + "".join(f"G {a} to {b}".rjust(22) for a, b in MAGS))
    for k, name in enumerate(FAKES):
        line = f"{name:<18}"
        for b in range(len(MAGS)):
            s = r[(r[:, 0] == k) & (r[:, 1] == b), 2]
            f = s[s >= 0]
            if len(s) == 0:
                line += "n/a".rjust(22)
            elif len(f) == 0:
                line += f"{0:.0f}: ".rjust(9) + "n/a".rjust(13)
            else:
                line += f"{100 * len(f) / len(s):.0f}: ".rjust(9) + " / ".join(f"{100 * (f == i).mean():.0f}" for i in range(3)).rjust(13)
        print(line)
    f = r[r[:, 2] >= 0, 2]
    if len(f):
        print(f"all {len(f)} found: {100 * (f == 0).mean():.1f}% pass, {100 * (f == 1).mean():.1f}% unconfirmed, {100 * (f == 2).mean():.1f}% rejected")
    else:
        print("all 0 found")
