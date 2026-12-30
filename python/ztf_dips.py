"""Are Gaia's one-time dips ordinary eclipsing pairs? Look for a period in the ZTF light curves of the same stars.

    python ztf_dips.py dips.csv --store data/store --curves gaia.parquet --plot dips.png

dips.csv is from quiet_dips.py: source_id, first_low and last_low, the first and last time Gaia saw the star faint. The store holds
ZTF light curves (`photdata import-ztf`) and their matches with Gaia (`photdata match`, or --matches from ztf_stars.py). The period is found from ZTF alone.
Then Gaia's two times are the test: in an eclipsing pair both must fall where the folded ZTF light curve is faint. The column "by chance" says how often random times would.
--curves is a file of the common measurements with Gaia's points of these stars, for the picture.
"""
import argparse
import csv
import glob
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

LOW, NORMAL = -5, -2.5  # in units of the star's usual scatter
HALF = 0.012  # half the width in phase that counts as inside an eclipse
CORE = 0.004  # no normal point may lie this close to its middle
SPAN = 2800  # days

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("dips")
p.add_argument("--store", default="data/store")
p.add_argument("--matches", help="matches.csv from ztf_stars.py, instead of the matches in the store")
p.add_argument("--curves")
p.add_argument("--plot")
p.add_argument("--longest", type=float, default=100, help="longest period tried, days")
a = p.parse_args()


def read(table, columns, **kw):
    files = sorted(glob.glob(f"{a.store}/{table}/*/*.parquet"))
    return pa.concat_tables([pq.read_table(f, columns=columns, **kw) for f in files])


want = {int(r["source_id"]): r for r in csv.DictReader(open(a.dips))}
if a.matches:
    match = {int(r["ztf_id"]): int(r["source_id"]) for r in csv.DictReader(open(a.matches)) if int(r["source_id"]) in want}
else:
    objects = read("objects", ["object_id", "dataset", "source_id", "relation"])
    pick = lambda name, relation: objects.filter(pc.and_(pc.starts_with(objects["dataset"], name), pc.equal(objects["relation"], relation)))
    anchor = pick("gaia", "anchor")
    stars = {o: s for o, s in zip(anchor["object_id"].to_pylist(), anchor["source_id"].to_pylist()) if s in want}
    match = pick("ztf", "match")
    match = {s: stars[o] for o, s in zip(match["object_id"].to_pylist(), match["source_id"].to_pylist()) if o in stars}
ids = list(match)

curves = {}
for f in sorted(glob.glob(f"{a.store}/measurements/ztf_*/*.parquet")):
    t = pq.read_table(f, columns=["source_id", "band", "time", "flux", "flag"], filters=[("source_id", "in", ids), ("flag", "=", 0)])
    s, x, y = (t[c].to_numpy() for c in ("source_id", "time", "flux"))
    for i in np.unique(s):
        k = s == i
        curves.setdefault(match[i], []).append((t["band"][int(np.flatnonzero(k)[0])].as_py(), x[k], y[k] / np.median(y[k])))


def distance(t, f, c):
    return (t * f - c + 0.5) % 1 - 0.5


def densest(phase):
    """Most phases that fit into one eclipse, and its middle."""
    q = np.sort(phase % 1)
    q = np.concatenate([q, q + 1])
    n = np.searchsorted(q, q[: len(phase)] + 2 * HALF, side="right") - np.arange(len(phase))
    k = n.argmax()
    return n[k], np.median(q[k : k + n[k]])


def score(visits, low, normal, f):
    """Faint visits that the frequency explains, less the normal points in the middle of its eclipses."""
    n, c = densest(visits * f)
    rest = visits[np.abs(distance(visits, f, c)) > HALF]
    m, d = densest(rest * f) if len(rest) else (0, None)
    middles = [c, d] if m >= 2 else [c]
    count = lambda t: sum((np.abs(distance(t, f, e)) < CORE).sum() for e in middles)
    inside = count(normal)
    # Noise makes a few faint points of a faint star look normal.
    return n + (m if m >= 2 else 0) - 2 * max(0, inside - 0.1 * count(low)), f, c, d if m >= 2 else None, n, m if m >= 2 else 0, int(inside)


def period(curve):
    """Visits when faint, and the period that puts most of them into one or two eclipses that hold no normal points."""
    t = np.concatenate([c[1] for c in curve])
    z = np.concatenate([(c[2] - 1) / max(1e-4, 1.4826 * np.median(np.abs(c[2] - 1))) for c in curve])
    low, normal = np.sort(t[z < LOW]), t[z > NORMAL]
    # A night with a hundred images counts once.
    visits = np.array([np.median(v) for v in np.split(low, np.flatnonzero(np.diff(low) > 0.3) + 1)]) if len(low) else low
    if len(visits) < 5:
        return visits, None
    step = HALF / SPAN / 2
    tries = sorted(((densest(visits * f)[0], f) for f in np.arange(1 / a.longest, 1.0, step)), reverse=True)[:400]
    fine = [f + k * step / 4 for _, f in tries for k in range(-2, 3)]
    # The harmonics of the best one too: a pair seen at a third of its real frequency looks nearly as good.
    first = max((score(visits, low, normal, f) for f in fine), key=lambda b: b[0])
    whole = [score(visits, low, normal, m * first[1] + k * step / 8) for m in (1, 2, 3) for k in range(-8, 9)]
    best = max(whole + [first], key=lambda b: b[0])
    return visits, max((b for b in whole + [first] if b[0] > best[0] - 1), key=lambda b: (round(b[1] / best[1], 1), b[0]))


def folded(curve, f):
    """Brightness at 500 phases of one orbit: the median of ZTF's points within 0.006, null where there are fewer than 3."""
    q = np.concatenate([c[1] for c in curve]) * f % 1
    y = np.concatenate([c[2] for c in curve])
    out = np.full(500, np.nan)
    for i in range(500):
        k = np.abs((q - i / 500 + 0.5) % 1 - 0.5) < 0.006
        if k.sum() >= 3:
            out[i] = np.median(y[k])
    return out


rows, by_chance = [], 0.0
print("source_id            faint visits  explained  period (d)  Gaia's depth  ZTF at Gaia's two times  by chance  verdict")
with ProcessPoolExecutor() as pool:
    found = list(pool.map(period, curves.values()))
for (s, curve), (visits, b) in zip(curves.items(), found):
    if b is None or b[4] + b[5] < 0.7 * len(visits):
        print(f"{s:<20} {len(visits):>12}  {'too few faint visits' if b is None else 'no period explains them'}")
        continue
    _, f, c, d, n, m, inside = b
    depth = float(want[s]["depth"])
    shape = folded(curve, f)
    # Faint enough: a third of Gaia's depth, since a time may fall on the side of an eclipse.
    faint = shape < 1 - depth / 3
    at = [shape[round(float(want[s][k]) * f % 1 * 500) % 500] for k in ("first_low", "last_low")]
    chance = faint[np.isfinite(shape)].mean() ** 2
    sure = all(v < 1 - depth / 3 for v in at) and chance < 0.02
    by_chance += min(chance, 1)
    print(f"{s:<20} {len(visits):>12}  {n + m:>9}  {1 / f:>10.5f}  {depth:>12.2f}  {at[0]:>16.2f} {at[1]:>6.2f}  {chance:>9.4f}  {'eclipsing pair' if sure else 'not confirmed by Gaia'}")
    if sure:
        rows.append((s, curve, f, c))
print(f"\n{len(rows)} of {len(curves)} stars with ZTF light curves are eclipsing pairs; {by_chance:.2f} expected by chance if Gaia's times were random")

if a.plot and rows:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    gaia = pq.read_table(a.curves, filters=[("source_id", "in", [r[0] for r in rows]), ("band", "=", "G"), ("flag", "=", 0)]) if a.curves else None
    fig, axes = plt.subplots(len(rows), 1, figsize=(9, 2.5 * len(rows)), squeeze=False, layout="constrained")
    for ax, (s, curve, f, c) in zip(axes[:, 0], rows):
        shown = []
        for band, t, y in curve:
            ax.plot(distance(t, f, c + 0.25), 100 * y, ".", ms=3, alpha=0.5, color={"g": "#1b8a5a", "r": "#d1495b", "i": "#8d6a9f"}[band], label=f"ZTF {band}")
            shown.append(y[y < 1.5])
        if gaia is not None:
            k = gaia["source_id"].to_numpy() == s
            y = gaia["flux"].to_numpy()[k]
            ax.plot(distance(gaia["time"].to_numpy()[k], f, c + 0.25), 100 * y / np.median(y), "o", ms=5, mfc="none", color="black", label="Gaia G")
            shown.append(y / np.median(y))
        lo, hi = np.percentile(np.concatenate(shown), [0.2, 99.5])
        ax.set(xlim=(-0.5, 0.5), ylim=(100 * lo - 6, 100 * hi + 6), ylabel="Brightness (%)")
        ax.set_title(f"Gaia DR4 {s}: period {1 / f:.4f} days", fontsize=10, loc="left")
        ax.grid(alpha=0.2)
    axes[0, 0].legend(loc="lower right", fontsize=8, ncols=3)
    axes[-1, 0].set_xlabel("Phase: part of one orbit")
    fig.savefig(a.plot, dpi=160)
