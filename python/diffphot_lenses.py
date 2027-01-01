"""Put artificial lensing events on real stars of a Roman field, and count what the search brings back.

    diffphot run ... --max-stars 500000 --max-events 100000 --out RUN
    python diffphot_lenses.py make RUN --n 1500 --out fakes
    diffphot run ... --max-stars 500000 --max-events 100000 --inject fakes.csv --out RUN2
    gaiaphot microlens RUN2/flux.parquet --only-events --out lenses.parquet
    python diffphot_lenses.py check RUN2 fakes.parquet lenses.parquet

The events get brighter and fainter as a point lens makes them, image by image. Whatever the lens search finds far from
them is a false alarm, or a real event. See docs/roman-bulge.md.
"""
import argparse

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
s = p.add_subparsers(dest="cmd", required=True)
m = s.add_parser("make")
m.add_argument("run")
m.add_argument("--n", type=int, default=1500)
m.add_argument("--mag", default="18,24", help="AB magnitudes of the stars, as many in each")
m.add_argument("--te", default="0.3,4", help="Einstein times, hours")
m.add_argument("--seed", type=int, default=1)
m.add_argument("--out", required=True, help="writes OUT.csv for diffphot and OUT.parquet for check")
c = s.add_parser("check")
c.add_argument("run")
c.add_argument("fakes")
c.add_argument("lenses")
c.add_argument("--false-alarms", help="save the verdicts of the untouched stars here")
a = p.parse_args()

images = pd.read_parquet(a.run + "/images.parquet")
stars = pd.read_parquet(a.run + "/sources.parquet")


def near(table, places, reach):
    """Distance from each place to the nearest row, infinite beyond reach, and which row that is."""
    if table.empty or places.empty:
        return np.full(len(places), np.inf), np.zeros(len(places), int)
    return cKDTree(table[["x", "y"]].to_numpy()).query(places[["x", "y"]].to_numpy(), distance_upper_bound=reach)


if a.cmd == "make":
    rng = np.random.default_rng(a.seed)
    lo, hi = map(int, a.mag.split(","))
    t = images.mjd_utc[images.used].to_numpy()
    hours = (t - t.min()) * 24
    size = stars[["x", "y"]].max().min()
    stars["mag"] = 23.9 - 2.5 * np.log10(stars.ref_flux)
    stars["bin"] = np.floor(stars.mag)
    f = stars[stars[["x", "y"]].min(axis=1).gt(50) & stars[["x", "y"]].max(axis=1).lt(size - 50) & stars.mag.between(lo, hi, "left")]
    f = f.sample(frac=1, random_state=a.seed).groupby("bin").head(a.n // (hi - lo))
    # Far enough apart that no event lies in another's background.
    close = {j for _, j in cKDTree(f[["x", "y"]].to_numpy()).query_pairs(25)}
    f = f.iloc[[i for i in range(len(f)) if i not in close]].reset_index(drop=True)
    edge = 0.1 * hours.max()
    f["t0"] = rng.uniform(edge, hours.max() - edge, len(f))
    f["te"] = 10 ** rng.uniform(*np.log10([float(v) for v in a.te.split(",")]), len(f))
    f["u0"] = rng.uniform(0.02, 1, len(f))
    with open(a.out + ".csv", "w") as out:
        for r in f.itertuples():
            u = np.hypot(r.u0, (hours - r.t0) / r.te)
            extra = ((u**2 + 2) / (u * np.sqrt(u**2 + 4)) - 1) * r.ref_flux
            for day, v in zip(t, extra):
                out.write(f"{r.ra:.9f},{r.dec:.9f},{v:.6f},{day - 2e-5:.7f},{day + 2e-5:.7f}\n")
    f.to_parquet(a.out + ".parquet")
    print(len(f), "events")
else:
    f = pd.read_parquet(a.fakes)
    found = pd.read_parquet(a.lenses).merge(stars[["source_id", "x", "y", "ref_flux"]], on="source_id")
    d, i = near(found, f, 1.5)
    f["verdict"] = ["nothing" if np.isinf(d) else found.verdict.iloc[i] for d, i in zip(d, i)]
    f["event"] = np.isfinite(near(pd.read_parquet(a.run + "/events.parquet"), f, 1.5)[0])
    f["hours"] = pd.cut(f.te, np.geomspace(f.te.min() * 0.999, f.te.max() * 1.001, 4)).astype(str)
    for by in ("bin", "hours"):
        print(f"| {'Magnitude from' if by == 'bin' else 'Einstein time, hours'} | Events | Found by diffphot | lens | unclear | neither | flare | nothing |")
        print("| --- | --- | --- | --- | --- | --- | --- | --- |")
        for k, g in f.groupby(by):
            share = " | ".join(f"{(g.verdict == v).mean():.0%}" for v in ("lens", "unclear", "neither", "flare", "nothing"))
            print(f"| {k} | {len(g)} | {g.event.mean():.0%} | {share} |")
        print()
    rest = found[~np.isfinite(near(f, found, 12)[0])]
    print(f"{len(stars)} stars; verdicts on those away from the artificial events:", rest.verdict.value_counts().to_dict())
    if a.false_alarms:
        rest.to_parquet(a.false_alarms)
