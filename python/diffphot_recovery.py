"""Test a whole run with artificial stars.

    python diffphot_recovery.py make RUN --n 400 --flux 0.1,30 --epochs 8,25 --out fakes.csv
    diffphot run ... --inject fakes.csv --out RUN2
    python diffphot_recovery.py check RUN2 fakes.csv

RUN is an earlier run on the same images, which gives the field and the times.
"""
import argparse
import warnings

import numpy as np
import pyarrow.parquet as pq
from astropy.io import fits
from astropy.wcs import WCS

warnings.filterwarnings("ignore")
p = argparse.ArgumentParser()
s = p.add_subparsers(dest="cmd", required=True)
m = s.add_parser("make")
m.add_argument("run")
m.add_argument("--n", type=int, default=400)
m.add_argument("--flux", default="0.1,30")
m.add_argument("--epochs", default="8,25")
m.add_argument("--out", required=True)
c = s.add_parser("check")
c.add_argument("run")
c.add_argument("fakes")
a = p.parse_args()
wcs = WCS(fits.getheader(a.run + "/reference.fits"))
im = pq.read_table(a.run + "/images.parquet").to_pandas()

if a.cmd == "make":
    rng = np.random.default_rng(11)
    lo, hi = map(float, a.flux.split(","))
    e0, e1 = map(int, a.epochs.split(","))
    x, y = rng.uniform(40, wcs.pixel_shape[0] - 40, a.n), rng.uniform(40, wcs.pixel_shape[1] - 40, a.n)
    ra, dec = wcs.all_pix2world(x, y, 0)
    n = rng.integers(e0, e1 + 1, a.n)
    first = rng.integers(0, len(im) - n)
    t = im.mjd_utc.to_numpy()
    flux = 10 ** rng.uniform(np.log10(lo), np.log10(hi), a.n)
    with open(a.out, "w") as f:
        for v in zip(ra, dec, flux, t[first] - 1e-4, t[first + n - 1] + 1e-4):
            f.write("%.9f,%.9f,%.6f,%.6f,%.6f\n" % v)
else:
    fakes = np.loadtxt(a.fakes, delimiter=",", ndmin=2)
    ev = pq.read_table(a.run + "/events.parquet").to_pandas()
    ep = dict(list(pq.read_table(a.run + "/event_epochs.parquet").to_pandas().groupby("event_id")))
    if fakes.size == 0:
        print("no injected stars")
        raise SystemExit(0)
    x, y = wcs.all_world2pix(fakes[:, 0], fakes[:, 1], 0)
    out = []
    for i, (_, _, flux, t0, t1) in enumerate(fakes):
        if len(ev) == 0:
            out.append((flux, False, np.nan, np.nan, np.nan))
            continue
        d = np.hypot(ev.x - x[i], ev.y - y[i])
        k = d.idxmin()
        if d[k] > 1.5:
            out.append((flux, False, np.nan, np.nan, np.nan))
            continue
        q = ep[ev.event_id[k]]
        on = (q.mjd_utc >= t0) & (q.mjd_utc <= t1)
        g, b = q[on & (q.flag == 0)], q[~on & (q.flag == 0)]
        if len(g) < 3 or len(b) < 3:
            out.append((flux, True, np.nan, np.nan, d[k]))
            continue
        off = np.median(b.flux)
        w = 1 / g.flux_err**2
        out.append((flux, True, ((g.flux - off) * w).sum() / w.sum() / flux, np.median((g.flux - off - flux) / g.flux_err), d[k]))
    out = np.array(out, float).reshape(-1, 5)
    print("| Flux, uJy | Injected | Recovered | Median measured / true | 16-84% range | Median position error, px |\n| --- | --- | --- | --- | --- | --- |")
    edges = np.geomspace(out[:, 0].min(), out[:, 0].max() * 1.0001, 7)
    for lo, hi in zip(edges, edges[1:]):
        b = out[(out[:, 0] >= lo) & (out[:, 0] < hi)]
        r = b[b[:, 1] == 1]
        q = np.nanpercentile(r[:, 2], [16, 50, 84]) if len(r) and np.isfinite(r[:, 2]).any() else [np.nan] * 3
        print(f"| {lo:.3g} to {hi:.3g} | {len(b)} | {len(r)} ({len(r) / max(len(b), 1):.0%}) | {q[1]:.3f} | {q[0]:.3f} to {q[2]:.3f} | {np.nanmedian(r[:, 4]) if len(r) else np.nan:.2f} |")
