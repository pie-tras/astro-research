"""Cuts sky-aligned pieces out of the Roman images that cover a mover. Fetches from MAST once and keeps the pieces."""
import hashlib
import io
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import map_coordinates

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))  # for roman_movers
PX = 0.055  # arcsec: half a Roman pixel
HALF = 16.0  # arcsec to either side of the path
END = 18.0  # arcsec beyond its ends
VISIT = 0.05  # days: exposures closer than this belong to one visit


def powers(a, d):
    return np.stack([a**i * d**j for i in range(4) for j in range(4 - i)], -1)


class Strip:
    """A rectangle along the path of a mover: x runs the way it moves, and north is up as far as that allows."""

    def __init__(self, x):
        self.ra0, self.dec0 = x.ra.mean(), x.dec.mean()
        self.cos = np.cos(np.radians(self.dec0))
        e, n = self.offsets(x.ra.values, x.dec.values)
        u = np.array([e[-1] - e[0], n[-1] - n[0]])
        u = u / np.hypot(*u) if np.hypot(*u) > 0 else np.array([-1.0, 0.0])
        w = np.array([-u[1], u[0]])
        self.u, self.w = u, w if w[1] >= 0 else -w
        a, b = self.along(e, n)
        self.a0, self.b0 = a.min() - END, (b.min() + b.max()) / 2 - HALF
        self.shape = int(2 * HALF / PX), int((np.ptp(a) + 2 * END) / PX)

    def offsets(self, ra, dec):
        return (ra - self.ra0) * self.cos * 3600, (dec - self.dec0) * 3600

    def along(self, e, n):
        return e * self.u[0] + n * self.u[1], e * self.w[0] + n * self.w[1]

    def pixel(self, ra, dec):
        a, b = self.along(*self.offsets(ra, dec))
        return (a - self.a0) / PX, (b - self.b0) / PX

    def sky(self):
        b, a = np.mgrid[: self.shape[0], : self.shape[1]] * PX
        a, b = a + self.a0, b + self.b0
        return self.ra0 + (a * self.u[0] + b * self.w[0]) / self.cos / 3600, self.dec0 + (a * self.u[1] + b * self.w[1]) / 3600


class Still:
    """A square with north up and east left, as Skydex wants it. Row 0 is the south edge."""

    def __init__(self, ra, dec, size, pixels=512):
        self.ra0, self.dec0, self.size, self.pixels = ra, dec, size, pixels
        self.cos = np.cos(np.radians(dec))

    def pixel(self, ra, dec):
        s = self.pixels / self.size
        return self.pixels / 2 - 0.5 - (ra - self.ra0) * self.cos * 3600 * s, self.pixels / 2 - 0.5 + (dec - self.dec0) * 3600 * s

    def sky(self):
        y, x = (np.mgrid[: self.pixels, : self.pixels] + 0.5 - self.pixels / 2) * self.size / self.pixels
        return self.ra0 - x / self.cos / 3600, self.dec0 + y / 3600


def still_visits(x, most=8, gap=3.0):
    """The visits for a set of stills with the sky held still, and the width that holds them. A wide view hides a faint
    object, so take the narrowest that shows at least four places."""
    first = x[x.mjd.diff().fillna(1) > VISIT]
    n, e = (first.dec - first.dec.iloc[0]).values * 3600, ((first.ra - first.ra.iloc[0]) * np.cos(np.radians(first.dec))).values * 3600
    best = None
    for size in (20, 28, 40, 56):
        for start in range(len(first)):
            keep = [start]
            for k in range(start + 1, len(first)):
                every = [*keep, k]
                if max(np.ptp(e[every]), np.ptp(n[every])) > size - 8:
                    break
                if np.hypot(e[k] - e[keep[-1]], n[k] - n[keep[-1]]) >= gap and len(keep) < most:
                    keep = every
            if best is None or len(keep) > len(best[0]):
                best = keep, size
        if len(best[0]) >= 4:
            break
    return first.iloc[best[0]], best[1]


def gather(todo, threads=8):
    """Cuts pieces out of exposures and keeps them: {exposure: [(grid, file), ...]}."""
    import pyarrow.parquet as pq
    import roman_movers as R

    def one(job):
        name, wants = job
        c = pq.read_table(io.BytesIO(R.get(R.MAST, params={"product_name": f"{name}_cat.parquet"})), columns=["ra_psf", "dec_psf", "x_psf", "y_psf"])
        c = c.to_pandas().dropna()
        # The exposure's own source list says which pixel each position is.
        o = c[["ra_psf", "dec_psf"]].mean().values
        x, y = powers(*(c[["ra_psf", "dec_psf"]].values - o).T), c[["x_psf", "y_psf"]].values
        use = np.ones(len(c), bool)
        for _ in range(3):
            fit = np.linalg.lstsq(x[use], y[use], rcond=None)[0]
            miss = np.hypot(*(x @ fit - y).T)
            use = miss < 5 * np.median(miss) + 0.01
        image = R.science_plane(name)
        for grid, f in wants:
            ra, dec = grid.sky()
            q = (powers((ra - o[0]).ravel(), (dec - o[1]).ravel()) @ fit).reshape(*ra.shape, 2)
            s = map_coordinates(image, [q[..., 1], q[..., 0]], order=1, cval=np.nan, prefilter=False).astype("f4")
            part = f.with_suffix(".part")
            with open(part, "wb") as h:
                np.save(h, s)
            part.rename(f)

    with ThreadPoolExecutor(threads) as p:
        list(p.map(one, todo.items()))


def fetch(spec, work, threads=8):
    """Strips and stills of every object: {id: (strip, visits, still, still visits)}. Each row of the visits has its piece in `s`."""
    src = spec.source
    e, v = spec.table(src["exposures"]), spec.table(src["places"])
    v = v[v.id.isin(spec.ids) & ~v.band.isin(src.get("skip_bands", []))].sort_values(["id", "mjd"]).reset_index(drop=True)
    v["exposure"] = e.name.values[v.image]
    seen = spec.table(src["sightings"])
    pairs = set(zip(seen.id, seen.image))
    v["linked"] = [p in pairs for p in zip(v.id, v.exposure)]
    store = work / "cuts"
    store.mkdir(parents=True, exist_ok=True)
    out, jobs = {}, []
    for i, x in v.groupby("id"):
        strip = Strip(x)
        # Stills only of exposures that show it: sightings, one per visit.
        good = x[x.linked]
        chosen, size = still_visits(good)
        mid = lambda c: (chosen[c].min() + chosen[c].max()) / 2
        still = Still(mid("ra"), mid("dec"), size)
        out[i] = strip, x, still, chosen
        for grid, rows in ((strip, x), (still, chosen)):
            key = hashlib.sha1(repr(sorted((k, np.round(val, 7).tolist()) for k, val in vars(grid).items())).encode()).hexdigest()[:10]
            jobs += [(t.exposure, grid, store / f"{t.exposure}-{key}.npy") for t in rows.itertuples()]
            rows_files = [store / f"{t.exposure}-{key}.npy" for t in rows.itertuples()]
            if grid is strip:
                strip_files = rows_files
        out[i] = strip, x.assign(file=strip_files), still, chosen.assign(file=rows_files)
    todo = {}
    for name, grid, f in jobs:
        if not f.exists():
            todo.setdefault(name, []).append((grid, f))
    print(f"{len(v)} places in {v.exposure.nunique()} exposures, {len(todo)} to fetch", flush=True)

    gather(todo, threads)
    return out


def snr(s, x, y):
    """Signal to noise in 2 Roman pixels around a place. The sky and its scatter come from a ring of 4 to 9 pixels."""
    h = int(9 / 0.5) + 1
    xi, yi = int(round(x)), int(round(y))
    if not (h <= xi < s.shape[1] - h and h <= yi < s.shape[0] - h):
        return np.nan
    c = s[yi - h : yi + h + 1, xi - h : xi + h + 1]
    r = np.hypot(*np.mgrid[-h : h + 1, -h : h + 1]) / 2
    core, ring = r < 2, (r > 4) & (r < 9)
    level = np.nanmedian(c[ring])
    # Interpolating between pixels takes a third off the noise.
    noise = 1.4826 * np.nanmedian(abs(c[ring] - level)) * 1.5
    return np.nansum(c[core] - level) / 4 / noise / np.sqrt(core.sum() / 4)
