"""Measure which movers `roman_movers.py` misses. See docs/slow-movers.md.

    python -m venv .romancal && .romancal/bin/pip install romancal==1.2.0
    xargs -P 3 -n 1 .romancal/bin/python python/roman_completeness.py WORK stars < IMAGE_NAMES    # about a minute each
    python roman_completeness.py WORK bodies

`stars` adds 500 artificial stars, blurred by a mover's motion, to a real image and runs the pipeline that made MAST's
source lists. `--plain` adds none, to check that MAST's own list comes out. `bodies` puts artificial bodies on orbits,
gives each sighting the fate of a star of like brightness, mixes them into the real sightings and links everything.
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd

import roman_movers as rm

REFERENCES = "https://stpubdata.s3.us-east-1.amazonaws.com/roman/crds/references/roman/"
PIXEL = 0.109  # arcsec
KEEP = ["x_psf", "y_psf", *rm.COLUMNS]
TRIES = [30, 40, 50, 70, 100, 150, 200, 300, 500, 800]  # au


def fetch(url, path, **kw):
    if not path.exists():
        part = path.with_name(f"{path.name}.{os.getpid()}")
        part.write_bytes(rm.get(url, **kw))
        part.rename(path)
    return path


def cmd_stars(a):
    os.environ.setdefault("CRDS_PATH", str(a.work / "crds"))
    import pyarrow.parquet as pq
    import roman_datamodels.datamodels as models
    import romancal.source_catalog._source_catalog as inner
    from romancal.source_catalog.psf import add_jitter, get_gridded_psf_model
    from romancal.source_catalog.source_catalog_step import SourceCatalogStep

    def no_dust(*args, **kw):
        raise OSError("the dust map is not needed")

    inner.getreferences = no_dust
    d = a.work / "stars"
    d.mkdir(exist_ok=True)
    cat = fetch(rm.MAST, d / f"{a.image}_cat.parquet", params={"product_name": f"{a.image}_cat.parquet"})
    cal = fetch(rm.MAST, d / f"{a.image}_cal.asdf", params={"product_name": f"{a.image}_cal.asdf"})
    meta = pq.read_schema(cat).metadata
    ref = {}
    for k in ("epsf", "apcorr"):
        name = meta[f"roman.meta.ref_file.{k}".encode()].decode().removeprefix("crds://")
        ref[k] = str(fetch(REFERENCES + name, d / name))
    image = models.open(cal).copy()
    if not a.plain:
        rng = np.random.default_rng(sum(map(ord, a.image)))
        n, spots = 500, []
        while len(spots) < n:
            p = rng.uniform(40, 4048, 2)
            if all(np.hypot(*(p - q)) > 60 for q in spots):
                spots.append(p)
        t = pd.DataFrame(spots, columns=["x", "y"])
        t["mag"], t["rate"] = rng.uniform(22, 27.6, n), rng.uniform(0.8, 1.8, n)  # arcsec per hour
        epsf = models.open(ref["epsf"])
        epsf.psf = add_jitter(epsf, image)
        shape = get_gridded_psf_model(epsf)
        native = 1e-15 / float(image.meta.photometry.pixel_area) / float(image.meta.photometry.conversion_megajanskys)
        hours, half, steps = float(image.meta.exposure.exposure_time) / 3600, 15, 5
        data = np.array(image.data)
        for s, turn in zip(t.itertuples(), rng.uniform(0, 2 * np.pi, n)):
            for k in np.linspace(-0.5, 0.5, steps):
                x, y = s.x + k * s.rate * hours / PIXEL * np.cos(turn), s.y + k * s.rate * hours / PIXEL * np.sin(turn)
                i, j = round(x), round(y)
                yy, xx = np.mgrid[j - half : j + half + 1.0, i - half : i + half + 1.0]
                data[j - half : j + half + 1, i - half : i + half + 1] += np.nan_to_num(shape.evaluate(xx, yy, 1, x, y)) * 10 ** ((31.4 - s.mag) / 2.5) / steps * native
        image.data = data
        t.to_parquet(d / f"{a.image}_truth.parquet")
    step = SourceCatalogStep()
    step.get_reference_file = lambda model, kind: ref[kind]
    step.compute_skyvals = False
    out = step.process(image)
    out = next(x for x in (out if isinstance(out, (tuple, list)) else [out]) if hasattr(x, "source_catalog")).source_catalog
    pd.DataFrame({k: np.asarray(out[k]) for k in KEEP}).to_parquet(d / f"{a.image}_{'plain' if a.plain else 'found'}.parquet")
    cal.unlink()
    print(a.image, len(out), "sources, MAST has", pq.read_metadata(cat).num_rows)


def fates(work):
    """What became of each artificial star."""
    from scipy.spatial import cKDTree

    out = []
    for f in sorted((work / "stars").glob("*_truth.parquet")):
        name = f.name.removesuffix("_truth.parquet")
        t, c = pd.read_parquet(f), pd.read_parquet(f.with_name(f"{name}_found.parquet"))
        d, i = cKDTree(c[["x_psf", "y_psf"]].fillna(-999)).query(t[["x", "y"]])
        c = c.iloc[i].reset_index(drop=True)
        t["listed"] = (d < 1) & (abs(31.4 - 2.5 * np.log10(c.psf_flux.clip(lower=1)) - t.mag) < 1)
        t["kept"] = t.listed & rm.cuts(c)
        t["dx"], t["dy"], t["error_mas"], t["band"] = c.x_psf - t.x, c.y_psf - t.y, rm.position_error(c), name[-4:].upper()
        out.append(t)
    return pd.concat(out, ignore_index=True)


def taken(work, e, rng):
    """Chance that some image at another time shows a source where a mover is."""
    from scipy.spatial import cKDTree

    c = rm.outlines(e).mean(1)
    ra, dec = np.median(c, 0)
    near = np.where((abs(c[:, 0] - ra) < 0.1) & (abs(c[:, 1] - dec) < 0.1))[0]
    p = pd.concat(pd.read_parquet(work / "lists" / f"{e.name[i]}.parquet", columns=["ra_centroid", "dec_centroid"]) for i in near)
    t = cKDTree(np.c_[(p.ra_centroid - ra) * np.cos(np.radians(dec)), p.dec_centroid - dec] * 3600)
    return np.isfinite(t.query(rng.uniform(-90, 90, (20000, 2)), distance_upper_bound=rm.SAME)[0]).mean()


def cmd_bodies(a):
    rng = np.random.default_rng(11)
    e, movers = rm.images(a.work), pd.read_csv(a.work / "movers.csv")
    stars = fates(a.work)
    bins = (stars.mag * 2).round() / 2
    for what in ("listed", "kept"):
        print(f"share of artificial stars {what}\n", stars.pivot_table(index="band", columns=bins, values=what).round(2).to_string())
    blocked = taken(a.work, e, rng)
    bright = movers[movers.F146_abmag < 25.5]
    colour = {b: (bright[f"{b}_abmag"] - bright.F146_abmag).median() for b in stars.band.unique()}
    print(f"spot already taken: {blocked:.3f}; colours against F146: { {b: round(float(c), 2) for b, c in colour.items()} }")
    pool = {b: z.sort_values("mag").reset_index(drop=True) for b, z in stars.groupby("band")}
    real = rm.sightings(pd.read_parquet(a.work / "leftovers.parquet"), e)
    corners, obs, mjd = rm.outlines(e), e[rm.OBS].values, e.mjd.values
    middle, gm, n, results = np.argmin(abs(mjd - np.median(mjd))), rm.GM * 1.00134, 500, []
    centre = corners.mean(1)
    lo, hi = np.percentile(centre, 5, axis=0), np.percentile(centre, 95, axis=0)
    for run in range(a.runs):
        dist, mag = rng.choice(TRIES, n), rng.uniform(22.5, 27.3, n)
        ra, dec = rng.uniform(lo[0], hi[0], n), rng.uniform(lo[1], hi[1], n)
        ar, dr = np.radians(ra), np.radians(dec)
        u = np.c_[np.cos(dr) * np.cos(ar), np.cos(dr) * np.sin(ar), np.sin(dr)]
        r = obs[middle] + u * dist[:, None]
        sun = np.linalg.norm(r, axis=1)
        side = np.cross(u, rng.normal(size=(n, 3)))
        side /= np.linalg.norm(side, axis=1)[:, None]
        v = np.sqrt(gm / sun)[:, None] * (side * rng.uniform(0.75, 1.2, n)[:, None] + u * rng.uniform(-0.3, 0.3, n)[:, None])
        seen, visits = [[] for _ in range(n)], np.zeros(n, int)
        for j in np.where(e.band != "F213")[0]:
            band = e.band[j]
            c = np.where((abs(ra - centre[j, 0]) < 0.12) & (abs(dec - centre[j, 1]) < 0.12))[0]
            if not len(c):
                continue
            t = (mjd[j] - mjd[middle] - dist[c] * 0.0057755)[:, None]
            w = r[c] + v[c] * t - gm * r[c] / (2 * sun[c, None] ** 3) * t**2 - obs[j]
            w /= np.linalg.norm(w, axis=1)[:, None]
            x, y = np.degrees(np.arctan2(w[:, 1], w[:, 0])), np.degrees(np.arcsin(w[:, 2]))
            for i, x, y in zip(c, x, y):
                m = mag[i] + colour[band]
                if not rm.holds(corners[j], x, y):
                    continue
                visits[i] += 1
                p = pool[band]
                s = p.iloc[np.clip(p.mag.searchsorted(m) + rng.integers(-12, 13), 0, len(p) - 1)]
                if m < 27.6 and s.kept and rng.random() > blocked:
                    seen[i].append((mjd[j] - rm.DAY0, x + s.dx * PIXEL / 3600 / np.cos(np.radians(y)), y + s.dy * PIXEL / 3600, s.error_mas, *obs[j]))
        rows, owner = [], []
        for i, s in enumerate(seen):
            for q in s:
                # A body that hardly moves is taken for something that stays, as in the real filter.
                if not any(abs(o[0] - q[0]) > rm.SOON and rm.separation(o[1], o[2], q[1], q[2]) < rm.SAME for o in s):
                    rows.append(q)
                    owner.append(i)
        g, _ = rm.link(a.work, np.r_[real, np.array(rows)])
        found, others = {}, 0
        for m, d in zip(g.members, g.distance_au):
            who = [owner[k - len(real)] for k in m if k >= len(real)]
            if len(who) > len(m) / 2:
                found[max(set(who), key=who.count)] = d
            else:
                others += 1
        print(f"run {run}: {len(found)} of {n} bodies, {others} other groups")
        results.append(pd.DataFrame({"distance": dist, "sun": sun, "mag": mag, "images": visits, "found": [i in found for i in range(n)], "as": [found.get(i, np.nan) for i in range(n)]}))
    b = pd.concat(results, ignore_index=True)
    b.to_parquet(a.work / "bodies.parquet")
    far, light = pd.cut(b.distance, [0, 60, 120, 250, 1000]), pd.cut(b.mag, [22.5, 24, 25, 25.5, 26, 26.25, 26.5, 26.75, 27, 27.3])
    print("share found, by distance (au) and F146 magnitude\n", b.pivot_table(index=far, columns=light, values="found", observed=True).round(2).to_string())
    miss = abs(b["as"] - b["sun"])
    print("error of the distance, au\n", miss.groupby(far, observed=True).quantile([0.5, 0.95]).unstack().round(2).to_string())


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("work", type=Path)
    q.add_argument("step", choices=["stars", "bodies"])
    q.add_argument("image", nargs="?", help="for `stars`: name without the ending")
    q.add_argument("--plain", action="store_true")
    q.add_argument("--runs", type=int, default=5)
    args = q.parse_args()
    globals()[f"cmd_{args.step}"](args)
