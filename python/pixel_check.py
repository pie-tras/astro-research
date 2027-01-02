"""Do the raw pixels confirm the one-CCD dips of `gaiaphot ccd-events`? Needs fsspec and aiohttp.

    python pixel_check.py --files 10 --seed 2

Takes random pieces of Gaia DR4's epoch images (stars of G = 13 to 16) and the published per-CCD fluxes of the same transits. A dip is
confirmed if the light summed over the window, against the median of the star's other CCDs in that transit, fell by
at least half as much as the published flux. Then puts artificial dips into both and counts how many are confirmed.
Each file is about 100 MB of download.
"""
import argparse
import random
import warnings
from concurrent.futures import ThreadPoolExecutor

import fsspec
import numpy as np
import pyarrow.parquet as pq

import gaiaphot

BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/"
IMAGES, FLUXES = "EpochImageGoldenSample/", "EpochPhotometryCcdGoldenSample/"
WINDOW = 18 * 12 * 4.42  # samples, pixels per sample, seconds: from background per pixel and second to the whole window
RELIABLE = slice(2, 7)  # AF4 to AF8. The real background is lower in AF2 and AF3, and AF9 has a neighbour on one side only.


def listing(product):
    with fsspec.open(BASE + product + "_data_file_sizes.txt", "rt") as f:
        return [line.split()[0].removeprefix("./") for line in f]


def ids(path):
    """Source identifiers that a file can hold, from its region."""
    region = path.split("region=")[1].split("/")[0]
    pixel = int(region[0], 12)
    for digit in region[1:]:
        pixel = pixel * 4 + int(digit)
    shift = 35 + 2 * (12 - (len(region) - 1))
    return pixel << shift, ((pixel + 1) << shift) - 1


def table(path, block):
    return pq.ParquetFile(fsspec.open(BASE + path, block_size=block << 20).open())


def lists(t, name, width):
    return t[name].combine_chunks().flatten().to_numpy(zero_copy_only=False).reshape(-1, width)


def piece(job):
    path, flux_files, pick = job
    p = table(IMAGES + path, 16)
    t = p.read_row_group(pick % p.metadata.num_row_groups,
                         columns=["source_id", "transit_id", "g_class", "af19_samples", "background", "ccd_row"])
    t = t.filter(t["g_class"].to_numpy() == 2).combine_chunks()
    a = t["af19_samples"].chunk(0)
    outer, inner, values = a.offsets.to_numpy(), a.values.offsets.to_numpy(), a.values.values.to_numpy(zero_copy_only=False)
    light = np.full((len(t), 8, 18), np.nan)
    for i in np.flatnonzero(np.diff(outer) == 9):  # row 4 of the focal plane has no AF9
        s = inner[outer[i] + 1 : outer[i] + 10]
        if (np.diff(s) == 18).all():
            light[i] = values[s[0] : s[-1]].reshape(8, 18)
    light, back, row = light.sum(2), lists(t, "background", 10)[:, 2:] * WINDOW, t["ccd_row"].to_numpy()
    where = {k: i for i, k in enumerate(zip(t["source_id"].to_pylist(), t["transit_id"].to_pylist()))}
    if not where:
        return None
    lo, hi = min(where)[0], max(where)[0]
    out = []
    for f in flux_files:
        if ids(f)[0] > hi or ids(f)[1] < lo:
            continue
        p = table(FLUXES + f, 4)
        for g in range(p.metadata.num_row_groups):
            s = p.metadata.row_group(g).column(1).statistics
            if s.min > hi or s.max < lo:
                continue
            c = p.read_row_group(g, columns=["source_id", "transit_id", "af_flux", "af_flux_error", "ccd_acq_flags",
                                             "ccd_proc_flags", "phot_ccd_proc_flags"])
            c = c.filter((c["source_id"].to_numpy() >= lo) & (c["source_id"].to_numpy() <= hi))
            if not len(c):
                continue
            acq, proc, phot = (lists(c, n, w).astype(int) for n, w in
                               (("ccd_acq_flags", 10), ("ccd_proc_flags", 20), ("phot_ccd_proc_flags", 12)))
            flux = lists(c, "af_flux", 9).astype(float)
            # the quality cuts of ccd.rs
            bad = (acq[:, 1:] & 0xBF) | (proc[:, 1:10] & 0x1FFF) | (proc[:, 11:] & 0x1BF) | (phot[:, 1:10] & 0x17F)
            flux[(bad != 0) | ~(flux > 0)] = np.nan
            flux[:, 0] = np.nan
            at = np.array([where.get(k, -1) for k in zip(c["source_id"].to_pylist(), c["transit_id"].to_pylist())])
            m = at >= 0
            at = at[m]
            out.append((c["source_id"].to_numpy()[m], flux[m], lists(c, "af_flux_error", 9)[m].astype(float), light[at], back[at], row[at]))
    if not out:
        return None
    out = [np.concatenate(x) for x in zip(*out)]
    order = np.argsort(out[0], kind="stable")
    return [x[order] for x in out]


def others(a):
    return np.stack([np.nanmedian(np.delete(a, j, 1), 1) for j in range(8)], 1)


def change(light, back, row, usual=None):
    """Light in each CCD against the others of the transit, as a share of the star's. CCDs differ a little, by row."""
    x = (light - others(light)) / (others(light) - others(back))
    if usual is None:
        usual = np.stack([np.nanmedian(x[row == r], 0) for r in range(1, 8)])
    return x - usual[row - 1], usual


def dips(sid, flux, err):
    """Transit, CCD and height of the dips in one CCD whose neighbours are quiet."""
    stars = np.array([0], dtype=np.int64) if len(sid) == 0 else np.r_[0, np.flatnonzero(np.diff(sid)) + 1, len(sid)].astype(np.int64)
    e, _ = gaiaphot.single_events(flux.ravel(), err.ravel(), np.arange(len(sid) + 1) * 9, stars, 2)
    start, width, height, chi2 = e[1].astype(int), e[2], e[4], e[6]
    q = (width == 1) & (chi2 < 2.5) & (height < 0)
    return start[q] // 9, start[q] % 9 - 1, height[q]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--files", type=int, default=5)
    p.add_argument("--seed", type=int, default=2)
    a = p.parse_args()
    warnings.filterwarnings("ignore", "All-NaN|Mean of empty|invalid value|divide by zero")
    random.seed(a.seed)
    flux_files = listing(FLUXES)
    jobs = [(f, flux_files, random.randrange(9)) for f in random.sample(listing(IMAGES), a.files)]
    with ThreadPoolExecutor(5) as pool:
        parts = [part for part in pool.map(piece, jobs) if part is not None]
    if not parts:
        raise SystemExit("no matching sources found")
    # A star can be in two pieces only if one file was cut there; its identifier then appears in two runs.
    sid, flux, err, light, back, row = (np.concatenate(x) for x in zip(*parts))
    fell, usual = change(light, back, row)
    reliable = np.isfinite(flux[:, 1:][:, RELIABLE]) & np.isfinite(fell[:, RELIABLE])
    print(f"{np.isfinite(flux).sum()} fluxes, {reliable.sum()} in AF4 to AF8 with pixels")
    t, c, h = dips(sid, flux, err)
    f = fell[t, c]
    inner = (c >= RELIABLE.start) & (c < RELIABLE.stop) & np.isfinite(f)
    print("published dips        AF4 to AF8   confirmed    other CCDs   confirmed")
    for lo, hi in ((0.03, 0.05), (0.05, 0.1), (0.1, 1)):
        m = (-h >= lo) & (-h < hi)
        n = [(m & s & np.isfinite(f)).sum() for s in (inner, ~inner)] + [(m & s & (f < 0.5 * h)).sum() for s in (inner, ~inner)]
        print(f"  {lo:4.0%} to {hi:4.0%}{n[0]:15}{n[2]:12}{n[1]:14}{n[3]:12}")

    rng = np.random.default_rng(a.seed)
    good = reliable
    mag = 25.6237 - 2.5 * np.log10(np.nanmedian(flux, 1))
    print("artificial dips in AF4 to AF8: found, and of those confirmed")
    print("       " + "".join(f"G {m} to {m + 1}".rjust(16) for m in (13, 14, 15)))
    for depth in (0.03, 0.05, 0.1, 0.2, 0.5):
        rows = np.flatnonzero((np.isfinite(flux).sum(1) >= 6) & good.any(1))
        rows = rng.choice(rows, min(20000, len(rows)), replace=False)
        ccd = np.array([rng.choice(np.flatnonzero(good[r])) for r in rows]) + RELIABLE.start
        f2, l2 = flux.copy(), light[rows].copy()
        f2[rows, ccd + 1] *= 1 - depth
        k = np.arange(len(rows))
        l2[k, ccd] -= depth * (l2[k, ccd] - back[rows, ccd])
        now = change(l2, back[rows], row[rows], usual)[0]
        t, c, h = dips(sid, f2, err)
        at = np.full(len(sid), -1)
        at[rows] = k
        i = at[t]
        m = (i >= 0) & (ccd[i] == c)
        i, h = i[m], h[m]
        ok = now[i, ccd[i]] < 0.5 * h
        g = mag[rows]
        print(f"  {depth:4.0%} " + "".join(
            f"{((g[i] >= b) & (g[i] < b + 1)).sum() / ((g >= b) & (g < b + 1)).sum():.0%}, {ok[(g[i] >= b) & (g[i] < b + 1)].mean():.0%}".rjust(16)
            for b in (13, 14, 15)))
