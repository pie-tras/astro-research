"""Run the microlensing fit on real light curves whose nature is known.

    python lens_known.py moa DIR     # events and rejected objects of the MOA-II nine-year survey, 2 GB
    python lens_known.py tess DIR    # flares of nearby active stars seen by TESS, 60 MB

Files are downloaded to DIR once. MOA offers single light curves for only three of its fields, 3, 18
and 19, so only those are used: every candidate and rejected object, and 350 of the objects tagged "m".
"""
import argparse
import collections
import glob
import gzip
import io
import os
import random
import re
import tarfile
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

from lens_validate import VERDICTS, fit

MOA = "https://exoplanetarchive.ipac.caltech.edu/data/Contributed/MOA/"
TESS = "https://stpubdata.s3.amazonaws.com/"
PLANETS = {"gb19-R-7-7-39836": "MOA-9y-5919", "gb3-R-7-6-65303": "MOA-9y-770"}
STARS = {"AU Mic": 441420236, "YZ CMi": 266744225, "Proxima": 388857263, "EV Lac": 154101678, "AD Leo": 95431305,
         "Wolf 359": 365006789, "GJ 1243": 273589987, "UV Cet": 632499596, "V374 Peg": 283410775}


def fetch(url, path):
    if not os.path.exists(path):
        with urllib.request.urlopen(url, timeout=120) as r:
            data = r.read()
        with open(path + ".part", "wb") as f:
            f.write(data)
        os.replace(path + ".part", path)


def ipac(text):
    """Column names and rows of an IPAC table."""
    lines = text.split("\n")
    names = [c.strip() for c in next(x for x in lines if x.startswith("|")).strip("|\n ").split("|")]
    return names, [x.split() for x in lines if x and x[0] not in "\\|"]


def moa_curve(path):
    with gzip.open(path, "rt") as f:
        names, rows = ipac(f.read())
    col = lambda c: np.array([float(r[names.index(c)].replace("null", "nan")) for r in rows])
    flux, corrected = col("flux"), col("cor_flux")
    if np.isfinite(corrected).mean() > 0.5:
        flux = np.where(np.isfinite(corrected), corrected, flux)
    t, e = col("HJD"), col("flux_err")
    ok = np.array([r[names.index("included")] == "True" for r in rows]) & np.isfinite(flux) & (e > 0)
    return t[ok], flux[ok], e[ok]


def moa(folder, workers, metadata):
    if metadata is None:
        metadata = os.path.join(folder, "metadata.ipac.tar.gz")
        fetch(MOA + "bulk/metadata.ipac.tar.gz", metadata)
    with tarfile.open(metadata) as tar:
        lines = (x.decode() for m in tar if m.isfile() for x in io.BufferedReader(tar.extractfile(m)))
        names, rows = None, []
        for x in lines:
            if x[0] == "|":
                names = names or [c.strip() for c in x.strip("|\n ").split("|")]
            elif x[0] != "\\":
                r = x.split()
                if r[0] in ("3", "18", "19") and r[4] != "null":
                    rows.append(dict(zip(names, r)))
    random.seed(1)
    many = [r for r in rows if r["tag"] == "m"]
    rows = [r for r in rows if r["tag"] != "m"] + random.sample(many, min(350, len(many)))
    names = ["gb{field}-R-{chip}-{subframe}-{id}".format(**r) for r in rows]
    paths = [os.path.join(folder, n + ".ipac.gz") for n in names]
    urls = [f"{MOA}gb{r['field']}/R/{r['chip']}/{n}.ipac.gz" for r, n in zip(rows, names)]
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(fetch, urls, paths))
    with ProcessPoolExecutor(workers) as pool:
        curves = list(pool.map(moa_curve, paths, chunksize=8))
    reports = fit(curves, difference_flux=True)

    groups = collections.defaultdict(list)
    ratios, glare = [], 0
    for r, n, rep in zip(rows, names, reports):
        if rep is None:
            continue
        kind = "candidate events" if r["tag"][0] == "c" and r["tag"] != "cb" else "binary lenses" if r["tag"] == "cb" else f"rejected, tag {r['tag']}"
        groups[kind].append(rep["verdict"])
        best = min(rep["point"], rep["disc"], key=lambda f: f["chi2"])
        glare += r["tag"] == "j" and rep["verdict"] == "lens" and 6030 < best["t0"] < 6060
        if n in PLANETS:
            d = rep["disc"]
            print(f"{PLANETS[n]}: {rep['verdict']}, te {d['te']:.3f} d, rho {d['rho']:.2f}")
        te, u0 = r["pspl_tE"], r["pspl_u0"]
        if r["tag"] == "c" and te != "null" and 0.001 < abs(float(u0)) < 1:
            ratios.append(rep["point"]["te"] / float(te))
    show(groups)
    print(f"tag j called lens within the same month: {glare}")
    ratios = np.abs(np.array(ratios) - 1)
    print(f"te against MOA's own point-lens fits, {len(ratios)} events: median difference {np.median(ratios):.1e}, "
          f"{100 * np.mean(ratios < 1e-3):.0f}% within 0.1%")


def tess_flares(path):
    """Light curves of one day either side of each flare, with other flares cut out."""
    from astropy.io import fits
    from scipy.ndimage import median_filter

    d = fits.getdata(path, 1)
    ok = (d["QUALITY"] == 0) & np.isfinite(d["PDCSAP_FLUX"])
    t, f = d["TIME"][ok].astype(float), d["PDCSAP_FLUX"][ok].astype(float)
    f /= np.median(f)
    calm, quiet = f, np.ones(len(f), bool)
    for _ in range(4):
        base = median_filter(calm, 361)  # half a day
        r = f - base
        s = 1.4826 * np.median(np.abs(r[quiet] - np.median(r[quiet])))
        high = r > 3 * s
        calm, quiet = np.where(high, base, f), ~high
    peaks = np.flatnonzero((r[1:-1] > 8 * s) & (r[1:-1] >= r[:-2]) & (r[1:-1] >= r[2:])) + 1
    used, out = [], []
    for i in peaks[np.argsort(-r[peaks])]:
        away = np.abs(t - t[i])
        if all(abs(t[i] - t[j]) > 0.4 for j in used):
            used.append(i)
            if (away < 1).sum() > 1000 and (away < 0.05).sum() > 60:
                k = (away < 1) & ~(high & (away > 0.125))
                out.append((t[k], 1 + r[k], np.full(k.sum(), s)))
    return out


def tess(folder, workers):
    def files(a):
        i = f"{a[0]:016d}"
        prefix = f"tess/public/tid/s{a[1]:04d}/{i[:4]}/{i[4:8]}/{i[8:12]}/{i[12:]}/"
        with urllib.request.urlopen(f"{TESS}?list-type=2&prefix={prefix}", timeout=60) as r:
            return re.findall("<Key>([^<]*-s_lc.fits)", r.read().decode())

    with ThreadPoolExecutor(16) as pool:
        if not glob.glob(folder + "/*_lc.fits"):
            keys = [k for x in pool.map(files, [(s, n) for s in STARS.values() for n in range(1, 75)]) for k in x]
            list(pool.map(lambda k: fetch(TESS + k, os.path.join(folder, os.path.basename(k))), keys))
    ids = {f"{i:016d}" for i in STARS.values()}
    paths = [p for p in sorted(glob.glob(folder + "/*_lc.fits")) if os.path.basename(p).split("-")[2] in ids]
    with ProcessPoolExecutor(workers) as pool:
        curves = [c for x in pool.map(tess_flares, paths) for c in x]
    rng = np.random.default_rng(1)
    start = rng.integers(6, size=len(curves))
    show({
        "flares, every 2 min": [r["verdict"] for r in fit(curves)],
        "the same, every 12 min": [r["verdict"] for r in fit([tuple(a[s::6] for a in c) for s, c in zip(start, curves)])],
    })


def show(groups):
    print(f"{'':28}{'n':>6}" + "".join(f"{v:>9}" for v in VERDICTS))
    for k in sorted(groups):
        c = collections.Counter(groups[k])
        print(f"{k:28}{len(groups[k]):>6}" + "".join(f"{c[v]:>9}" for v in VERDICTS))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("survey", choices=["moa", "tess"])
    p.add_argument("folder")
    p.add_argument("--metadata", help="MOA's metadata.ipac.tar.gz, if already downloaded")
    a = p.parse_args()
    os.makedirs(a.folder, exist_ok=True)
    workers = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    if a.survey == "tess":
        tess(a.folder, workers)
    else:
        moa(a.folder, workers, a.metadata)
