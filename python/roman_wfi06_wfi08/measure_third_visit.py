#!/usr/bin/env python3
"""Measures stars in the third visit of the LMC field: F146 images of Roman program 1006, 9-10 November 2026.

It asks MAST which images cover the stars, downloads one image at a time per process, measures every
star with two aperture sizes, and deletes the image again. 288 images take about 5 minutes with 6 processes.

  python measure_third_visit.py --stars findings/roman_lmc_wfi06_wfi08_two_visit_ebs.csv \\
      --sources run_wfi06/sources.parquet run_wfi08/sources.parquet --out third_visit.parquet

--sources are the star lists of `diffphot`. They supply comparison stars, which set the level of each image,
and ordinary stars to test against. Needs asdf, gwcs, photutils and matplotlib.
"""
import argparse
import csv
import io
import re
import tempfile
import time
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

MAST = "https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
IMAGES = "https://stpubdata.s3.amazonaws.com/roman/public/1006/L2/"
EDGE = 12  # pixels


def images_with(ra, dec):
    """Names of the F146 images whose outline holds at least one of the stars."""
    from matplotlib.path import Path as Outline
    query = ("select top 50000 s_region, access_url from ivoa.obscore where obs_collection='ROMAN' "
             "and obs_id like 'r01006%f146%' and access_url like '%_cal.asdf'")
    url = MAST + "?" + urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query))
    names = set()
    for row in csv.DictReader(io.StringIO(urllib.request.urlopen(url, timeout=120).read().decode())):
        corners = np.array(re.findall(r"-?\d+\.?\d*", row["s_region"]), float).reshape(-1, 2)
        if Outline(corners).contains_points(np.c_[ra, dec]).any():
            names.add(row["access_url"].rsplit("/", 1)[-1])
    return sorted(names)


def pick(sources, seed=1):
    """Bright lonely comparison stars, and ordinary stars as faint as the ones we test."""
    rng = np.random.default_rng(seed)
    s = pd.read_parquet(sources)
    mag = 23.9 - 2.5 * np.log10(s.ref_flux.to_numpy())
    xy = np.c_[s.ra * np.cos(np.radians(s.dec.median())), s.dec] * 3600
    bright = np.flatnonzero((mag > 18.8) & (mag < 21))
    bright = bright[cKDTree(xy).query(xy[bright], k=2)[0][:, 1] > 0.8]
    faint = np.flatnonzero((mag > 22.2) & (mag < 25))
    parts = []
    for role, index, most in (("comparison", bright, 900), ("ordinary", faint, 250)):
        index = rng.choice(index, min(most, len(index)), replace=False)
        parts.append(s.iloc[index][["source_id", "ra", "dec", "ref_flux"]].assign(role=role))
    return pd.concat(parts)


def measure(name, stars):
    import asdf
    from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture, aperture_photometry
    warnings.simplefilter("ignore")
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / name
        for attempt in range(3):
            try:
                urllib.request.urlretrieve(IMAGES + name, path)
                break
            except OSError:
                if attempt == 2:
                    raise
                time.sleep(2)
        with asdf.open(path) as file:
            roman = file["roman"]
            x, y = (np.asarray(v, float) for v in roman["meta"]["wcs"].invert(
                stars.ra.to_numpy(), stars.dec.to_numpy(), with_bounding_box=False))
            data, dq = np.asarray(roman["data"]).astype(float), np.asarray(roman["dq"])
            exposure = roman["meta"]["exposure"]
            mjd = (float(exposure["start_time"].mjd) + float(exposure["end_time"].mjd)) / 2
    height, width = data.shape
    on = np.isfinite(x) & (x > EDGE) & (x < width - EDGE) & (y > EDGE) & (y < height - EDGE)
    at = np.c_[x[on], y[on]]
    sky = ApertureStats(data, CircularAnnulus(at, 5, 8)).median
    out = stars.loc[on, ["source_id", "role", "ref_flux"]].assign(
        image=name, detector=re.search(r"wfi\d\d", name)[0], mjd_utc=mjd, x=x[on], y=y[on])
    for column, radius in (("flux15", 1.5), ("flux20", 2.0)):
        aperture = CircularAperture(at, radius)
        out[column] = np.asarray(aperture_photometry(data, aperture)["aperture_sum"]) - sky * aperture.area
    bad = aperture_photometry(((dq & 1) > 0).astype(float), CircularAperture(at, 2.0))["aperture_sum"]
    return out[np.asarray(bad) == 0]


def level(t, column):
    """Divides each image by the median of its comparison stars, twice, so that a star's own mean drops out."""
    value = t[column] / t.ref_flux
    for own in (False, True):
        c = pd.DataFrame(dict(image=t.image, star=t.source_id, v=value))[t.role == "comparison"]
        if own:
            c["v"] /= c.groupby("star").v.transform("median")
        value = value / t.image.map(c.groupby("image").v.median())
    return value


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stars", required=True, help="CSV with source_id, ra, dec")
    p.add_argument("--sources", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--processes", type=int, default=6)
    p.add_argument("--limit", type=int, help="only the first images, for a trial")
    a = p.parse_args()
    targets = pd.read_csv(a.stars)[["source_id", "ra", "dec"]].assign(role="target")
    every = pd.concat([pd.read_parquet(s, columns=["source_id", "ref_flux"]) for s in a.sources])
    targets = targets.merge(every.drop_duplicates("source_id"), on="source_id")
    others = pd.concat([pick(s) for s in a.sources])
    others = others[~others.source_id.isin(targets.source_id)]
    stars = pd.concat([targets, others]).drop_duplicates("source_id").reset_index(drop=True)
    names = images_with(targets.ra, targets.dec)[:a.limit]
    print(f"{len(names)} images, {len(targets)} stars to test, {len(others)} others")
    with ProcessPoolExecutor(a.processes) as pool:
        t = pd.concat(pool.map(partial(measure, stars=stars), names), ignore_index=True)
    for c in ("flux15", "flux20"):
        t["rel" + c[-2:]] = level(t, c)
    t.to_parquet(a.out, index=False)
    counts = t[t.role == "target"].groupby("source_id").size()
    print(f"{len(t)} measurements; images per tested star: {counts.min()} to {counts.max()}")


if __name__ == "__main__":
    main()
