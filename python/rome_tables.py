"""Put ROME/REA light curves of chosen stars into the common photometry tables.

    python rome_tables.py --stars stars.csv --cache DIR --store data/store --section NAME

`stars.csv` needs the columns rome_id, ra and dec. The light curves come from the data centre in Heidelberg, one request
per star of about 1 to 5 s, and are kept in the cache. ROME/REA is Street et al. 2024, PASP 136, 064501, under the
licence CC BY-SA 4.0.

Times there are heliocentric UTC. They are moved to TDB; the Sun's distance from the barycentre, up to 5 s, is not corrected.
"""
import argparse
import csv
import os
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.io.votable import parse
from astropy_healpix import HEALPix

URL = "https://dc.zah.uni-heidelberg.de/rome/q/sdl/dlget?ID=rome/ts/{}"
EPOCH = 2455197.5
TDB_UTC = 69.184 / 86400  # since 2017
BANDS = {"i": 754.5, "r": 621.5, "g": 477.0}


def fetch(rome_id, cache):
    path = os.path.join(cache, f"{rome_id}.vot")
    if not os.path.exists(path):
        with urllib.request.urlopen(URL.format(rome_id), timeout=120) as r:
            data = r.read()
        if b"</VOTABLE>" not in data:
            raise OSError(f"{rome_id}: the answer is cut off")
        with open(path + ".part", "wb") as f:
            f.write(data)
        os.replace(path + ".part", path)
    return path


def curve(path):
    """{band: (time, mag, error)} in time order; time in TDB days since JD 2455197.5."""
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tables = list(parse(path).iter_tables())
    for band, table in zip(BANDS, tables):
        a = table.array
        t, m, e = (np.ma.filled(np.ma.asarray(a[c], dtype=float), np.nan) for c in ("obs_time", "phot", "phot_err"))
        good = np.isfinite(t) & np.isfinite(m) & (m > 5) & (e > 0)
        order = np.argsort(t[good])
        out[band] = t[good][order] - EPOCH + TDB_UTC, m[good][order], e[good][order]
    return out


def write(store, table, section, columns, sort):
    t = pa.table(columns)
    t = t.sort_by([(c, "ascending") for c in sort])
    meta = {"format_version": "2", "table": table, "dataset": "rome", "section": section, "software": "rome_tables.py 1"}
    path = os.path.join(store, table, "rome", section + ".parquet")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pq.write_table(t.replace_schema_metadata(meta), path + ".part")
    os.replace(path + ".part", path)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--stars", "--cache", "--store", "--section"):
        p.add_argument(name, required=True)
    a = p.parse_args()
    os.makedirs(a.cache, exist_ok=True)
    with open(a.stars) as f:
        stars = {int(r["rome_id"]): (float(r["ra"]), float(r["dec"])) for r in csv.DictReader(f)}
    with ThreadPoolExecutor(4) as pool:
        paths = list(pool.map(lambda s: fetch(s, a.cache), stars))
    rows, mean = {k: [] for k in ("source_id", "band", "time", "flux", "flux_err")}, {}
    for star, path in zip(stars, paths):
        for band, (t, m, e) in curve(path).items():
            flux = 10 ** ((23.9 - m) / 2.5)
            if band == "i" and len(t):
                mean[star] = float(np.median(flux))
            for name, v in zip(rows, ([star] * len(t), [band] * len(t), t, flux, flux * e * np.log(10) / 2.5)):
                rows[name].extend(v)
    n = len(rows["time"])
    write(a.store, "measurements", a.section, {
        "dataset": pa.array(["rome"] * n), "source_id": pa.array(rows["source_id"], pa.int64()), "band": pa.array(rows["band"]),
        "time": pa.array(rows["time"], pa.float64()), "flux": pa.array(rows["flux"], pa.float64()),
        "flux_err": pa.array(rows["flux_err"], pa.float64()), "flag": pa.array(np.zeros(n, np.int32)),
        "exposure_id": pa.nulls(n, pa.int64())}, ["source_id", "band", "time"])
    ids = list(stars)
    ra, dec = np.array([stars[i] for i in ids]).T
    import astropy.units as u
    pixel = HEALPix(2**29, order="nested").lonlat_to_healpix(ra * u.deg, dec * u.deg)
    empty = pa.nulls(len(ids), pa.float64())
    columns = {"dataset": pa.array(["rome"] * len(ids)), "source_id": pa.array(ids, pa.int64()), "healpix29": pa.array(pixel, pa.int64()),
               "ra": pa.array(ra), "dec": pa.array(dec), "epoch": pa.array(np.full(len(ids), 2018.5)),
               "ra_err": pa.array(np.full(len(ids), 50.0)), "dec_err": pa.array(np.full(len(ids), 50.0))}
    columns |= {c: empty for c in ("pm_ra", "pm_dec", "pm_ra_err", "pm_dec_err", "parallax", "parallax_err")}
    columns |= {"band": pa.array(["i"] * len(ids)), "ref_flux": pa.array([mean.get(i) for i in ids], pa.float64()), "ref_flux_err": empty}
    write(a.store, "sources", a.section, columns, ["healpix29"])
    b = len(BANDS)
    write(a.store, "bands", "all", {
        "dataset": pa.array(["rome"] * b), "band": pa.array(list(BANDS)), "wavelength_nm": pa.array(list(BANDS.values())),
        "native_unit": pa.array(["mag"] * b), "ujy_per_native": pa.nulls(b, pa.float64()), "scale_error": pa.nulls(b, pa.float64())}, ["band"])
    print(f"{len(ids)} stars, {n} measurements")


if __name__ == "__main__":
    main()
