"""Check the ZTF reader of photdata against pyarrow and astropy, and time it. Exits non-zero on a mismatch.

    python ztf_validate.py data/ztf/ztf_000600_zr_c01_q1_dr24.parquet

The file is one of ZTF's bulk light curve files, from `gaiaphot ztf` or IRSA.
"""
import argparse
import sys
import time
import warnings

import astropy.units as u
import numpy as np
import pyarrow.parquet as pq
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

import photdata

warnings.filterwarnings("ignore")
# The Earth's rotation is not needed to a millisecond, so do not go looking for new tables of it.
iers.conf.auto_download = False
iers.conf.iers_degraded_accuracy = "warn"

failures = 0


def check(name, worst, tol):
    global failures
    ok = bool(worst <= tol)
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:<72} {worst:.1e} (limit {tol:.0e})")


def best(f, n=3):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        out = f()
        t.append(time.perf_counter() - a)
    return min(t), out


p = argparse.ArgumentParser()
p.add_argument("file")
a = p.parse_args()

palomar = EarthLocation.from_geodetic(-116.8597 * u.deg, 33.3573 * u.deg, 1712 * u.m)
epoch = Time(2455197.5, 0, format="jd", scale="tdb")

# Times, for stars all over the sky and nights over the whole survey. ZTF's own times are heliocentric UTC.
rng = np.random.default_rng(3)
utc = Time(np.sort(rng.uniform(58194, 61400, 200)), format="mjd", scale="utc", location=palomar)
to_tdb = to_utc = 0.0
for ra, dec in zip(rng.uniform(0, 360, 30), np.degrees(np.arcsin(rng.uniform(-0.5, 1, 30)))):
    star = SkyCoord(ra * u.deg, dec * u.deg)
    helio = (utc + utc.light_travel_time(star, "heliocentric")).utc.mjd
    bary = (utc.tdb + utc.light_travel_time(star, "barycentric") - epoch).to_value(u.day)
    to_tdb = max(to_tdb, np.abs(photdata.heliocentric_to_tdb(helio, ra, dec) - bary).max() * 86400)
    to_utc = max(to_utc, np.abs(photdata.heliocentric_to_utc(helio, ra, dec) - utc.mjd).max() * 86400)
check("heliocentric UTC to barycentric TDB vs astropy (s)", to_tdb, 0.1)
check("heliocentric UTC back to the ground vs astropy (s)", to_utc, 0.2)


def with_astropy():
    """What one would write with pyarrow and astropy: fluxes, and times good for each star."""
    t = pq.read_table(a.file, columns=["objectid", "objra", "objdec", "hmjd", "mag", "magerr", "catflags", "clrcoeff"])
    lists = {c: t[c].combine_chunks() for c in ("hmjd", "mag", "magerr", "catflags", "clrcoeff")}
    offsets = lists["mag"].offsets.to_numpy()
    v = {c: x.values.to_numpy() for c, x in lists.items()}
    flux = (v["mag"].astype(float) * u.ABmag).to_value(u.uJy)
    err = flux * v["magerr"].astype(float) * (0.4 * np.log(10))
    ra, dec = t["objra"].to_numpy().astype(float), t["objdec"].to_numpy().astype(float)
    # The Sun moves slowly around the barycentre, and TDB around TT: astropy once a day, and straight lines in between.
    # Asking astropy for the TDB of every point takes 50 s more.
    grid = np.arange(np.floor(v["hmjd"].min()), v["hmjd"].max() + 2)
    sun = get_body_barycentric("sun", Time(grid, format="mjd", scale="utc")).xyz.to_value(u.lightyear).T * 365.25
    days = Time(grid, format="mjd", scale="utc")
    late = (days.tdb.jd2 - days.tt.jd2) + (days.tdb.jd1 - days.tt.jd1)
    n = np.repeat(SkyCoord(ra * u.deg, dec * u.deg).cartesian.xyz.value.T, np.diff(offsets), axis=0)
    when = Time(v["hmjd"], format="mjd", scale="utc").tt
    when = (when.jd1 - 2455197.5) + when.jd2 + np.interp(v["hmjd"], grid, late)
    light = sum(np.interp(v["hmjd"], grid, sun[:, k]) * n[:, k] for k in range(3))
    return offsets, flux, err, when + light, v, t["objectid"].to_numpy(), ra, dec


slow, (offsets, flux, err, t, v, ids, ra, dec) = best(with_astropy)
fast, f = best(lambda: photdata.read_ztf(a.file))
same = np.array_equal(f["offsets"], offsets) and all(np.array_equal(f[x], y) for x, y in [
    ("source_id", ids), ("ra", ra), ("dec", dec), ("hmjd", v["hmjd"]), ("catflags", v["catflags"]), ("clrcoeff", v["clrcoeff"])])
check(f"columns of {len(ids)} stars and {len(t)} points that differ from pyarrow", 0 if same else 1, 0)
check("flux vs astropy.units (relative)", np.abs(f["flux"] / flux - 1).max(), 1e-12)
check("flux error vs astropy.units (relative)", np.abs(f["flux_err"] / err - 1).max(), 1e-12)
check("times of every point vs astropy (s)", np.abs(f["time"] - t).max() * 86400, 0.1)
good = (v["catflags"] == 0) & (v["magerr"] > 0)
check("points whose flag is not ZTF's", (good != (f["flag"] == 0)).sum(), 0)

plain, _ = best(lambda: pq.read_table(a.file), 3)
print(f"\n{len(ids)} stars, {len(t)} points, {100 * (1 - good.mean()):.1f}% flagged")
print(f"| photdata | pyarrow and astropy | faster | pyarrow, reading only |\n| --- | --- | --- | --- |\n| {fast:.2f} s | {slow:.2f} s | {slow / fast:.0f}x | {plain:.2f} s |")
print("\nall checks passed" if not failures else f"\n{failures} checks FAILED")
sys.exit(bool(failures))
