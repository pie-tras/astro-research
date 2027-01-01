"""Check the ZTF reader of photdata against pyarrow and astropy, and time it. Exits non-zero on a mismatch.

    python ztf_validate.py data/ztf/ztf_000600_zr_c01_q1_dr24.parquet
    python ztf_validate.py --synthetic

The file is one of ZTF's bulk light curve files, from `gaiaphot ztf` or IRSA.
With --synthetic, writes a temporary synthetic DR24 Parquet file so all checks run offline.
"""
import argparse
import os
import sys
import tempfile
import time
import warnings

import astropy.units as u
import numpy as np
import pyarrow as pa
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


def make_synthetic_ztf(tmpdir, rng, n_stars=120):
    """Write a synthetic ZTF DR24 light-curve Parquet file matching IRSA's schema."""
    path = os.path.join(tmpdir, "ztf_000600_zr_c01_q1_dr24.parquet")
    objectid = np.arange(1_000_000, 1_000_000 + n_stars, dtype=np.int64)
    objra = rng.uniform(0.0, 360.0, n_stars).astype(np.float32)
    objdec = rng.uniform(-28.0, 88.0, n_stars).astype(np.float32)
    filterid = np.full(n_stars, 2, dtype=np.int32)  # zr -> band index 1 -> filterid 2
    fieldid = np.full(n_stars, 600, dtype=np.int32)
    rcid = np.zeros(n_stars, dtype=np.int32)  # c01 q1 -> rcid 0

    mag_rows, err_rows, hmjd_rows, clr_rows, flag_rows = [], [], [], [], []
    for _ in range(n_stars):
        k = int(rng.integers(10, 45))
        hmjd = np.sort(rng.uniform(58194.0, 61400.0, k)).astype(np.float64)
        mag = rng.uniform(13.5, 21.0, k).astype(np.float32)
        magerr = rng.uniform(0.005, 0.2, k).astype(np.float32)
        # Include bogus negative errors and non-zero catflags to exercise ZTF flagging.
        magerr[rng.random(k) < 0.05] = np.float32(-1.0)
        clrcoeff = rng.uniform(-0.1, 0.1, k).astype(np.float32)
        catflags = np.where(rng.random(k) < 0.15, 32768, 0).astype(np.int32)
        mag_rows.append(mag.tolist())
        err_rows.append(magerr.tolist())
        hmjd_rows.append(hmjd.tolist())
        clr_rows.append(clrcoeff.tolist())
        flag_rows.append(catflags.tolist())

    schema = pa.schema([
        ("objectid", pa.int64()),
        ("objra", pa.float32()),
        ("objdec", pa.float32()),
        ("filterid", pa.int32()),
        ("fieldid", pa.int32()),
        ("rcid", pa.int32()),
        ("mag", pa.list_(pa.float32())),
        ("magerr", pa.list_(pa.float32())),
        ("hmjd", pa.list_(pa.float64())),
        ("clrcoeff", pa.list_(pa.float32())),
        ("catflags", pa.list_(pa.int32())),
    ])
    table = pa.table(
        {
            "objectid": objectid,
            "objra": objra,
            "objdec": objdec,
            "filterid": filterid,
            "fieldid": fieldid,
            "rcid": rcid,
            "mag": mag_rows,
            "magerr": err_rows,
            "hmjd": hmjd_rows,
            "clrcoeff": clr_rows,
            "catflags": flag_rows,
        },
        schema=schema,
    )
    pq.write_table(table, path)
    return path


def run_file_checks(file_path):
    def with_astropy():
        """What one would write with pyarrow and astropy: fluxes, and times good for each star."""
        t = pq.read_table(file_path, columns=["objectid", "objra", "objdec", "hmjd", "mag", "magerr", "catflags", "clrcoeff"])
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
    fast, f = best(lambda: photdata.read_ztf(file_path))
    same = np.array_equal(f["offsets"], offsets) and all(np.array_equal(f[x], y) for x, y in [
        ("source_id", ids), ("ra", ra), ("dec", dec), ("hmjd", v["hmjd"]), ("catflags", v["catflags"]), ("clrcoeff", v["clrcoeff"])])
    check(f"columns of {len(ids)} stars and {len(t)} points that differ from pyarrow", 0 if same else 1, 0)
    check("flux vs astropy.units (relative)", np.abs(f["flux"] / flux - 1).max(), 1e-12)
    check("flux error vs astropy.units (relative)", np.abs(f["flux_err"] / err - 1).max(), 1e-12)
    check("times of every point vs astropy (s)", np.abs(f["time"] - t).max() * 86400, 0.1)
    good = (v["catflags"] == 0) & (v["magerr"] > 0)
    check("points whose flag is not ZTF's", (good != (f["flag"] == 0)).sum(), 0)

    plain, _ = best(lambda: pq.read_table(file_path), 3)
    print(f"\n{len(ids)} stars, {len(t)} points, {100 * (1 - good.mean()):.1f}% flagged")
    print(f"| photdata | pyarrow and astropy | faster | pyarrow, reading only |\n| --- | --- | --- | --- |\n| {fast:.2f} s | {slow:.2f} s | {slow / fast:.0f}x | {plain:.2f} s |")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("file", nargs="?")
    p.add_argument("--synthetic", action="store_true", help="run offline on a synthetic ZTF DR24 Parquet file")
    a = p.parse_args()
    if not a.synthetic and a.file is None:
        p.error("pass FILE.parquet or --synthetic")
    if a.synthetic and a.file is not None:
        p.error("pass FILE.parquet or --synthetic, not both")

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

    if a.synthetic:
        with tempfile.TemporaryDirectory() as tmpdir:
            run_file_checks(make_synthetic_ztf(tmpdir, rng))
    else:
        run_file_checks(a.file)

    print("\nall checks passed" if not failures else f"\n{failures} checks FAILED")
    sys.exit(bool(failures))


if __name__ == "__main__":
    main()
