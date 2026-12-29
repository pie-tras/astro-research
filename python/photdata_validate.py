"""Check photdata against astropy, and time it. Exits non-zero on a mismatch.

    python photdata_validate.py [GAIA_SOURCES.parquet] [--store STORE --dataset roman_1018] [--synthetic]

GAIA_SOURCES is the output of `gaiaphot cone` with ref_epoch, pmra and pmdec. With --store, also checks saved matches.
"""
import argparse
import warnings
import glob
import sys
import time

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord, search_around_sky
from astropy.time import Time
from astropy_healpix import HEALPix

import photdata

warnings.filterwarnings("ignore", message="ERFA")  # unknown distances

failures = 0


def check(name, worst, tol):
    global failures
    ok = bool(worst <= tol)
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:<62} {worst:.1e} (limit {tol:.0e})")


def best(f, n=3):
    t = []
    for _ in range(n):
        a = time.perf_counter()
        out = f()
        t.append(time.perf_counter() - a)
    return min(t), out


p = argparse.ArgumentParser()
p.add_argument("sources", nargs="?")
p.add_argument("--store")
p.add_argument("--dataset")
p.add_argument("--synthetic", action="store_true", help="run offline on a synthetic star field")
a = p.parse_args()
if not a.synthetic and a.sources is None:
    p.error("pass GAIA_SOURCES.parquet or --synthetic")

col = lambda t, c: np.asarray(t[c].to_numpy(zero_copy_only=False), dtype=float).copy()
if a.sources is not None and not a.synthetic:
    import pyarrow.parquet as pq

    cat = pq.read_table(a.sources)
    ra, dec, pmra, pmdec = (col(cat, c) for c in ("ra", "dec", "pmra", "pmdec"))
else:
    rng = np.random.default_rng(7)
    n_src = 5000
    dec = rng.uniform(-70.0, -69.0, n_src)
    ra = (80.42 + rng.uniform(-0.5, 0.5, n_src) / np.cos(np.radians(dec))) % 360.0
    pmra = rng.normal(0.0, 20.0, n_src)
    pmdec = rng.normal(0.0, 20.0, n_src)
    pmra[:100] = np.nan
    pmdec[:100] = np.nan
rows = []

t = np.linspace(1600, 6500, 2001)
ref = (Time(2455197.5, t, format="jd", scale="tcb").tdb - Time(2455197.5, 0, format="jd", scale="tdb")).to_value(u.day)
check("TCB to TDB vs astropy.time (s)", np.abs(photdata.tcb_to_tdb(t) - ref).max() * 86400, 1e-6)

hp = HEALPix(nside=2**29, order="nested")
slow, want = best(lambda: hp.lonlat_to_healpix(ra * u.deg, dec * u.deg))
fast, got = best(lambda: photdata.healpix29(ra, dec))
# A star within rounding of a cell's edge (0.0004 arcsec cells) may fall on either side.
check("share of order-29 cells that differ from astropy_healpix", (got != want).mean(), 1e-3)
rows.append(("order-29 HEALPix cell", "astropy_healpix", len(ra), slow, fast))

k = np.isfinite(pmra)
r, d, pr, pd = ra[k], dec[k], pmra[k], pmdec[k]


def astropy_motion():
    # Without a distance astropy assumes one, and the motion stays on the sky.
    c = SkyCoord(r * u.deg, d * u.deg, pm_ra_cosdec=pr * u.mas / u.yr, pm_dec=pd * u.mas / u.yr, obstime=Time(2017.5, format="jyear", scale="tdb"))
    return c.apply_space_motion(Time(2026.9, format="jyear", scale="tdb"))


slow, want = best(astropy_motion, 1)
fast, (gr, gd) = best(lambda: photdata.propagate(r, d, pr, pd, 9.4))
check("position after 9.4 years vs apply_space_motion (arcsec)", SkyCoord(gr * u.deg, gd * u.deg).separation(want).arcsec.max(), 1e-6)
rows.append(("proper motion over 9.4 years", "SkyCoord.apply_space_motion", len(r), slow, fast))

# Real crowding, and the same stars moved by up to 0.3 arcsec.
g = np.random.default_rng(1)
r2, d2 = ra + g.normal(0, 1e-4, len(ra)) / np.cos(np.radians(dec)), dec + g.normal(0, 1e-4, len(ra))
for radius in (1.5, 5.0):
    c1, c2 = SkyCoord(ra * u.deg, dec * u.deg), SkyCoord(r2 * u.deg, d2 * u.deg)
    slow, (i, j, s, _) = best(lambda: search_around_sky(SkyCoord(ra * u.deg, dec * u.deg), SkyCoord(r2 * u.deg, d2 * u.deg), radius * u.arcsec))
    fast, (x, y, z) = best(lambda: photdata.pairs(ra, dec, r2, d2, radius / 3600))
    o = np.lexsort((j, i))
    same = len(i) == len(x) and np.array_equal(i[o], x) and np.array_equal(j[o], y)
    check(f"pairs within {radius} arcsec that differ from search_around_sky", 0 if same else 1, 0)
    if same:
        check("their separations (arcsec)", np.abs(s.arcsec[o] - z * 3600).max(), 1e-8)
    rows.append((f"{len(x)} pairs within {radius} arcsec", "search_around_sky", len(ra), slow, fast))

if a.store:
    import pyarrow.parquet as pq

    read = lambda t, d: pq.read_table(sorted(glob.glob(f"{a.store}/{t}/{d}/*.parquet")))
    o = read("objects", "all")
    o = {c: o[c].to_numpy(zero_copy_only=False) for c in ("object_id", "dataset", "source_id", "relation", "separation")}
    gs, rs = read("sources", "gaia_dr4"), read("sources", a.dataset)
    row = lambda t: {k: v for v, k in enumerate(t["source_id"].to_pylist())}
    gi, ri = row(gs), row(rs)
    anchor = {k: gi[s] for k, s, l in zip(o["object_id"], o["source_id"], o["relation"]) if l == "anchor"}
    m = np.flatnonzero((o["relation"] == "match") & (o["dataset"] == a.dataset))
    A, B = np.array([anchor[k] for k in o["object_id"][m]]), np.array([ri[k] for k in o["source_id"][m]])
    pm = [np.nan_to_num(col(gs, c)[A]) for c in ("pm_ra", "pm_dec")]
    c = SkyCoord(col(gs, "ra")[A] * u.deg, col(gs, "dec")[A] * u.deg, pm_ra_cosdec=pm[0] * u.mas / u.yr, pm_dec=pm[1] * u.mas / u.yr,
                 obstime=Time(2017.5, format="jyear", scale="tdb")).apply_space_motion(Time(col(rs, "epoch")[0], format="jyear", scale="tdb"))
    q = SkyCoord(col(rs, "ra")[B] * u.deg, col(rs, "dec")[B] * u.deg)
    c = SkyCoord(c.ra, c.dec)
    e, n = c.spherical_offsets_to(q)
    e, n = e.arcsec, n.arcsec
    # The frame offset that was taken out is the one that explains the saved separations best.
    from scipy.optimize import least_squares
    fit = least_squares(lambda v: np.hypot(e - v[0], n - v[1]) - o["separation"][m], [np.median(e), np.median(n)], x_scale=1e-3, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    check(f"separations of {len(m)} saved matches vs astropy (arcsec)", np.abs(fit.fun).max(), 1e-6)

print("\n| Task | Compared with | sources | time | photdata | faster |\n| --- | --- | --- | --- | --- | --- |")
ms = lambda t: f"{t:.2f} s" if t >= 1 else f"{t * 1e3:.2g} ms" if t < 0.1 else f"{t * 1e3:.0f} ms"
for what, ref, n, slow, fast in rows:
    print(f"| {what} | {ref} | {n} | {ms(slow)} | {ms(fast)} | {slow / fast:.0f}x |")
print("\nall checks passed" if not failures else f"\n{failures} checks FAILED")
sys.exit(bool(failures))
