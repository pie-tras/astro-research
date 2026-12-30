"""Check every gaiaphot kernel against astropy on identical inputs. Exits non-zero on a mismatch.

    python validate.py [CATALOG.parquet] [--epochs EPOCHS.parquet] [--synthetic]
"""
import argparse
import sys

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.stats import sigma_clipped_stats
from astropy.timeseries import BoxLeastSquares, LombScargle

import gaiaphot
from common import ZP, load, synthetic

failures = 0


def check(name, got, want, tol, relative=False):
    global failures
    got, want = np.asarray(got, float), np.asarray(want, float)
    same_nan = np.array_equal(np.isnan(got), np.isnan(want))
    d = np.abs(got - want)
    if relative:
        d = d / np.abs(want)
    worst = np.nanmax(d) if d.size and not np.all(np.isnan(d)) else 0.0
    ok = same_nan and got.shape == want.shape and worst <= tol
    failures += not ok
    kind = "relative" if relative else "absolute"
    print(f"{'ok  ' if ok else 'FAIL'} {name:<58} n={got.size:<8} max {kind} diff {worst:.1e} (limit {tol:.0e})")


p = argparse.ArgumentParser()
p.add_argument("catalog", nargs="?")
p.add_argument("--epochs")
p.add_argument("--synthetic", action="store_true", help="run offline without a Gaia catalogue file")
a = p.parse_args()
if not a.synthetic and a.catalog is None:
    p.error("pass CATALOG.parquet or --synthetic")

if a.catalog is not None and not a.synthetic:
    import pyarrow.parquet as pq

    print("Gaia catalogue sources")
    cat = pq.read_table(a.catalog)
    col = lambda c: np.asarray(cat[c].to_numpy(zero_copy_only=False), dtype=float).copy()
    for band in ("g", "bp", "rp"):
        f, e = col(f"phot_{band}_mean_flux"), col(f"phot_{band}_mean_flux_error")
        m, me = gaiaphot.flux_to_mag(f, e, ZP[band])
        q = f * u.electron / u.s
        with np.errstate(invalid="ignore"):
            ref = q.to(u.mag(u.electron / u.s)).value + ZP[band]
        check(f"{band} magnitude vs astropy.units", m, ref, 1e-13)
        # A magnitude and its error do not exist for the few BP/RP fluxes that are not positive.
        check(f"{band} magnitude error vs 2.5/ln10 * err/flux", me, np.where(f > 0, 2.5 / np.log(10) * e / f, np.nan),
              1e-14, relative=True)
        published = col(f"phot_{band}_mean_mag")
        has = np.isfinite(published) & np.isfinite(f)  # DR4 has some G magnitudes without a flux
        check(f"{band} magnitude vs the published column (float32)", m[has], published[has], 4e-6)
    ra, dec = col("ra"), col("dec")
else:
    print("Synthetic catalogue sources")
    rng = np.random.default_rng(1)
    n_cat = 5000
    for band in ("g", "bp", "rp"):
        f = 10.0 ** rng.uniform(1.5, 6.5, n_cat)
        e = f * rng.uniform(1e-4, 0.05, n_cat)
        f[:10], f[10:20] = -10.0, np.nan
        m, me = gaiaphot.flux_to_mag(f, e, ZP[band])
        q = f * u.electron / u.s
        with np.errstate(invalid="ignore"):
            ref = q.to(u.mag(u.electron / u.s)).value + ZP[band]
        check(f"{band} magnitude vs astropy.units", m, ref, 1e-13)
        check(f"{band} magnitude error vs 2.5/ln10 * err/flux", me, np.where(f > 0, 2.5 / np.log(10) * e / f, np.nan),
              1e-14, relative=True)
    ra = rng.uniform(0.0, 360.0, n_cat)
    dec = np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, n_cat)))
sep = SkyCoord(ra[0] * u.deg, dec[0] * u.deg).separation(SkyCoord(ra * u.deg, dec * u.deg)).deg
check("separation vs SkyCoord.separation (deg)", gaiaphot.separation(ra[0], dec[0], ra, dec), sep, 1e-13)

sets = [
    ("synthetic light curves, Gaia-like sampling (direct sums)", synthetic(200)),
    ("synthetic light curves, 200-1500 epochs (FFT)", synthetic(12, seed=2, epochs=(200, 1500))),
]
if a.epochs:
    sets.append(("Gaia DR4 epoch photometry", load(a.epochs, 200)))
for title, (t, f, e, off) in sets:
    print(title)
    FMAX = 10.0
    s = gaiaphot.summarize(t, f, e, off, ZP["g"], FMAX)
    clip_ref, power_diff, peaks, bls_got, bls_ref = [], [], [], [], []
    for i in range(len(off) - 1):
        r = slice(off[i], off[i + 1])
        ti, m = t[r].copy(), ZP["g"] - 2.5 * np.log10(f[r])
        me = 2.5 / np.log(10) * e[r] / f[r]
        clip_ref.append(sigma_clipped_stats(m, sigma=3, maxiters=5))
        if len(ti) < 5:
            continue
        ls = LombScargle(ti, m, me)
        if i < 40:
            freq = ls.autofrequency(maximum_frequency=FMAX)
            # 'cython' evaluates the same sums exactly; astropy's default 'fast' approximates them.
            ref = ls.power(freq, method="cython", assume_regular_frequency=True)
            got = gaiaphot.lombscargle(ti, m, me, freq[0], freq[1] - freq[0], len(freq))
            power_diff.append(np.abs(got - ref).max())
            z, k = ref.max(), ref.argmax()
            fap = ls.false_alarm_probability(z, method="baluev", maximum_frequency=freq[-1])
            peaks.append((s[7][i], freq[k], s[8][i], z, s[9][i], fap))
        if i < 40:
            periods = np.exp(np.linspace(np.log(0.6), np.log(30), 500))
            dur = np.array([0.05, 0.1, 0.2])
            for obj in ("likelihood", "snr"):
                b = BoxLeastSquares(ti, m, me).power(periods, dur, objective=obj)
                g = gaiaphot.box_least_squares(ti, m, me, periods, dur, objective=obj)
                bls_ref.append([b.power, b.depth, b.depth_err, b.depth_snr, b.log_likelihood, b.duration, b.transit_time])
                bls_got.append(g)
    clip_ref = np.array(clip_ref)
    for j, name in enumerate(("mean", "median", "std")):
        check(f"clipped {name} vs sigma_clipped_stats", s[3 + j], clip_ref[:, j], 1e-12)
    check("Lomb-Scargle power vs LombScargle(method='cython')", power_diff, np.zeros(len(power_diff)), 1e-8)
    pk = np.array(peaks)
    check("best frequency", pk[:, 0], pk[:, 1], 1e-9)
    check("peak power", pk[:, 2], pk[:, 3], 1e-8)
    check("Baluev false-alarm probability", pk[:, 4], pk[:, 5], 1e-7)
    g, w = np.array(bls_got), np.array(bls_ref)
    # Where no box fits, both report power = -inf, but astropy leaves the other outputs
    # uninitialised; gaiaphot sets them to NaN.
    none = np.isneginf(w[:, 0])
    assert np.array_equal(none, np.isneginf(g[:, 0])) and np.isnan(g[:, 1][none]).all()
    g, w = (np.moveaxis(x, 1, 0)[:, ~none].T for x in (g, w))
    for j, name in enumerate(("power", "depth", "depth_err", "depth_snr", "log_likelihood", "duration", "transit_time")):
        check(f"BLS {name} vs BoxLeastSquares", g[:, j], w[:, j], 1e-9, relative=True)

print("one-time events")
t, f, e, off = synthetic(300, seed=7)
gap = np.flatnonzero(np.diff(t) > 200) + 1
groups = np.unique(np.concatenate([off, gap])).astype(np.int64)
sources = np.searchsorted(groups, off).astype(np.int64)
for side in (0, 6):
    ev, _ = gaiaphot.single_events(f, e, groups, sources, 3, side, 4, 5.0, scale_errors=False)
    got, want, expected = [], [], []
    for a, b in zip(groups[:-1], groups[1:]):
        # astropy's exhaustive search, given one period too long to repeat and each box on its own
        trials = []
        for width in range(1, 4):
            for i in range(a, b - width + 1):
                lo, hi = (a, b) if side == 0 else (max(a, i - side), min(b, i + width + side))
                if hi - lo - width < 4:
                    continue
                n = np.arange(hi - lo, dtype=float)
                m = BoxLeastSquares(n, f[lo:hi], e[lo:hi]).compute_stats(1e4, width, i - lo + (width - 1) / 2)
                d, de = m["depth"]
                trials.append((i, width, -d / de, -d))
        trials = sorted((x for x in trials if abs(x[2]) >= 5), key=lambda x: (-abs(x[2]), x[0]))
        kept = []
        for x in trials:
            if all(x[0] + x[1] <= k[0] or k[0] + k[1] <= x[0] for k in kept):
                kept.append(x)
        expected += kept
    got = np.array([ev[1], ev[2], ev[5], ev[4] * ev[3]]).T
    want = np.array(expected)
    label = "whole group" if side == 0 else f"{side} points each side"
    check(f"events, {label}: first point and length", got[:, :2], want[:, :2], 0)
    check(f"events, {label}: signal-to-noise vs BoxLeastSquares", got[:, 2], want[:, 2], 1e-9, relative=True)
    check(f"events, {label}: height vs BoxLeastSquares", got[:, 3], want[:, 3], 1e-9, relative=True)

print("event filter")
# The same change during each event, from its definition in numpy.
rng = np.random.default_rng(4)
bp, rp = (f * rng.uniform(0.4, 0.8) * (1 + rng.normal(0, 0.02, len(f))) for _ in range(2))
none = np.zeros(0, np.int32)
got = gaiaphot.vetted_events(off, t, f, e, bp, 0.02 * bp, rp, 0.02 * rp, none, none, np.zeros(0, np.int64), 1e9, 3, 6, 5.0)
want = []
for star, start, width, points in zip(*(got[k].astype(int) for k in ("star", "start", "width", "points"))):
    i = np.arange(off[star], off[star + 1])
    # The excursion is the run of points that includes the event; its length is the one that was reported.
    fits = []
    for a in range(max(i[0], start - points + width), min(start, i[-1] + 1 - points) + 1):
        out = (i < a) | (i >= a + points)
        row = []
        for y, dy in ((f, e), (bp, 0.02 * bp), (rp, 0.02 * rp)):
            m = np.median(y[i][out])
            scale = max(1, 1.4826 * np.median(np.abs(y[i][out] - m) / dy[i][out]))
            typical = np.median(dy[i][out])
            s = np.maximum(dy[start:start + width], typical) * scale
            mean, w = np.average(y[start:start + width], weights=s**-2, returned=True)
            row += [mean / m - 1, np.sqrt(1 / w + (1.25 * typical * scale) ** 2 / out.sum()) / m]
        fits.append(row)
    here = np.array([got[k][len(want)] for k in ("g", "g_err", "bp", "bp_err", "rp", "rp_err")])
    want.append(min(fits, key=lambda r: np.abs(np.array(r) - here).max()))
want = np.array(want)
for j, k in enumerate(("g", "g_err", "bp", "bp_err", "rp", "rp_err")):
    check(f"change during an event, {k}", got[k], want[:, j], 1e-11)

print("all checks passed" if not failures else f"{failures} checks FAILED")
sys.exit(bool(failures))
