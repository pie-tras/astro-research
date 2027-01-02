"""Time gaiaphot against astropy on identical inputs, best of several runs.

    python bench.py [--catalog CATALOG.parquet] [--epochs EPOCHS.parquet] [--json OUT.json]

Rows marked "1 thread" are single-threaded on both sides. "all cores" uses every core for gaiaphot
and, for the light-curve pipeline, a process pool with one worker per core for astropy.
"""
import argparse
import json
import multiprocessing as mp
import os
import time

# One thread per astropy process, so that the process pool does not oversubscribe the cores.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import astropy
import astropy.units as u
import numpy as np
import pyarrow.parquet as pq
from astropy.stats import sigma_clipped_stats
from astropy.timeseries import BoxLeastSquares, LombScargle

import gaiaphot
from common import ZP, load, synthetic

FMAX = 10.0
rows = []


def best(f, budget=2.0):
    """Shortest of at least three runs within a time budget, after one warm-up run."""
    f()
    times, start = [], time.perf_counter()
    while len(times) < 3 or (time.perf_counter() - start < budget and len(times) < 50):
        t = time.perf_counter()
        f()
        times.append(time.perf_counter() - t)
    return min(times)


def row(task, reference, ref_s, one=None, par=None):
    r = dict(task=task, reference=reference, reference_ms=ref_s * 1e3,
             rust_1_thread_ms=one and one * 1e3, rust_all_cores_ms=par and par * 1e3)
    rows.append(r)
    f = lambda s: f"{s * 1e3:10.3f} ms ({ref_s / s:7.1f}x)" if s else " " * 24
    print(f"{task:<47} {reference:<40} {ref_s * 1e3:10.3f} ms | {f(one)} | {f(par)}", flush=True)


def astropy_source(args):
    """What gaiaphot.summarize does for one source, with astropy's own functions."""
    t, f, e = args
    m, me = ZP["g"] - 2.5 * np.log10(f), 2.5 / np.log(10) * e / f
    w = 1 / me**2
    mean = (w * m).sum() / w.sum()
    chi2 = (((m - mean) / me) ** 2).sum() / max(len(m) - 1, 1)
    c = sigma_clipped_stats(m, sigma=3, maxiters=5)
    if len(t) < 5:
        return mean, *c, chi2, np.nan, np.nan, np.nan
    ls = LombScargle(t, m, me)
    freq = ls.autofrequency(maximum_frequency=FMAX)
    p = ls.power(freq, method="fast", assume_regular_frequency=True)
    k = p.argmax()
    fap = ls.false_alarm_probability(p[k], method="baluev", maximum_frequency=freq[-1])
    return mean, *c, chi2, freq[k], p[k], fap


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog")
    ap.add_argument("--epochs")
    ap.add_argument("--json")
    a = ap.parse_args()
    cores = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    print(f"astropy {astropy.__version__}, numpy {np.__version__}, {cores} cores\n")
    print(f"{'task':<47} {'astropy call':<40} {'astropy':>13} | {'gaiaphot, 1 thread':^24} | gaiaphot, all cores")

    # Flux to magnitude
    if a.catalog:
        c = pq.read_table(a.catalog, columns=["phot_g_mean_flux", "phot_g_mean_flux_error"])
        f, e = (np.asarray(x.to_numpy(zero_copy_only=False), dtype=float) for x in c.columns)
        k = 2_000_000 // len(f) + 1
        f, e = np.tile(f, k)[:2_000_000], np.tile(e, k)[:2_000_000]
    else:
        rng = np.random.default_rng(0)
        f = rng.lognormal(7, 2, 2_000_000)
        e = f * 0.01
    one = best(lambda: gaiaphot.flux_to_mag(f, e, ZP["g"], parallel=False))
    par = best(lambda: gaiaphot.flux_to_mag(f, e, ZP["g"]))
    unit = u.electron / u.s
    row("flux to magnitude + error, 2M sources", "units: Quantity.to(u.mag(...))",
        best(lambda: ((f * unit).to(u.mag(unit)).value + ZP["g"], 2.5 / np.log(10) * e / f)), one, par)
    row("  same", "plain numpy, no astropy",
        best(lambda: (ZP["g"] - 2.5 * np.log10(f), 2.5 / np.log(10) * e / f)), one, par)

    # Sigma clipping, given to astropy as one array so that it does not loop in Python
    rng = np.random.default_rng(0)
    d = rng.normal(15, 0.01, (20_000, 60))
    d[rng.random(d.shape) < 0.03] += 1
    row("sigma-clipped stats, 20k light curves x 60", "sigma_clipped_stats(axis=1)",
        best(lambda: sigma_clipped_stats(d, axis=1, maxiters=5)),
        best(lambda: gaiaphot.sigma_clipped_stats(d, parallel=False)), best(lambda: gaiaphot.sigma_clipped_stats(d)))

    # Period search: 66-month baseline, frequencies to 10 per day
    for n in (60, 300, 1000, 5000):
        t = np.sort(rng.uniform(1665, 3665, n))
        y = 15 + 0.1 * np.sin(2 * np.pi * 1.234 * t) + rng.normal(0, 0.02, n)
        dy = np.full(n, 0.02)
        ls = LombScargle(t, y, dy)
        fr = ls.autofrequency(maximum_frequency=FMAX)
        g = (t, y, dy, fr[0], fr[1] - fr[0], len(fr))
        one = best(lambda: gaiaphot.lombscargle(*g, parallel=False))
        par = best(lambda: gaiaphot.lombscargle(*g))
        name = f"Lomb-Scargle, {n} epochs x {len(fr) // 1000}k frequencies"
        row(name, "LombScargle, fast (default)",
            best(lambda: ls.power(fr, method="fast", assume_regular_frequency=True)), one, par)
        row("  same", "LombScargle, fast, algorithm='fasper'",
            best(lambda: ls.power(fr, method="fast", assume_regular_frequency=True,
                                  method_kwds=dict(algorithm="fasper"))), one, par)

    # Transit search
    for n, label in ((60, "sparse, Gaia-like"), (5000, "dense, Roman-like")):
        t = np.sort(rng.uniform(0, 2000 if n == 60 else 70, n))
        y = 1 - 0.01 * ((t % 3.21) < 0.12) + rng.normal(0, 0.002, n)
        dy = np.full(n, 0.002)
        P = np.exp(np.linspace(np.log(0.5), np.log(20), 5000))
        D = np.array([0.05, 0.1, 0.2])
        b = BoxLeastSquares(t, y, dy)
        row(f"BLS, {n} epochs x 5k periods ({label})", "BoxLeastSquares, fast (default)",
            best(lambda: b.power(P, D)), best(lambda: gaiaphot.box_least_squares(t, y, dy, P, D, parallel=False)),
            best(lambda: gaiaphot.box_least_squares(t, y, dy, P, D)))

    # One-time events: boxes of 1 to 3 points at every position, against the same boxes in astropy
    n = 1000
    y = 1 + rng.normal(0, 0.002, n)
    y[500:502] -= 0.03
    dy, x = np.full(n, 0.002), np.arange(n, dtype=float)
    g, s = np.array([0, n], np.int64), np.array([0, 1], np.int64)
    P, D = np.array([4.0 * n]), np.array([1.0, 2.0, 3.0])
    b = BoxLeastSquares(x, y, dy)
    many = 400
    ym, dm, gm, sm = np.tile(y, many), np.tile(dy, many), np.arange(many + 1) * n, np.arange(many + 1)
    row(f"one-time events, {many} light curves x {n}", "BoxLeastSquares, one long period",
        best(lambda: b.power(P, D, objective="snr", oversample=1)) * many,
        best(lambda: gaiaphot.single_events(ym, dm, gm, sm, parallel=False)),
        best(lambda: gaiaphot.single_events(ym, dm, gm, sm)))

    # Whole pipeline per source
    sets = [("synthetic", synthetic(200))]
    if a.epochs:
        sets.append(("Gaia DR4", load(a.epochs, 200)))
    for label, (t, f, e, off) in sets:
        n = len(off) - 1
        jobs = [(t[off[i]:off[i + 1]], f[off[i]:off[i + 1]], e[off[i]:off[i + 1]]) for i in range(n)]
        with mp.get_context("spawn").Pool(cores) as pool:
            pool.map(astropy_source, jobs[:cores * 4])
            s = time.perf_counter()
            pool.map(astropy_source, jobs, chunksize=8)
            ref = time.perf_counter() - s
        row(f"full summary of {n} light curves ({label})", f"astropy in {cores} processes", ref,
            par=best(lambda: gaiaphot.summarize(t, f, e, off, ZP["g"], FMAX)))

    if a.json:
        with open(a.json, "w") as fh:
            json.dump(dict(astropy=astropy.__version__, numpy=np.__version__, cores=cores, rows=rows), fh, indent=1)
