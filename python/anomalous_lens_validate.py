"""Validate anomalous microlensing screening across Levels 1-4:

  Level 1 (Arithmetic): Rust vs Python mass-drop magnification, Witt 2L1S lens-equation
                        residuals, finite-source IRS vs gaiaphot.lens_magnification.
  Level 2 (Recovery):   Roman GBTDS (12.1 min, 70 d) and Gaia DR4 sparse multi-year cadence
                        synthetic populations: 1L1S planets, 2L1S binary caustics, 2L1S
                        planetary anomalies, time-varying-mass (truncated) lenses, caustic
                        echoes, single/multi-peak flares, periodic variables, and pure noise.
  Level 3 (Known):      Optional --real benchmark on real MOA-II binary/single/variable/nova
                        curves (data/moa) and real TESS 2-min & 12-min flares (data/tess).
  Level 4 (Nulls):      Pure-noise false-alarm rate and multi-peak flare contamination rate.

Usage:
    python python/anomalous_lens_validate.py [--fast] [--seed 7] [--real]
"""
from __future__ import annotations

import argparse
import collections
import glob
import io
import os
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import anomalous_lens_sim as sim
import gaiaphot

CADENCE = 12.1 / 1440.0  # days, Roman GBTDS
BASE_VERDICTS = ("lens", "flare", "unclear", "neither", "nothing")
ANOM_VERDICTS = (
    "single_lens",
    "anomalous_lens",
    "mass_drop_lens",
    "flare",
    "multi_flare",
    "unclear",
    "other_anomaly",
    "variable",
    "nothing",
)


def _pack(curves):
    offsets = np.r_[0, np.cumsum([len(c[0]) for c in curves])].astype(np.int64)
    tt, ff, ee = (np.concatenate([c[i] for c in curves]).astype(float) for i in range(3))
    stars = np.arange(len(curves) + 1, dtype=np.int64)
    return tt, ff, ee, offsets, stars


def run_baseline(curves, difference_flux: bool = False):
    tt, ff, ee, offsets, stars = _pack(curves)
    return gaiaphot.microlens(tt, ff, ee, offsets, stars, 0.0, True, difference_flux)


def run_anomalous(curves, difference_flux: bool = False, anomaly_margin: float = 25.0):
    tt, ff, ee, offsets, stars = _pack(curves)
    return gaiaphot.anomalous_microlens(
        tt, ff, ee, offsets, stars, 0.0, True, difference_flux, anomaly_margin, 3.5
    )


def _add_noise(t, excess, rng, gain_lo=3.0, gain_hi=5.0):
    gain = 10.0 ** rng.uniform(gain_lo, gain_hi)
    s2 = float(np.sum(excess * excess))
    e = np.sqrt(max(s2, 1e-12) / gain)
    return (t, 1.0 + excess + e * rng.normal(size=len(t)), np.full(len(t), e))


def make_roman_suite(n_per_class: int, seed: int):
    """Generate 9 synthetic populations at Roman GBTDS 12.1-min cadence (70 d)."""
    t = np.arange(0.0, 70.0, CADENCE)
    rng = np.random.default_rng(seed)

    def gen_single():
        out = []
        for _ in range(n_per_class):
            te = 10 ** rng.uniform(np.log10(0.1), np.log10(5.0))
            rho = 10 ** rng.uniform(np.log10(0.005), np.log10(0.1))
            u0 = rng.uniform(0.05, 0.8)
            t0 = rng.uniform(15.0, 55.0)
            ex = gaiaphot.lens_magnification(np.hypot((t - t0) / te, u0), rho, 0.3) - 1.0
            out.append(_add_noise(t, ex, rng))
        return out

    def gen_binary_caustic():
        out = []
        tries = 0
        while len(out) < n_per_class and tries < n_per_class * 25:
            tries += 1
            te = 10 ** rng.uniform(np.log10(0.5), np.log10(6.0))
            q = 10 ** rng.uniform(np.log10(0.1), np.log10(1.0))
            s = rng.uniform(0.65, 1.65)
            u0 = rng.uniform(0.02, 0.55)
            alpha = rng.uniform(0.0, 2.0 * np.pi)
            rho = 10 ** rng.uniform(np.log10(0.008), np.log10(0.04))
            t0 = rng.uniform(18.0, 52.0)
            t_c = np.linspace(t0 - 2.5 * te, t0 + 2.5 * te, 200)
            a0 = sim.binary_lens_magnification(t_c, t0, te, u0, s, q, alpha, rho=0.0)
            a_ps0 = sim.pspl_point(np.hypot((t_c - t0) / te, u0))
            if (
                np.median(np.abs(a0 - a_ps0)) / max(np.median(a_ps0 - 1.0), 1e-3) < 0.08
                and np.max(np.abs(a0 - a_ps0)) / max(np.max(a_ps0 - 1.0), 1e-3) < 0.35
            ):
                continue
            a = sim.binary_lens_magnification(t, t0, te, u0, s, q, alpha, rho=rho, irs_grid=48)
            out.append(_add_noise(t, a - 1.0, rng))
        return out

    def gen_planetary():
        out = []
        tries = 0
        while len(out) < n_per_class and tries < n_per_class * 45:
            tries += 1
            te = 10 ** rng.uniform(np.log10(1.0), np.log10(6.0))
            q = 10 ** rng.uniform(-3.0, -1.5)
            s = rng.uniform(0.65, 1.55)
            xp = s - 1.0 / s
            alpha = rng.uniform(0.0, 2.0 * np.pi)
            if rng.random() < 0.7:
                u0 = abs(xp * np.sin(alpha)) + rng.uniform(-0.08, 0.08)
            else:
                u0 = rng.uniform(0.02, 0.18)
            u0 = max(0.01, min(u0, 0.85))
            rho = 10 ** rng.uniform(-2.3, -1.7)
            t0 = rng.uniform(18.0, 52.0)
            t_c = np.linspace(t0 - 2.5 * te, t0 + 2.5 * te, 250)
            a0 = sim.binary_lens_magnification(t_c, t0, te, u0, s, q, alpha, rho=0.0)
            a_ps0 = sim.pspl_point(np.hypot((t_c - t0) / te, u0))
            if np.sum((np.minimum(a0, 30.0) - a_ps0) ** 2) / max(np.sum((a_ps0 - 1.0) ** 2), 1e-6) < 0.015:
                continue
            a = sim.binary_lens_magnification(t, t0, te, u0, s, q, alpha, rho=rho, irs_grid=48)
            out.append(_add_noise(t, a - 1.0, rng))
        return out

    def gen_mass_drop():
        out = []
        for _ in range(n_per_class):
            te = 10 ** rng.uniform(np.log10(0.2), np.log10(5.0))
            u0 = rng.uniform(0.05, 0.65)
            t0 = rng.uniform(18.0, 52.0)
            t_drop = t0 + rng.uniform(-0.25, 0.5) * te
            tau_drop = rng.uniform(0.015, 0.18) * te
            f_rem = rng.uniform(0.0, 0.45)
            ex = sim.mass_drop_magnification(t, t0, te, u0, t_drop, tau_drop, f_rem) - 1.0
            out.append(_add_noise(t, ex, rng))
        return out

    def gen_caustic_echo():
        out = []
        for _ in range(n_per_class):
            te = 10 ** rng.uniform(np.log10(0.3), np.log10(5.0))
            u0 = rng.uniform(0.1, 0.6)
            t0 = rng.uniform(18.0, 52.0)
            t_echo = t0 + rng.uniform(-0.4, 0.4) * te
            dt_echo = rng.uniform(0.02, 0.12) * te
            peak_ps = sim.pspl_point(np.array([u0]))[0] - 1.0
            amp_echo = rng.uniform(0.25, 1.2) * peak_ps
            n_e = int(rng.integers(1, 4))
            ex = sim.caustic_echo_magnification(t, t0, te, u0, t_echo, dt_echo, amp_echo, n_echoes=n_e) - 1.0
            out.append(_add_noise(t, ex, rng))
        return out

    def gen_single_flare():
        out = []
        for _ in range(n_per_class):
            w = 10 ** rng.uniform(np.log10(0.01), np.log10(0.3))
            pk = rng.uniform(15.0, 55.0)
            r = 10 ** rng.uniform(-0.7, 0.3)
            ex = sim.multi_peak_flare(t, [pk], [w], [r], [1.0])
            out.append(_add_noise(t, ex, rng))
        return out

    def gen_multi_flare():
        out = []
        for _ in range(n_per_class):
            k = int(rng.integers(2, 4))
            w0 = 10 ** rng.uniform(np.log10(0.015), np.log10(0.25))
            pk0 = rng.uniform(18.0, 52.0)
            pks = [pk0] + [pk0 + rng.uniform(0.4, 3.0) * w0 * (j + 1) for j in range(k - 1)]
            ws = [w0] + [w0 * rng.uniform(0.4, 1.6) for _ in range(k - 1)]
            rs = [10 ** rng.uniform(-0.7, 0.2) for _ in range(k)]
            amps = [1.0] + [rng.uniform(0.25, 1.2) for _ in range(k - 1)]
            ex = sim.multi_peak_flare(t, pks, ws, rs, amps)
            out.append(_add_noise(t, ex, rng))
        return out

    def gen_periodic():
        out = []
        for _ in range(n_per_class):
            per = 10 ** rng.uniform(np.log10(0.3), np.log10(15.0))
            ph = rng.uniform(0, 2 * np.pi)
            amp = rng.uniform(0.05, 0.4)
            ex = amp * (np.sin(2 * np.pi * t / per + ph) + 0.3 * np.sin(4 * np.pi * t / per + 2 * ph))
            e = amp / rng.uniform(5.0, 25.0)
            out.append((t, 1.0 + ex + e * rng.normal(size=len(t)), np.full(len(t), e)))
        return out

    def gen_noise():
        return [(t, 1.0 + 0.01 * rng.normal(size=len(t)), np.full(len(t), 0.01)) for _ in range(n_per_class)]

    return [
        ("1L1S planet", gen_single()),
        ("2L1S binary caustic", gen_binary_caustic()),
        ("2L1S planetary anom", gen_planetary()),
        ("Mass-drop / trunc", gen_mass_drop()),
        ("Caustic-echo lens", gen_caustic_echo()),
        ("Single flare", gen_single_flare()),
        ("Multi-peak flare", gen_multi_flare()),
        ("Periodic variable", gen_periodic()),
        ("Pure noise", gen_noise()),
    ]


def _gaia_times(rng):
    """Realistic Gaia DR4 5.5-year scan-law times (~90-130 epochs in 6 h pairs every ~25-45 d)."""
    ts = []
    cur = rng.uniform(5.0, 25.0)
    while cur < 2000.0:
        # 2 to 4 consecutive 6-hour scan-law crossings per visibility window
        n_rep = int(rng.integers(2, 5))
        for j in range(n_rep):
            ts.append(cur + j * 0.25 + rng.uniform(-0.02, 0.02))
        cur += rng.uniform(18.0, 48.0)
    return np.sort(np.array(ts, dtype=np.float64))


def make_gaia_suite(n_per_class: int, seed: int):
    """Sparse multi-year Gaia DR4 cadence for long stellar/BH events (t_E = 30-150 d)."""
    rng = np.random.default_rng(seed + 1000)

    def gen_1l():
        out = []
        for _ in range(n_per_class):
            t = _gaia_times(rng)
            te = rng.uniform(35.0, 140.0)
            u0 = rng.uniform(0.08, 0.65)
            t0 = rng.uniform(300.0, 1700.0)
            ex = sim.pspl_point(np.hypot((t - t0) / te, u0)) - 1.0
            out.append(_add_noise(t, ex, rng, 2.7, 4.3))
        return out

    def gen_2l():
        out = []
        tries = 0
        while len(out) < n_per_class and tries < n_per_class * 20:
            tries += 1
            t = _gaia_times(rng)
            te = rng.uniform(50.0, 160.0)
            q = 10 ** rng.uniform(-1.0, 0.0)
            s = rng.uniform(0.7, 1.8)
            u0 = rng.uniform(0.05, 0.5)
            alpha = rng.uniform(0, 2 * np.pi)
            t0 = rng.uniform(350.0, 1650.0)
            a = sim.binary_lens_magnification(t, t0, te, u0, s, q, alpha, rho=0.02, irs_grid=48)
            a_ps = sim.pspl_point(np.hypot((t - t0) / te, u0))
            if np.sum((a - a_ps) ** 2) / max(np.sum((a_ps - 1.0) ** 2), 1e-6) < 0.08:
                continue
            out.append(_add_noise(t, a - 1.0, rng, 3.0, 4.5))
        return out

    def gen_md():
        out = []
        for _ in range(n_per_class):
            t = _gaia_times(rng)
            te = rng.uniform(45.0, 150.0)
            u0 = rng.uniform(0.08, 0.55)
            t0 = rng.uniform(350.0, 1650.0)
            t_drop = t0 + rng.uniform(-0.2, 0.4) * te
            tau_drop = rng.uniform(0.02, 0.15) * te
            f_rem = rng.uniform(0.0, 0.4)
            ex = sim.mass_drop_magnification(t, t0, te, u0, t_drop, tau_drop, f_rem) - 1.0
            out.append(_add_noise(t, ex, rng, 3.0, 4.5))
        return out

    def gen_fl():
        out = []
        for _ in range(n_per_class):
            t = _gaia_times(rng)
            w = rng.uniform(15.0, 80.0)
            pk = rng.uniform(350.0, 1650.0)
            r = 10 ** rng.uniform(-0.7, 0.2)
            ex = sim.multi_peak_flare(t, [pk], [w], [r], [1.0])
            out.append(_add_noise(t, ex, rng, 2.7, 4.3))
        return out

    def gen_noise():
        return [
            (t := _gaia_times(rng), 1.0 + 0.01 * rng.normal(size=len(t)), np.full(len(t), 0.01))
            for _ in range(n_per_class)
        ]

    return [
        ("Gaia 1L1S long lens", gen_1l()),
        ("Gaia 2L1S binary", gen_2l()),
        ("Gaia Mass-drop", gen_md()),
        ("Gaia Outburst/flare", gen_fl()),
        ("Gaia Pure noise", gen_noise()),
    ]


def print_anomalous_table(title: str, groups, difference_flux: bool = False):
    print(f"\n=== {title} ===")
    hdr = f"{'Class':<22} {'n':>4} | {'1L1S':>6} {'AnomL':>6} {'MDrop':>6} | {'AnyL':>6} | {'Flare':>6} {'MFlr':>6} {'Uncl':>6} {'OthA':>6} {'Var':>6} {'Noth':>6} | {'ms/st':>5}"
    print(hdr)
    print("-" * len(hdr))
    summary = {}
    for name, curves in groups:
        t0 = time.perf_counter()
        reps = run_anomalous(curves, difference_flux=difference_flux)
        dt_ms = (time.perf_counter() - t0) * 1e3 / max(len(curves), 1)
        cnt = collections.Counter(r["verdict"] for r in reps if r)
        n = max(len(curves), 1)
        p = lambda k: 100.0 * cnt[k] / n
        any_l = p("single_lens") + p("anomalous_lens") + p("mass_drop_lens")
        summary[name] = {v: cnt[v] / n for v in ANOM_VERDICTS}
        summary[name]["any_lens"] = any_l / 100.0
        summary[name]["anom_or_md"] = (cnt["anomalous_lens"] + cnt["mass_drop_lens"]) / n
        print(
            f"{name:<22} {len(curves):>4} | "
            f"{p('single_lens'):5.1f}% {p('anomalous_lens'):5.1f}% {p('mass_drop_lens'):5.1f}% | "
            f"{any_l:5.1f}% | "
            f"{p('flare'):5.1f}% {p('multi_flare'):5.1f}% {p('unclear'):5.1f}% "
            f"{p('other_anomaly'):5.1f}% {p('variable'):5.1f}% {p('nothing'):5.1f}% | "
            f"{dt_ms:5.1f}"
        )
    return summary


def run_real_benchmarks():
    from lens_known import STARS, moa_curve, tess_flares

    if os.path.isdir("data/tess"):
        ids = {f"{i:016d}" for i in STARS.values()}
        paths = [p for p in sorted(glob.glob("data/tess/*_lc.fits")) if os.path.basename(p).split("-")[2] in ids]
        if paths:
            with ProcessPoolExecutor() as pool:
                tess_curves = [c for x in pool.map(tess_flares, paths) for c in x]
            rng = np.random.default_rng(1)
            start = rng.integers(6, size=len(tess_curves))
            tess_12 = [tuple(a[s::6] for a in c) for s, c in zip(start, tess_curves)]
            print_anomalous_table(
                "REAL TESS FLARES (Level 3 Confounder)",
                [("TESS flares 2 min", tess_curves), ("TESS flares 12 min", tess_12)],
                difference_flux=False,
            )

    meta = "data/moa/metadata.ipac.tar.gz"
    if os.path.exists(meta):
        with tarfile.open(meta) as tar:
            lines = (x.decode() for m in tar if m.isfile() for x in io.BufferedReader(tar.extractfile(m)))
            names, rows = None, []
            for x in lines:
                if x[0] == "|":
                    names = names or [c.strip() for c in x.strip("|\n ").split("|")]
                elif x[0] != "\\":
                    r = x.split()
                    if r[0] in ("3", "18", "19") and r[4] != "null":
                        d = dict(zip(names, r))
                        fn = os.path.join("data/moa", "gb{field}-R-{chip}-{subframe}-{id}.ipac.gz".format(**d))
                        if os.path.exists(fn):
                            d["path"] = fn
                            rows.append(d)
        if rows:
            with ProcessPoolExecutor() as pool:
                curves = list(pool.map(moa_curve, [r["path"] for r in rows]))
            by_tag = collections.defaultdict(list)
            for r, c in zip(rows, curves):
                by_tag[r["tag"]].append(c)
            label_map = [("cb", "MOA binary (cb)"), ("c", "MOA single (c)"), ("v", "MOA variable (v)"), ("n", "MOA nova/flare (n)")]
            groups = [(lbl, by_tag[t]) for t, lbl in label_map if by_tag[t]]
            print_anomalous_table("REAL MOA-II SURVEY (Level 3 Known Objects)", groups, difference_flux=True)


def verify_rust_parity() -> int:
    failures = sim.verify_level1()
    t = np.linspace(-5.0, 5.0, 1001)
    py_a = sim.mass_drop_magnification(t, 0.2, 1.3, 0.25, 0.5, 0.08, 0.2)
    rs_a = gaiaphot.mass_drop_magnification(t, 0.2, 1.3, 0.25, 0.5, 0.08, 0.2)
    err = float(np.max(np.abs(py_a - rs_a)))
    ok = err < 1e-13
    failures += int(not ok)
    print(f"{'ok  ' if ok else 'FAIL'} {'Rust vs Python mass_drop_magnification':<62} err={err:.2e} (lim 1.0e-13)")
    a0 = float(gaiaphot.lens_magnification(np.array([0.0]), 0.15, 0.36, False)[0])
    ae = float(gaiaphot.lens_magnification(np.array([1e-7]), 0.15, 0.36, False)[0])
    err0 = abs(a0 / ae - 1.0) if np.isfinite(a0) else np.inf
    ok0 = err0 < 1e-8
    failures += int(not ok0)
    print(f"{'ok  ' if ok0 else 'FAIL'} {'gaiaphot.lens_magnification(u=0, gamma=0.36) finite':<62} err={err0:.2e} (lim 1.0e-08)")
    return failures


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--seed", type=int, default=7)
    p.add_argument("--fast", action="store_true", help="smaller sample sizes for CI")
    p.add_argument("--real", action="store_true", help="also evaluate real MOA-II and TESS curves in data/")
    p.add_argument("--gaia", action="store_true", help="also run Gaia DR4 sparse-cadence suite")
    args = p.parse_args()

    print("=== LEVEL 1: ARITHMETIC PARITY ===")
    fails = verify_rust_parity()

    n_cls = 30 if args.fast else 100
    groups = make_roman_suite(n_cls, args.seed)
    res = print_anomalous_table(f"LEVEL 2: ROMAN 12.1-MIN CADENCE (seed={args.seed}, n={n_cls}/class)", groups)

    # Guardrail assertions (frozen acceptance gates)
    gates = [
        ("1L1S called single_lens >= 90%", res["1L1S planet"]["single_lens"] >= 0.90),
        ("2L1S binary caustic caught as any lens >= 75%", res["2L1S binary caustic"]["any_lens"] >= 0.75),
        ("2L1S planetary caught as any lens >= 85%", res["2L1S planetary anom"]["any_lens"] >= 0.85),
        ("Mass-drop caught as mass_drop/any lens >= 80%", res["Mass-drop / trunc"]["any_lens"] >= 0.80),
        ("Caustic-echo caught as any lens >= 85%", res["Caustic-echo lens"]["any_lens"] >= 0.85),
        ("Single flare lens false positive <= 2%", res["Single flare"]["any_lens"] <= 0.02),
        ("Multi-peak flare lens false positive <= 12%", res["Multi-peak flare"]["any_lens"] <= 0.12),
        ("Periodic variable lens false positive <= 2%", res["Periodic variable"]["any_lens"] <= 0.02),
        ("Pure noise false positive == 0%", res["Pure noise"]["any_lens"] == 0.0),
    ]
    print("\n=== ACCEPTANCE GATES ===")
    for label, ok in gates:
        fails += int(not ok)
        print(f"{'ok  ' if ok else 'FAIL'} {label}")

    if args.gaia:
        g_groups = make_gaia_suite(30 if args.fast else 80, args.seed)
        print_anomalous_table(f"LEVEL 2B: GAIA DR4 SPARSE CADENCE (seed={args.seed})", g_groups)

    if args.real:
        run_real_benchmarks()

    print("\nALL CHECKS PASSED" if fails == 0 else f"\n{fails} CHECK(S) FAILED")
    sys.exit(bool(fails))
