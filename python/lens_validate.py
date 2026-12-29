"""Check the microlensing fit: magnification against direct integration, fits against scipy, and how
simulated planets and flares are classified. Exits non-zero on a mismatch. Takes about a minute.

    python lens_validate.py [--seed 1]

With VBMicrolensing installed, also compares the magnification with its tables.
"""
import argparse
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares, nnls

import gaiaphot

CADENCE = 12.1 / 1440  # days, as in Roman's bulge survey
VERDICTS = ("lens", "flare", "unclear", "neither", "nothing")
failures = 0


def check(name, worst, limit):
    global failures
    ok = worst <= limit
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:<66} worst {worst:.1e} (limit {limit:.0e})")


def disc(u, rho):
    """Magnification averaged over the disc, as rings around the lens."""
    a = lambda r: (r * r + 2) / np.sqrt(r * r + 4)  # times r / r
    arc = lambda r: 2 * np.arccos(np.clip((r * r + u * u - rho * rho) / (2 * r * u), -1, 1))
    total = 2 * np.pi * quad(a, 0, rho - u, epsrel=1e-13, epsabs=0)[0] if rho > u else 0.0
    lo, hi = abs(u - rho), u + rho
    m, h = (lo + hi) / 2, (hi - lo) / 2
    ring = lambda q: a(m + h * np.sin(q)) * arc(m + h * np.sin(q)) * h * np.cos(q)
    return (total + quad(ring, -np.pi / 2, np.pi / 2, epsrel=1e-12, epsabs=0, limit=400)[0]) / (np.pi * rho**2)


def darkened(u, rho, gamma):
    f = lambda a: np.sin(a) ** 3 * disc(u, rho * np.sin(a))
    kink = [np.arcsin(u / rho)] if u < rho else None
    return (1 - gamma) * disc(u, rho) + 1.5 * gamma * quad(f, 0, np.pi / 2, points=kink, epsrel=1e-9, limit=200)[0]


def flare(x):
    x = np.asarray(x, float)
    rise = 1 + x * (1.941 + x * (-0.175 + x * (-2.246 - 1.125 * x)))
    y = np.clip(x, 0, None)
    return np.where(x <= -1, 0, np.where(x <= 0, rise, 0.6890 * np.exp(-1.6 * y) + 0.3030 * np.exp(-0.2783 * y)))


def fit(curves, gamma=0.0, parallel=True, difference_flux=False):
    """Fit a list of (time, flux, error) in one band."""
    offsets = np.r_[0, np.cumsum([len(c[0]) for c in curves])].astype(np.int64)
    t, f, e = (np.concatenate([c[i] for c in curves]).astype(float) for i in range(3))
    return gaiaphot.microlens(t, f, e, offsets, np.arange(len(curves) + 1), gamma, parallel, difference_flux)


def noisy(shape, t, rng):
    """Add noise so that the event improves chi-squared by 160 to 100,000 over a constant star."""
    gain = 10 ** rng.uniform(2.2, 5)
    e = np.sqrt((shape**2).sum() / gain)
    return gain, (t, 1 + shape + e * rng.normal(size=len(t)), np.full(len(t), e))


def planets(n, rng):
    """Planet-mass lenses at Roman's cadence: Einstein times of 0.02 to 2 days and discs that take
    0.012 to 0.06 days to cross, with limb darkening."""
    t = np.arange(0, 70, CADENCE)
    out = []
    while len(out) < n:
        te = 10 ** rng.uniform(np.log10(0.02), np.log10(2))
        rho = 10 ** rng.uniform(np.log10(0.012), np.log10(0.06)) / te
        u0, t0 = rng.uniform(0, max(1, rho)), rng.uniform(10, 60)
        shape = gaiaphot.lens_magnification(np.hypot((t - t0) / te, u0), rho, 0.3) - 1
        gain, curve = noisy(shape, t, rng)
        out.append((gain, (t0, te, u0, rho), curve))
    return out


def flares(n, rng):
    t = np.arange(0, 70, CADENCE)
    out = []
    for _ in range(n):
        width, peak = 10 ** rng.uniform(np.log10(0.005), np.log10(0.2)), rng.uniform(10, 60)
        gain, curve = noisy(flare((t - peak) / width), t, rng)
        out.append((gain, (peak, width), curve))
    return out


def table(name, gain, reports):
    for lo, hi in ((100, 300), (300, 1000), (1000, 1e4), (1e4, 1e6)):
        s = [r["verdict"] for g, r in zip(gain, reports) if lo <= g < hi]
        share = "  ".join(f"{v} {100 * s.count(v) / max(len(s), 1):5.1f}%" for v in VERDICTS)
        print(f"     {name}, chi-squared gain {lo:>6g} to {hi:<7g} n={len(s):<4} {share}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--fast", action="store_true", help="smaller sample sizes for quick CI checks")
    args = p.parse_args()
    rng = np.random.default_rng(args.seed)
    n_disc = 300 if args.fast else 1500
    n_dark = 20 if args.fast else 60
    n_fit = 40 if args.fast else 200
    n_cls = 200 if args.fast else 1000

    print("Magnification")
    worst = 0
    for _ in range(n_disc):
        rho = 10 ** rng.uniform(-3, 1)
        near = 1 + 10 ** rng.uniform(-6, -1) * rng.choice([-1, 1])  # rim close to the lens
        u = min(rho * rng.choice([10 ** rng.uniform(-3, 3), near]), 8.0)
        worst = max(worst, abs(gaiaphot.lens_magnification(np.array([u]), rho)[0] / disc(u, rho) - 1))
    check(f"uniform disc vs direct integration, relative, {n_disc} cases", worst, 1e-8)
    worst = 0
    for _ in range(n_dark):
        rho = 10 ** rng.uniform(-2, 0.7)
        u = rho * rng.uniform(0, 2)
        worst = max(worst, abs(gaiaphot.lens_magnification(np.array([u]), rho, 0.36)[0] / darkened(u, rho, 0.36) - 1))
    check(f"limb-darkened disc vs direct integration, relative, {n_dark} cases", worst, 1e-8)
    try:
        import VBMicrolensing
        from pathlib import Path

        vb = VBMicrolensing.VBMicrolensing()
        vb.LoadESPLTable(str(next(Path(VBMicrolensing.__path__[0]).rglob("ESPL.tbl"))))
        u = rng.uniform(0, 2, 5000)
        for rho in (0.01, 0.1, 1.0, 3.0):
            ref = np.array([vb.ESPLMag2(x, rho) for x in u])
            check(f"uniform disc of {rho} vs VBMicrolensing, whose table is coarser",
                  np.abs(gaiaphot.lens_magnification(u, rho) / ref - 1).max(), 3e-3)
    except ImportError:
        print("     VBMicrolensing not installed, skipped")

    print(f"Fits to {n_fit} simulated planets")
    events = planets(n_fit, rng)
    for limited in (False, True):
        reports = fit([c for _, _, c in events], 0.3, difference_flux=not limited)
        behind, pulls = 0, []
        for (_, true, (t, f, e)), r in zip(events, reports):
            def residual(p):
                a = gaiaphot.lens_magnification(np.hypot((t - p[0]) / p[1], p[2]), p[3], 0.3, False)
                x = np.c_[a, np.ones_like(a)] / e[:, None]
                return f / e - x @ (nnls(x, f / e)[0] if limited else np.linalg.solve(x.T @ x, x.T @ (f / e)))

            low = [0, 1e-4, 0, 1e-4]
            s = least_squares(residual, true, bounds=(low, [70, 70, 15, 10]), x_scale=np.maximum(true, 1e-3), diff_step=1e-6, max_nfev=30)
            best = min(r["disc"]["chi2"], r["point"]["chi2"])
            behind = max(behind, best - 2 * s.cost)
            d = r["disc"]
            pulls.append((d["t0"] - true[0]) / np.sqrt(d["covariance"][0][0]))
        fluxes = "no negative blend" if limited else "any blend"
        check(f"chi-squared above scipy's when scipy starts from the truth, {fluxes}", behind, 1)
    pulls = np.array(pulls)
    print(f"     error in t0 over its uncertainty: middle 68% spans {np.ptp(np.percentile(pulls, [16, 84])) / 2:.2f} (1 expected)")

    print("Classification at Roman's cadence")
    events = planets(n_cls, rng)
    reports = fit([c for _, _, c in events])
    table("planets", [g for g, _, _ in events], reports)
    strong = [r["verdict"] == "lens" for (g, _, _), r in zip(events, reports) if g > 1e4]
    check("strong planets not called lens", 1 - np.mean(strong), 0.05 if args.fast else 0.03)
    events = flares(n_cls, rng)
    reports = fit([c for _, _, c in events])
    table("flares ", [g for g, _, _ in events], reports)
    check("flares called lens", np.mean([r["verdict"] == "lens" for r in reports]), 0.01 if args.fast else 0.005)

    print("all checks passed" if not failures else f"{failures} checks FAILED")
    sys.exit(bool(failures))
