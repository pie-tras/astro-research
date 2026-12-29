"""Time the microlensing fit against MulensModel and VBMicrolensing on one simulated planet.

    pip install MulensModel VBMicrolensing
    python lens_bench.py [--slow]        # --slow adds MulensModel's fit, about 20 s
"""
import argparse
import time
from pathlib import Path

import MulensModel
import numpy as np
import VBMicrolensing
from scipy.optimize import least_squares, minimize

import gaiaphot
from lens_validate import CADENCE, fit

p = argparse.ArgumentParser()
p.add_argument("--slow", action="store_true")
slow = p.parse_args().slow

TRUE = (20.123, 0.3, 0.35, 0.25)  # t0, te, u0, rho
START = (20.1, 0.4, 0.5, 0.4)
rng = np.random.default_rng(1)
t = np.arange(0, 40, CADENCE)
shape = lambda q, parallel=False: gaiaphot.lens_magnification(np.hypot((t - q[0]) / q[1], q[2]), q[3], 0.0, parallel)
e = np.full(len(t), 0.01)
f = shape(TRUE) + 0.5 + 0.01 * rng.normal(size=len(t))


def best(call, n=5):
    times = []
    for _ in range(n):
        s = time.perf_counter()
        out = call()
        times.append(time.perf_counter() - s)
    return min(times), out


vb = VBMicrolensing.VBMicrolensing()
vb.LoadESPLTable(str(next(Path(VBMicrolensing.__path__[0]).rglob("ESPL.tbl"))))
times = t.tolist()
vbm = lambda q: np.array(vb.ESPLLightCurve([np.log(abs(q[2])), np.log(q[1]), q[0], np.log(q[3])], times)[0])


def residual(q):
    a = vbm(q)
    x = np.c_[a, np.ones_like(a)] / e[:, None]
    return f / e - x @ np.linalg.solve(x.T @ x, x.T @ (f / e))


def event(q):
    m = MulensModel.Model(dict(t_0=q[0], t_E=q[1], u_0=q[2], rho=q[3]))
    m.set_magnification_methods([q[0] - 3, "finite_source_uniform_WittMao94", q[0] + 3])
    return MulensModel.Event(MulensModel.MulensData([t, f, e], phot_fmt="flux"), m)


print(f"{len(t)} points, one core unless noted")
a, ref = best(lambda: vbm(TRUE))
b, own = best(lambda: shape(TRUE))
print(f"light curve of a disc: VBMicrolensing {a * 1e3:.2f} ms, gaiaphot {b * 1e3:.2f} ms ({a / b:.1f}x), "
      f"largest difference {np.abs(ref / own - 1).max():.0e}")
a, _ = best(event(TRUE).get_chi2)
print(f"one chi-squared, MulensModel: {a * 1e3:.1f} ms")
if slow:
    ev = event(START)

    def chi2(q):
        if q[1] <= 0 or q[3] <= 0:
            return 1e30
        x = ev.model.parameters
        x.t_0, x.t_E, x.u_0, x.rho = q
        return ev.get_chi2()

    a, r = best(lambda: minimize(chi2, START, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-4, maxiter=2000)), 1)
    print(f"fit from one start, MulensModel + Nelder-Mead: {a:.1f} s, chi-squared {r.fun:.1f}")
a, r = best(lambda: least_squares(residual, START, x_scale=[0.1] * 4, diff_step=1e-4))
print(f"fit from one start, VBMicrolensing + scipy: {a * 1e3:.0f} ms, chi-squared {2 * r.cost:.1f}")
b, r = best(lambda: fit([(t, f, e)], parallel=False)[0])
print(f"full search, both lenses and a flare, gaiaphot: {b * 1e3:.0f} ms, chi-squared {min(r['point']['chi2'], r['disc']['chi2']):.1f}")
b, _ = best(lambda: fit([(t, f, e)] * 64), 3)
print(f"the same per star, all cores: {b / 64 * 1e3:.1f} ms")
