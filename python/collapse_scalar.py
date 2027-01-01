"""Solve one real collapse at the edge of a visible singularity and record the wave that gets far away.

The matter is a massless scalar field in perfect spherical symmetry, the textbook case (Choptuik 1993).
It sends out scalar waves, not gravitational waves, so its signal is a stand-in for the shape only.
Method: light cones and the equations of Goldwirth and Piran (1987); points fall inward with the light
and are refilled where needed, close to Garfinkle (1995). Units G = c = 1. Needs numpy.

    python3 python/collapse_scalar.py      # about 2 minutes; checks itself, writes python/collapse_scalar.json
"""
import json
import pathlib

import numpy as np

OUT = pathlib.Path(__file__).with_suffix(".json")


def cum(y, x):
    return np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])


def rate(r, h):
    """Change of r and h per unit of time at the centre, mean of h, and the metric factors. r[0] is 0."""
    hb, q, gb, d = h.copy(), np.zeros_like(h), np.ones_like(h), np.zeros_like(h)
    hb[1:] = cum(h, r)[1:] / r[1:]
    q[1:] = (h[1:] - hb[1:]) ** 2 / r[1:]
    g = np.exp(np.minimum(4 * np.pi * cum(q, r), 300))
    gb[1:] = cum(g, r)[1:] / r[1:]
    d[1:] = (g[1:] - gb[1:]) * (h[1:] - hb[1:]) / (2 * r[1:])
    return -gb / 2, d, hb, g, gb


def centre(r, h):
    h[0] = np.polyfit(r[1:5], h[1:5], 2)[2]
    return h


def refill(r, h, s, n):
    """Put a new point (cubic fit) into every gap that is too wide for the size s of the collapse."""
    gap = np.diff(r)
    wide = np.flatnonzero(gap > 1.5 * np.maximum(r[:-1], s) / n)
    new = r[wide] + gap[wide] / 2
    j = np.clip(wide - 1, 0, len(r) - 4)
    val = 0
    for a in range(4):
        t = h[j + a].copy()
        for b in range(4):
            if b != a:
                t *= (new - r[j + b]) / (r[j + a] - r[j + b])
        val = val + t
    return np.insert(r, wide + 1, new), np.insert(h, wide + 1, val)


def run(amp, n=60, r0=0.7, w=0.3, rmax=1e4, smin=1e-7):
    """Returns whether a black hole forms, and rows of: time at the centre, time far away, wave far away
    (r times the field), mass, redshift factor, field at the centre."""
    s = w
    r = np.concatenate([np.arange(n) * s / n, s * np.exp(np.arange(0, np.log(rmax / s), 1 / n))])
    f = amp * r**2 * np.exp(-(((r - r0) / w) ** 2))
    h = 3 * f - 2 * r * (r - r0) / w**2 * f
    u = far = 0.0
    rows = []
    while True:
        v, d, hb, g, gb = rate(r, h)
        x = 1 - gb / g  # 2m/r
        rows.append((u, far, np.trapezoid(h, r), cum(2 * np.pi * gb / g * (h - hb) ** 2, r)[-1], g[-1], hb[0]))
        if not x.max() <= 0.99 or x.max() < 0.02:
            return not x.max() <= 0.99, np.array(rows)
        i = np.flatnonzero((x[1:-1] > x[:-2]) & (x[1:-1] >= x[2:]) & (x[1:-1] > 0.3 * x.max())) + 1
        if len(i):  # the first clear peak of 2m/r marks the size of the collapse
            s = max(smin, min(s, r[i[0]]))
        du = s / n * min(1, 3 * (1 - x.max()))  # slower when a horizon is about to form
        r1, h1 = r + v * du, h + d * du
        ok = r1 > 0.2 * s / n  # the others have reached the centre
        ok[0], r1[0] = True, 0
        r1, h1 = r1[ok], centre(r1[ok], h1[ok])
        v1, d1, _, g1, _ = rate(r1, h1)
        r2, h2 = r[ok] + du * (v[ok] + v1) / 2, h[ok] + du * (d[ok] + d1) / 2
        ok = r2 > 0.2 * s / n
        ok[0], r2[0] = True, 0
        r, h = refill(r2[ok], centre(r2[ok], h2[ok]), s, n)
        far += du * (g[-1] + g1[-1]) / 2
        u += du


def edge(n=60, lo=0.05, hi=0.25):
    """Largest amplitude that does not make a black hole."""
    while lo < (m := (lo + hi) / 2) < hi:
        lo, hi = (lo, m) if run(m, n)[0] else (m, hi)
    return lo


def echoes(rows):
    """Echo period and size of the swings of the field at the centre."""
    f = rows[:, 5]
    i = np.flatnonzero((np.abs(f[1:-1]) > np.abs(f[:-2])) & (np.abs(f[1:-1]) >= np.abs(f[2:]))) + 1
    t = rows[i, 0]
    return 2 * np.log((t[4] - t[3]) / (t[5] - t[4])), np.abs(f[i[2:6]]).mean()


def exponent(amp, n=60):
    """How the smallest size reached depends on the distance to the edge."""
    k = np.arange(8, 25, 1.0)
    size = []
    for x in k:
        rows = run(amp * (1 - np.exp(-x)), n)[1]
        size.append(np.log(np.abs(np.gradient(rows[:, 5], rows[:, 0])).max()))
    return np.polyfit(k, size, 1)[0]


def thin(rows, end):
    """About 500 rows, closer together near the end."""
    left = np.log(np.maximum(end - rows[:, 1], 0) + 1e-5 * end)
    path = np.concatenate([[0], np.cumsum(np.abs(np.diff(left)) + np.abs(np.diff(rows[:, 1])) / end)])
    keep = np.unique(np.searchsorted(path, np.linspace(0, path[-1], 500)).clip(max=len(rows) - 1))
    return [[round(float(t), 8), round(float(c), 8)] for t, c in rows[keep, 1:3]]


def main():
    np.seterr(all="ignore")  # a run ends with an overflow when a strong black hole forms at once
    amp = edge()
    _, rows = run(amp)
    period, swing = echoes(rows)
    gamma = exponent(amp)
    news = np.gradient(rows[:, 2], rows[:, 1])
    sent = np.trapezoid(4 * np.pi * news**2, rows[:, 1])
    lost = rows[0, 3] - rows[-1, 3]
    print(f"edge at amplitude {amp:.8f}; echo period {period:.3f} (published 3.44); "
          f"exponent {gamma:.3f} (published 0.374); swing {swing:.3f} (published 0.61)")
    print(f"mass lost {lost:.5f} of {rows[0, 3]:.5f}, carried by the wave {sent:.5f}")
    assert abs(period - 3.445) < 0.05 and abs(gamma - 0.374) < 0.01 and abs(sent / lost - 1) < 0.005
    hole, over = run(amp * 1.01)
    assert hole and np.isfinite(over).all()
    print(f"1% above the edge: black hole with {over[-1, 3] / over[0, 3]:.0%} of the mass")
    OUT.write_text(json.dumps({"note": "columns: time far away, wave (r times field); G = c = 1; made by collapse_scalar.py",
                               "edge": {"mass": round(rows[0, 3], 6), "wave": thin(rows, rows[-1, 1])},
                               "above": {"mass": round(over[0, 3], 6), "left": round(over[-1, 3], 6),
                                         "wave": thin(over, over[-1, 1])}}) + "\n")


if __name__ == "__main__":
    main()
