"""Toy only: flux/photocentre closure with 1D scan projections.
Run: python python/research_moment_closure.py
Requires NumPy. No network or survey data. Not a Gaia simulator or calibrated FAP.
"""
import time
import numpy as np


def trial(n=1000, seed=2912):
    rng = np.random.default_rng(seed)
    out = {}
    for mode in ("null", "offset", "scan_artifact", "single_event"):
        vals = []
        for _ in range(n):
            t = np.sort(rng.uniform(-2.5, 2.5, 48))
            a = rng.uniform(0, 2 * np.pi, len(t))
            nx, ny = np.cos(a), np.sin(a)
            p = np.cos(2 * np.pi * t) * nx + np.sin(2 * np.pi * t) * ny
            X = np.column_stack([nx, ny, t * nx, t * ny, p])
            d = np.zeros(len(t))
            if mode == "scan_artifact":
                d = -.08 * (1 + np.cos(2 * a))
            else:
                d[rng.choice(len(t), 1 if mode == "single_event" else 10,
                             replace=False)] = -.10
            g = d / (1 + d)
            dm = d + rng.normal(0, .002, len(t))
            gm = dm / (1 + dm)
            Z = np.column_stack([gm * nx, gm * ny])
            pos = (np.array([30., 40.]) if mode in ("offset", "single_event")
                   else np.zeros(2))
            y = (X @ rng.normal(0, 2, 5) + g * (nx * pos[0] + ny * pos[1])
                 + rng.normal(0, .5, len(t)))
            if mode == "scan_artifact":
                # Deliberately degenerate contamination, not a real variable source.
                y += g * (30 * nx + 40 * ny)
            Q = np.linalg.qr(X)[0]
            z = Z - Q @ (Q.T @ Z)
            u = y - Q @ (Q.T @ y)
            s = np.linalg.svd(z, compute_uv=False)
            if (np.abs(dm) > .02).sum() < 3 or s[-1] < .05:
                vals.append((0, np.nan, False))
                continue
            fit = np.linalg.lstsq(z, u, rcond=None)[0]
            delta = (u @ u - np.sum((u - z @ fit) ** 2)) / .5 ** 2
            vals.append((delta, np.linalg.norm(fit - pos), True))
        v = np.array(vals)
        good = v[:, 2] > 0
        out[mode] = (int(good.sum()), int(((v[:, 0] > 13.8155) & good).sum()),
                     float(np.median(v[good, 1])) if good.any() else None)
    return out


if __name__ == "__main__":
    start = time.perf_counter()
    for mode, result in trial().items():
        print(mode, "eligible, flagged, median offset error (mas):", result)
    print(f"elapsed: {time.perf_counter() - start:.3f} s")
