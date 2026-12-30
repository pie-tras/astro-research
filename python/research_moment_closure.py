"""Toy fixed-VIM regression with nuisance controls; NumPy only, no network.
Run: python python/research_moment_closure.py
Not a Gaia LSF simulator or calibrated survey false-alarm test.
"""
import time
import numpy as np


def test(y, X, Z):
    """Nested least squares, estimated common variance, F(2, residual df)."""
    Q, _ = np.linalg.qr(X)
    z = Z - Q @ (Q.T @ Z)
    u = y - Q @ (Q.T @ y)
    if np.linalg.svd(z, compute_uv=False)[-1] < .05:
        return False, None
    fit = np.linalg.lstsq(z, u, rcond=None)[0]
    rss = np.sum((u - z @ fit) ** 2)
    df = len(y) - X.shape[1] - 2
    gain = max(0., u @ u - rss)
    p = (1 + gain / rss) ** (-df / 2)  # F(2, df) survival
    return p < .001, fit


def trial(n=1000, seed=2912):
    rng = np.random.default_rng(seed)
    out = {}
    for mode in ('null', 'offset', 'scan_artifact', 'chromatic_null',
                 'noisy_null', 'single_event'):
        counts = np.zeros((2, 2), dtype=int)
        errors = [[], []]
        for _ in range(n):
            t = np.sort(rng.uniform(-2.5, 2.5, 48))
            a = rng.uniform(0, 2 * np.pi, len(t))
            nx, ny = np.cos(a), np.sin(a)
            p = np.cos(2 * np.pi * t) * nx + np.sin(2 * np.pi * t) * ny
            X = np.column_stack([nx, ny, t * nx, t * ny, p])
            d = np.zeros(len(t))
            if mode == 'scan_artifact':
                d = -.08 * (1 + np.cos(2 * a))
            else:
                d[rng.choice(len(t), 1 if mode == 'single_event' else 10,
                             replace=False)] = -.10
            g = d / (1 + d)
            dm = d + rng.normal(0, .002, len(t))
            gm = dm / (1 + dm)
            Z = np.column_stack([gm * nx, gm * ny])
            pos = np.array([30., 40.]) if mode in ('offset', 'single_event') else np.zeros(2)
            ck = rng.uniform(-6, 5, len(t))  # illustrative mas micron
            colour = ck * (d != 0)  # event colour basis, coefficient fitted
            H = np.column_stack([X, np.cos(3*a), np.sin(3*a), ck, colour])
            y = (X @ rng.normal(0, 2, 5) + g * (nx * pos[0] + ny * pos[1])
                 + rng.normal(0, 1. if mode == 'noisy_null' else .5, len(t)))
            if mode == 'scan_artifact':
                y += 2*np.cos(3*a) + 1.5*np.sin(3*a)
            if mode == 'chromatic_null':
                y += .3 * colour  # illustrative effective wavenumber change
            # A real search also needs a flux-vs-angle diagnostic, not a veto
            # based only on this idealized astrometric test.
            if (np.abs(dm) > .02).sum() < 3:
                continue
            for j, design in enumerate((X, H)):
                flag, fit = test(y, design, Z)
                if fit is not None:
                    counts[j] += (1, int(flag))
                    errors[j].append(np.linalg.norm(fit - pos))
        out[mode] = [(int(e), int(f), round(float(np.median(err)), 2) if err else None)
                     for (e, f), err in zip(counts, errors)]
    return out


if __name__ == '__main__':
    start = time.perf_counter()
    for mode, result in trial().items():
        print(mode, 'basic / nuisance: eligible, flagged, median error (mas):', result)
    print(f'elapsed: {time.perf_counter() - start:.3f} s')
