"""Inputs shared by validate.py and bench.py."""
import numpy as np
import pyarrow.parquet as pq

# Gaia DR4 Vega zero points, as in mag.rs
ZP = {"g": 25.6237152, "bp": 25.3313385, "rp": 24.7746569}
COLUMNS = ("source_id", "g_obs_time", "g_flux", "g_flux_error")


def synthetic(n_sources, seed=1, epochs=(30, 90)):
    """Light curves with Gaia-like sampling: 66 months, pairs of transits 106.5 min apart,
    revisits every few weeks, and a third of the sources periodic."""
    rng = np.random.default_rng(seed)
    t, f, e, off = [], [], [], [0]
    for i in range(n_sources):
        n = rng.integers(*epochs)
        visits = np.sort(rng.uniform(1665, 3665, n // 2 + 1))
        ti = np.sort(np.concatenate([visits, visits + 106.5 / 1440]))[:n]
        mag = rng.uniform(12, 19)
        y = np.full(n, mag)
        if i % 3 == 0:
            y += rng.uniform(0.05, 0.4) * np.sin(2 * np.pi * ti * rng.uniform(0.05, 8) + rng.uniform(0, 6))
        flux = 10 ** (0.4 * (ZP["g"] - y))
        err = flux * (0.002 + 0.01 * 10 ** (0.3 * (mag - 19)))
        flux = flux + rng.normal(0, err)
        flux[rng.random(n) < 0.02] *= 1.5  # outliers for the clipping to remove
        t.append(ti), f.append(flux), e.append(err), off.append(off[-1] + n)
    return np.concatenate(t), np.concatenate(f), np.concatenate(e), np.array(off, dtype=np.int64)


def load(path, limit=None):
    """Epoch photometry parquet in the DR4 layout -> usable G epochs, grouped by source."""
    d = pq.read_table(path, columns=list(COLUMNS))
    sid = d["source_id"].to_numpy()
    t, f, e = (np.asarray(d[c].to_numpy(zero_copy_only=False), dtype=float) for c in COLUMNS[1:])
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (f > 0) & (e > 0)
    sid, t, f, e = sid[ok], t[ok], f[ok], e[ok]
    off = np.array([0], dtype=np.int64) if len(sid) == 0 else np.concatenate([[0], np.flatnonzero(np.diff(sid)) + 1, [len(sid)]]).astype(np.int64)
    if limit and len(off) > limit + 1:
        off = off[: limit + 1]
        t, f, e = (a[: off[-1]].copy() for a in (t, f, e))
    return t, f, e, off
