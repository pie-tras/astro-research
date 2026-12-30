"""Do the LMC events vary the same way in images that the search did not use?

    diffphot fetch-roman --program 1018 --prefix <exposure> --out b       # 130 unused exposures of 29-30 November 2026
    diffphot run --dataset "Roman LMC other exposures" --max-events 800 --out unused b/*.asdf
    python3 findings/repeat_lmc.py <run of the search> unused

Writes input/lmc_repeat.csv. `repeat_corr` compares the new brightness with the old one at the same time.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).parent
MATCH = 0.1  # arcsec
GAP = 10 / 1440  # days to the nearest old measurement


def load(run):
    t = {n: pd.read_parquet(Path(run) / f"{n}.parquet") for n in ("images", "events", "event_epochs", "sources", "flux")}
    curves = {}
    for i, q in t["event_epochs"][t["event_epochs"].flag == 0].sort_values("time").groupby("event_id"):
        curves["event", i] = q.time.to_numpy(), q.flux.to_numpy()
    for i, q in t["flux"][t["flux"].flag == 0].sort_values("g_obs_time").groupby("source_id"):
        curves["star", i] = q.g_obs_time.to_numpy(), q.g_flux.to_numpy()
    return t, curves


def flat(ra, dec):
    return np.c_[np.asarray(ra) * np.cos(np.radians(69.5)), np.asarray(dec)] * 3600


def correlate(old, new):
    near = np.abs(old[0][:, None] - new[0]).min(0) < GAP
    if len(old[0]) < 20 or near.sum() < 15:
        return np.nan, int(near.sum())
    return np.corrcoef(np.interp(new[0][near], *old), new[1][near])[0, 1], int(near.sum())


def period(t, f):
    """Best period in hours, for curves that show two cycles or more: a fit of four harmonics."""
    grid, best = 1 / np.linspace(1 / 12, 1 / 2, 1500), (0, np.nan)
    for p in grid:
        a = 2 * np.pi * 24 * t[:, None] / p * np.arange(1, 5)
        m = np.c_[np.ones(len(t)), np.sin(a), np.cos(a)]
        e = f - m @ np.linalg.lstsq(m, f, rcond=None)[0]
        best = max(best, (1 - e.var() / f.var(), p))
    return best


def main(old_run, new_run):
    old, a = load(old_run)
    new, b = load(new_run)
    assert not set(old["images"].name) & set(new["images"].name), "the two runs share images"
    trees = {k: cKDTree(flat(new[t].ra, new[t].dec)) for k, t in (("event", "events"), ("star", "sources"))}
    ids = {"event": new["events"].event_id.to_numpy(), "star": new["sources"].source_id.to_numpy()}

    def find(ra, dec):
        for k in ("event", "star"):
            d, i = trees[k].query(flat([ra], [dec])[0])
            if d < MATCH and (k, ids[k][i]) in b:
                return b[k, ids[k][i]], k
        return None, ""

    rows = []
    for x in pd.read_csv(HERE / "input/lmc_variables.csv").itertuples():
        p, (q, kind) = a.get(("event", x.event_id)), find(x.ra, x.dec)
        corr, n = correlate(p, q) if p and q else (np.nan, 0)
        fit, hours = 0, np.nan
        if corr >= 0.8:
            t, f = p
            if kind == "event":
                off = np.median(q[1] - np.interp(q[0], t, f))
                t, f = np.r_[t, q[0]], np.r_[f, q[1] - off]
            fit, hours = period(t, f)
        rows.append((x.event_id, n, corr, hours if fit > 0.8 and hours < 11.99 else np.nan))
    out = pd.DataFrame(rows, columns=["event_id", "unused_images", "repeat_corr", "period_hours"])
    out.round({"repeat_corr": 3, "period_hours": 2}).to_csv(HERE / "input/lmc_repeat.csv", index=False)

    events = cKDTree(flat(old["events"].ra, old["events"].dec))
    s = old["sources"]
    s = s[events.query(flat(s.ra, s.dec))[0] > 1].sample(6000, random_state=1)
    c = np.array([correlate(a["star", x.source_id], q)[0] for x in s.itertuples()
                  if ("star", x.source_id) in a and (q := find(x.ra, x.dec)[0])])
    c = c[np.isfinite(c)]
    print(f"{len(c)} ordinary stars: {np.mean(c >= 0.8):.2%} at 0.8 or more, {np.mean(c >= 0.3):.2%} at 0.3 or more")
    print(out.repeat_corr.describe())


if __name__ == "__main__":
    main(*sys.argv[1:])
