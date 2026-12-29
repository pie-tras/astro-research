"""Did Gaia look at the short microlensing events that OGLE and KMTNet found, and did it see the same thing?

    python event_lists.py find --work DIR [--longest 5]            # events with a Gaia look within one Einstein time
    python event_lists.py fit  --work DIR EVENT:GAIA_SOURCE ...    # one shape for all telescopes, with and without a shift

`find` asks for one Gaia cone per event, about 20 minutes for 1,800 events. `gaiaphot` must be built with `cargo build --release`.
The lists and light curves belong to OGLE (Udalski et al. 2015, AcA 65, 1) and KMTNet (Kim et al. 2016, JKAS 49, 37). Both ask to be
cited, and OGLE's Early Warning System data need its permission before they are reproduced, so nothing of them is kept in this repository.
"""
import argparse
import os
import re
import subprocess
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import least_squares

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GAIAPHOT = os.path.join(ROOT, "target", "release", "gaiaphot")
OGLE = "https://www.astrouw.edu.pl/ogle/ogle4/ews/"
KMTNET = "https://kmtnet.kasi.re.kr/~ulens/event/"
YEARS = range(2014, 2020)  # Gaia DR4 ends in January 2020
EPOCH = 2455197.5
TDB_UTC, TCB_TDB = 69.2 / 86400, 19.5 / 86400


def get(url, path):
    if not os.path.exists(path):
        with urllib.request.urlopen(url, timeout=120) as r:
            data = r.read()
        with open(path + ".part", "wb") as f:
            f.write(data)
        os.replace(path + ".part", path)
    with open(path, encoding="utf-8", errors="replace") as f:
        return f.read()


def degrees(ra, dec):
    r, d = ([abs(float(x)) for x in s.split(":")] for s in (ra, dec))
    value = [a + b / 60 + c / 3600 for a, b, c in (r, d)]
    return 15 * value[0], -value[1] if dec[0] == "-" else value[1]


def events(work):
    """name, ra, dec, t0 (days since JD 2455197.5, TDB), te, u0, partner (OGLE's number in KMTNet's list)."""
    rows = []
    for y in YEARS:
        for line in get(f"{OGLE}{y}/lenses.par", f"{work}/ogle{y}.txt").splitlines():
            p = line.split()
            if len(p) > 10 and re.match(r"\d{4}-BLG", p[0]):
                rows.append(("OGLE-" + p[0], *degrees(p[3], p[4]), p[5], p[7], p[8], ""))
        if y >= 2016:
            for line in get(f"{KMTNET}{y}/listpage.dat", f"{work}/kmt{y}.txt").splitlines():
                m = re.match(r"(KMT-\S+)\s.*?(\d\d:\d\d:\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)(.*)", line)
                if m:
                    o = re.search(r"OB(\d\d)(\d{4})", m[7])
                    rows.append((m[1], *degrees(m[2], m[3]), m[4], m[5], m[6], f"OGLE-20{o[1]}-BLG-{o[2]}" if o else ""))
    t = pd.DataFrame(rows, columns=["name", "ra", "dec", "t0", "te", "u0", "partner"])
    for c in ("t0", "te", "u0"):
        t[c] = pd.to_numeric(t[c], errors="coerce")
    t.loc[t.t0 < 1e6, "t0"] += 2450000
    t["t0"] += TDB_UTC - EPOCH
    return t.dropna()


def magnification(u):
    u = np.maximum(np.abs(u), 1e-3)
    return (u * u + 2) / (u * np.sqrt(u * u + 4))


def gaia_curve(g, t0, quiet):
    """Time (TDB), flux relative to the level more than `quiet` days from t0, and error, not below the star's scatter there."""
    t, f, e = g.g_obs_time.values - TCB_TDB, g.g_flux.values, g.g_flux_error.values
    far = abs(t - t0) > quiet
    if far.sum() < 4:
        return None
    level = np.median(f[far])
    return t, f / level, np.maximum(np.hypot(e / level, 0.004), 1.4826 * np.median(abs(f[far] / level - 1)))


def find(work, longest):
    t = events(work)
    short = t[t.te < longest]
    print(f"{len(t)} entries, {len(short)} shorter than {longest} days")
    os.makedirs(f"{work}/cones", exist_ok=True)

    def cone(x):
        path = f"{work}/cones/{x.name}.parquet"
        if not os.path.exists(path):
            subprocess.run([GAIAPHOT, "cone", "--ra", str(x.ra), "--dec", str(x.dec), "--radius", "0.0003", "--out", path], check=True, stdout=subprocess.DEVNULL)
        g = pq.read_table(path, columns=["source_id", "ra", "dec", "phot_g_mean_mag"]).to_pandas()
        return g.assign(name=x.name, separation=3600 * np.hypot((g.ra - x.ra) * np.cos(np.radians(x.dec)), g.dec - x.dec)).drop(columns=["ra", "dec"])

    with ThreadPoolExecutor(8) as pool:
        near = pd.concat(pool.map(cone, [x for x in short.set_index("name", drop=False).itertuples(index=False)]))
    ids, light = f"{work}/ids.parquet", f"{work}/epochs.parquet"
    pq.write_table(pa.table({"source_id": np.unique(near.source_id.values)}), ids)
    subprocess.run([GAIAPHOT, "epochs", "--ids-from", ids, "--out", light], check=True)
    g = pq.read_table(light, columns=["source_id", "g_obs_time", "g_flux", "g_flux_error"]).to_pandas().dropna()
    curves, rows = dict(list(g.groupby("source_id"))), []
    for x in near.merge(short, on="name").itertuples():
        c = gaia_curve(curves[x.source_id], x.t0, 4 * x.te) if x.source_id in curves else None
        if c is None or not (k := abs(c[0] - x.t0) < x.te).any():
            continue
        time, flux, w = c[0][k], c[1][k], c[2][k] ** -2
        expected = magnification(np.hypot(max(x.u0, 0.05), (time - x.t0) / x.te)) - 1
        rows.append((x.name, x.source_id, x.separation, x.phot_g_mean_mag, x.te, k.sum(), (expected * w).sum() / w.sum(),
                     ((flux - 1) * w).sum() / w.sum(), ((flux - 1) * w).sum() / np.sqrt(w.sum())))
    r = pd.DataFrame(rows, columns=["name", "source_id", "separation", "g_mag", "te", "looks", "expected_rise", "rise", "rise_errors"])
    r.to_csv(f"{work}/looks.csv", index=False)
    print(f"Gaia looked within one Einstein time of the peak: {r.name.nunique()} entries, {r[r.looks >= 3].name.nunique()} at least 3 times")
    print(r[r.rise_errors > 4].sort_values("te").round(3).to_string())


def linear(a, f, e):
    """Residuals of the best source flux and blend for a magnification, forgiving to outliers."""
    m, w = np.c_[a, np.ones_like(a)] / e[:, None], np.ones(len(f))
    for _ in range(6):
        c = np.linalg.lstsq(m * w[:, None], f / e * w, rcond=None)[0]
        r = f / e - m @ c
        w = 1 / np.sqrt(1 + (r / 3) ** 2)
    return r


def ground(work, t, name):
    """Light curves of an event from OGLE and each KMTNet site, under any of its names."""
    x = t[t.name == name].iloc[0]
    names = {name, x.partner} | set(t.name[t.partner == name]) - {""}
    names |= set(t.name[(t.partner == x.partner) & (x.partner != "")])
    os.makedirs(f"{work}/ground", exist_ok=True)
    out = []
    for n in sorted(names - {""}):
        y = n.split("-")[1]
        if n.startswith("OGLE"):
            a = np.array([[float(v) for v in s.split()[:3]] for s in get(f"{OGLE}{y}/blg-{n[-4:]}/phot.dat", f"{work}/ground/{n}.txt").splitlines()])
            f = 10 ** (-0.4 * (a[:, 1] - 18))
            out.append((a[:, 0] - EPOCH + TDB_UTC, f, f * a[:, 2] * 0.921))
            continue
        page = get(f"{KMTNET}{y}/view.php?event={n}", f"{work}/ground/{n}.html")
        for link in sorted(set(re.findall(r"href=(data/[^>]*KMT[ACS]\d\d_I\.pysis)", page))):
            text = get(f"{KMTNET}{y}/{link}", f"{work}/ground/{n}-{os.path.basename(link)}")
            a = np.array([[float(v) for v in s.split()[:6]] for s in text.splitlines() if s.strip() and s[0] != "#"])
            a = a[np.isfinite(a).all(axis=1) & (a[:, 2] > 0) & (a[:, 5] < 8)]  # seeing below 8 pixels
            if len(a):
                unit = np.median(a[:, 2])
                out.append((a[:, 0] + 2450000 - EPOCH + TDB_UTC, -a[:, 1] / unit, a[:, 2] / unit))
    return x, out


def search(sets, x, shifted):
    """Fit t0, te, u0 to all sets, and if `shifted` also the offset of the last one along and across the path, in Einstein radii."""
    def residuals(p):
        out = []
        for i, (t, f, e) in enumerate(sets):
            along, across = p[3:] if shifted and i == len(sets) - 1 else (0, 0)
            out.append(linear(magnification(np.hypot(np.exp(p[2]) + across, (t - p[0]) / np.exp(p[1]) - along)), f, e))
        return np.concatenate(out)

    best = None
    for w in (0.7, 1, 1.5):
        for u in (max(x.u0, 0.05), 0.2, 0.7):
            for s in [(0.2, 0.2), (-0.2, -0.2), (-0.3, 0.2), (0.3, -0.2)] if shifted else [()]:
                q = least_squares(residuals, [x.t0, np.log(x.te * w), np.log(u), *s], loss="soft_l1", f_scale=3, max_nfev=80,
                                  x_scale=[x.te * 0.1] + [0.1] * (2 + len(s)))
                best = q if best is None or q.cost < best.cost else best
    return best, residuals(best.x)


def fit(work, pairs):
    warnings.simplefilter("ignore")
    t = events(work)
    g = pq.read_table(f"{work}/epochs.parquet", columns=["source_id", "g_obs_time", "g_flux", "g_flux_error"]).to_pandas().dropna()
    for pair in pairs:
        name, source = pair.split(":")
        x, sets = ground(work, t, name)
        sets = [tuple(a[abs(s[0] - x.t0) < 150] for a in s) for s in sets]
        sets = [s for s in sets if len(s[0]) > 20 and (abs(s[0] - x.t0) < 3 * x.te).sum() >= 2]
        _, r = search(sets, x, False)  # only to put the errors right
        ends = np.cumsum([len(s[0]) for s in sets])
        sets = [(a, b, e * max(0.3, 1.4826 * np.median(abs(k)))) for (a, b, e), k in zip(sets, np.split(r, ends[:-1]))]
        c = gaia_curve(g[g.source_id == int(source)].sort_values("g_obs_time"), x.t0, 30)
        sets.append((c[0], c[1], c[2] * np.sqrt(np.maximum(c[1], 1))))
        near = abs(c[0] - x.t0) < 4 * x.te
        same, r = search(sets, x, False)
        moved, _ = search(sets, x, True)
        print(f"{name}: te {np.exp(same.x[1]):.2f} d, u0 {np.exp(same.x[2]):.2f}; Gaia's {near.sum()} points near it, in errors: "
              f"{np.round(r[-len(c[0]):][near], 1).tolist()}")
        print(f"   a shift of ({moved.x[3]:.2f}, {moved.x[4]:.2f}) Einstein radii improves chi-squared by {2 * (same.cost - moved.cost):.1f}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("task", choices=["find", "fit"])
    p.add_argument("pairs", nargs="*")
    p.add_argument("--work", required=True)
    p.add_argument("--longest", type=float, default=5)
    a = p.parse_args()
    os.makedirs(a.work, exist_ok=True)
    if a.task == "find":
        find(a.work, a.longest)
    else:
        fit(a.work, a.pairs)


if __name__ == "__main__":
    main()
