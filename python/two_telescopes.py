"""Short brightenings that Gaia and the ROME/REA survey saw at the same time.

    python two_telescopes.py plan    --work DIR              # how often both look, and which planets both would catch
    python two_telescopes.py search  --work DIR              # Gaia's one-time brightenings, checked in ROME/REA
    python two_telescopes.py lenses  --work DIR              # known lensing events that both covered

DIR is filled once: about 12 GB for the 20 fields. `gaiaphot` must be built with `cargo build --release`. The results are in
docs/two-telescopes.md.
"""
import argparse
import io
import os
import subprocess
import urllib.parse
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

from rome_tables import curve, fetch

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GAIAPHOT = os.path.join(ROOT, "target", "release", "gaiaphot")
TAP = "https://dc.zah.uni-heidelberg.de/tap/sync"
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariMicrolensing/"
EPOCH = 2455197.5
FIELDS = range(1, 21)
COLUMNS = ("source_id,transit_id,g_n_obs,g_obs_time,g_flux,g_flux_error,bp_obs_time,bp_flux,bp_flux_error,rp_obs_time,rp_flux,"
           "rp_flux_error,transit_acq_flags,transit_proc_flags")
KAPPA = 8.144  # 4 G / (c^2 au), mas per solar mass
PLANETS = {"Earth": 3.0e-6, "Neptune": 5.15e-5, "Saturn": 2.86e-4, "Jupiter": 9.55e-4, "10 Jupiters": 9.55e-3}


def query(adql, path):
    """The answer of the data centre in Heidelberg as a table, kept in `path`."""
    if not os.path.exists(path):
        form = urllib.parse.urlencode({"LANG": "ADQL", "FORMAT": "csv", "MAXREC": 2_000_000, "QUERY": adql}).encode()
        with urllib.request.urlopen(TAP, form, timeout=300) as r:
            data = r.read()
        pd.read_csv(io.BytesIO(data))
        with open(path + ".part", "wb") as f:
            f.write(data)
        os.replace(path + ".part", path)
    return pd.read_csv(path)


def images(work):
    """Time of every good ROME/REA image in i or r: {field: sorted times}."""
    t = query("select field, hjd, filter, qc_flag from rome.images where hjd is not null", f"{work}/images.csv")
    t = t[(t.qc_flag.fillna(0) == 0) & t["filter"].str.contains("[ir]'")]
    return {f: np.sort(g.hjd.values - EPOCH) for f, g in t.groupby("field")}


def stars(work, field):
    """ROME/REA's stars of a field. In three parts, because the server cuts long answers off."""
    parts = ["np_i <= 60", "np_i > 60 and np_i <= 200", "np_i > 200"]
    ask = "select rome_id, ra, dec, mag_i_mean, np_i from rome.time_series where field = {} and {}"
    got = [query(ask.format(field, p), f"{work}/stars-{field}-{i}.csv") for i, p in enumerate(parts)]
    return pd.concat([g for g in got if len(g)], ignore_index=True)


def gaia(work, field):
    """Download Gaia's stars and light curves of a field."""
    cone, epochs = f"{work}/cone-{field}.parquet", f"{work}/epochs-{field}.parquet"
    s = stars(work, field)
    if not os.path.exists(cone):
        centre = [str((s[c].min() + s[c].max()) / 2) for c in ("ra", "dec")]
        subprocess.run([GAIAPHOT, "cone", "--ra", centre[0], "--dec", centre[1], "--radius", "0.32", "--gmax", "20", "--out", cone], check=True)
    if not os.path.exists(epochs):
        subprocess.run([GAIAPHOT, "epochs", "--ids-from", cone, "--columns", COLUMNS, "--out", epochs], check=True)
    return cone, epochs


def unit(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]


def match(work, field, table):
    """Add the nearest ROME/REA star to rows with ra and dec, and its distance in arcsec."""
    s = stars(work, field)
    far, i = cKDTree(unit(s.ra, s.dec)).query(unit(table.ra, table.dec))
    return table.assign(rome_id=s.rome_id.values[i], i=s.mag_i_mean.values[i], separation=np.degrees(far) * 3600)


# ---- plan

def magnification(u, rho):
    """Point lens, with the largest value that a star of radius rho allows. Good enough to count points."""
    u = np.maximum(u, rho)
    return np.minimum((u * u + 2) / (u * np.sqrt(u * u + 4)), np.sqrt(1 + 4 / rho**2))


def plant(job):
    """Share of planted planets that Gaia, ROME/REA and both would see with at least 3 points of 3 errors and 10 in total."""
    work, field = job
    rng = np.random.default_rng(field)
    look = images(work)[field]
    f = pq.ParquetFile(f"{work}/epochs-{field}.parquet")
    groups = [int(g) for g in rng.choice(f.num_row_groups, min(2, f.num_row_groups), replace=False)]
    t = f.read_row_groups(groups, columns=["source_id", "g_obs_time", "g_flux", "g_flux_error"]).to_pandas().dropna()
    mag = pq.read_table(f"{work}/cone-{field}.parquet", columns=["source_id", "phot_g_mean_mag"]).to_pandas().set_index("source_id").phot_g_mean_mag
    light = {k: v for k, v in t.groupby("source_id") if len(v) > 20 and k in mag.index}
    chosen = rng.choice(list(light), min(1000, len(light)), replace=False)
    out = []
    for name, mass in PLANETS.items():
        seen, n = np.zeros(3), 0
        for k in chosen:
            v = light[k].sort_values("g_obs_time")
            time, flux = v.g_obs_time.values, v.g_flux.values / np.median(v.g_flux.values)
            err = np.maximum(np.maximum(v.g_flux_error.values / np.median(v.g_flux.values), 0.005), 1.48 * np.median(abs(flux - 1)))
            err_rome = max(0.02, 0.05 * 10 ** (0.4 * (mag[k] - 18.7)))
            star = 0.6e-3 if mag[k] > 17.5 else 3e-3  # radius on the sky, mas: dwarf or giant in the bulge
            for _ in range(40):
                n += 1
                shift = 1 / rng.uniform(1, 7.5) - 1 / 8
                ring = np.sqrt(KAPPA * mass * shift)
                te, rho = ring / rng.uniform(4, 9) * 365.25, star / ring
                u0, t0, angle = rng.uniform(0, max(1, rho)), rng.uniform(look[0], look[-1]), rng.uniform(0, 2 * np.pi)
                off = shift / ring * 0.0095 * np.array([np.cos(angle), np.sin(angle)])
                reach = 1.5 * te * max(1, rho)
                hit = []
                for x, e, d in ((time, err, off), (look, err_rome, (0, 0))):
                    a, b = np.searchsorted(x, [t0 - reach - abs(d[0]) * te, t0 + reach + abs(d[0]) * te])
                    z = (magnification(np.hypot((x[a:b] - t0) / te + d[0], u0 + d[1]), rho) - 1) / (e if np.isscalar(e) else e[a:b])
                    hit.append((z > 3).sum() >= 3 and (z * z).sum() > 100)
                seen += [hit[0], hit[1], hit[0] and hit[1]]
        out.append((field, name, n, *(seen / n)))
    return out


def plan(work, workers):
    with ProcessPoolExecutor(workers) as pool:
        rows = [r for x in pool.map(plant, [(work, f) for f in FIELDS]) for r in x]
    t = pd.DataFrame(rows, columns=["field", "planet", "planted", "gaia", "rome", "both"])
    print(t.groupby("planet", sort=False)[["gaia", "rome", "both"]].mean().to_string())
    n = sum(len(m[m.separation < 0.5]) for m in (match(work, f, pq.read_table(f"{work}/cone-{f}.parquet", columns=["ra", "dec"]).to_pandas()) for f in FIELDS))
    print(f"{n} stars in both, counting overlaps of fields twice")


# ---- search

def light_curve(work, rome_id):
    """[(time, flux relative to the median, error)] per filter, errors not below the star's own scatter."""
    out = []
    for t, m, e in curve(f"{work}/curves/{rome_id}.vot").values():
        if len(t) >= 15:
            f = 10 ** (-0.4 * (m - np.median(m)))
            e = f * e * np.log(10) / 2.5
            out.append((t, f, e * max(1.0, 1.4826 * np.median(abs(f - 1)) / np.median(e))))
    return out


def rise(light, start, end):
    """Mean rise of the star in ROME/REA from `start` to `end`, its error, and the number of points."""
    pad = max(0.25, (end - start) / 2)
    w = [(f[k], e[k]) for t, f, e in light for k in [(t > start - pad) & (t < end + pad)]]
    f, e = (np.concatenate([x[i] for x in w]) if w else np.zeros(0) for i in (0, 1))
    if not len(f):
        return np.nan, np.nan, 0
    weight = (1 / e**2).sum()
    return ((f - 1) / e**2).sum() / weight, weight**-0.5, len(f)


def candidates(work, field):
    """Gaia's one-time brightenings of quiet stars lasting up to 6 days, at which ROME/REA was looking."""
    cone, epochs = gaia(work, field)
    out = f"{work}/events-{field}.parquet"
    if not os.path.exists(out):
        subprocess.run([GAIAPHOT, "events", epochs, "--max-width", "12", "--out", out], check=True, stdout=subprocess.DEVNULL)
    t = pq.read_table(out).to_pandas()
    t = t[(t.height > 0) & (t.end_time - t.start_time <= 6) & (t.events_of_source == 1) & ~t.vet_reasons.str.contains("busy_star|usual_range")]
    look = images(work)[field]
    t["images"] = np.searchsorted(look, t.end_time + 0.25) - np.searchsorted(look, t.start_time - 0.25)
    t = t[t.images > 0]
    t = t.merge(pq.read_table(cone, columns=["source_id", "ra", "dec", "phot_g_mean_mag"]).to_pandas(), on="source_id")
    t = match(work, field, t).assign(field=field)
    # Error of one ROME/REA point by brightness, from the first 320 curves. Leaves out rises that would not show.
    could = t.height * np.sqrt(t.images) / 10 ** (0.181 * t.i - 4.18)
    print(f"field {field}: {(t.separation < 0.5).sum()} brightenings with images and a star, {((t.separation < 0.5) & (could > 2.5)).sum()} strong enough")
    return t[(t.separation < 0.5) & (could > 2.5)]


def search(work, workers):
    t = pd.concat([candidates(work, f) for f in FIELDS]).drop_duplicates("source_id")
    os.makedirs(f"{work}/curves", exist_ok=True)

    def get(rome_id):
        try:
            return fetch(rome_id, f"{work}/curves")
        except OSError:
            return None

    with ThreadPoolExecutor(4) as pool:
        have = np.array([p is not None for p in pool.map(get, t.rome_id)])
    print(f"{len(t)} brightenings, {have.sum()} with a ROME/REA light curve")
    t = t[have].reset_index(drop=True)
    light = {r: light_curve(work, r) for r in t.rome_id.unique()}
    r = [rise(light[k], a, b) for k, a, b in zip(t.rome_id, t.start_time, t.end_time)]
    t[["rise", "rise_err", "points_rome"]] = r
    t = t[(t.points_rome > 0) & (t.height / t.rise_err > 4)].copy()
    t["seen"] = (t.rise / t.rise_err > 4) & (t.rise > 0.3 * t.height)
    t["excluded"] = t.rise + 3 * t.rise_err < 0.5 * t.height
    print(f"{len(t)} that ROME/REA would show at 4 errors: {t.seen.sum()} seen, {t.excluded.sum()} excluded")
    # Is it the star, or the night? The same for 40 stars of the field picked at random, of similar brightness in ROME/REA.
    control = {}
    for f in t.field[t.seen].unique():
        s = stars(work, f)
        i = t.i[(t.field == f) & t.seen]
        s = s[s.mag_i_mean.between(i.min() - 0.3, i.max() + 0.3) & (s.np_i > 60) & ~s.rome_id.isin(t.rome_id)]
        control[f] = s.rome_id.sample(40, random_state=1).tolist()
    with ThreadPoolExecutor(5) as pool:
        ids = [k for v in control.values() for k in v]
        light |= {k: light_curve(work, k) for k, p in zip(ids, pool.map(get, ids)) if p is not None}
    for x in t[t.seen].itertuples():
        z = np.array([a / e for k in control[x.field] if k in light for a, e, n in [rise(light[k], x.start_time, x.end_time)] if n])
        t.loc[x.Index, ["others", "others_seen", "others_as_strong"]] = len(z), (z > 4).sum(), (z >= x.rise / x.rise_err).sum()
    t.to_csv(f"{work}/checked.csv", index=False)
    print(t[t.seen].sort_values("start_time")[["source_id", "field", "phot_g_mean_mag", "start_time", "end_time", "points", "height", "rise",
                                               "rise_err", "points_rome", "others", "others_seen", "others_as_strong"]].to_string())


# ---- lenses

def shape(sets, t0, te, u0):
    """Peak time that fits best when te and u0 are given, its error, and the improvement over a constant star."""
    times = t0 + np.linspace(-1.5 * te, 1.5 * te, 601)
    cost = lambda r: (18 * (np.sqrt(1 + (r / 3) ** 2) - 1)).sum()  # forgiving to outliers
    total = np.zeros(len(times))
    for t, f, e in sets:
        for i, x in enumerate(times):
            u = np.hypot(u0, (t - x) / te)
            m = np.c_[(u * u + 2) / (u * np.sqrt(u * u + 4)), np.ones(len(t))] / e[:, None]
            w = np.ones(len(t))
            for _ in range(8):
                c = np.linalg.lstsq(m * w[:, None], f / e * w, rcond=None)[0]
                r = f / e - m @ c
                w = 1 / np.sqrt(1 + (r / 3) ** 2)
            total[i] += cost(r) + (1e3 if c[0] < 0 else 0)
    flat = sum(cost((f - np.average(f, weights=e**-2.0)) / e) for _, f, e in sets)
    best, unit_ = total.argmin(), max(1, total.min() / sum(len(s[0]) for s in sets))
    near = times[total < total.min() + unit_]
    return times[best], max((near[-1] - near[0]) / 2, times[1] - times[0]), (flat - total.min()) / unit_


def lenses(work, workers):
    path = f"{work}/lenses.parquet"
    if not os.path.exists(path):
        with urllib.request.urlopen(CDN + "_data_file_sizes.txt", timeout=60) as r:
            names = [x.split()[0].removeprefix("./") for x in r.read().decode().splitlines() if x.strip()]

        def get(name):
            with urllib.request.urlopen(CDN + name, timeout=60) as r:
                return pq.read_table(io.BytesIO(r.read()), columns=["source_id", "paczynski0_te", "paczynski0_tmax", "paczynski0_u0"])

        with ThreadPoolExecutor(8) as pool:
            pq.write_table(pa.concat_tables(pool.map(get, names)), path)
    t, found = pq.read_table(path).to_pandas(), []
    for f in FIELDS:
        c = pq.read_table(f"{work}/cone-{f}.parquet", columns=["source_id", "ra", "dec"]).to_pandas().merge(t, on="source_id")
        if len(c):
            look = images(work)[f]
            c = match(work, f, c)
            found.append(c[(c.separation < 0.5) & c.paczynski0_tmax.between(look[0], look[-1])])
    t = pd.concat(found).drop_duplicates("source_id")
    ids = ",".join(map(str, t.source_id))
    subprocess.run([GAIAPHOT, "epochs", "--source-id", ids, "--out", f"{work}/lens-epochs.parquet"], check=True)
    g = pq.read_table(f"{work}/lens-epochs.parquet", columns=["source_id", "g_obs_time", "g_flux", "g_flux_error"]).to_pandas().dropna()
    os.makedirs(f"{work}/curves", exist_ok=True)
    print("source_id, Einstein time, ROME/REA points within one of it, then peak time, error and chi-squared gained: Gaia | ROME/REA")
    for x in t.itertuples():
        fetch(x.rome_id, f"{work}/curves")
        k = g[g.source_id == x.source_id]
        f = k.g_flux.values / np.median(k.g_flux.values)
        one = [(k.g_obs_time.values - 20 / 86400, f, np.hypot(k.g_flux_error.values / np.median(k.g_flux.values), 0.008))]  # TCB to TDB
        two = [(a, b, np.maximum(np.hypot(c, 0.015), 1.05 * np.median(abs(np.diff(b))))) for a, b, c in light_curve_raw(work, x.rome_id)]
        args = x.paczynski0_tmax, x.paczynski0_te, x.paczynski0_u0
        near = sum((abs(s[0] - args[0]) < args[1]).sum() for s in two)
        text = " | ".join("%.2f +- %.2f, %.0f" % shape(s, *args) if s else "none" for s in (one, two))
        print(f"{x.source_id}  {args[1]:.1f} d  {near}  {text}")


def light_curve_raw(work, rome_id):
    out = []
    for t, m, e in curve(f"{work}/curves/{rome_id}.vot").values():
        if len(t) >= 15:
            f = 10 ** (-0.4 * (m - np.median(m)))
            out.append((t, f, f * e * np.log(10) / 2.5))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("task", choices=["plan", "search", "lenses"])
    p.add_argument("--work", required=True)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    os.makedirs(a.work, exist_ok=True)
    for f in FIELDS:
        gaia(a.work, f)
    {"plan": plan, "search": search, "lenses": lenses}[a.task](a.work, a.workers)


if __name__ == "__main__":
    main()
