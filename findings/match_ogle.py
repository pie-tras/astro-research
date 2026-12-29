#!/usr/bin/env python3
"""Compare the LMC variables with OGLE's variable star lists and write input/ogle_matches.csv.

    python3 findings/match_ogle.py [diffphot run folder]

Downloads the OGLE-IV and OGLE-III position lists (about 30 MB) from www.astrouw.edu.pl. With the
run folder of the LMC images, it also folds each light curve at OGLE's period. Needs numpy, pandas,
scipy, and pyarrow for the folding.
"""
from pathlib import Path
import re
import sys
import urllib.request
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

HERE = Path(__file__).parent
URL = "https://www.astrouw.edu.pl/ogle/"
# folder: files that hold periods, always in the fourth column
OGLE4 = {"acep": ["acepF", "acep1O"], "cep": ["cepF", "cep1O", "cep2O", "cepF1O", "cep1O2O"], "dsct": ["dsct"], "ecl": ["ecl", "ell"],
         "hb": ["hb"], "rrlyr": ["RRab", "RRc", "RRd", "aRRd"], "t2cep": ["t2cep"]}
OGLE3 = {"acep": [], "cep": [], "dpv": ["DPV"], "dsct": ["singlemode"], "ecl": ["ecl"], "lpv": ["Miras", "OSARGs", "SRVs"], "rcb": [], "rrlyr": ["RRe"], "t2cep": []}
PLACE = re.compile(r"\s(\d{1,2})[: ]\s?(\d{1,2})[: ]\s?(\d{1,2}\.\d+)\s+-\s?(\d{1,2})[: ]\s?(\d{1,2})[: ]\s?(\d{1,2}\.?\d*)")
MATCH, NEAR = 0.5, 1.0  # arcsec


def lines(path):
    return urllib.request.urlopen(URL + path, timeout=120).read().decode(errors="replace").splitlines()


def catalogue():
    rows = []
    for base, folders in (("ogle4/OCVS/lmc/", OGLE4), ("ogle3/OIII-CVS/lmc/", OGLE3)):
        for folder, tables in folders.items():
            period = {}
            for line in (x for t in tables for x in lines(f"{base}{folder}/{t}.dat")):
                w = line.split()
                try:
                    period[w[0]] = float(w[3])
                except (IndexError, ValueError):
                    pass
            for line in lines(f"{base}{folder}/ident.dat"):
                h, m, s, d, am, asec = map(float, PLACE.search(line).groups())
                rows.append((line.split()[0], base[:5], 15 * (h + m / 60 + s / 3600), -(d + am / 60 + asec / 3600), period.get(line.split()[0])))
    t = pd.DataFrame(rows, columns=["ogle", "release", "ra", "dec", "period_days"])
    return t[t.ra.between(80, 81) & t.dec.between(-70, -69)].reset_index(drop=True)


def xy(t):
    return np.c_[t.ra * np.cos(np.radians(69.5)), t.dec] * 3600


def explained(t, y, period):
    """Share of the scatter that three harmonics of this period take away."""
    a = np.column_stack([np.ones_like(t)] + [f(2 * np.pi * n * t / period) for n in (1, 2, 3) for f in (np.sin, np.cos)])
    return 1 - np.var(y - a @ np.linalg.lstsq(a, y, rcond=1e-6)[0]) / np.var(y)


def fold(m, run):
    """Fold at OGLE's period, and at periods that are not this star's, for comparison. The images span 21 hours."""
    e = pd.read_parquet(run / "events.parquet")[["event_id", "x", "y"]].merge(m[["event_id"]], on="event_id")
    s = pd.read_parquet(run / "sources.parquet")
    e["source_id"] = s.source_id.values[cKDTree(s[["x", "y"]]).query(e[["x", "y"]])[1]]
    f = pd.read_parquet(run / "flux.parquet", columns=["source_id", "g_obs_time", "g_flux", "flag"])
    f = dict(list(f[(f.flag == 0) & f.source_id.isin(e.source_id)].groupby("source_id")))
    source = e.set_index("event_id").source_id
    others = m.period_days[m.period_days.between(0.05, 0.8)].unique()
    for i, x in m.iterrows():
        g = f.get(source[x.event_id])
        if g is None or len(g) < 30 or not 0.05 <= x.period_days <= 0.8:
            continue
        t, y, p = g.g_obs_time.values, g.g_flux.values, x.period_days
        wrong = np.r_[others, np.geomspace(max(0.05, p / 3), p, 40)]
        wrong = wrong[(np.abs(wrong / p - 1) > 0.05) & (wrong < p)]
        at = explained(t, y, p)
        m.loc[i, ["fold_explains", "other_periods_as_good"]] = round(at, 3), round(np.mean([explained(t, y, w) >= at for w in wrong]), 3)
    return m


def main():
    v = pd.read_csv(HERE / "input/lmc_variables.csv", keep_default_na=False)
    c = catalogue()
    # the newest release first, the older one only where it adds a star
    found = {}
    for release in ("ogle4", "ogle3"):
        part = c[c.release == release].reset_index(drop=True)
        d, i = cKDTree(xy(part)).query(xy(v))
        for k in np.flatnonzero(d < NEAR):
            if k not in found or (found[k][1] > MATCH and d[k] < MATCH):
                found[k] = (part.ogle[i[k]], d[k], part.period_days[i[k]])
    m = pd.DataFrame([dict(event_id=v.event_id[k], ogle=o, separation_arcsec=round(d, 3), period_days=p, matched=d < MATCH)
                      for k, (o, d, p) in sorted(found.items())])
    m["fold_explains"] = m["other_periods_as_good"] = np.nan
    if len(sys.argv) > 1:
        m = fold(m, Path(sys.argv[1]))
    m.to_csv(HERE / "input/ogle_matches.csv", index=False)
    tree = cKDTree(xy(c))
    open_ = xy(v[(v.known == "") & (v.published_as == "")])
    by_chance = [(tree.query(open_ + [r * np.cos(a), r * np.sin(a)])[0] < MATCH).sum() for r in (8, 12, 16, 20) for a in np.arange(12) * np.pi / 6]
    print(f"{m.matched.sum()} of {len(v)} within {MATCH} arcsec; of the {len(open_)} open leads {(tree.query(open_)[0] < MATCH).sum()}, "
          f"and {np.mean(by_chance):.2f} on average when shifted by 8 to 20 arcsec")


if __name__ == "__main__":
    main()
