"""Checks that need no download: python python/visuals/test_visuals.py"""
import json
import re
from datetime import datetime

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

import cut
import methods
import space
from spec import slug

mjd = 61399.0
sun = get_body_barycentric("sun", Time(mjd, format="mjd")).xyz.to_value("au")
for name in space.PLANETS:
    theirs = space.ecliptic(get_body_barycentric(name.lower(), Time(mjd, format="mjd")).xyz.to_value("au") - sun)
    assert np.linalg.norm(space.planet(name, mjd) - theirs) < 0.01 * np.linalg.norm(theirs), name

here = space.planet("Earth", mjd)
d = space.ecliptic(space.unit(35.0, -3.2))
for r in (5.0, 27.0, 69.0):
    assert abs(np.linalg.norm(here + d * space.solve_distance(here, d, r)) - r) < 1e-9
assert np.allclose(space.equatorial(space.ecliptic(d)), d)

x, y = space.view_from_inside([36.0, 35.0], [0.0, 1.0], 35.0, 0.0).T
assert x[0] < 0 and y[1] > 0, "east must be left and north up"

got = space.spread([1.0, 1.1, 5.0, 0.9], 1.0)
assert (np.diff(np.sort(got)) > 1 - 1e-9).all() and (np.argsort(got) == [3, 0, 1, 2]).all()

path = pd.DataFrame({"ra": [35.02, 35.01, 35.0], "dec": [-3.2, -3.198, -3.195]})
for grid in (cut.Strip(path), cut.Still(35.01, -3.197, 40)):
    ra, dec = grid.sky()
    px, py = grid.pixel(ra[100, 200], dec[100, 200])
    assert abs(px - 200) < 1e-4 and abs(py - 100) < 1e-4
ra, dec = cut.Still(35.01, -3.197, 40).sky()
assert ra[0, 0] > ra[0, -1] and dec[-1, 0] > dec[0, 0]

rng = np.random.default_rng(1)
for power in (0, 20):
    many = []
    for _ in range(200):
        s = rng.normal(5, 1, (60, 60))
        s[29:32, 29:32] += power * np.sqrt(np.pi * 4) / 9  # all inside the aperture
        many.append(cut.snr(np.kron(s, np.ones((2, 2))), 60.5, 60.5) * 1.5)  # no interpolation here, so no loss of noise
    assert abs(np.mean(many) - power) < 0.1 * power + 1, (power, np.mean(many))
assert slug("2015 TP362") == "2015-TP362"

named = [i for f in methods.HERE.glob("specs/*.json") for s in json.loads(f.read_text())["flow"] for i in s.get("methods", [])]
assert named and methods.named(named), "every link to a method must have a section"
for f in methods.HERE.glob("specs/*.json"):
    m = json.loads(f.read_text())["meaning"]
    assert m["probably"] and m["others"] and m["next"], f"{f.name} must say what it probably is, what else it could be and what would settle it"
    assert all(x["what"] and x["why"] and x.get("verdict") for x in m["others"]) and all(x["what"] and x["why"] for x in m["next"]), f.name
    log = json.loads(f.read_text())["log"]
    assert log and all(x["text"] and datetime.fromisoformat(x["when"]) for x in log), f"{f.name} must log its updates"
british = re.compile(r"colour|grey|centre|metres?\b|neighbour|catalogue|favour|behaviour|labelled|licence|(?:out|in|to)wards\b", re.I)
for f in [*methods.HERE.glob("specs/*.json"), *methods.HERE.glob("*.html"), methods.HERE / "page.js"]:
    assert not (m := british.search(f.read_text())), f"{f.name}: {m[0]} should have the US spelling"

p = space.PLANETS["Neptune"]
e = space.elements(p[0], p[1], p[2], p[5], p[4] - p[5], p[3] - p[4] + p[6] * (mjd - 51544.5) / 36525)
assert np.allclose(space.on_ellipse(*e[:5], space.eccentric(np.radians(e[5]), e[1])), space.planet("Neptune", mjd), atol=1e-3)

# A body with an orbit stands on it, at the distance it is said to have. One without has a bar for the error of its distance.
for f in (methods.HERE.parents[1] / "findings/visuals").glob("*/finding.js"):
    for q in json.loads(f.read_text().split("=", 1)[1].rstrip().rstrip(";"))["scene"]["objects"]:
        if "orbit" in q:
            a, e, i, node, peri, mean = q["elements"]
            there = space.on_ellipse(a, e, i, node, peri, space.eccentric(np.radians(mean), e))
            assert np.linalg.norm(there - q["at"]) < 0.01 and abs(np.linalg.norm(there) - q["au"]) < 0.01 and "near" not in q, q["name"]
        elif "au" in q:
            r = [np.linalg.norm(q[k]) for k in ("near", "at", "far")]
            assert np.allclose(r, [q["au"] - q["err"], q["au"], q["au"] + q["err"]], atol=0.02), q["name"]

# The sideways error of an orbit, against the spread of orbits drawn from the same errors.
import kepler
w = pd.Series(dict(a=89.8, e=0.578, i=20.0, om=106.3, w=315.9))
s = np.array([0.03, 2e-4, 1e-3, 1e-3, 0.03])
mix = np.eye(5)
mix[0, 1] = mix[1, 0] = 0.9
cov, turn = mix * s * s[:, None], np.linspace(0, 2 * np.pi, 5)[:4]
got, rng = np.linalg.norm(kepler.line_error(w, cov, turn), axis=1), np.random.default_rng(2)
drawn = w.values + rng.multivariate_normal(np.zeros(5), mix, 400) * s
for m, one in zip(turn, got):
    spot, fine = kepler.on_ellipse(*w, np.array([m])), m + np.linspace(-0.01, 0.01, 2001)
    far = [((kepler.on_ellipse(*q, fine) - spot) ** 2).sum(1).min() for q in drawn]
    assert 0.85 < np.sqrt(np.mean(far)) / one < 1.2, "the band must be as wide as the orbits spread"

import fold

t = np.r_[np.linspace(20, 20.9, 90), np.linspace(0.05, 0.12, 20)]
y = -30 * np.exp(-(((t / 0.4) % 1 - 0.25) / 0.1) ** 2)
c = pd.DataFrame({"visit": ["late"] * 90 + ["early"] * 20, "t_bary": t, "rel_flux_pct": y + np.r_[np.zeros(90), np.full(20, 12.0)]})
assert abs(fold.level(c, 0.4, 6).rel_flux_pct - y).max() < 0.5, "a visit's own level must come out"
print("all checks pass")
