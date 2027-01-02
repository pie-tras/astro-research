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

# The error of a distance, against the spread of orbits drawn from the same errors.
import kepler
at, s = np.array([89.2, 0.575, 353.0]), np.array([0.03, 2e-4, 0.01])
mix = np.array([[1, 0.9, 0.5], [0.9, 1, 0.6], [0.5, 0.6, 1]])
days = np.array([mjd - 15000, mjd, mjd + 15000])
drawn = at + np.random.default_rng(2).multivariate_normal(np.zeros(3), mix, 4000) * s
far = [a * (1 - e * np.cos(kepler.eccentric(np.radians(m) + 0.01720209895 / a**1.5 * (days - mjd), e))) for a, e, m in drawn]
assert np.allclose(np.std(far, axis=0), kepler.distance_error(at, mjd, mix * s * s[:, None], days), rtol=0.05)

import fold

t = np.r_[np.linspace(20, 20.9, 90), np.linspace(0.05, 0.12, 20)]
y = -30 * np.exp(-(((t / 0.4) % 1 - 0.25) / 0.1) ** 2)
c = pd.DataFrame({"visit": ["late"] * 90 + ["early"] * 20, "t_bary": t, "rel_flux_pct": y + np.r_[np.zeros(90), np.full(20, 12.0)]})
assert abs(fold.level(c, 0.4, 6).rel_flux_pct - y).max() < 0.5, "a visit's own level must come out"
# Every page in the repository is made from the current template, so a change to page.html or page.js reaches all of them.
import page

for f in (methods.HERE.parents[1] / "findings/visuals").glob("*/finding.js"):
    d = json.loads(f.read_text().removeprefix("window.FINDING=").replace("<\\/", "</"))
    assert (f.parent / "index.html").read_text() == page.render(d["title"], True), f"{f.parent.name}/index.html is out of date: python python/visuals/rebuild.py"

# Telescope & data-source registry, spec observations, generated sources/ pages, and US spelling on all new source files.
import sources

registry = sources.load_registry()
source_ids = {s["id"] for s in registry}
assert "roman" in source_ids and len(registry) >= 10, "registry must include Roman and supporting telescopes/catalogs"
valid_kinds = {"space-telescope", "ground-survey", "catalog"}
valid_roles = {"search", "check", "older-images", "comparison"}
repo_root = methods.HERE.parents[1]
for s in registry:
    assert s["kind"] in valid_kinds, f"{s['id']}: bad kind {s['kind']}"
    assert s["name"] and s["short_name"] and s["summary"] and s["how_we_use_it"], s["id"]
    assert s.get("facts") and all(x.get("text") and x.get("url", "").startswith("http") for x in s["facts"]), f"{s['id']}: cited facts required"
    assert s.get("official_links") and all(x.get("text") and x.get("url", "").startswith("http") for x in s["official_links"]), f"{s['id']}: official links required"
    for fl in s.get("filters", []):
        assert fl["name"] and 0 < fl["min_um"] < fl["max_um"], f"{s['id']}: bad filter {fl}"

for f in methods.HERE.glob("specs/*.json"):
    spec_data = json.loads(f.read_text())
    obs = spec_data.get("observations")
    assert obs and isinstance(obs, list), f"{f.name}: must define observations"
    for o in obs:
        assert o["telescope"] in source_ids, f"{f.name}: unknown telescope {o['telescope']!r}"
        assert o["role"] in valid_roles, f"{f.name}: unknown role {o['role']!r}"
        assert o.get("what"), f"{f.name}: observation missing what"
        if "start" in o:
            datetime.fromisoformat(o["start"].rstrip("Z"))
        if "end" in o:
            datetime.fromisoformat(o["end"].rstrip("Z"))
        if "source" in o:
            assert (repo_root / o["source"]).exists(), f"{f.name}: missing repo source {o['source']}"

sources_out = repo_root / "findings/visuals/sources"
assert (sources_out / "index.html").exists() and (sources_out / "sources_vis.js").exists(), "run python python/visuals/rebuild.py"
by_source, _ = sources.scan_findings(repo_root / "findings/visuals")
roman_findings = []
for rf in by_source.get("roman", []):
    sd, cd, fl = set(), set(), set()
    for e in rf["entries"]:
        fl.update(e.get("filters", []))
        for det in e.get("detectors", []):
            (sd if e.get("role") == "search" else cd).add(det)
    roman_findings.append({"id": rf["id"], "title": rf["title"], "search_detectors": sorted(sd), "check_detectors": sorted(cd - sd), "filters": sorted(fl)})
assert (sources_out / "index.html").read_text() == sources.render_index(registry, by_source), "sources/index.html is out of date: python python/visuals/rebuild.py"
for s in registry:
    p = sources_out / f"{s['id']}.html"
    assert p.exists(), f"missing generated source page {p}"
    used_f = by_source.get(s["id"], [])
    used_flts = {fl for item in used_f for e in item["entries"] for fl in e.get("filters", [])}
    assert p.read_text() == sources.render_source_page(s, used_f, roman_findings, used_flts), f"sources/{s['id']}.html is out of date: python python/visuals/rebuild.py"
assert (sources_out / "sources_vis.js").read_text() == (methods.HERE / "sources_vis.js").read_text(), "sources_vis.js is out of date"
assert (repo_root / "findings/visuals/observatory.js").read_text() == (methods.HERE / "observatory.js").read_text(), "observatory.js is out of date"

# observatory.js SOURCE_NAMES stays in sync with python/visuals/sources/*.json, and Roman WFI GRID uses sky orientation (WFI16 upper-left).
obs_js = (methods.HERE / "observatory.js").read_text()
for s in registry:
    assert f"{s['name']!r}" in obs_js and f"{s['short_name']!r}" in obs_js, f"observatory.js SOURCE_NAMES missing or out of sync for {s['id']}"
assert "['WFI16', 'WFI13', 'WFI10', 'WFI01', 'WFI04', 'WFI07']" in (methods.HERE / "sources_vis.js").read_text(), "WFI sky orientation must place WFI16 upper-left"

new_source_files = [
    *methods.HERE.glob("sources/*.json"),
    methods.HERE / "sources_index.html",
    methods.HERE / "source_page.html",
    methods.HERE / "sources_vis.js",
    methods.HERE / "observatory.js",
    *sources_out.glob("*.html"),
]
for f in new_source_files:
    assert not (m := british.search(f.read_text())), f"{f}: {m[0]} should have the US spelling"

print("all checks pass")
