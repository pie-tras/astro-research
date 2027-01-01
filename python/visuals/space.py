"""Where a finding is: the sky as it looks from here, and a map of the solar system in three dimensions.

`scene` works everything out once. The still pictures here and the page that can be turned both draw that scene.
Solar system places are in au from the Sun, on ecliptic axes (x to the equinox, z to ecliptic north).
"""
import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from PIL import Image

from blink import animate
from kepler import eccentric, line_error, on_day, on_ellipse
from style import FAINT, FIND, GROUND, INK, KNOWN, SOFT, save

HERE = Path(__file__).parent
TILT = np.radians(23.4392911)
# How many formal errors the distance of a body without an orbit is given. Of our distances from a few days of Roman images, seven can be
# compared with an orbit from years of data. They miss by 0.1 to 2.6 formal errors, so one error says too little. See docs/visuals.md.
ERRORS = 3
# JPL's approximate elements, J2000, good to a fraction of a degree: a, e, i, mean longitude, longitude of perihelion, node, degrees a century
PLANETS = {
    "Earth": (1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0, 35999.37244981),
    "Jupiter": (5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909, 3034.74612775),
    "Saturn": (9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448, 1222.49362201),
    "Uranus": (19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503, 428.48202785),
    "Neptune": (30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574, 218.45945325),
}


def unit(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec) * np.ones_like(ra)], -1)


def ecliptic(v):
    """From equatorial to ecliptic axes."""
    v = np.asarray(v, float)
    c, s = np.cos(TILT), np.sin(TILT)
    return np.stack([v[..., 0], v[..., 1] * c + v[..., 2] * s, v[..., 2] * c - v[..., 1] * s], -1)


def equatorial(v):
    c, s = np.cos(TILT), np.sin(TILT)
    return np.stack([v[..., 0], v[..., 1] * c - v[..., 2] * s, v[..., 2] * c + v[..., 1] * s], -1)


def planet(name, mjd):
    a, e, i, long, peri, node, rate = PLANETS[name]
    m = np.radians((long + rate * (mjd - 51544.5) / 36525 - peri + 180) % 360 - 180)
    return on_ellipse(a, e, i, node, peri - node, eccentric(m, e))


def elements(a, e, i, node, peri, mean):
    """An orbit for the page, which lets time run along it: au and degrees, with the mean anomaly on the day of the scene."""
    return [round(float(v), 6) for v in (a, e, i, node, peri, mean % 360)]


def ellipse(a, e, i, node, peri, points=181):
    return on_ellipse(a, e, i, node, peri, np.linspace(0, 2 * np.pi, points))


def solve_distance(observer, direction, r):
    """How far along the line of sight the distance from the Sun is r."""
    b = direction @ observer
    return -b + np.sqrt(b * b - observer @ observer + r * r)


def known_bodies(work, mjd):
    """Every cataloged distant object within 110 au, on the day, for the backdrop. Downloaded whole, so our places stay here."""
    f = work / "known-bodies.parquet"
    if not f.exists():
        sys.path.insert(0, str(HERE.parent))
        import roman_movers as R

        k = R.orbits()
        k = k[k.catalogue == "MPC"].drop_duplicates("full_name")
        k.to_parquet(f)
    k = pd.read_parquet(f)
    # The mean anomaly at the day, then the place.
    m = np.radians(k.ma) + np.sqrt(0.01720209895**2 / k.a**3) * (mjd + 2400000.5 - k.epoch)
    ecc = eccentric(m.values, k.e.values)
    p = np.array([on_ellipse(*q) for q in zip(k.a, k.e, k.i, k.om, k.w, ecc)])
    r = np.linalg.norm(p, axis=1)
    return p[(r > 25) & (r < 110)]


def scene(spec, work):
    o = spec.objects()
    middle = unit(o.ra.values, o.dec.values).mean(0)
    middle /= np.linalg.norm(middle)
    ra, dec = np.degrees(np.arctan2(middle[1], middle[0])) % 360, np.degrees(np.arcsin(middle[2]))
    s = {"title": spec.title, "mjd": float(o.mjd.median()), "center": [ra, dec], "place": place_name(ra, dec),
         "objects": [{"name": t.name, "ra": t.ra, "dec": t.dec, "note": t.note} for t in o.itertuples(index=False)]}
    if spec.source["kind"] == "movers":
        e, v = spec.table(spec.source["exposures"]), spec.table(spec.source["places"])
        c = np.stack(e.corners.values).reshape(-1, 4, 2)
        s["field"] = np.round(outline(c), 4).tolist()
        for q, i in zip(s["objects"], o.id):
            x = v[v.id == i].sort_values("mjd")
            q["path"] = np.round(x[["ra", "dec"]].values, 6).tolist()
    if o.distance_au.isna().any():
        return s
    day = s["mjd"]
    s["planets"] = [{"name": n, "at": planet(n, day).round(4).tolist(), "orbit": ellipse(p[0], p[1], p[2], p[5], p[4] - p[5]).round(3).tolist(),
                     "elements": elements(p[0], p[1], p[2], p[5], p[4] - p[5], p[3] - p[4] + p[6] * (day - 51544.5) / 36525)} for n, p in PLANETS.items()]
    here = planet("Earth", day)
    s["here"] = here.round(4).tolist()
    for q, t in zip(s["objects"], o.itertuples()):
        d = ecliptic(unit(t.ra, t.dec))
        at = lambda r: (here + d * solve_distance(here, d, r)).round(3).tolist()
        err = ERRORS * float(t.distance_err_au)
        q.update(at=at(t.distance_au), near=at(max(t.distance_au - err, 2)), far=at(t.distance_au + err), au=round(float(t.distance_au), 2), err=round(err, 2))
    if spec.raw.get("orbits"):
        k = spec.table(spec.raw["orbits"]).set_index("name")
        known = json.loads(spec.file(spec.raw["orbit_errors"]).read_text())["bodies"] if spec.raw.get("orbit_errors") else {}
        for q in s["objects"]:
            if q["name"] in k.index:
                w = k.loc[q["name"]]
                q["orbit"] = ellipse(w.a, w.e, w.i, w.om, w.w, 361).round(3).tolist()
                if q["name"] in known:
                    off = ERRORS * line_error(w, known[q["name"]]["covariance"], np.linspace(0, 2 * np.pi, 361))
                    q["spread"], q["spread_most"] = off.round(5).tolist(), round(float(np.linalg.norm(off, axis=1).max()), 3)
                # Without an error the catalog itself calls the orbit unsettled.
                q["rough"] = bool(pd.isna(w.get("a_error", np.nan)))
                m, place = on_day(w, day)
                q["elements"] = elements(w.a, w.e, w.i, w.om, w.w, np.degrees(m))
                # What the text says of the orbit, where a table gives it. Otherwise straight from the elements.
                own = lambda c, value: float(w[c]) if c in w and pd.notna(w[c]) else float(value)
                q["reach"] = [round(own("closest_au", w.a * (1 - w.e)), 1), round(own("farthest_au", w.a * (1 + w.e)), 1), round(own("years", w.a**1.5))]
                # The orbit knows the distance better than a few days of images, which fix it only roughly.
                q["images_au"], q["images_err"] = q["au"], q.pop("err")
                del q["near"], q["far"]
                q["at"], q["au"] = place.round(3).tolist(), round(float(np.linalg.norm(place)), 2)
    s["bodies"] = known_bodies(work, day).round(1).tolist()
    return s


def outline(corners, step=0.05):
    """The edge of the sky that a set of images covers, as short pieces: the sides of a fine grid."""
    from matplotlib.path import Path as Outline

    (r0, d0), (r1, d1) = corners.min((0, 1)) - step, corners.max((0, 1)) + step
    ra, dec = np.arange(r0, r1, step), np.arange(d0, d1, step)
    g = np.stack(np.meshgrid(ra, dec), -1)
    hit = np.zeros(g.shape[:2], bool)
    for c in np.unique(corners.round(2), axis=0):
        i0, i1 = np.searchsorted(ra, [c[:, 0].min(), c[:, 0].max()])
        j0, j1 = np.searchsorted(dec, [c[:, 1].min(), c[:, 1].max()])
        part = g[j0:j1, i0:i1]
        if part.size:
            hit[j0:j1, i0:i1] |= Outline(c).contains_points(part.reshape(-1, 2)).reshape(part.shape[:2])
    h = step / 2
    j, i = np.where(hit[:, 1:] != hit[:, :-1])
    sides = [[[ra[a] + h, dec[b] - h], [ra[a] + h, dec[b] + h]] for a, b in zip(i, j)]
    j, i = np.where(hit[1:] != hit[:-1])
    return np.array(sides + [[[ra[a] - h, dec[b] + h], [ra[a] + h, dec[b] + h]] for a, b in zip(i, j)])


def place_name(ra, dec):
    from astropy import units as u
    from astropy.coordinates import SkyCoord, get_constellation

    return str(get_constellation(SkyCoord(ra * u.deg, dec * u.deg)))


# ---- drawing


class Camera:
    """Looks at the Sun from a direction. x to the right, y up, depth toward the viewer."""

    def __init__(self, azimuth, height):
        a, h = np.radians([azimuth, height])
        self.right = np.array([-np.sin(a), np.cos(a), 0])
        self.back = np.array([np.cos(h) * np.cos(a), np.cos(h) * np.sin(a), np.sin(h)])
        self.up = np.cross(self.back, self.right)

    def __call__(self, p):
        p = np.asarray(p, float)
        # Mild perspective, from 260 au away.
        z = 260 / (260 - p @ self.back)
        return np.stack([p @ self.right * z, p @ self.up * z, p @ self.back], -1)


def side_on(s):
    """The azimuth from which the line of sight runs across the picture."""
    far = np.mean([q["at"] for q in s["objects"]], 0)
    return np.degrees(np.arctan2(far[1], far[0])) - 90


def solar(ax, s, azimuth, height, labels=True):
    cam = Camera(azimuth, height)
    flat = lambda p: cam(p)[..., :2]
    b = cam(s["bodies"])
    ax.scatter(b[:, 0], b[:, 1], s=1.6 + 1.2 * (b[:, 2] > 0), c="#8d93a1", alpha=0.32, lw=0, zorder=1, rasterized=True)
    for p in s["planets"]:
        ax.plot(*flat(p["orbit"]).T, c="#6d7382", lw=1.0, zorder=2)
        x, y = flat(p["at"])
        ax.plot(x, y, "o", c="#c3c7d1", ms=3.5, zorder=4)
        if labels and p["name"] in ("Neptune", "Uranus", "Saturn"):
            ax.annotate(p["name"], (x, y), (5, -11), textcoords="offset points", fontsize=8.5, color=SOFT, zorder=9)
    ax.plot(*flat([0, 0, 0]), "o", c="#fff3cf", ms=6, zorder=5)
    if labels:
        ax.annotate("Sun", flat([0, 0, 0]), (-26, 6), textcoords="offset points", fontsize=9, color=INK, zorder=9)
    here = np.array(s["here"])
    for q in s["objects"]:
        at = np.array(q["at"])
        below = at * [1, 1, 0]
        ax.plot(*flat([at, below]).T, c=FAINT, lw=0.7, zorder=2)
        if "orbit" in q:
            ax.plot(*flat(q["orbit"]).T, c=KNOWN, lw=1.3, ls=(0, (4, 3)) if q["rough"] else "-", alpha=0.9, zorder=3)
        ax.plot(*flat([here, at]).T, c=FIND, lw=0.6, alpha=0.35, zorder=3)
        if "near" in q:
            bar = flat([q["near"], q["far"]])
            ax.plot(*bar.T, c=FIND, lw=1.6, zorder=6)
            side = (bar[1] - bar[0])[::-1] * [-1, 1]
            side = side / max(np.hypot(*side), 1e-9) * 0.9
            for end in bar:
                ax.plot(*np.stack([end - side, end + side]).T, c=FIND, lw=1.6, zorder=6)
        ax.plot(*flat(at), "o", c=FIND, ms=6.5, mec=GROUND, mew=1.2, zorder=7)
    ax.set_aspect("equal")
    ax.axis("off")
    return flat


def spread(want, gap):
    """Moves labels apart along a line, each as little as possible, in the order they come."""
    order = np.argsort(want)
    y = np.array(want, float)[order]
    blocks = []
    for v in y:
        blocks.append([v, 1])
        while len(blocks) > 1 and blocks[-1][0] - blocks[-2][0] < gap * (blocks[-1][1] + blocks[-2][1]) / 2:
            b, a = blocks.pop(), blocks.pop()
            blocks.append([(a[0] * a[1] + b[0] * b[1]) / (a[1] + b[1]), a[1] + b[1]])
    placed = np.concatenate([c + gap * (np.arange(n) - (n - 1) / 2) for c, n in blocks])
    out = np.empty(len(want))
    out[order] = placed
    return out


def label_row(ax, flat, s, y, gap, size=8.5):
    """Names in a slanted row under the objects, with a line to each."""
    p = np.array([flat(q["at"]) for q in s["objects"]])
    x = spread(p[:, 0], gap)
    for (px, py), lx, q in zip(p, x, s["objects"]):
        ax.plot([px, px, lx], [py, y + 6, y + 1], c=SOFT, lw=0.6, alpha=0.6, zorder=3)
        ax.text(lx, y, f"{q['name']}  {q['au']:.0f} au", rotation=-55, ha="left", va="top", rotation_mode="anchor", fontsize=size, color=INK, zorder=9)


def view_from_inside(ra, dec, ra0, dec0):
    """Stereographic, east to the left as the sky really looks. NaN behind the viewer."""
    v = unit(np.asarray(ra, float), np.asarray(dec, float))
    f = unit(ra0, dec0)
    east = np.array([-np.sin(np.radians(ra0)), np.cos(np.radians(ra0)), 0])
    north = np.cross(f, east)
    z = v @ f
    k = np.where(z > -0.2, 2 / (1 + np.maximum(z, -0.2)), np.nan)
    return np.stack([-(v @ east) * k, v @ north * k], -1) * 180 / np.pi


def draw_sky(ax, s, wide=52, tall=36):
    sky = json.loads((HERE / "sky/sky.json").read_text())
    ra0, dec0 = s["center"]
    to = lambda p: view_from_inside(*np.asarray(p, float).T, ra0, dec0)
    inside = lambda p: abs(p[0]) < wide and abs(p[1]) < tall
    ax.add_collection(LineCollection([to(line) for c in sky["constellations"] for line in c["lines"]], colors="#4d5363", lw=0.8, zorder=1))
    st = np.array(sky["stars"])
    ax.scatter(*to(st[:, :2]).T, s=np.maximum(5.6 - st[:, 2], 0.3) ** 1.9, c="#e9ebf2", lw=0, zorder=2)
    for c in sky["constellations"]:
        p = to(c["at"])
        if inside(p * 1.12):
            ax.text(*p, c["name"], fontsize=8.5, color="#8990a0", ha="center", zorder=3)
    lon = np.radians(np.arange(0, 361, 2))
    e = equatorial(np.stack([np.cos(lon), np.sin(lon), 0 * lon], -1))
    line = to(np.stack([np.degrees(np.arctan2(e[:, 1], e[:, 0])), np.degrees(np.arcsin(e[:, 2]))], -1))
    ax.plot(*line.T, c="#c9b77c", lw=1, alpha=0.8, zorder=1)
    shown = [p for p in line if inside(p * 1.25)]
    if shown:
        p = min(shown, key=lambda q: q[0])
        ax.annotate("Ecliptic, the plane of the planets", p, (4, 7), textcoords="offset points", fontsize=8, color="#c9b77c", zorder=3)
    p = to([[q["ra"], q["dec"]] for q in s["objects"]])
    if "field" in s:
        sides = [to(x) for x in s["field"]]
        ax.add_collection(LineCollection(sides, colors=FIND, lw=1.6, zorder=4))
        p = np.concatenate(sides)
    middle = (p.min(0) + p.max(0)) / 2
    r = max(3.2, np.ptp(p, axis=0).max() * 0.68)
    ax.add_patch(plt.Circle(middle, r, fill=False, ec=FIND, lw=1.4, zorder=5))
    ax.annotate(s["raw_label"], middle + r * 0.7, (10, 10), textcoords="offset points", fontsize=10.5, color=INK, zorder=6, weight="bold")
    ax.set(xlim=(-wide, wide), ylim=(-tall, tall), aspect="equal", xticks=[], yticks=[])
    for side in ax.spines.values():
        side.set_visible(False)


def draw_field(ax, s):
    """The survey field, with each object where it was. The paths are too short to see at this scale, so arrows show which way."""
    ra0, dec0 = s["center"]
    c = np.cos(np.radians(dec0))
    ax.add_collection(LineCollection(s["field"], colors="#8990a0", lw=1.1, zorder=1))
    corner = np.array(s["field"]).reshape(-1, 2)
    p = np.array([[q["ra"], q["dec"]] for q in s["objects"]])
    (r0, d0), (r1, d1) = np.minimum(corner.min(0), p.min(0)), np.maximum(corner.max(0), p.max(0))
    pad = 0.05 * (d1 - d0)
    ax.set(xlim=(r1 + 0.36 * (r1 - r0), r0 - 0.36 * (r1 - r0)), ylim=(d0 - pad, d1 + pad), aspect=1 / c, xlabel="Right ascension (degrees)", ylabel="Declination (degrees)")
    ax.set_xticks(np.arange(np.ceil(r0), r1 + 0.01))
    ax.tick_params(labelsize=8.5, length=0)
    ax.xaxis.label.set_size(9), ax.yaxis.label.set_size(9)
    for side in ax.spines.values():
        side.set_visible(False)
    span = (d1 - d0) / 22
    for q in s["objects"]:
        path = np.array(q["path"])
        go = (path[-1] - path[0]) * [c, 1]
        go = go / max(np.hypot(*go), 1e-12) * span * 1.9
        ax.annotate("", (q["ra"] + go[0] / c, q["dec"] + go[1]), (q["ra"], q["dec"]), arrowprops=dict(arrowstyle="-|>", color=FIND, lw=1.2, shrinkA=0, shrinkB=0), zorder=3)
        ax.plot(q["ra"], q["dec"], "o", c=FIND, ms=6.5, mec=GROUND, mew=1, zorder=4)
    # Names stand in a column on either side, each with a line to its object.
    for left in (True, False):
        side = [q for q in s["objects"] if (q["ra"] > (r0 + r1) / 2) == left]
        if not side:
            continue
        x = r1 + 0.02 * (r1 - r0) if left else r0 - 0.02 * (r1 - r0)
        for q, y in zip(side, spread([q["dec"] for q in side], span * 1.45)):
            ax.plot([q["ra"], x], [q["dec"], y], c=SOFT, lw=0.6, alpha=0.6, zorder=2, clip_on=False)
            ax.text(x, y, " " + q["name"] + " ", ha="right" if left else "left", va="center", fontsize=8.5, color=INK, zorder=5)


def head(fig, x, y, title, text):
    fig.text(x, y, title, fontsize=13, weight="bold", va="top")
    fig.text(x, y - 0.034, text, fontsize=9.5, color=SOFT, va="top", linespacing=1.45)


def run(spec, work, out, skydex, turning=True):
    s = scene(spec, work)
    s["raw_label"] = spec.raw.get("field", spec.title)
    (out / "scene.json").write_text(json.dumps({k: v for k, v in s.items()}, separators=(",", ":"), ensure_ascii=False))
    if "planets" not in s:
        fig = plt.figure(figsize=(10, 7))
        draw_sky(fig.add_axes([0, 0, 1, 0.86]), s)
        head(fig, 0.03, 0.97, f"Where to look: in the constellation {s['place']}", "The sky as seen from Earth, north up and east left.")
        save(fig, out, "where", skydex)
        return s
    fig = plt.figure(figsize=(16, 9))
    head(fig, 0.02, 0.97, f"Where to look: in the constellation {s['place']}", "The sky as seen from Earth, north up and east left.")
    draw_sky(fig.add_axes([0.02, 0.50, 0.42, 0.385]), s, 52, 27)
    head(fig, 0.02, 0.455, "The survey field, and the way each object moved", "Arrows show direction only, they are far longer than the real paths.")
    draw_field(fig.add_axes([0.055, 0.065, 0.375, 0.32]), s)
    drawn = [q for q in s["objects"] if "orbit" in q]
    far = [q["au"] for q in s["objects"]]
    span = f"{min(far):.0f} to {max(far):.0f} au" if len(far) > 1 else f"{far[0]:.0f} au"
    if drawn:
        text = "Blue: published orbits. Dashed: published without an error, so the orbit is rough." if any(q["rough"] for q in drawn) else "Blue: published orbits."
        if len(drawn) < len(s["objects"]):
            text += " For the others only direction and distance are known, the distance within the red bar."
    else:
        text = "Only direction and distance are measured, the distance within the red bar. The orbits are not known, so none are drawn."
    if off := [q["spread_most"] for q in drawn if "spread_most" in q]:
        text += f"\nThe {'solid ' if any(q['rough'] for q in drawn) else ''}orbits could be off by up to {max(off):.1f} au, less than the width of the lines."
    head(fig, 0.47, 0.97, f"How far: {span} from the Sun", text + "\nGray dots: known distant bodies on the same day. Thin upright lines: from each object to the planets' plane.")
    ax = fig.add_axes([0.46, 0.0, 0.54, 0.87])
    flat = solar(ax, s, side_on(s), 33)
    reach = max(62, max(far) * 1.0)
    p = np.array([flat(q["at"]) for q in s["objects"]])
    ax.set_anchor((0.5, 0.75))
    low = p[:, 1].min() - 10
    label_row(ax, flat, s, low, 6.3 * reach / 70)
    ax.set(xlim=(-reach * 0.86, reach * 1.3), ylim=(min(low - 28, -reach * 0.62), reach * 0.66))
    save(fig, out, "where", skydex)
    if turning:
        frames = []
        for k in range(72):
            fig = plt.figure(figsize=(6.4, 5.2), dpi=125)
            ax = fig.add_axes([0, 0, 1, 1])
            solar(ax, s, side_on(s) + 5 * k, 24, labels=True)
            ax.set(xlim=(-reach * 1.12, reach * 1.12), ylim=(-reach * 0.91, reach * 0.91))
            fig.text(0.03, 0.95, f"{spec.title}, {span}", fontsize=10.5, weight="bold", va="top")
            fig.canvas.draw()
            frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()))
            plt.close(fig)
        animate(frames, [100] * 72, out / "solar-system.gif")
    return s
