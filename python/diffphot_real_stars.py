"""How well does diffphot measure a star that gets brighter, when its light has the shape of a real Roman star?

Every artificial star is light copied pixel by pixel from a lonely, bright star in an image of the same detector, and made
fainter. It moves by whole pixels only: for each image a donor is chosen whose place inside its pixel is the one wanted,
so nothing is interpolated. The star is in all images at a constant brightness, so diffphot finds it and measures it for
the reference like any other. A second copy of the images has it brighter, as in a lensing event.

    python diffphot_real_stars.py make --field FIELD_FRAMES --field-ref FIELD_REF --field-images DIR \\
        --donors DONOR_REF --donor-frames DONOR_FRAMES --donor-images DIR2 --out FAKE
    diffphot build-ref --phot psf --out REF FAKE/constant/*.asdf
    diffphot build-ref --phot psf --out REF_BRIGHT FAKE/bright/*.asdf
    diffphot subtract --phot psf --ref-model REF --dataset t --out CLEAN FAKE/constant/SOME
    diffphot subtract --phot psf --ref-model REF --dataset t --out BRIGHT FAKE/bright/SOME      # the same images
    python diffphot_real_stars.py check FAKE --ref REF --bright-ref REF_BRIGHT --clean CLEAN --run BRIGHT

For round Gaussian stars, which is what diffphot itself adds, `gaussian FAKE --ref REF` writes FAKE/gaussian.csv, for
`subtract --inject` on the images of CLEAN. Repeat all with --phot aperture for the circles.

FIELD_FRAMES and DONOR_FRAMES are runs of `subtract --phot aperture --save-frames` on the untouched images, FIELD_REF and
DONOR_REF are references made with --phot psf.
See docs/roman-bulge.md.
"""
import argparse
import json
import struct
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import lz4.block
import numpy as np
import pandas as pd
import yaml
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

R = 10  # Radius of the copied piece, pixels. The background ring of the circles ends at 9.


def mag(f):
    return 23.9 - 2.5 * np.log10(f)


def read_planes(path):
    """Science and error planes, and where their blocks are in the file."""
    b = path.read_bytes()
    tree_end = b.index(b"\xd3BLK")

    class Loader(yaml.SafeLoader):
        pass

    def any_tag(loader, _, node):
        make = {yaml.MappingNode: loader.construct_mapping, yaml.SequenceNode: loader.construct_sequence}
        return make[type(node)](node, deep=True) if type(node) in make else loader.construct_scalar(node)

    Loader.add_multi_constructor("", any_tag)
    tree = yaml.load(b[:tree_end].split(b"\n...")[0], Loader)["roman"]
    blocks, p = [], tree_end
    while b[p : p + 4] == b"\xd3BLK":
        head = struct.unpack(">H", b[p + 4 : p + 6])[0]
        comp, alloc, used, size = struct.unpack(">4sQQQ", b[p + 10 : p + 38])
        blocks.append((p, p + 6 + head, comp, used, size, p + 6 + head + alloc))
        p = blocks[-1][-1]

    def plane(name, dtype):
        i = tree[name]["source"]
        _, at, comp, used, size, _ = blocks[i]
        raw = b[at : at + used]
        if comp == b"lz4\0":
            out, q = [], 0
            while q < len(raw):
                n = struct.unpack(">I", raw[q : q + 4])[0]
                out.append(lz4.block.decompress(raw[q + 4 : q + 4 + n]))
                q += 4 + n
            raw = b"".join(out)
        assert len(raw) == size
        return i, np.frombuffer(raw, dtype).reshape(tree[name]["shape"]).copy()

    return b, blocks, plane("data", "<f4"), plane("err", "<f2")


def write_planes(path, b, blocks, planes):
    """The same file with some blocks replaced, not compressed."""
    with open(path, "wb") as out:
        out.write(b[: blocks[0][0]])
        for i, (p, at, _, _, _, end) in enumerate(blocks):
            if i in planes:
                raw = planes[i].tobytes()
                head = bytearray(b[p:at])
                head[10:14] = b"\0\0\0\0"
                head[14:38] = struct.pack(">QQQ", len(raw), len(raw), len(raw))
                head[38:54] = bytes(16)
                out.write(head + raw)
            else:
                out.write(b[p:end])


def load_shape(ref):
    """The star shape that diffphot measured, used here only to take a donor's faint neighbors away."""
    m = json.loads((ref / "epsf.json").read_text())
    side = 2 * m["half_size"] * m["oversample"] + 1
    cell = np.fromfile(ref / "epsf.f32", "<f4").reshape(-1, side, side).mean(0)
    at = np.linspace(-m["half_size"], m["half_size"], side)
    return RegularGridInterpolator((at, at), cell, bounds_error=False, fill_value=0.0)


class Field:
    """The images of a run made with --save-frames, and where each one points on the reference grid."""

    def __init__(self, run, images, ref):
        self.run, self.dir = Path(run), Path(images)
        self.ref_crpix = crpix(Path(ref))
        self.stars = pd.read_parquet(self.run / "sources.parquet")
        im = pd.read_parquet(self.run / "images.parquet")
        self.im = im[im.used].reset_index(drop=True)

    def load(self, k):
        row = self.im.iloc[k]
        h = fits.open(self.run / f"frames/{row.epoch:05}_sci.fits")[0]
        frame = h.data.astype("f4")
        planes = read_planes(self.dir / row["name"])
        data = planes[2][1]
        part = frame[2000:2100, 2000:2100]
        near = sorted(((sx, sy) for sx in range(-80, 81) for sy in range(-80, 81)), key=lambda s: s[0] ** 2 + s[1] ** 2)
        shift = next(s for s in near if np.nanmax(np.abs(data[2000 - s[1] : 2100 - s[1], 2000 - s[0] : 2100 - s[0]][::9, ::9] - part[::9, ::9])) == 0)
        return row["name"], frame, planes, shift, self.offset(frame, h.header)

    def offset(self, frame, header):
        """Offset of the image in its middle, from the run, and how it changes over the field, from its bright stars.

        diffphot solves for both but saves only the first.
        """
        xy = self.stars[["x", "y"]].to_numpy()
        pick = np.flatnonzero((xy.min(1) > 30) & (xy.max(1) < SIZE - 30))[2000:12000]
        mid = np.array([header["CRPIX1"], header["CRPIX2"]]) - self.ref_crpix
        at = np.round(xy[pick] + mid).astype(int)
        dy, dx = np.mgrid[-2:3, -2:3]
        box = frame[at[:, 1, None, None] + dy, at[:, 0, None, None] + dx].astype(float)
        good = np.isfinite(box).all((1, 2))
        box, at, pos = box[good], at[good], xy[pick][good]
        box = box - box.min((1, 2), keepdims=True)
        center = np.stack([(box * d).sum((1, 2)) / box.sum((1, 2)) for d in (dx, dy)], 1)
        miss = at + center - pos - mid
        u = np.c_[np.ones(len(pos)), pos / (SIZE / 2) - 1]
        keep = np.abs(miss - np.median(miss, 0)).max(1) < 0.4
        for _ in range(4):
            fit = np.linalg.lstsq(u[keep], miss[keep], rcond=None)[0]
            left = np.abs(miss - u @ fit).max(1)
            keep = left < 3 * 1.4826 * np.median(left)
        # A centroid of 25 pixels moves a little less than the star. The slopes are below 0.06 pixels, so a rough factor will do.
        slope = fit[1:] / CENTROID_GAIN
        return lambda p: mid + (np.atleast_2d(p) / (SIZE / 2) - 1) @ slope


SIZE = 4088
CENTROID_GAIN = 0.8


def make(a):
    rng = np.random.default_rng(a.seed)
    out = Path(a.out)
    for d in ("constant", "bright"):
        (out / d).mkdir(parents=True, exist_ok=True)
    ref = Path(a.donors)
    donor = Field(a.donor_frames, a.donor_images, ref)
    field = Field(a.field, a.field_images, a.field_ref)

    # The donors: bright, whole, and nearly alone. What little light the neighbors have is taken away.
    s = pd.read_parquet(ref / "sources.parquet")
    xy, flux = s[["x", "y"]].to_numpy(), s.ref_flux.to_numpy()
    m, tree = mag(flux), cKDTree(xy)
    lo, hi = a.donor_mag
    donors = []
    for i in np.flatnonzero((m > lo) & (m < hi) & (xy.min(1) > 60) & (xy.max(1) < SIZE - 60)):
        near = np.array([j for j in tree.query_ball_point(xy[i], R + 4) if j != i], int)
        if len(near) == 0 or (np.hypot(*(xy[near] - xy[i]).T).min() > 5 and flux[near].sum() < a.neighbors * flux[i]):
            donors.append(i)
    donors = np.array(donors)
    shape = load_shape(ref)
    by, bx = np.mgrid[-R - 4 : R + 5, -R - 4 : R + 5]
    far = np.hypot(bx, by)

    def stamps(k):
        """Every donor in one image: light, extra variance, place inside the pixel."""
        _, frame, (_, _, (_, data), (_, err)), shift, offset = donor.load(k)
        rows = []
        for d, off in zip(donors, offset(xy[donors])):
            at = xy[d] + off
            px, py = np.round(at).astype(int)
            good = np.isfinite(frame[py - R - 4 : py + R + 5, px - R - 4 : px + R + 5])
            if not good[far < 6].all():
                continue
            cy, cx = py - shift[1], px - shift[0]
            box = np.s_[cy - R - 4 : cy + R + 5, cx - R - 4 : cx + R + 5]
            if min(cy, cx) < R + 4 or max(cy, cx) > SIZE - R - 5:
                continue
            light, var = data[box].astype(float), err[box].astype(float) ** 2
            for j in tree.query_ball_point(xy[d], R + 12):
                if j != d:
                    sx, sy = xy[j] + off - (px, py)
                    light -= flux[j] / a.ujy * shape(np.stack([by - sy, bx - sx], -1))
            ring = (far > R) & good
            v = light[ring]
            for _ in range(5):
                v = v[np.abs(v - np.median(v)) <= 3 * 1.4826 * np.median(np.abs(v - np.median(v)))]
            own = (far <= R) & good
            light = np.where(own, light - np.median(v), 0)
            var = np.where(own, np.maximum(var - np.median(var[ring]), 0), 0)
            rows.append((d, *(at - (px, py)), *xy[d], light.astype("f4") / flux[d], var.astype("f4") / flux[d]))
        return rows

    with ThreadPoolExecutor(4) as pool:
        lib = [r for rows in pool.map(stamps, range(len(donor.im))) for r in rows]
    spot = np.array([r[1:5] for r in lib])
    light, var = np.array([r[5] for r in lib]), np.array([r[6] for r in lib])
    total = light[:, far <= 6].sum(1) * a.ujy
    print(f"{len(donors)} donors, {len(lib)} copies; light within 6 pixels / donor's flux: {np.median(total):.3f}, 68% within {np.percentile(total, 84) - np.percentile(total, 16):.3f} / 2")
    # A donor crossed by a cosmic ray or an unseen neighbor does not look like the others.
    fine = np.abs(total - np.median(total)) < 3 * 1.4826 * np.median(np.abs(total - np.median(total)))
    spot, light, var, who = spot[fine], light[fine], var[fine], np.array([r[0] for r in lib])[fine]

    # The artificial stars, anywhere in the field, as crowded as it is there.
    places = []
    grid = {}
    while len(places) < a.n:
        p = rng.uniform(60, SIZE - 60, 2)
        c = tuple((p // 40).astype(int))
        if all(np.hypot(*(q - p)) > 40 for i in (-1, 0, 1) for j in (-1, 0, 1) for q in grid.get((c[0] + i, c[1] + j), [])):
            grid.setdefault(c, []).append(p)
            places.append(p)
    f = pd.DataFrame(places, columns=["x", "y"])
    f["flux"] = 10 ** (-0.4 * (rng.uniform(*a.mag, a.n) - 23.9))
    f["gain"] = np.minimum(np.exp(rng.uniform(np.log(0.2), np.log(5), a.n)), np.maximum(a.brightest / f.flux - 1, 0.2))
    place = f[["x", "y"]].to_numpy()

    def paint(k):
        name, _, (b, blocks, (di, data), (ei, err)), shift, offset = field.load(k)
        add, noise = np.zeros((2, 2, *data.shape), "f4")
        at = place + offset(place)
        cell = np.round(at).astype(int)
        inside = at - cell
        # The shape changes over the field, so take a donor from the same part: 1,000 pixels count as 0.05 of a pixel.
        look = cKDTree(np.c_[spot[:, :2], spot[:, 2:] * 5e-5])
        miss, use = look.query(np.c_[inside, place * 5e-5], k=3)
        use = use[np.arange(a.n), np.random.default_rng([a.seed, k]).integers(0, 3, a.n)]
        for i, (px, py) in enumerate(cell - shift):
            if min(px, py) < R + 4 or max(px, py) > SIZE - R - 5:
                continue
            box = np.s_[py - R - 4 : py + R + 5, px - R - 4 : px + R + 5]
            for j, times in enumerate((1, 1 + f.gain[i])):
                add[j][box] += light[use[i]] * f.flux[i] * times
                noise[j][box] += var[use[i]] * f.flux[i] * times
        for j, d in enumerate(("constant", "bright")):
            if j and k % a.bright_every:
                continue
            new = {di: (data + add[j]).astype("<f4"), ei: np.sqrt(err.astype("f4") ** 2 + noise[j]).astype("<f2")}
            write_planes(out / d / name, b, blocks, new)
        return np.hypot(*(spot[use, :2] - inside).T), name

    with ThreadPoolExecutor(4) as pool:
        for miss, name in pool.map(paint, range(len(field.im))):
            print(name, f"donors miss the wanted place by {np.median(miss):.3f} pixels (median), {np.percentile(miss, 95):.3f} (95%)", flush=True)
    # The true light is what lies within 6 pixels, which needs no model of the star's shape.
    f["flux"] *= np.median(total)
    f.to_parquet(out / "fakes.parquet")


def crpix(ref):
    h = fits.getheader(ref / "reference.fits")
    return np.array([h["CRPIX1"], h["CRPIX2"]])


def gaussian(a):
    """The same brightenings as round Gaussian stars, for --inject, at the places where diffphot found the stars."""
    f, s, near = matched(a)
    with open(Path(a.fakes) / "gaussian.csv", "w") as o:
        for i in np.flatnonzero(near >= 0):
            o.write(f"{s.ra[near[i]]:.9f},{s.dec[near[i]]:.9f},{f.flux[i] * f.gain[i]:.6f},0,99999\n")


def matched(a):
    f = pd.read_parquet(Path(a.fakes) / "fakes.parquet")
    s = pd.read_parquet(Path(a.ref) / "sources.parquet")
    d, i = cKDTree(s[["x", "y"]].to_numpy()).query(f[["x", "y"]].to_numpy(), distance_upper_bound=1.0)
    return f, s, np.where(np.isfinite(d), i, -1)


def check(a):
    f, s, near = matched(a)
    print(f"{(near >= 0).mean():.1%} of {len(f)} artificial stars are in the reference")
    f, near = f[near >= 0].reset_index(drop=True), near[near >= 0]
    xy, flux = s[["x", "y"]].to_numpy(), s.ref_flux.to_numpy()
    f["id"], f["found"] = s.source_id.to_numpy()[near], flux[near]
    f["off"] = np.hypot(*(xy[near] - f[["x", "y"]].to_numpy()).T)
    dist, who = cKDTree(xy).query(xy[near], k=2)
    f["next_px"], f["next_id"], f["next_flux"] = dist[:, 1], s.source_id.to_numpy()[who[:, 1]], flux[who[:, 1]]

    def curves(run):
        t = pd.read_parquet(Path(run) / "flux.parquet")
        t = t[t.source_id.isin(set(f.id) | set(f.next_id)) & (t.flag == 0)]
        t = t.merge(pd.read_parquet(Path(run) / "images.parquet")[["epoch", "name"]], on="epoch")
        return t.pivot(index="source_id", columns="name", values="g_flux")

    new, old = curves(a.run), curves(a.clean)
    assert list(new.columns) == list(old.columns)
    # The run saves each star in units of its brightness in the reference.
    diff = (new.reindex(f.id).to_numpy() - old.reindex(f.id).to_numpy()) * f.found.to_numpy()[:, None]
    added = (f.flux * f.gain).to_numpy()[:, None]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # Stars without one good measurement.
        f["light"] = np.nanmedian(diff / added, 1)
        f["wobble"] = np.nanstd(diff / added, 1)
        f["lost"] = np.isnan(diff).mean(1)
        leak = (new.reindex(f.next_id).to_numpy() - old.reindex(f.next_id).to_numpy()) * f.next_flux.to_numpy()[:, None]
        f["leak"] = np.nanmedian(leak / added, 1)
    f["base"] = f.found / f.flux
    f["event"] = np.nan
    if a.bright_ref:
        # How much more a star has in the reference when the same light is added there. The neighbors' light cancels.
        b = pd.read_parquet(Path(a.bright_ref) / "sources.parquet")
        d, i = cKDTree(b[["x", "y"]].to_numpy()).query(f[["x", "y"]].to_numpy())
        scale = (b.ref_flux.to_numpy()[i] - f.found) / (f.flux * f.gain)
        f["event"] = np.where(d < 1, f.light / scale, np.nan)
    if a.save:
        f.to_parquet(a.save)
    f = f[np.isfinite(f.light)]

    def table(name, groups):
        print(f"| {name} | Stars | Added light, measured / true | Middle 68% | Star in the reference, measured / true | Rise on the scale of the star, measured / true | Middle 68% | Scatter between images | On the neighbor |")
        print("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
        for k, g in groups:
            if len(g) > 9:
                q = np.percentile(g.light, [16, 50, 84])
                v = np.nanpercentile(g.event, [16, 50, 84])
                e = 1.2533 * (q[2] - q[0]) / 2 / len(g) ** 0.5
                print(f"| {k} | {len(g)} | {q[1]:.3f} ± {e:.3f} | {q[0]:.3f} to {q[2]:.3f} | {g.base.median():.3f} | {v[1]:.3f} | {v[0]:.3f} to {v[2]:.3f} | {g.wobble.median():.3f} | {g.leak.median():+.3f} |")
        print()

    table("All", [("all", f)])
    table("Nearest star, pixels", f.groupby(pd.cut(f.next_px, [0, 2, 3, 4, 6, 99]), observed=True))
    table("Magnitude of the star", f.groupby(np.floor(mag(f.flux))))
    table("Found this far from the true place, pixels", f.groupby(pd.cut(f.off, [0, 0.05, 0.1, 0.2, 0.4, 1]), observed=True))
    table("Brighter by a factor of 1 +", f.groupby(pd.cut(f.gain, [0, 0.5, 1, 2, 6]), observed=True))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    c = p.add_subparsers(dest="cmd", required=True)
    q = c.add_parser("make")
    for n in ("field", "field-ref", "field-images", "donors", "donor-frames", "donor-images", "out"):
        q.add_argument("--" + n, required=True)
    q.add_argument("--n", type=int, default=3000)
    q.add_argument("--mag", type=float, nargs=2, default=(19, 23))
    q.add_argument("--brightest", type=float, default=150, help="brightest an artificial star gets, microjansky")
    q.add_argument("--donor-mag", type=float, nargs=2, default=(17.5, 19))
    q.add_argument("--neighbors", type=float, default=0.1, help="most light of other stars near a donor, as a share of its own")
    q.add_argument("--bright-every", type=int, default=1, help="write the brighter copy of every n-th image only")
    q.add_argument("--ujy", type=float, default=0.05042625269658423, help="microjansky per image unit")
    q.add_argument("--seed", type=int, default=1)
    for n in ("gaussian", "check"):
        q = c.add_parser(n)
        q.add_argument("fakes")
        q.add_argument("--ref", required=True)
        if n == "check":
            q.add_argument("--clean", required=True)
            q.add_argument("--run", required=True)
            q.add_argument("--bright-ref", help="reference made of the brighter copies: tells on which scale a star itself is measured")
            q.add_argument("--save")
    a = p.parse_args()
    {"make": make, "gaussian": gaussian, "check": check}[a.cmd](a)
