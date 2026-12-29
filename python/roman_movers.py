"""Find slow movers in Roman's own source lists at MAST, without downloading images. See docs/slow-movers.md.

    cargo build --release -p correlate --example link_csv
    pip install astroquery pandas pyarrow scipy requests lz4
    python roman_movers.py WORK list --program 1400 --box 33 38.5 -7.5 -2.5
    python roman_movers.py WORK fetch       # 3 MB per image, stored as 0.5 MB
    python roman_movers.py WORK filter      # drop everything that stays put
    python roman_movers.py WORK link        # and controls
    python roman_movers.py WORK check       # is each one seen wherever it should be?
    python roman_movers.py WORK known       # compare with the orbits of JPL and the MPC, which are downloaded
    python roman_movers.py WORK images      # is it in the pixels?

WORK is a directory. `link` writes WORK/movers.csv and WORK/detections.csv, and the later steps add columns.
"""
import argparse
import gzip
import io
import json
import os
import re
import struct
import subprocess
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests
from scipy.spatial import cKDTree

MAST = "https://mast.stsci.edu/search/roman/api/v0.1/retrieve_product"
LINKER = Path(__file__).parent.parent / "target/release/examples/link_csv"
AU = 149597870.7  # km
GM = 0.01720209895**2  # au^3 / day^2
DAY0 = 55197.0  # MJD of the linker's time zero
UTC_TO_TDB = 69.184 / 86400
OBS = ["obs_x", "obs_y", "obs_z"]
COLUMNS = ["ra_psf", "dec_psf", "ra_psf_err", "dec_psf_err", "psf_flux", "psf_flux_err", "psf_gof", "sharpness", "is_extended",
           "image_flags", "psf_flags", "det_significance", "ra_centroid", "dec_centroid"]
SAME = 0.3  # arcsec: closer than this is the same source
SOON = 0.05  # days: a mover may still be at the same place
SEEN = 0.06  # arcsec from the predicted place
TILE = 0.4  # degrees
_local = threading.local()


def get(url, **kw):
    if not hasattr(_local, "s"):
        _local.s = requests.Session()
    for attempt in range(4):
        try:
            r = _local.s.get(url, timeout=90, **kw)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def images(work):
    return pd.read_parquet(work / "images.parquet")


def outlines(e):
    return np.stack(e.corners.values).reshape(-1, 4, 2)


def holds(corners, ra, dec):
    """Whether each outline contains its point."""
    x = (corners[..., 0] - np.asarray(ra)[..., None]) * np.cos(np.radians(np.asarray(dec)))[..., None]
    y = corners[..., 1] - np.asarray(dec)[..., None]
    c = x * np.roll(y, -1, -1) - y * np.roll(x, -1, -1)
    return (c > 0).all(-1) | (c < 0).all(-1)


def separation(ra1, dec1, ra2, dec2):
    """Arcsec, for small angles."""
    return np.hypot((ra1 - ra2) * np.cos(np.radians(dec2)), dec1 - dec2) * 3600


def cuts(d):
    """Point sources that are well measured. Bright ones always carry the jump flag and never fit the model perfectly, so
    they must not be held to the limits that remove cosmic rays and hot pixels among faint ones."""
    snr = d.psf_flux / d.psf_flux_err
    bright = snr >= 12
    allowed = np.where(bright, 2048 | 4096 | 4 | 16 | 1 << 30, 2048 | 4096)
    off = separation(d.ra_psf, d.dec_psf, d.ra_centroid, d.dec_centroid)
    return ((d.det_significance > 5) & (snr > 5) & (d.psf_flags == 0) & (~d.is_extended | (snr > 25))
            & ((d.image_flags.values & ~allowed) == 0) & d.sharpness.between(0, 1.12)
            & (d.psf_gof < np.where(bright, 2 + 0.8 * (snr / 12) ** 2, 2)) & (off < 0.12))


def position_error(d):
    """mas on one axis. The floor covers offsets between images, which are 1 to 2 mas."""
    return np.hypot(5, np.hypot(d.ra_psf_err, d.dec_psf_err) * 1000 / np.sqrt(2))


def cmd_list(a):
    from astropy.time import Time
    from astroquery.mast import MastMissions

    names = ["fileSetName", "optical_element", "exposure_start_time", "exposure_time", "s_region", "ephemeris_time",
             "spatial_x", "spatial_y", "spatial_z", "velocity_x", "velocity_y", "velocity_z"]

    def one(detector):
        found = []
        while True:
            t = MastMissions(mission="roman").query_criteria(
                program=a.program, detector=f"WFI{detector:02}", limit=5000, offset=sum(map(len, found)), select_cols=names)
            if len(t):
                found.append(t.to_pandas())
            if len(t) < 5000:
                return found

    with ThreadPoolExecutor(6) as p:
        t = pd.concat([x for f in p.map(one, range(1, 19)) for x in f], ignore_index=True)
    corners = [[float(v) for v in s.split()[2:10]] for s in t.s_region]
    e = pd.DataFrame({"name": t.fileSetName.astype(str), "band": t.optical_element.astype(str), "corners": corners})
    e["mjd"] = Time(list(t.exposure_start_time.astype(str))).mjd + t.exposure_time.astype(float) / 2 / 86400
    # The telescope's position is for a time (UTC) up to a minute from mid-exposure, in which it moves 1800 km. At 40 au that is 60 mas.
    late = (e.mjd - t.ephemeris_time.astype(float)) * 86400
    for o, s in zip(OBS, "xyz"):
        e[o] = (t[f"spatial_{s}"].astype(float) + late * t[f"velocity_{s}"].astype(float)) / AU
    c = outlines(e).mean(1)
    r0, r1, d0, d1 = a.box
    e = e[(c[:, 0] > r0) & (c[:, 0] < r1) & (c[:, 1] > d0) & (c[:, 1] < d1)].sort_values("name").reset_index(drop=True)
    e.to_parquet(a.work / "images.parquet")
    print(f"{len(t)} images in the program, {len(e)} in the box, {np.ptp(e.mjd):.1f} days")


def cmd_fetch(a):
    (a.work / "lists").mkdir(exist_ok=True)

    def one(name):
        out = a.work / "lists" / f"{name}.parquet"
        if out.exists():
            return 0
        t = pq.read_table(io.BytesIO(get(MAST, params={"product_name": f"{name}_cat.parquet"})), columns=COLUMNS)
        # Positions need all digits, the rest does not.
        wide = {"ra_psf", "dec_psf", "ra_centroid", "dec_centroid"}
        t = pa.table({c: t[c].cast(pa.float32()) if pa.types.is_floating(t[c].type) and c not in wide else t[c] for c in COLUMNS})
        pq.write_table(t, out.with_suffix(".part"), compression="zstd")
        out.with_suffix(".part").rename(out)
        return 1

    with ThreadPoolExecutor(16) as p:
        print(sum(p.map(one, images(a.work).name)), "source lists downloaded")


def tile(job):
    """Good sources of one tile that no image at another time shows at the same place."""
    work, ra0, dec0 = job
    e, m = images(work), 2 / 3600
    p = outlines(e)
    near = np.where((p[..., 0].max(1) > ra0 - m) & (p[..., 0].min(1) < ra0 + TILE + m)
                    & (p[..., 1].max(1) > dec0 - m) & (p[..., 1].min(1) < dec0 + TILE + m))[0]
    box = [("ra_centroid", ">", ra0 - m), ("ra_centroid", "<", ra0 + TILE + m), ("dec_centroid", ">", dec0 - m), ("dec_centroid", "<", dec0 + TILE + m)]
    parts = []
    for i in near:
        t = pq.read_table(work / "lists" / f"{e.name[i]}.parquet", filters=box)
        if len(t):
            parts.append(t.to_pandas().assign(image=i))
    if not parts:
        return None
    d = pd.concat(parts, ignore_index=True)
    mjd = e.mjd.values[d.image]
    xy = np.c_[(d.ra_centroid - ra0) * np.cos(np.radians(dec0)), d.dec_centroid - dec0] * 3600
    inside = d.ra_centroid.between(ra0, ra0 + TILE, "left") & d.dec_centroid.between(dec0, dec0 + TILE, "left")
    good = np.where(cuts(d) & inside & np.isfinite(d.ra_psf) & np.isfinite(d.dec_psf))[0]
    if not len(good):
        return None
    j = cKDTree(xy).query(xy[good], k=12, distance_upper_bound=SAME)[1]
    there = j < len(d)
    stays = (there & (abs(mjd[np.minimum(j, len(d) - 1)] - mjd[good][:, None]) > SOON)).any(1)
    return d.iloc[good[~stays]]


def cmd_filter(a):
    c = outlines(images(a.work))
    (r0, d0), (r1, d1) = c.min((0, 1)), c.max((0, 1))
    jobs = [(a.work, r, d) for r in np.arange(r0, r1, TILE) for d in np.arange(d0, d1, TILE)]
    with Pool(a.threads) as p:
        s = pd.concat([x for x in p.imap_unordered(tile, jobs) if x is not None], ignore_index=True)
    s["error_mas"] = position_error(s)
    s = s.sort_values(["image", "ra_psf"]).reset_index(drop=True)
    s.to_parquet(a.work / "leftovers.parquet")
    print(len(s), "sources seen once")


def sightings(s, e):
    i = s.image.values
    return np.c_[e.mjd.values[i] - DAY0, s.ra_psf, s.dec_psf, s.error_mas, e[OBS].values[i]]


def link(work, rows, near=28, far=1000, members=6, shuffles=0, exposures=None):
    f = work / "sightings.csv"
    np.savetxt(f, rows, delimiter=",", fmt="%.10f")
    args = [LINKER, f, near, far, members, shuffles]
    if exposures is not None:
        np.savetxt(work / "exposures.csv", exposures, delimiter=",", fmt="%.10f")
        args.append(work / "exposures.csv")
    r = subprocess.run([str(x) for x in args], capture_output=True, text=True, check=True)
    g = [line.split(",") for line in r.stdout.splitlines()]
    t = pd.DataFrame([[float(v) for v in x[:7]] for x in g], columns=["score", "chi2", "distance_au", "distance_err_au", "axis_au", "e", "tilt"])
    t["members"] = [[int(v) for v in x[7].split()] for x in g]
    return t, r.stderr.strip()


def cmd_link(a):
    e, s = images(a.work), pd.read_parquet(a.work / "leftovers.parquet")
    rows = sightings(s, e)
    g, log = link(a.work, rows, shuffles=a.shuffles, exposures=np.c_[e.mjd - DAY0, e[OBS]])
    print(f"{len(g)} groups in {len(s)} sightings; {log}")
    mirrored = rows.copy()
    mirrored[:, 4:] = 2 * rows[:, 4:].mean(0) - rows[:, 4:]
    print(len(link(a.work, mirrored)[0]), "groups with the telescope moving backwards")
    p = pd.read_csv(a.work / "exposures.csv.places", names=["id", "image", "ra", "dec"])
    p["id"] += 1
    p.to_parquet(a.work / "places.parquet")
    (a.work / "exposures.csv.places").unlink()
    g.insert(0, "id", np.arange(1, len(g) + 1))
    g["detections"] = g.members.map(len)
    d = s.loc[np.concatenate(g.members.values)].assign(id=np.repeat(g.id.values, g.detections))
    pd.DataFrame({"id": d.id, "mjd_utc": e.mjd.values[d.image], "ra": d.ra_psf, "dec": d.dec_psf, "error_mas": d.error_mas, "band": e.band.values[d.image],
                  "flux_njy": d.psf_flux, "flux_err_njy": d.psf_flux_err, "image": e.name.values[d.image]}).to_csv(a.work / "detections.csv", index=False)
    g.drop(columns="members").to_csv(a.work / "movers.csv", index=False)


def nearest(job):
    path, z = job
    d = pq.read_table(path, columns=["ra_psf", "dec_psf", "psf_flux"]).to_pandas()
    out = []
    for t in z.itertuples():
        s = separation(d.ra_psf, d.dec_psf, t.ra, t.dec)
        i = s.idxmin()
        out.append((t.id, t.image, t.ra, t.dec, s[i], d.psf_flux[i]))
    return out


def cmd_check(a):
    e, g, p = images(a.work), pd.read_csv(a.work / "movers.csv"), pd.read_parquet(a.work / "places.parquet")
    p = p[holds(outlines(e)[p.image], p.ra, p.dec)]
    jobs = [(a.work / "lists" / f"{e.name[i]}.parquet", z) for i, z in p.groupby("image")]
    with Pool(a.threads) as pool:
        v = pd.DataFrame([r for x in pool.imap_unordered(nearest, jobs, 20) for r in x], columns=["id", "image", "ra", "dec", "sep", "flux"])
    v["band"], v["mjd"], v["seen"] = e.band.values[v.image], e.mjd.values[v.image], v.sep < SEEN
    v.sort_values(["id", "mjd"]).to_parquet(a.work / "visits.parquet")
    first = v.sort_values("mjd").groupby("id").first()
    g["mjd_utc"], g["ra"], g["dec"] = (g.id.map(first[c]) for c in ("mjd", "ra", "dec"))
    for b in sorted(v.band.unique()):
        x = v[v.band == b]
        g[f"{b}_abmag"] = g.id.map(31.4 - 2.5 * np.log10(x[x.seen].groupby("id").flux.median())).round(2)
        g[f"{b}_seen"] = g.id.map(x.groupby("id").seen.sum())
        g[f"{b}_images"] = g.id.map(x.groupby("id").size())
    g.to_csv(a.work / "movers.csv", index=False)
    print(v.groupby("band").seen.agg(["mean", "size"]).round(2).to_string())


def heliocentric(k, mjd):
    """Unperturbed places, ICRS axes, au. Good to about 10 arcsec beyond 30 au within a year of the elements."""
    m = np.radians(k.ma) + np.sqrt(GM / k.a**3) * (mjd + 2400000.5 - k.epoch)
    ea = m + k.e * np.sin(m)
    for _ in range(60):
        ea = ea - (ea - k.e * np.sin(ea) - m) / (1 - k.e * np.cos(ea))
    x, y = k.a * (np.cos(ea) - k.e), k.a * np.sqrt(1 - k.e**2) * np.sin(ea)
    w, o, i, tilt = np.radians(k.w), np.radians(k.om), np.radians(k.i), np.radians(23.4392911)
    u, v = x * np.cos(w) - y * np.sin(w), x * np.sin(w) + y * np.cos(w)
    ex, ey, ez = u * np.cos(o) - v * np.sin(o) * np.cos(i), u * np.sin(o) + v * np.cos(o) * np.cos(i), v * np.sin(i)
    return np.c_[ex, ey * np.cos(tilt) - ez * np.sin(tilt), ey * np.sin(tilt) + ez * np.cos(tilt)]


def seen_from(k, mjd, observer):
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time

    sun = get_body_barycentric("sun", Time(mjd, format="mjd")).xyz.to_value("au")
    dist = np.full(len(k), 40.0)
    for _ in range(3):
        r = heliocentric(k, mjd + UTC_TO_TDB - dist * 0.0057755) + sun - observer
        dist = np.linalg.norm(r, axis=1)
    return np.degrees(np.arctan2(r[:, 1], r[:, 0])) % 360, np.degrees(np.arcsin(r[:, 2] / dist)), dist


def orbits():
    """Every known distant object, from both catalogues. Only whole catalogues are fetched, so nothing about our finds leaves."""
    j = json.loads(get("https://ssd-api.jpl.nasa.gov/sbdb_query.api?fields=full_name,epoch,a,e,i,om,w,ma,data_arc&sb-class=TNO,CEN"))
    jpl = pd.DataFrame(j["data"], columns=j["fields"]).assign(catalogue="JPL")
    m = pd.DataFrame(json.loads(gzip.decompress(get("https://www.minorplanetcenter.net/Extended_Files/distant_extended.json.gz"))))
    m["full_name"] = m.Principal_desig.fillna(m.Name)
    mpc = m.rename(columns={"Epoch": "epoch", "M": "ma", "Peri": "w", "Node": "om"}).assign(catalogue="MPC")
    k = pd.concat([x[["catalogue", "full_name", "epoch", "a", "e", "i", "om", "w", "ma"]] for x in (jpl, mpc)], ignore_index=True)
    for c in k.columns[2:]:
        k[c] = pd.to_numeric(k[c], errors="coerce")
    return k[(k.e < 1) & k.a.notna() & k.ma.notna()].reset_index(drop=True)


def cmd_known(a):
    e, g, p, k = images(a.work), pd.read_csv(a.work / "movers.csv"), pd.read_parquet(a.work / "places.parquet"), orbits()
    ends = [e.mjd.idxmin(), e.mjd.idxmax()]
    (ra0, dec0, dist), (ra1, dec1, _) = (seen_from(k, e.mjd[i], e.loc[i, OBS].values.astype(float)) for i in ends)
    p0, p1 = (p[p.image == i].set_index("id").loc[g.id] for i in ends)
    c, pad = outlines(e), 0.5
    near = np.where((ra0 > c[..., 0].min() - pad) & (ra0 < c[..., 0].max() + pad) & (dec0 > c[..., 1].min() - pad) & (dec0 < c[..., 1].max() + pad))[0]
    names = {}
    for q in near:
        sep = separation(p0.ra.values, p0.dec.values, ra0[q], dec0[q])
        moved = np.hypot((p1.ra.values - p0.ra.values - ra1[q] + ra0[q]) * np.cos(np.radians(dec0[q])), p1.dec.values - p0.dec.values - dec1[q] + dec0[q]) * 3600
        # A poor orbit can be off by a lot in place, but hardly in motion.
        hit = [i for i in np.argsort(sep) if sep[i] < 300 and moved[i] < 3]
        text = "no match"
        if hit:
            i = hit[0]
            names[g.id[i]] = k.full_name[q].strip()
            text = f"mover {g.id[i]}, {sep[i]:.1f} arcsec away, motion differs by {moved[i]:.2f} arcsec"
        print(f"{k.catalogue[q]} {k.full_name[q].strip()} at {ra0[q]:.3f} {dec0[q]:.3f}, {dist[q]:.1f} au: {text}")
    g["known_as"] = g.id.map(names)
    g.to_csv(a.work / "movers.csv", index=False)
    print(len(names), "known,", g.known_as.isna().sum(), "not in either catalogue")


def science_plane(name):
    """The calibrated image: the first third of the file, whose blocks are read by hand because the rest is missing."""
    import lz4.block

    b = get(MAST, params={"product_name": f"{name}_cal.asdf"}, headers={"Range": "bytes=0-81999999"})
    at = b.index(b"\n...\n") + 5
    want = int(re.search(rb"\n  data: !core/ndarray[^\n]*\n    source: (\d+)", b[:at]).group(1))
    at = b.index(b"\xd3BLK", at)
    for _ in range(want + 1):
        head = struct.unpack(">H", b[at + 4 : at + 6])[0]
        codec, room, used = b[at + 10 : at + 14], *struct.unpack(">QQ", b[at + 14 : at + 30])
        start = at + 6 + head
        at = start + room
    raw = b[start : start + used]
    if len(raw) < used:
        raise ValueError(f"{name}: the image lies beyond the part that was read")
    if codec == b"lz4\0":
        out, i = [], 0
        while i < len(raw):
            n = struct.unpack(">I", raw[i : i + 4])[0]
            out.append(lz4.block.decompress(raw[i + 4 : i + 4 + n]))
            i += 4 + n
        raw = b"".join(out)
    return np.frombuffer(raw, "<f4").reshape(4088, 4088)


def cmd_images(a):
    """Signal to noise in the pixels, in F146: where a mover should be, and at a place it occupied at another time."""
    e, g, v = images(a.work), pd.read_csv(a.work / "movers.csv"), pd.read_parquet(a.work / "visits.parquet")
    w = v[v.band == "F146"].sort_values(["id", "mjd"])
    pick = pd.concat(z.iloc[np.unique(np.linspace(0, len(z) - 1, a.each).round().astype(int))] for _, z in w.groupby("id"))
    half = 12
    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    r = np.hypot(xx, yy)
    core, ring = r < 2, (r > 4) & (r < 9)

    def powers(ra, dec):
        return np.stack([ra**i * dec**j for i in range(4) for j in range(4 - i)], -1)

    def one(job):
        i, z = job
        name = e.name[i]
        c = pq.read_table(io.BytesIO(get(MAST, params={"product_name": f"{name}_cat.parquet"})), columns=["ra_psf", "dec_psf", "x_psf", "y_psf"]).to_pandas().dropna()
        # The list itself says which pixel each position is.
        o = c[["ra_psf", "dec_psf"]].mean().values
        x, y = powers(*(c[["ra_psf", "dec_psf"]].values - o).T), c[["x_psf", "y_psf"]].values
        use = np.ones(len(c), bool)
        for _ in range(3):
            fit = np.linalg.lstsq(x[use], y[use], rcond=None)[0]
            miss = np.hypot(*(x @ fit - y).T)
            use = miss < 5 * np.median(miss) + 0.01
        image, out = science_plane(name), []
        for t in z.itertuples():
            other = v[(v.id == t.id) & (abs(v.mjd - t.mjd) > 0.3)]
            spots = [("image_snr", t.ra, t.dec)] + ([("image_snr_empty", *other.iloc[len(other) // 2][["ra", "dec"]])] if len(other) else [])
            for what, ra, dec in spots:
                px, py = np.round(powers(np.float64(ra - o[0]), np.float64(dec - o[1])) @ fit).astype(int)
                if half <= px < 4088 - half and half <= py < 4088 - half:
                    s = image[py - half : py + half + 1, px - half : px + half + 1]
                    level = np.nanmedian(s[ring])
                    noise = 1.4826 * np.nanmedian(abs(s[ring] - level))
                    out.append((t.id, what, np.nansum(s[core] - level) / noise / np.sqrt(core.sum())))
        return out

    with ThreadPoolExecutor(8) as p:
        s = pd.DataFrame([r for x in p.map(one, pick.groupby("image")) for r in x], columns=["id", "what", "snr"])
    m = s.pivot_table(index="id", columns="what", values="snr", aggfunc="median")
    for c in m:
        g[c] = g.id.map(m[c]).round(1)
    g.to_csv(a.work / "movers.csv", index=False)
    print(g[["image_snr", "image_snr_empty"]].describe().round(1).to_string())


if __name__ == "__main__":
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("work", type=Path)
    q.add_argument("step", choices=["list", "fetch", "filter", "link", "check", "known", "images"])
    q.add_argument("--program", type=int, default=1400)
    q.add_argument("--box", type=float, nargs=4, default=[33, 38.5, -7.5, -2.5], metavar=("RA0", "RA1", "DEC0", "DEC1"))
    q.add_argument("--shuffles", type=int, default=5, help="searches of shuffled data")
    q.add_argument("--each", type=int, default=3, help="images to look at for each mover")
    q.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    args = q.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    globals()[f"cmd_{args.step}"](args)
