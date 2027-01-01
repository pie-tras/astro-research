"""Find a mover with a few days of positions in years of older DECam images, by adding the images along its possible orbits.
See docs/precovery.md.

    python precovery.py WORK start POSITIONS.csv --object RXL0182 --mag 24.87
    python precovery.py WORK paths --from 2024-06-01     # then: decam_relay.py --paths WORK/paths.json.gz (Google Cloud Shell)
    python precovery.py WORK fetch gs://decam-relay-...  # images from the bucket
    python precovery.py WORK stars                       # Gaia and DES catalogues around them
    python precovery.py WORK calibrate                   # signal-to-noise maps
    python precovery.py WORK search 2025                 # every allowed orbit, one season, with shifted skies
    python precovery.py WORK fit 2025                    # orbit from the positions and those images, then frozen
    python precovery.py WORK test 2024                   # images the fit has not seen
    python precovery.py WORK fit 2025 2024               # and so on, backwards in time

POSITIONS.csv needs mjd_utc, ra_deg, dec_deg, error_mas and the telescope's barycentric place roman_x_au, roman_y_au, roman_z_au.
A season is named after the year in which it starts (May to April). Write down the rule for passing before `test`, not after.
"""
import argparse
import gzip
import io
import json
import os
import pickle
import sys
import time
import urllib.parse
import urllib.request
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")  # its threads and numba's get in each other's way, five times slower

import numba as nb
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, get_body_barycentric
from astropy.time import Time

GM = 0.00029591220828 * (1 + 1 / 1047.35 + 1 / 3498.8 + 1 / 22903 + 1 / 19412)  # au^3/day^2, Sun and giant planets
LIGHT = 173.1446  # au/day
ARCSEC = 206264.806
FLOOR_MAS = 5  # added to every position error
CLIP = 3.5  # most a single night may add, in sigma
MASKED = 127  # in the maps, which hold 10 x signal-to-noise as int8
GAIA_ZP = dict(g=1.277, r=0.013, i=-0.67, z=-1.1)  # Gaia G to DES zero points, medians of 5519 stars; z is a guess
COLOUR = dict(g=0.65, r=0.0, i=-0.2, z=-0.3)  # magnitude minus r, typical of distant bodies
BLANCO = EarthLocation.from_geodetic(-70.8063, -30.1690, 2215)
DES = "https://stpubdata.s3.amazonaws.com/mast/public/des/hats/des_dr2/des_dr2/"
GAIA = "https://dc.zah.uni-heidelberg.de/tap/sync"  # GAVO's copy; ESA's own server is often busy


# ---------------------------------------------------------------- orbits

def kepler(r, v, dt):
    """Two-body motion of many bound orbits about the barycentre."""
    d = np.linalg.norm(r, axis=1)
    a = 1 / (2 / d - (v**2).sum(1) / GM)
    n = np.sqrt(GM / a**3)
    s, c = (r * v).sum(1) / np.sqrt(GM * a), 1 - d / a
    m = n * dt
    x = np.array(m)
    for _ in range(30):
        sin, cos = np.sin(x), np.cos(x)
        step = (x + s * (1 - cos) - c * sin - m) / (1 + s * sin - c * cos)
        x -= step
        if not (abs(step) > 1e-14).any():
            break
    return (1 - a / d * (1 - np.cos(x)))[:, None] * r + (dt - (x - np.sin(x)) / n)[:, None] * v


def blanco(mjd):
    t = Time(mjd, format="mjd")
    return (get_body_barycentric("earth", t).xyz.to_value("au") + BLANCO.get_gcrs_posvel(t)[0].xyz.to_value("au")).T


def tangent(ra, dec, centre):
    """Arcsec east and north of the centre."""
    a, d, a0, d0 = map(np.radians, (ra, dec, *centre))
    z = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    return np.array([np.cos(d) * np.sin(a - a0) / z, (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / z]) * ARCSEC


def untangent(x, y, centre):
    x, y = x / ARCSEC, y / ARCSEC
    a0, d0 = map(np.radians, centre)
    d = np.arcsin((np.sin(d0) + y * np.cos(d0)) / np.sqrt(1 + x * x + y * y))
    return np.degrees(a0 + np.arctan2(x, np.cos(d0) - y * np.sin(d0))) % 360, np.degrees(d)


class Body:
    """The short arc. An orbit is six numbers at its mean time t0: place (a, b, 1)/g and velocity (a', b', g')/g on axes east, north and outwards,
    with the time counted in light arriving, so that one light travel time is already in it."""

    def __init__(self, table):
        t = table.sort_values("mjd_utc")
        ra, dec = np.radians(t.ra_deg.values), np.radians(t.dec_deg.values)
        a, d = ra.mean(), dec.mean()
        out = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
        east = np.array([-np.sin(a), np.cos(a), 0])
        self.axes = np.array([east, np.cross(out, east), out])
        p = np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)] @ self.axes.T
        self.seen = np.r_[p[:, 0] / p[:, 2], p[:, 1] / p[:, 2]]
        self.error = np.tile(np.hypot(t.error_mas.values, FLOOR_MAS) / 1000 / ARCSEC, 2)
        self.where = t[["roman_x_au", "roman_y_au", "roman_z_au"]].values
        self.t0 = t.mjd_utc.mean()
        self.dt = t.mjd_utc.values - self.t0

    def state(self, q):
        q = np.atleast_2d(q)
        g = q[:, 2:3]
        return np.c_[q[:, 0], q[:, 1], np.ones(len(q))] / g @ self.axes, q[:, 3:6] / g @ self.axes

    def direction(self, q, mjd, observer):
        """Unit vectors to every orbit at one time."""
        r, v = self.state(q)
        far = np.linalg.norm(r - self.where.mean(0), axis=1)
        dt = np.zeros(len(r)) + mjd - self.t0
        x = kepler(r, v, dt) - observer
        x = kepler(r, v, dt - (np.linalg.norm(x, axis=1) - far) / LIGHT) - observer
        return x / np.linalg.norm(x, axis=1)[:, None]

    def arc(self, q):
        n, m = len(np.atleast_2d(q)), len(self.dt)
        p = self.direction(np.tile(q, (m, 1)), self.t0 + np.repeat(self.dt, n), np.repeat(self.where, n, 0)).reshape(m, n, 3) @ self.axes.T
        return np.concatenate([p[:, :, 0] / p[:, :, 2], p[:, :, 1] / p[:, :, 2]]).T

    def chi2(self, q):
        return (((self.arc(q) - self.seen) / self.error) ** 2).sum(1)

    def sky(self, q, mjd, observer):
        n = self.direction(q, mjd, observer)
        return np.degrees(np.arctan2(n[:, 1], n[:, 0])) % 360, np.degrees(np.arcsin(n[:, 2]))

    def path(self, q, s):
        """Places in the maps of one season: (orbits, 2 x exposures) in arcsec."""
        q, m = np.atleast_2d(q), len(s.t)
        if len(q) < 100:  # all at once is faster for a few orbits
            n = len(q)
            x = tangent(*self.sky(np.tile(q, (m, 1)), np.repeat(s.t, n), np.repeat(s.observer, n, 0)), s.centre)
            return x.reshape(2, m, n).transpose(2, 1, 0).reshape(n, -1)
        return np.array([tangent(*self.sky(q, t, o), s.centre) for t, o in zip(s.t, s.observer)]).reshape(-1, len(q)).T

    def sample(self, n, seed=1):
        """Bound orbits that the arc allows. The radial velocity, which it hardly limits, runs on a grid; the rest is Gaussian at each step."""
        rng = np.random.default_rng(seed)
        x, y, z = (self.where @ self.axes.T).T
        k = len(self.dt)
        weight = 1 / self.error

        def fit(gd):
            q = np.array([self.seen[:k].mean(), self.seen[k:].mean(), 1 / 42, 0, 0])

            def model(q):
                a, b, g, ad, bd = q
                r = np.array([a, b, 1]) / g
                pull = -GM * g * (r @ r) ** -1.5 * r
                den = 1 + gd * self.dt + 0.5 * pull[2] * self.dt**2 - g * z
                return np.r_[(a + ad * self.dt + 0.5 * pull[0] * self.dt**2 - g * x) / den, (b + bd * self.dt + 0.5 * pull[1] * self.dt**2 - g * y) / den]

            for _ in range(6):
                m = model(q)
                j = np.array([(model(q + h) - m) / h.sum() for h in np.eye(5) * 1e-7]).T
                cov = np.linalg.inv((j * weight[:, None]).T @ (j * weight[:, None]))
                q = q + cov @ (j.T @ (weight**2 * (self.seen - m)))
            return q, cov, (((self.seen - model(q)) * weight) ** 2).sum()

        top = 1.3 * np.sqrt(2 * GM * fit(0)[0][2] ** 3)
        grid = np.linspace(-top, top, 61)
        fits = [fit(g) for g in grid]
        chi = np.array([f[2] for f in fits])
        w = np.exp(-(chi - chi.min()) / 2) * np.array([np.sqrt(np.linalg.det(f[1] * 1e18)) for f in fits])
        j = rng.choice(61, n * 6, p=w / w.sum())
        q = np.array([f[0] for f in fits])[j] + np.einsum("nij,nj->ni", np.array([np.linalg.cholesky(f[1]) for f in fits])[j], rng.normal(size=(len(j), 5)))
        q = np.c_[q, grid[j] + (rng.random(len(j)) - 0.5) * (grid[1] - grid[0])]
        q = q[q[:, 2] > 1 / 2000]
        e = elements(*self.state(q))
        p = np.where((e.a > 0) & (e.a < 2000), np.exp(-(e.e**2) / 2 / 0.35**2) * q[:, 2], 0)  # mild preference for round and near
        return q[rng.choice(len(q), n, p=p / p.sum())]


def elements(r, v):
    """Barycentric elements, angles in degrees from the ecliptic of J2000."""
    c, s = np.cos(np.radians(23.4392911)), np.sin(np.radians(23.4392911))
    turn = np.array([[1, 0, 0], [0, c, s], [0, -s, c]])
    r, v = r @ turn.T, v @ turn.T
    d = np.linalg.norm(r, axis=1)
    a = 1 / (2 / d - (v**2).sum(1) / GM)
    h = np.cross(r, v)
    ev = np.cross(v, h) / GM - r / d[:, None]
    e = np.linalg.norm(ev, axis=1)
    node = np.arctan2(h[:, 0], -h[:, 1])
    inc = np.arccos(h[:, 2] / np.linalg.norm(h, axis=1))
    peri = np.arctan2(ev[:, 2] / np.sin(inc), ev[:, 0] * np.cos(node) + ev[:, 1] * np.sin(node))
    return pd.DataFrame(dict(a=a, e=e, q=a * (1 - e), i=np.degrees(inc), node=np.degrees(node) % 360, peri=np.degrees(peri) % 360, r=d))


# ---------------------------------------------------------------- images

def season_of(mjd):
    return (2000 + (np.asarray(mjd) - 51544.5) / 365.25 - 0.33).astype(int)


def images(work):
    t = pd.concat([pd.read_csv(f) for f in sorted(work.glob("images*.csv"))]).drop_duplicates("file")
    t = t[(t.object == config(work)["object"]) & t.band.isin(list(GAIA_ZP))].copy()
    t["season"] = season_of(t.mjd)
    g = t.groupby("season")
    t["ra0"] = ((g.ra_min.transform("min") + g.ra_max.transform("max")) / 2).round(1)
    t["dec0"] = ((g.dec_min.transform("min") + g.dec_max.transform("max")) / 2).round(1)
    t["map"] = [f"{f[:-5]}_{a:.1f}_{d:.1f}.npz" for f, a, d in zip(t.file, t.ra0, t.dec0)]
    return t


def scatter(v):
    return 1.4826 * np.median(abs(v - np.median(v)))


def calibrate(job):
    """One detector image to a map of the signal-to-noise a star would have at each place, on the sky grid of its season."""
    import sep
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import map_coordinates
    from scipy.signal import fftconvolve
    warnings.simplefilter("ignore")
    work, row = job
    centre, px = (row["ra0"], row["dec0"]), pixel(work)
    try:
        with fits.open(work / "img" / row["file"]) as h:
            im, w = h[1].data.astype("f4").copy(order="C"), WCS(h[1].header)
        ny, nx = im.shape
        bad = ~np.isfinite(im)
        im[bad] = 0
        back = sep.Background(im, mask=bad, bw=64, bh=64)
        im -= back.back()
        g = pd.read_parquet(work / "gaia.parquet")
        years = (row["mjd"] - 57388.5) / 365.25
        ra, dec = g.ra.values + g.pmra.values / 3.6e6 * years / np.cos(np.radians(g.dec.values)), g.dec.values + g.pmdec.values / 3.6e6 * years
        c = w.pixel_to_world_values(nx / 2, ny / 2)
        k = (abs(ra - c[0]) * np.cos(np.radians(c[1])) < 0.32) & (abs(dec - c[1]) < 0.32) & (g.g.values < 20.7)
        x, y = w.world_to_pixel_values(ra[k], dec[k])
        mag = g.g.values[k]
        k = (x > 32) & (x < nx - 32) & (y > 32) & (y < ny - 32)
        x, y, mag = x[k], y[k], mag[k]
        xc, yc = sep.winpos(im, x, y, 2.0)[:2]
        flux = sep.sum_circle(im, xc, yc, 8.0)[0]
        peak = np.array([im[int(j) - 2:int(j) + 3, int(i) - 2:int(i) + 3].max() for i, j in zip(xc.clip(5, nx - 6), yc.clip(5, ny - 6))])
        dx, dy = xc - x, yc - y
        ok = (flux > 0) & (peak > 15 * back.globalrms) & (peak < 25000) & (np.hypot(dx, dy) < 6)
        for _ in range(4):
            ok &= np.hypot(dx - np.median(dx[ok]), dy - np.median(dy[ok])) < max(0.5, 4 * scatter(dx[ok]))
        if ok.sum() < 8:
            return row["file"], f"only {ok.sum()} stars"
        plane = lambda x, y: np.c_[np.ones(len(x)), x / 2000, y / 2000]
        fx, fy = (np.linalg.lstsq(plane(x, y)[ok], q[ok], rcond=None)[0] for q in (dx, dy))
        # The star shape: median of the stars, moved to a common centre.
        yy, xx = np.mgrid[-12:13, -12:13]
        far = np.hypot(xx, yy)
        stamps = []
        for i in np.where(ok)[0]:
            a, b = int(xc[i]), int(yc[i])
            stamps.append(map_coordinates(im[b - 22:b + 23, a - 22:a + 23], [yy + yc[i] - b + 22, xx + xc[i] - a + 22], order=3) / flux[i])
        psf = np.median(stamps, 0)
        psf -= np.median(psf[far > 10])
        psf[far > 9] = 0
        psf /= psf.sum()
        zero = np.median(mag[ok] + 2.5 * np.log10(flux[ok]))
        signal = fftconvolve(im, psf[::-1, ::-1], "same") / (psf**2).sum()
        hole = fftconvolve(bad.astype("f4"), (far < 5).astype("f4"), "same") > 0.5
        # Noise of the filtered image itself, in blocks of 256 pixels.
        def block(j, i):
            good = ~hole[j:j + 256, i:i + 256]
            return scatter(signal[j:j + 256, i:i + 256][good][::7]) if good.sum() > 9000 else np.nan
        noise = np.array([[block(j, i) for i in range(0, nx, 256)] for j in range(0, ny, 256)])
        sigma = np.nanmedian(noise)
        noise = np.where(np.isfinite(noise), np.maximum(noise, 0.7 * sigma), sigma)
        sn = signal / noise.repeat(256, 0).repeat(256, 1)[:ny, :nx]
        sn[hole] = np.nan
        sn[:15] = sn[-15:] = np.nan
        sn[:, :15] = sn[:, -15:] = np.nan
        # Resample to the sky grid, with the star offsets taken out.
        cx, cy = np.meshgrid(np.linspace(0, nx - 1, 12), np.linspace(0, ny - 1, 20))
        u = tangent(*w.pixel_to_world_values(cx.ravel(), cy.ravel()), centre) / px
        lo, hi = np.floor(u.min(1)).astype(int), np.ceil(u.max(1)).astype(int)
        gx, gy = np.meshgrid(np.arange(lo[0], hi[0] + 17, 16), np.arange(lo[1], hi[1] + 17, 16))
        x0, y0 = w.world_to_pixel_values(*untangent(gx.ravel() * px, gy.ravel() * px, centre))
        x1, y1 = (x0 + plane(x0, y0) @ fx).reshape(gx.shape), (y0 + plane(x0, y0) @ fy).reshape(gx.shape)
        at = np.meshgrid(np.arange(hi[1] - lo[1] + 1) / 16, np.arange(hi[0] - lo[0] + 1) / 16, indexing="ij")
        at = [map_coordinates(y1, at, order=1), map_coordinates(x1, at, order=1)]
        gap = ~np.isfinite(sn)
        m = map_coordinates(np.where(gap, 0, sn), at, order=3, cval=0).astype("f4")
        m[map_coordinates(gap.astype("f4"), at, order=1, cval=1) > 0.01] = np.nan
        fwhm = 2.355 * 0.263 / np.sqrt(4 * np.pi * (psf**2).sum())
        np.savez(work / "map" / row["map"], m=m.astype("f2"), lo=lo, limit=zero + GAIA_ZP[row["band"]] - 2.5 * np.log10(5 * sigma), fwhm=fwhm)
        return row["file"], "ok"
    except Exception as e:  # one broken image must not stop the others; it is reported
        return row["file"], f"failed: {e!r}"[:160]


@nb.njit(cache=True)
def paint(m, x, y, r):
    for k in range(len(x)):
        for j in range(max(0, int(y[k] - r[k])), min(m.shape[0], int(y[k] + r[k]) + 2)):
            for i in range(max(0, int(x[k] - r[k])), min(m.shape[1], int(x[k] + r[k]) + 2)):
                if (i - x[k]) ** 2 + (j - y[k]) ** 2 <= r[k] * r[k]:
                    m[j, i] = np.nan


class Season:
    """All maps of one season in one array, with known stars and galaxies masked. `weight` is the signal-to-noise expected of the body."""

    def __init__(self, work, year):
        t = images(work)
        there = np.array([(work / "map" / m).exists() for m in t["map"]], bool)
        t = t[(t.season == year) & there].sort_values("mjd", kind="stable")
        if t.empty:
            sys.exit(f"No calibrated images in season {year}")
        self.year, self.centre, self.px = year, (t.ra0.iloc[0], t.dec0.iloc[0]), pixel(work)
        d = pd.read_parquet(work / "des.parquet")
        mag = np.fmin(d.r.fillna(99), d.i.fillna(99) + 0.2).values
        d, mag = d[mag < 24.8], mag[mag < 24.8]
        star = tangent(d.ra.values, d.dec.values, self.centre) / self.px
        radius = (1.3 + 0.55 * np.clip(23.5 - mag, 0, None) + 0.6 * np.clip(17 - mag, 0, None)) / self.px
        expect = config(work)["mag"]
        maps, meta, weight, rows, fwhm, at = [], [], [], [], [], 0
        for r in t.itertuples():
            with np.load(work / "map" / r.map) as z:
                m, lo, limit, width = z["m"].astype("f4"), z["lo"], float(z["limit"]), float(z["fwhm"])
            x, y = star[0] - lo[0], star[1] - lo[1]
            near = (x > -40) & (x < m.shape[1] + 40) & (y > -40) & (y < m.shape[0] + 40)
            paint(m, x[near], y[near], radius[near])
            v = m[::5, ::5]
            v = v[np.isfinite(v)]
            if len(v) < 500:
                continue
            c, s = np.median(v), scatter(v)
            m = np.clip((m - c) / max(s, 0.8), -8, 12)
            maps.append(np.where(np.isfinite(m), np.rint(m * 10), MASKED).astype("i1").ravel())
            meta.append((lo[0], lo[1], m.shape[1], m.shape[0], at))
            at += m.size
            weight.append(5 * 10 ** (-0.4 * (expect + COLOUR[r.band] - limit + 2.5 * np.log10(max(s, 1)))))
            rows.append(SimpleNamespace(**r._asdict()))
            fwhm.append(width)
        self.maps, self.meta, self.weight, self.fwhm, self.rows = np.concatenate(maps), np.array(meta, np.int64), np.array(weight, "f4"), fwhm, rows
        mjd = np.array([r.mjd for r in rows])
        self.t = np.unique(mjd)
        self.first = np.r_[np.searchsorted(mjd, self.t), len(mjd)]
        self.night = np.unique([rows[k].caldat for k in self.first[:-1]], return_inverse=True)[1]
        self.observer = blanco(self.t)
        if config(work).get("still"):
            self.maps = without_still(self.maps, self.meta, self.weight, np.repeat(self.night, np.diff(self.first)))

    @staticmethod
    def load(work, year):
        """From a copy on disk if there is one: masking takes minutes for large seasons."""
        f, made = work / f"season_{year}.pkl", (config(work), len(list((work / "map").glob("*.npz"))))
        if f.exists():
            was, s = pickle.loads(f.read_bytes())
            if was == made:
                return s
        s = Season(work, year)
        f.write_bytes(pickle.dumps((made, s), 4))
        return s

    def score(self, path, maps=None):
        """Signal and weight, added over nights: the score is u / sqrt(w)."""
        return add(np.ascontiguousarray(path) / self.px, self.maps if maps is None else maps, self.meta, self.weight, self.first, self.night)

    def values(self, path):
        """Signal-to-noise of one path in every image it falls in."""
        p, out = path.reshape(-1, 2) / self.px, []
        for t in range(len(self.t)):
            for k in range(self.first[t], self.first[t + 1]):
                lx, ly, nx, ny, at = self.meta[k]
                x, y = int(np.floor(p[t, 0])) - lx, int(np.floor(p[t, 1])) - ly
                if 0 <= x < nx - 1 and 0 <= y < ny - 1:
                    c = self.maps[at + np.array([y * nx + x, y * nx + x + 1, (y + 1) * nx + x, (y + 1) * nx + x + 1])]
                    if not (c == MASKED).any():
                        fx, fy = p[t] - np.floor(p[t])
                        r = self.rows[k]
                        ra, dec = untangent(*(p[t] * self.px), self.centre)
                        out.append(dict(season=self.year, exposure=Path(r.archive_filename).name.split(".")[0], hdu=r.hdu_idx, mjd_utc=r.mjd, night=r.caldat, band=r.band,
                                        ra_deg=round(ra, 7), dec_deg=round(dec, 7), snr=0.1 * c @ [(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy], expected=self.weight[k]))
        return out

    def windows(self, path, half):
        """The part of each map around the path: image number, centre, and a slice into `maps`."""
        p = path.reshape(-1, 2) / self.px
        for t in range(len(self.t)):
            for k in range(self.first[t], self.first[t + 1]):
                lx, ly, nx, ny, at = self.meta[k]
                x, y = p[t, 0] - lx, p[t, 1] - ly
                xs = np.arange(max(0, int(x) - half), min(nx, int(x) + half + 1))
                ys = np.arange(max(0, int(y) - half), min(ny, int(y) + half + 1))
                if len(xs) and len(ys):
                    yield k, x, y, xs, ys, at + ys[:, None] * nx + xs

    def masked(self, path, arcsec=1.6):
        m = self.maps.copy()
        for *_, where in self.windows(path, int(arcsec / self.px)):
            m[where] = MASKED
        return m

    def planted(self, path, fainter=0.0, maps=None):
        """Maps with an artificial body of the expected brightness, or fainter, on the path."""
        m = (self.maps if maps is None else maps).copy()
        for k, x, y, xs, ys, where in self.windows(path, 10):
            star = np.exp(-((xs - x) ** 2 + (ys[:, None] - y) ** 2) / 4 / (self.fwhm[k] / 2.355 / self.px) ** 2) * self.weight[k] * 10 ** (-0.4 * fainter)
            old = m[where].astype(float)
            m[where] = np.where(old == MASKED, MASKED, np.clip(np.rint(old + star * 10), -80, 120))
        return m


@nb.njit(parallel=True, fastmath=True, cache=True)
def without_still(maps, meta, weight, night, sure=3.0, least=0.7):
    """Masks what also shows on other nights: stars and galaxies that no catalogue has. A pixel goes when the other nights together see something
    there (above `sure` sigma) that would give more than `least` sigma in this image."""
    out, n = maps.copy(), len(meta)
    for k in nb.prange(n):
        ax, ay, nx, ny, at = meta[k]
        total, wsum = np.zeros(nx * ny, np.float32), np.zeros(nx * ny, np.float32)
        for j in range(n):
            if night[j] == night[k]:
                continue
            bx, by, mx, my, start = meta[j]
            w = weight[j]
            for y in range(max(ay, by), min(ay + ny, by + my)):
                here, there = (y - ay) * nx - ax, start + (y - by) * mx - bx
                for x in range(max(ax, bx), min(ax + nx, bx + mx)):
                    v = maps[there + x]
                    if v != MASKED:
                        total[here + x] += min(v, 60) * 0.1 * w
                        wsum[here + x] += w * w
        for i in range(nx * ny):
            if wsum[i] > 0 and total[i] > sure * np.sqrt(wsum[i]) and total[i] * weight[k] > least * wsum[i]:
                out[at + i] = MASKED
    return out


@nb.njit(parallel=True, fastmath=True, cache=True)
def add(path, maps, meta, weight, first, night):
    out = np.zeros((len(path), 2))
    last = len(night) - 1
    for i in nb.prange(len(path)):
        total = wsum = u = w = 0.0
        for t in range(last + 1):
            x, y = path[i, 2 * t], path[i, 2 * t + 1]
            bx, by = int(np.floor(x)), int(np.floor(y))
            fx, fy = x - bx, y - by
            for k in range(first[t], first[t + 1]):
                a, b = bx - meta[k, 0], by - meta[k, 1]
                if a >= 0 and b >= 0 and a < meta[k, 2] - 1 and b < meta[k, 3] - 1:
                    j = meta[k, 4] + b * meta[k, 2] + a
                    c, d, e, f = maps[j], maps[j + 1], maps[j + meta[k, 2]], maps[j + meta[k, 2] + 1]
                    if c != MASKED and d != MASKED and e != MASKED and f != MASKED:
                        u += 0.1 * ((c * (1 - fx) + d * fx) * (1 - fy) + (e * (1 - fx) + f * fx) * fy) * weight[k]
                        w += weight[k] ** 2
            if t == last or night[t + 1] != night[t]:
                if w > 0:
                    r = np.sqrt(w)
                    total += r * min(max(u / r, -CLIP), CLIP)
                    wsum += w
                u = w = 0.0
        out[i, 0], out[i, 1] = total, wsum
    return out


def ratio(s):
    return s[..., 0] / np.sqrt(np.maximum(s[..., 1], 1e-9))


# ---------------------------------------------------------------- blind search of one season

class Family:
    """Every allowed path through a season, as a grid. Six numbers describe a path to well under a pixel, and four of them follow from the
    first two up to a small remainder, so the grid has two long sides and a few short ones."""

    def __init__(self, body, season, n=60000, step=0.6):
        x = body.path(body.sample(n, seed=11), season)
        x = x[np.isfinite(x).all(1)]
        self.mean = np.median(x, 0)
        x = x - self.mean
        self.shape = np.linalg.svd(x[::10], full_matrices=False)[2][:6]
        z = self.z = x @ self.shape.T
        move = np.hypot(self.shape[:, ::2], self.shape[:, 1::2]).max(1)  # most that a unit step moves any image
        lo, hi = np.percentile(z, [0.05, 99.95], axis=0)
        unit = lambda q: (q[:, :2] - (hi + lo)[:2] / 2) / ((hi - lo)[:2] / 2)
        poly = lambda a: np.stack([a[:, 0] ** p * a[:, 1] ** r for p in range(7) for r in range(7 - p)], 1)
        coef = np.linalg.lstsq(poly(unit(z)), z[:, 2:], rcond=None)[0]
        rest = np.percentile(abs(z[:, 2:] - poly(unit(z)) @ coef), 99.5, axis=0)
        st = step / move
        a, b = np.meshgrid(*[np.arange(lo[k], hi[k] + st[k], st[k]) for k in (0, 1)], indexing="ij")
        q = np.c_[a.ravel(), b.ravel()]
        from scipy.ndimage import binary_closing, binary_dilation
        h = np.histogram2d(z[:, 0], z[:, 1], bins=50, range=[(lo[0], hi[0]), (lo[1], hi[1])])[0] > 0
        h = binary_dilation(binary_closing(h, iterations=2) | h)
        j = np.clip(((q - lo[:2]) / (hi - lo)[:2] * 50).astype(int), 0, 49)
        q = q[h[j[:, 0], j[:, 1]]]
        self.grid = np.concatenate([np.c_[p, poly(unit(p)) @ coef] for p in np.array_split(q, 1 + len(q) // 200000)]).astype("f4")
        side = [np.arange(-np.floor(rest[k] / st[k + 2]), np.floor(rest[k] / st[k + 2]) + 1) * st[k + 2] if rest[k] * move[k + 2] > 0.35 else np.zeros(1) for k in range(4)]
        self.side = np.array(np.meshgrid(*side, indexing="ij")).reshape(4, -1).T
        print(f"{len(self.grid):,} x {len(self.side)} paths")

    def path(self, k, j):
        z = self.grid[k].astype(float)
        z[2:] += self.side[j]
        return self.mean + z @ self.shape

    def scan(self, s, floor, maps=None, shift=(0, 0)):
        return scan(self.grid, self.side, (self.mean + np.tile(shift, len(s.t))) / s.px, self.shape / s.px, s.maps if maps is None else maps, s.meta, s.weight, s.first, s.night, floor)


@nb.njit(parallel=True, fastmath=True, cache=True)
def scan(grid, side, mean, shape, maps, meta, weight, first, night, floor):
    """Best score and its side step for every grid point. Takes the nearest pixel, for speed."""
    best, arg = np.full(len(grid), -9.0, np.float32), np.zeros(len(grid), np.int64)
    last = len(night) - 1
    for i in nb.prange(len(grid)):
        z = np.empty(6)
        for q in range(len(side)):
            z[0], z[1] = grid[i, 0], grid[i, 1]
            for k in range(4):
                z[2 + k] = grid[i, 2 + k] + side[q, k]
            total = wsum = u = w = 0.0
            for t in range(last + 1):
                x, y = mean[2 * t], mean[2 * t + 1]
                for k in range(6):
                    x += shape[k, 2 * t] * z[k]
                    y += shape[k, 2 * t + 1] * z[k]
                bx, by = int(np.floor(x + 0.5)), int(np.floor(y + 0.5))
                for k in range(first[t], first[t + 1]):
                    a, b = bx - meta[k, 0], by - meta[k, 1]
                    if a >= 0 and b >= 0 and a < meta[k, 2] and b < meta[k, 3]:
                        v = maps[meta[k, 4] + b * meta[k, 2] + a]
                        if v != MASKED:
                            u += v * 0.1 * weight[k]
                            w += weight[k] ** 2
                if t == last or night[t + 1] != night[t]:
                    if w > 0:
                        r = np.sqrt(w)
                        total += r * min(max(u / r, -CLIP), CLIP)
                        wsum += w
                    u = w = 0.0
            if wsum > floor * floor and total / np.sqrt(wsum) > best[i]:
                best[i], arg[i] = total / np.sqrt(wsum), q
    return best, arg


def search(work, body, a):
    s, start = Season.load(work, a.season), time.time()
    f = Family(body, s)
    print(f"{len(s.rows)} images, {len(s.t)} exposures, {s.night.max() + 1} nights", flush=True)
    best, arg = f.scan(s, a.floor)
    k = best.argmax()
    path = f.path(k, arg[k])
    table = pd.DataFrame(s.values(path))
    parts = {n: ratio(np.array([(q.snr * q.expected).sum(), (q.expected**2).sum()])) for n, q in (("g", table[table.band == "g"]), ("riz", table[table.band != "g"])) if len(q)}
    print(f"best score {best[k]:.2f};", ", ".join(f"{n} alone {v:.1f}" for n, v in parts.items()), f"; {time.time() - start:.0f} s", flush=True)
    # The same search on shifted skies, with the best real path blanked so that it cannot be found again.
    blank, rng, control = s.masked(path), np.random.default_rng(3), []
    for _ in range(a.controls):
        r, h = rng.uniform(15, 90), rng.uniform(0, 2 * np.pi)
        control.append(float(f.scan(s, a.floor, blank, (r * np.cos(h), r * np.sin(h)))[0].max()))
    print(f"{len(control)} shifted skies: best {max(control):.2f}, {sum(c >= best[k] for c in control)} as high; {time.time() - start:.0f} s", flush=True)
    for fainter in (0, 0.3):
        won = 0
        for z in f.z[rng.choice(len(f.z), a.plants)]:
            true = f.mean + z @ f.shape
            b, g = f.scan(s, a.floor, s.planted(true, fainter, blank))
            won += b.max() > max(control) and np.median(abs(f.path(b.argmax(), g[b.argmax()]) - true)) < 2
        print(f"planted at r {config(work)['mag'] + fainter:.2f}: {won} of {a.plants} found; {time.time() - start:.0f} s", flush=True)
    save(work, f"search_{a.season}", dict(score=float(best[k]), control=control, path=path, bands=parts))


# ---------------------------------------------------------------- blind search of two seasons

class Follower:
    """Takes the good paths of one season into another. A path of the first leaves a small patch of the second open; orbits are drawn over it, closer in each round."""

    def __init__(self, body, seasons, family, n=60000):
        self.body, self.seasons, self.family = body, seasons, family
        self.q = body.sample(n, seed=11)
        self.z = (body.path(self.q, seasons[0]) - family.mean) @ family.shape.T
        self.unit = family.shape
        self.z = self.z[:, :2] * np.hypot(self.unit[:2, ::2], self.unit[:2, 1::2]).max(1)
        self.q = self.q[np.isfinite(self.z).all(1)]
        self.z = self.z[np.isfinite(self.z).all(1)]
        self.weight = np.r_[1 / body.error, np.full(2 * len(seasons[0].t), 1 / 0.5 / np.sqrt(len(seasons[0].t) / 3))]

    def orbit(self, path):
        """The orbit of a path through the first season, its uncertainty, and how paths change with it."""
        z = (path - self.family.mean) @ self.unit[:2].T * np.hypot(self.unit[:2, ::2], self.unit[:2, 1::2]).max(1)
        q = self.q[((self.z - z) ** 2).sum(1).argmin()]
        for k in range(3):
            model = [expand(self.body.arc, q)] + [expand(lambda v: self.body.path(v, s), q) for s in (self.seasons if k == 2 else self.seasons[:1])]
            j = np.c_[model[0][1], model[1][1]] * self.weight
            far = np.r_[self.body.seen - model[0][0], path - model[1][0]] * self.weight
            if not np.isfinite(j).all():
                return None  # at the edge of the grid the nearest orbit can be unbound
            step = np.linalg.lstsq(j.T, far, rcond=None)[0]
            q = q + step
        return q, step, np.linalg.pinv(j @ j.T), model

    def best(self, path, maps, shift=(0, 0), many=(1000, 1000, 3000, 3000), seed=0):
        """Best score of both seasons together among the orbits near a path."""
        rng = np.random.default_rng(seed)
        found, top = self.orbit(path), (-9.0, None, None)
        if found is None:
            return top
        q, step, cov, model = found
        middle = step
        for k, n in enumerate(many):
            d = jitter(np.tile(middle, (n, 1)), cov * 4 * 0.2**k, n, rng)
            d[0] = middle
            u = [s.score(p + d @ j + np.tile(shift, len(s.t)), m) for s, m, (p, j) in zip(self.seasons, maps, model[1:])]
            chi2 = (((model[0][0] + d @ model[0][1] - self.body.seen) / self.body.error) ** 2).sum(1)
            total = np.where((chi2 < self.limit) & (u[1][:, 1] > self.least), ratio(sum(u)), -9)
            i = total.argmax()
            if total[i] > top[0]:
                top, middle = (float(total[i]), q - step + d[i], [float(ratio(v[i])) for v in u]), d[i]
            if k == 1 and top[0] < 5:
                break  # far below what luck reaches
        return top


def rows_apart(path, apart):
    """Paths in order of preference, without those that stay within `apart` arcsec of an earlier one."""
    kept = []
    for k, p in enumerate(path):
        if all(abs(p - path[j]).max() > apart for j in kept):
            kept.append(k)
    return kept


def joint_memo(work, a):
    return work / f"joint_{'blind' if a.blind else 'real'}_{'_'.join(map(str, a.season))}_{a.threshold:g}_m{a.most}_s{a.spacing:g}_f{a.floor:g}.jsonl"


def joint(work, body, a):
    seasons, start = [Season.load(work, y) for y in a.season], time.time()
    f = Family(body, seasons[0], step=a.spacing)
    follow = Follower(body, seasons, f)
    follow.limit = body.chi2(follow.q[:5000]).min() + 25
    follow.least = 0.0
    paths = body.path(follow.q[:4000], seasons[1])
    follow.least = 0.16 * np.median(seasons[1].score(paths)[:, 1])  # at least 40% of the usual signal
    for s in seasons:
        w = np.sqrt(s.score(body.path(follow.q[:4000], s))[:, 1])
        print(f"  {s.year}: {len(s.rows)} images, {len(s.t)} exposures, {s.night.max() + 1} nights, expected score {np.percentile(w, 10):.1f} to {np.percentile(w, 90):.1f}", flush=True)

    def sky(maps, shift=(0, 0), only=None):
        b, g = f.scan(seasons[0], a.floor, maps[0], shift)
        best_first = float(b.max()) if len(b) else -9.0
        k = np.where(b > a.threshold)[0]
        if not len(k):
            return (-9.0, None, None, 0, best_first)
        k = k[np.argsort(-b[k])][:6000]
        p = np.array([f.path(i, g[i]) for i in k]).reshape(len(k), -1)
        k = rows_apart(p, 1.5)[: a.most]
        found = [follow.best(p[i], maps, shift) for i in k]
        return (*max(found, key=lambda x: x[0], default=(-9.0, None, None)), len(k), best_first)

    memo = joint_memo(work, a)
    done = dict(json.loads(x) for x in memo.read_text().splitlines()) if memo.exists() else {}

    def once(name, make):
        """Every finished sky is written down, so that a run that is cut off can go on."""
        if name not in done:
            score, orbit, each, followed, first = make()
            done[name] = float(score), None if orbit is None else list(map(float, orbit)), each, followed, first
            with memo.open("a") as f:
                f.write(json.dumps([name, done[name]]) + "\n")
        score, orbit, *rest = done[name]
        return (score, None if orbit is None else np.array(orbit), *rest)

    won = None
    if not a.blind:
        won = once("real", lambda: sky([s.maps for s in seasons]))
        by_season = ", ".join(f"{s.year} {v:.2f}" for s, v in zip(seasons, won[2] or []))
        print(f"best joint score {won[0]:.2f}" + (f"; {by_season}" if by_season else "") + f"; {won[3]} paths followed; {time.time() - start:.0f} s", flush=True)
        if won[1] is not None:
            true = [body.path(won[1], s)[0] for s in seasons]
            table = pd.DataFrame([x for s, p in zip(seasons, true) for x in s.values(p)])
            for n, q in (("g", table[table.band == "g"]), ("riz", table[table.band != "g"])):
                print(f"  {n} alone {(q.snr * q.expected).sum() / np.sqrt((q.expected**2).sum()):.2f} from {len(q)} images")
            table.round(4).to_csv(work / "joint_images.csv", index=False)
            save(work, "joint", dict(score=won[0], each=won[2], orbit=won[1], seasons=a.season))
            for s, p in zip(seasons, true):  # from here on without the best path, so that it cannot be found again
                s.maps = s.masked(p)
    blank = [s.maps for s in seasons]
    rng, control = np.random.default_rng(3), []
    for n in range(a.controls):
        r, h = rng.uniform(15, 90), rng.uniform(0, 2 * np.pi)
        control.append(once(f"shifted {n}", lambda: sky(blank, (r * np.cos(h), r * np.sin(h)))))
        if n % 10 == 9:
            print(f"  {n + 1} shifted skies: best {max(c[0] for c in control):.2f}, usual {np.median([c[0] for c in control]):.2f}, "
                  f"{np.median([c[3] for c in control]):.0f} paths followed; {time.time() - start:.0f} s", flush=True)
    high = max((c[0] for c in control), default=0)
    if won and won[1] is not None:
        print(f"{sum(c[0] >= won[0] for c in control)} of {len(control)} shifted skies as high, best {high:.2f}", flush=True)
    aside = (0, 100) if a.blind else (0, 0)  # so that the real sky stays unseen
    for brighter in (0, 0.3):
        got = []
        for n, q in enumerate(follow.q[np.random.default_rng(int(10 * brighter)).choice(len(follow.q), a.plants)]):
            true = [body.path(q, s)[0] for s in seasons]
            there = [p + np.tile(aside, len(s.t)) for s, p in zip(seasons, true)]
            x = once(f"planted {brighter} {n}", lambda: sky([s.planted(p, -brighter, m) for s, p, m in zip(seasons, there, blank)], aside))
            near = x[1] is not None and np.median(abs(body.path(x[1], seasons[0])[0] - true[0])) < 2
            got.append((round(x[0], 1), [round(v, 1) for v in x[2] or []], bool(near and x[0] > high), round(float(np.sqrt(sum(s.score(p[None])[0, 1] for s, p in zip(seasons, there)))), 1)))
        if got:
            print(f"planted at r {config(work)['mag'] - brighter:.2f}: {sum(g[2] for g in got)} of {len(got)} found; (score, by season, found, expected): {got}; {time.time() - start:.0f} s", flush=True)
    if won and won[1] is not None:
        save(work, "joint", dict(score=won[0], each=won[2], orbit=won[1], control=[c[0] for c in control], seasons=a.season))


# ---------------------------------------------------------------- fit and test

def expand(model, q):
    """Value and slopes of a function of the six orbit numbers at q. Straight lines are good to a small part of a pixel over the width of a fit."""
    h = np.array([1e-7, 1e-7, 1e-6, 1e-8, 1e-8, 1e-8])
    m = model(np.vstack([q, q + np.diag(h), q - np.diag(h)]))
    return m[0], (m[1:7] - m[7:]) / (2 * h[:, None])


class Posterior:
    """-chi2/2 of the short arc plus S^2/2 of the images, for bound orbits near q0. Calling it gives that and S."""

    def __init__(self, body, seasons, q0):
        self.body, self.seasons, self.q0 = body, seasons, q0
        self.arc = expand(body.arc, q0)
        self.path = [expand(lambda q: body.path(q, s), q0) for s in seasons]

    def __call__(self, q):
        r, v = self.body.state(q)
        bound = (v**2).sum(1) / 2 - GM / np.linalg.norm(r, axis=1) < -GM / 4000
        d = q - self.q0
        z = np.maximum(ratio(sum(s.score(p + d @ j) for s, (p, j) in zip(self.seasons, self.path))), 0)
        chi2 = (((self.arc[0] + d @ self.arc[1] - self.body.seen) / self.body.error) ** 2).sum(1)
        return np.where(bound, -chi2 / 2 + z**2 / 2, -1e12), z


def walk(value, q, steps, seed):
    """Differential evolution sampler. Returns the second half of the walk and the best orbit."""
    rng, n = np.random.default_rng(seed), len(q)
    q = q.copy()
    p = value(q)[0]
    kept, top = [], (p.max(), q[p.argmax()].copy())
    for k in range(steps):
        for half in (0, 1):
            me, you = np.arange(half, n, 2), np.arange(1 - half, n, 2)
            step = 2.38 / np.sqrt(12) * rng.choice([1.0, 0.3, np.sqrt(12) / 2.38], len(me), p=[0.6, 0.3, 0.1])
            new = q[me] + step[:, None] * (q[rng.choice(you, len(me))] - q[rng.choice(you, len(me))]) * (1 + rng.normal(0, 0.01, (len(me), 1)))
            pn = value(new)[0]
            go = np.log(rng.random(len(me))) < pn - p[me]
            q[me[go]], p[me[go]] = new[go], pn[go]
        if p.max() > top[0]:
            top = p.max(), q[p.argmax()].copy()
        if k >= steps // 2 and k % 20 == 0:
            kept.append(q.copy())
    return np.concatenate(kept), q, top[1]


def join(body, season, path):
    """The orbit nearest to a path found by `search`, by least squares on the short arc and the path."""
    all_ = body.sample(60000, seed=11)
    some = np.arange(0, len(season.t), 12)
    far = np.zeros(len(all_))
    for t in some:
        p = tangent(*body.sky(all_, season.t[t], season.observer[t]), season.centre)
        far = np.maximum(far, abs(p - path.reshape(-1, 2)[t][:, None]).max(0))
    q = all_[far.argmin()]
    w = np.r_[1 / body.error, np.full(len(path), 1 / 0.35 / np.sqrt(len(path) / 30))]
    model = lambda q: np.c_[body.arc(q), body.path(q, season)]
    for _ in range(6):
        m, j = expand(model, q)
        j = (j * w).T
        q = q + np.linalg.lstsq(j, (np.r_[body.seen, path] - m) * w, rcond=None)[0]
    return q, np.linalg.pinv(j.T @ j)


def fit(work, body, a):
    seasons = [Season.load(work, y) for y in a.season]
    rng = np.random.default_rng(1)
    if (work / "orbit.pkl").exists() and not a.restart:
        old = load(work, "orbit")
        q = doubled(old["cloud"], 4000)
        # The old spread is wide enough for the straight lines to fail, so this first choice is made without them.
        p = ratio(sum(x.score(body.path(q, x)) for x in seasons)).clip(0) ** 2 / 2 - body.chi2(q) / 2
        q, cov = q[p.argmax()], np.cov(old["cloud"].T) * 0.3**2
    else:
        s = next((x for x in seasons if (work / f"search_{x.year}.pkl").exists()), seasons[0])
        q, cov = join(body, s, body.path(load(work, "joint")["orbit"], s)[0] if (work / "joint.pkl").exists() else load(work, f"search_{s.year}")["path"])
    q0, q = q, jitter(q, cov, 200, rng)
    for n in range(3):  # the straight lines start again from the best orbit each time
        cloud, q, q0 = walk(Posterior(body, seasons, q0), q, a.steps, n)
    k = [x.score(body.path(q0, x))[0] for x in seasons]
    print(f"score {ratio(sum(k)):.2f}, chi2 of the short arc {body.chi2(q0[None])[0]:.1f} for {2 * len(body.dt) - 6} degrees of freedom")
    for x, y in zip(seasons, k):
        print(f"  {x.year}: {ratio(y):.2f}, expected {np.sqrt(y[1]):.1f}")
    e, spread = elements(*body.state(q0)), elements(*body.state(cloud)).std()
    print(pd.DataFrame(dict(value=e.iloc[0], formal_error=spread)).T.to_string(float_format=lambda v: f"{v:.5f}"))
    save(work, "orbit", dict(best=q0, cloud=cloud, seasons=a.season))
    r, v = body.state(q0)
    far = np.linalg.norm(r[0] - body.where.mean(0))
    (work / "orbit.json").write_text(json.dumps(dict(epoch_mjd_tdb=body.t0 - far / LIGHT + 69.18 / 86400, position_au=r[0].tolist(), velocity_au_day=v[0].tolist(),
                                                     **e.iloc[0].round(6).to_dict(), seasons=a.season), indent=1))
    pd.DataFrame([x for s in seasons for x in s.values(body.path(q0, s)[0])]).round(4).to_csv(work / "orbit_images.csv", index=False)


def jitter(q, cov, n, rng):
    """Small Gaussian steps from the orbit(s) q. Some directions are a million times better known than others, so draw along the axes of cov."""
    unit = np.sqrt(np.diag(cov))
    val, vec = np.linalg.eigh(cov / unit / unit[:, None])
    return q + (rng.normal(size=(n, 6)) * np.sqrt(np.maximum(val, 0))) @ vec.T * unit


def doubled(cloud, n):
    """Orbits from a fit with its errors doubled, smoothed a little because the fit keeps fewer orbits than a test needs."""
    rng = np.random.default_rng(4)
    q = cloud[rng.integers(0, len(cloud), n)]
    return jitter(cloud.mean(0) + 2 * (q - cloud.mean(0)), np.cov(cloud.T) * 0.4**2, n, rng)


def test(work, body, a):
    orbit, start = load(work, "orbit"), time.time()
    if set(a.season) & set(orbit["seasons"]):
        sys.exit(f"The orbit was fitted to {orbit['seasons']}; test it on other seasons.")
    seasons, q = [Season.load(work, y) for y in a.season], doubled(orbit["cloud"], a.orbits)
    paths = [body.path(q, s) for s in seasons]
    for s, p in zip(seasons, paths):
        print(f"  {s.year}: {len(s.rows)} images, orbits spread over {p.std(0).max():.1f} arcsec (1 sigma, doubled)")

    def best(shift=(0, 0), maps=None, floor=None):
        k = sum(s.score(p + np.tile(shift, len(s.t)), maps[j] if maps else None) for j, (s, p) in enumerate(zip(seasons, paths)))
        floor = floor if floor is not None else least
        return np.where(k[:, 1] > floor, ratio(k), -9), k

    k = best(floor=0)[1]
    least = 0.16 * np.median(k[:, 1])  # at least 40% of the usual signal
    score = best()[0]
    won, top = q[score.argmax()], score.max()
    rng, control = np.random.default_rng(6), []
    for _ in range(a.controls):
        r, h = rng.uniform(*a.shift), rng.uniform(0, 2 * np.pi)
        control.append(best((r * np.cos(h), r * np.sin(h)))[0].max())
    high = sum(c >= top for c in control)
    print(f"score {top:.2f}; {high} of {len(control)} shifted skies as high, best {max(control):.2f}; expected score {np.sqrt(np.median(k[:, 1])):.1f}")
    limit = np.sort(control)[-1 - a.allow]
    print("PASS" if high <= a.allow else "NOT CONFIRMED", f"(rule: at most {a.allow})", flush=True)
    for fainter in (0, 0.3):
        n = 0
        for p in rng.choice(len(q), a.plants):
            shift = np.array([rng.uniform(200, 300) * rng.choice([-1, 1]), rng.uniform(-60, 60)])
            maps = [s.planted(w[p] + np.tile(shift, len(s.t)), fainter) for s, w in zip(seasons, paths)]
            n += best(shift, maps)[0].max() > limit
        print(f"planted at r {config(work)['mag'] + fainter:.2f}: {n} of {a.plants} pass; {time.time() - start:.0f} s", flush=True)
    name = "_".join(map(str, a.season))
    save(work, f"test_{name}", dict(score=float(top), control=control, orbit=won))
    pd.DataFrame([x for s in seasons for x in s.values(body.path(won, s)[0])]).round(4).to_csv(work / f"test_{name}_images.csv", index=False)


# ---------------------------------------------------------------- files

def pixel(work):
    """Arcsec per map pixel. 0.4 needs less than half the memory of 0.25 and loses about 1% of the signal."""
    return config(work).get("pixel", 0.25)


def config(work):
    return json.loads((work / "config.json").read_text())


def save(work, name, what):
    (work / f"{name}.pkl").write_bytes(pickle.dumps(what))


def load(work, name):
    return pickle.loads((work / f"{name}.pkl").read_bytes())


def web(url, data=None, tries=4):
    for n in range(tries):
        try:
            with urllib.request.urlopen(url, data, timeout=120) as r:
                return r.read()
        except OSError:
            if n == tries - 1:
                raise
            time.sleep(3 * 2**n)


def start(work, a):
    t = pd.read_csv(a.positions)
    t = t[t.object == a.object] if a.object else t
    if len(t) < 4:
        sys.exit(f"{len(t)} positions of {a.object}")
    for d in ("img", "map"):
        (work / d).mkdir(parents=True, exist_ok=True)
    t.to_csv(work / "positions.csv", index=False)
    (work / "config.json").write_text(json.dumps(dict(object=a.object or t.object.iloc[0], mag=a.mag, pixel=a.pixel, still=a.still)))
    body = Body(t)
    q = body.sample(20000)
    print(f"{len(t)} positions over {np.ptp(body.dt):.1f} days; best chi2 {body.chi2(q).min():.1f} for {2 * len(t) - 6} degrees of freedom")
    print(elements(*body.state(q)).describe(percentiles=[0.025, 0.5, 0.975]).loc[["2.5%", "50%", "97.5%"], ["a", "e", "q", "i", "r"]].round(2).to_string())
    for y in range(2026, 2013, -2):
        ra, dec = body.sky(q, m := Time(f"{y}-10-01").mjd, blanco(np.array([m]))[0])
        wide = [np.ptp(np.percentile(v, [2.5, 97.5])) * 60 for v in (ra * np.cos(np.radians(dec.mean())), dec)]
        print(f"  October {y}: 95% of the orbits lie within {wide[0]:.1f} x {wide[1]:.1f} arcmin")


def paths(work, body, a):
    """Sampled orbits every five days, the input of decam_relay.py."""
    q = doubled(load(work, "orbit")["cloud"], 120) if a.frozen else body.sample(120)
    grid = np.arange(Time(a.first).mjd, Time(a.last).mjd, 5.0)
    ra, dec = zip(*[body.sky(q, t, o) for t, o in zip(grid, get_body_barycentric("earth", Time(grid, format="mjd")).xyz.to_value("au").T)])
    out = dict(mjd=grid.tolist(), paths={config(work)["object"]: dict(ra=np.round(ra, 4).tolist(), dec=np.round(dec, 4).tolist())})
    (work / "paths.json.gz").write_bytes(gzip.compress(json.dumps(out).encode()))
    print(f"{work / 'paths.json.gz'}: {len(q)} orbits, {len(grid)} dates")


def fetch(work, a):
    import xml.etree.ElementTree as xml
    name, todo, token = a.bucket.removeprefix("gs://").strip("/"), [], ""
    while token is not None:
        x = xml.fromstring(web(f"https://storage.googleapis.com/{name}?list-type=2&continuation-token={urllib.parse.quote(token)}" if token else f"https://storage.googleapis.com/{name}?list-type=2"))
        ns = x.tag[: x.tag.index("}") + 1]
        todo += [(k.findtext(ns + "Key"), int(k.findtext(ns + "Size"))) for k in x.iter(ns + "Contents")]
        token = x.findtext(ns + "NextContinuationToken")

    def one(k):
        to = work / ("img" if k[0].endswith(".fits") else "") / k[0].rsplit("/", 1)[-1]
        if not to.exists() or to.stat().st_size != k[1]:
            to.write_bytes(web(f"https://storage.googleapis.com/{name}/{k[0]}"))

    with ThreadPoolExecutor(8) as ex:
        list(ex.map(one, [k for k in todo if k[0].endswith(".csv")]))
        t = images(work)  # the bucket can hold other bodies too
        todo = [k for k in todo if k[0].rsplit("/", 1)[-1] in set(t.file)]
        list(ex.map(one, todo))
    print(f"{len(todo)} of {len(t)} images, {sum(k[1] for k in todo) / 1e9:.2f} GB")
    print(t.groupby(["season", "band"]).size().unstack(fill_value=0).to_string())


def boxes(t):
    """Quarter degrees that the images touch."""
    return sorted({(x / 4, y / 4) for r in t.itertuples() for x in range(int(r.ra_min // 0.25), int(r.ra_max // 0.25) + 1)
                   for y in range(int(r.dec_min // 0.25), int(r.dec_max // 0.25) + 1)})


def stars(work, a):
    """Gaia for the calibration and DES DR2, from MAST's public copy, for the mask."""
    import astropy.units as u
    import fsspec
    import pyarrow.parquet as pq
    from astropy_healpix import HEALPix
    box = boxes(images(work))

    def gaia(b):
        ra, dec = b
        ask = f"""select top 50000 ra,dec,pmra,pmdec,phot_g_mean_mag from gaia.dr3lite where phot_g_mean_mag<20.7 and
                  1=contains(point('ICRS',ra,dec),polygon('ICRS',{ra},{dec},{ra + 1},{dec},{ra + 1},{dec + 1},{ra},{dec + 1}))"""
        d = web(GAIA, urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=50000, QUERY=ask)).encode())
        d = pd.read_csv(io.BytesIO(d)).rename(columns=dict(phot_g_mean_mag="g")).dropna()
        if len(d) >= 50000:
            raise RuntimeError(f"Gaia cut off the list at {b}")
        return d

    degrees = sorted({(int(x // 1), int(y // 1)) for x, y in box})
    with ThreadPoolExecutor(4) as ex:
        g = pd.concat(ex.map(gaia, degrees))
    g.to_parquet(work / "gaia.parquet")
    print(f"Gaia: {len(g)} stars", flush=True)
    https = fsspec.filesystem("https")
    with https.open(DES + "partition_info.csv") as f:
        have = {(int(o), int(p)) for o, p in pd.read_csv(f)[["Norder", "Npix"]].values}
    need = set()
    for b in box:
        x, y = np.meshgrid(np.linspace(b[0], b[0] + 0.25, 15), np.linspace(b[1], b[1] + 0.25, 15))
        for o in {o for o, _ in have}:
            need |= {(o, int(p)) for p in np.unique(HEALPix(2**o, "nested").lonlat_to_healpix(x.ravel() * u.deg, y.ravel() * u.deg))} & have
    names = dict(RA="ra", DEC="dec", MAG_AUTO_R="r", MAG_AUTO_I="i")

    def des(p):
        with https.open(f"{DES}dataset/Norder={p[0]}/Dir={p[1] // 10000 * 10000}/Npix={p[1]}.parquet", block_size=2**20, cache_type="readahead") as f:
            f = pq.ParquetFile(f, pre_buffer=True)
            column = {f.metadata.schema.column(j).path: j for j in range(f.metadata.num_columns)}
            keep = []
            for k in range(f.metadata.num_row_groups):
                x, y = (f.metadata.row_group(k).column(column[n]).statistics for n in ("RA", "DEC"))
                if any(x.max >= b[0] and x.min < b[0] + 0.25 and y.max >= b[1] and y.min < b[1] + 0.25 for b in box):
                    keep.append(k)
            d = f.read_row_groups(keep, columns=list(names)).to_pandas().rename(columns=names)
        return d[[t in wanted for t in zip(d.ra // 0.25 / 4, d.dec // 0.25 / 4)]]

    wanted = set(box)
    with ThreadPoolExecutor(4) as ex:
        d = pd.concat(ex.map(des, sorted(need)))
    d = d.assign(r=d.r.where(d.r < 90), i=d.i.where(d.i < 90))
    d.to_parquet(work / "des.parquet")
    empty = len(wanted - set(zip(d.ra // 0.25 / 4, d.dec // 0.25 / 4)))
    print(f"DES DR2: {len(d)} sources" + (f"; {empty} of {len(box)} quarter degrees are outside DES, so nothing is masked there" if empty else ""))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("work", type=Path)
    sub = p.add_subparsers(dest="step", required=True)
    s = sub.add_parser("start")
    s.add_argument("positions")
    s.add_argument("--object")
    s.add_argument("--mag", type=float, required=True, help="expected r magnitude; F106 + 0.4 for distant bodies")
    s.add_argument("--pixel", type=float, default=0.25, help="arcsec per map pixel; 0.4 for more than about 500 images a season")
    s.add_argument("--still", action="store_true", help="also mask what shows on other nights at the same place; needs many nights a season")
    s = sub.add_parser("paths")
    s.add_argument("--from", dest="first", default="2024-06-01")
    s.add_argument("--to", dest="last", default="2026-12-31")
    s.add_argument("--frozen", action="store_true", help="use the fitted orbit instead of the short arc")
    sub.add_parser("fetch").add_argument("bucket")
    sub.add_parser("stars")
    sub.add_parser("calibrate")
    s = sub.add_parser("search")
    s.add_argument("season", type=int)
    s.add_argument("--controls", type=int, default=40)
    s.add_argument("--plants", type=int, default=10)
    s.add_argument("--floor", type=float, default=4, help="skip paths whose images could not give this score")
    s = sub.add_parser("joint")
    s.add_argument("season", type=int, nargs=2, help="the one closest to Roman's first")
    s.add_argument("--threshold", type=float, default=4.5, help="score in the first season from which a path is followed")
    s.add_argument("--most", type=int, default=400, help="paths to follow in each sky")
    s.add_argument("--spacing", type=float, default=0.8, help="arcsec between paths of the first season")
    s.add_argument("--controls", type=int, default=100)
    s.add_argument("--plants", type=int, default=20)
    s.add_argument("--floor", type=float, default=4)
    s.add_argument("--blind", action="store_true", help="leave out the real sky: only shifted skies and artificial bodies, to settle the settings")
    s = sub.add_parser("fit")
    s.add_argument("season", type=int, nargs="+")
    s.add_argument("--steps", type=int, default=1000)
    s.add_argument("--restart", action="store_true", help="start from the search, not from the last fit")
    s = sub.add_parser("test")
    s.add_argument("season", type=int, nargs="+")
    s.add_argument("--controls", type=int, default=1000)
    s.add_argument("--plants", type=int, default=40)
    s.add_argument("--orbits", type=int, default=20000, help="drawn from the frozen fit")
    s.add_argument("--allow", type=int, default=1, help="shifted skies that may do as well")
    s.add_argument("--shift", type=float, nargs=2, default=(60, 180), help="arcsec; more than the spread of the orbits")
    a = p.parse_args()
    if a.step == "start":
        return start(a.work, a)
    body = Body(pd.read_csv(a.work / "positions.csv"))
    if a.step == "fetch":
        fetch(a.work, a)
    elif a.step == "joint":
        joint(a.work, body, a)
    elif a.step == "stars":
        stars(a.work, a)
    elif a.step == "calibrate":
        jobs = [(a.work, r) for r in images(a.work).to_dict("records") if (a.work / "img" / r["file"]).exists() and not (a.work / "map" / r["map"]).exists()]
        with ProcessPoolExecutor(min(4, os.cpu_count())) as ex:
            bad = [x for x in ex.map(calibrate, jobs, chunksize=4) if x[1] != "ok"]
        print(f"{len(jobs) - len(bad)} of {len(jobs)} images calibrated")
        for x in bad:
            print(*x)
    else:
        dict(paths=paths, search=search, fit=fit, test=test)[a.step](a.work, body, a)


if __name__ == "__main__":
    main()
