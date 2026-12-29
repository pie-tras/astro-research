"""Check diffphot against astropy, photutils, asdf, gwcs and numpy on real images. Exits non-zero on a mismatch.

    python diffphot_validate.py --roman ROMAN_DIR --ztf ZTF_DIR

ROMAN_DIR holds level 2 files of one field (fetch-roman). ZTF_DIR holds science images and their reference (fetch-ztf).
"""
import argparse
import glob
import sys
import warnings

import asdf
import numpy as np
from astropy import units as u
from astropy.convolution import convolve
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.stats import SigmaClip, sigma_clip
from astropy.time import Time
from astropy.wcs import WCS
from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture, aperture_photometry
from photutils.background import Background2D, MedianBackground

import diffphot

warnings.filterwarnings("ignore")
BAD = 0x1 | 0x2 | 0x20 | 0x400 | 0x800 | 0x8000 | 0x100000 | 0x40000000
failures = 0


def check(name, got, want, tol, relative=False):
    global failures
    got, want = np.asarray(got, float), np.asarray(want, float)
    same_nan = np.array_equal(np.isnan(got), np.isnan(want))
    d = np.abs(got - want) / (np.abs(want) if relative else 1)
    worst = np.nanmax(d) if d.size else np.nan
    ok = same_nan and worst <= tol
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:58s} largest difference {worst:.1e} (limit {tol:.0e}){'' if same_nan else '  NaNs differ'}")


def load(path):
    """Science and error planes with the asdf library, bad pixels as NaN."""
    with asdf.open(path) as f:
        r = f["roman"]
        d, q, e = (np.array(r[k]) for k in ("data", "dq", "err"))
        return np.where((q & BAD) | ~(e > 0) | ~np.isfinite(e), np.nan, d).astype("f4"), e.astype("f4"), r["meta"]["wcs"]


def stars(d, n, rng, margin=30):
    y, x = np.nonzero((d > np.nanpercentile(d, 99)) & np.isfinite(d))
    k = (x > margin) & (y > margin) & (x < d.shape[1] - margin) & (y < d.shape[0] - margin)
    i = rng.choice(np.flatnonzero(k), n)
    return x[i] + rng.uniform(-0.5, 0.5, n), y[i] + rng.uniform(-0.5, 0.5, n)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--roman", required=True)
    p.add_argument("--ztf", required=True)
    a = p.parse_args()
    rng = np.random.default_rng(5)
    roman = sorted(glob.glob(a.roman + "/*_cal.asdf"))
    sci = sorted(glob.glob(a.ztf + "/*_sciimg.fits"))
    ref = glob.glob(a.ztf + "/*_refimg.fits")[0]

    print("reading")
    d, e, wcs = load(roman[0])
    gd, ge = diffphot.read_roman(roman[0], 4)
    check("Roman image against asdf", gd, d, 0)
    check("Roman error against asdf", ge, e, 0)
    x, y = rng.uniform(0, 4087, 5000), rng.uniform(0, 4087, 5000)
    r, dec = diffphot.pixel_to_sky(roman[0], False, x, y)
    want = SkyCoord(*wcs(x, y), unit="deg")
    check("Roman WCS against gwcs, arcsec", SkyCoord(r, dec, unit="deg").separation(want).arcsec, np.zeros(5000), 1e-6)
    x, y = rng.uniform(0, 3071, 5000), rng.uniform(0, 3079, 5000)
    r, dec = diffphot.pixel_to_sky(sci[0], True, x, y)
    want = SkyCoord(*WCS(fits.getheader(sci[0])).all_pix2world(x, y, 0), unit="deg")
    check("ZTF distorted WCS against astropy.wcs, arcsec", SkyCoord(r, dec, unit="deg").separation(want).arcsec, np.zeros(5000), 1e-6)

    print("photometry, 2000 positions on a Roman image")
    xs, ys = stars(d, 2000, rng)
    mask = np.isnan(d)
    f, fe, bg, flag = diffphot.photometry(d, e, xs, ys, 2.5, 5.0, 9.0, 4)
    clean = np.where(mask, 0, d).astype(float)
    ap = CircularAperture(np.transpose([xs, ys]), 2.5)
    ring = ApertureStats(clean, CircularAnnulus(np.transpose([xs, ys]), 5, 9), mask=mask, sigma_clip=SigmaClip(3, maxiters=5), sum_method="center")
    t = aperture_photometry(clean, ap, error=np.where(mask, 0, e).astype(float), mask=mask, method="exact")
    area = ap.area_overlap(clean, mask=mask, method="exact")
    check("annulus median against photutils", bg, ring.median, 1e-6)
    want = np.asarray(t["aperture_sum"]) - area * ring.median
    check("flux against photutils, exact overlap", f, want, 1e-6 * np.nanmax(np.abs(want)))
    # photutils does not report how many ring pixels its clipping kept, so clip them again.
    n = [sigma_clip(v.compressed(), 3, maxiters=5).count() for v in ApertureStats(clean, ring.aperture, mask=mask, sum_method="center").data_sumcutout]
    want = np.sqrt(np.asarray(t["aperture_sum_err"]) ** 2 + (area * ring.std) ** 2 / n * np.pi / 2)
    check("flux error against photutils, relative", fe, want, 1e-6, True)
    check("masked flag", flag & 1, ap.area_overlap(mask.astype(float) * 0 + 1, mask=mask, method="exact") < ap.area - 1e-9, 0)

    print("source finding, 600 x 600 pixels")
    c = np.s_[1000:1600, 1000:1600]
    dc, ec = d[c].copy(), e[c].copy()
    w = np.where(np.isnan(dc), 0, 1 / ec.astype(float) ** 2)
    s = 1.5 / 2.3548200450309493
    h = int(np.ceil(3 * s))
    g = np.exp(-(np.arange(-h, h + 1) ** 2) / (2 * s * s))
    k = np.outer(g, g)
    conv = lambda v, k: convolve(v, k, boundary="fill", normalize_kernel=False, nan_treatment="fill")
    # Where every pixel in reach is masked, diffphot gives 0 and the formula 0 / 0.
    want = np.nan_to_num(conv(np.nan_to_num(dc) * w, k) / np.sqrt(conv(w, k * k)))
    check("matched filter against astropy.convolution, relative", diffphot.snr_map(dc, ec, 1.5, 4), want, 1e-5 * np.abs(want).max())
    full = d[:4064, :4064].copy()
    b = Background2D(np.nan_to_num(full).astype(float), 32, mask=np.isnan(full), filter_size=1, exclude_percentile=100, sigma_clip=SigmaClip(3, maxiters=10), bkg_estimator=MedianBackground())
    check("background mesh against photutils Background2D", diffphot.background_mesh(full, 32, 4), b.background_mesh, 1e-6)

    print("reference from the dither phase, 60 x 60 pixels x 60 simulated frames")
    n = 60
    fx, fy = rng.uniform(-0.5, 0.5, (2, n))
    basis = np.array([fx**i * fy**j for i in range(4) for j in range(4 - i)]).T
    stack = (rng.normal(100, 30, (60, 60, 1)) + (rng.normal(0, 8, (60, 60, 10)) @ basis.T) + rng.normal(0, 1, (60, 60, n))).astype("f4")
    stack[rng.random(stack.shape) < 0.02] = np.nan
    stack[rng.random(stack.shape) < 0.01] += 300
    gr, res = diffphot.phase_model(np.moveaxis(stack, 2, 0).copy(), np.ones((60, 60), "f4"), fx, fy, 3, 4)
    wr, wres = np.empty((60, 60)), np.empty(stack.shape)
    for i in np.ndindex(60, 60):
        v = stack[i].astype(float)
        good = np.isfinite(v)
        for _ in range(4):
            q = np.linalg.lstsq(basis[good], v[good], rcond=None)[0]
            z = v - basis @ q
            new = np.abs(z) <= 4.5 * max(1.4826 * np.sort(np.abs(z[good]))[good.sum() // 2], 1)
            if np.array_equal(new, good) or _ == 3:
                break
            good = new
        wr[i], wres[i] = q[0], z
    check("reference against numpy.linalg.lstsq with clipping", gr, wr, 2e-4)
    check("residuals against numpy.linalg.lstsq with clipping", res.reshape(60, 60, n), wres, 2e-4)

    print("kernel matching, ZTF")
    im = diffphot.regrid(sci[0], ref, 4)
    rf, h = fits.getdata(ref).astype("f4"), fits.getheader(ref)
    # Lanczos-3 written out, at exact positions.
    px, py = rng.integers(100, 3000, (2, 3000))
    sd = fits.getdata(sci[0]).astype(float)
    sx, sy = WCS(fits.getheader(sci[0])).all_world2pix(*WCS(h).all_pix2world(px, py, 0), 0)
    ok = (sx > 5) & (sy > 5) & (sx < 3065) & (sy < 3070)
    px, py, sx, sy = (v[ok] for v in (px, py, sx, sy))
    ix, iy = np.floor(sx).astype(int), np.floor(sy).astype(int)
    lz = lambda t: np.sinc(t) * np.sinc(t / 3) * (np.abs(t) < 3)
    o = np.arange(-2, 4)
    wx, wy = lz(sx[:, None] - ix[:, None] - o), lz(sy[:, None] - iy[:, None] - o)
    wx, wy = wx / wx.sum(1, keepdims=True), wy / wy.sum(1, keepdims=True)
    want = np.einsum("nji,nj,ni->n", sd[iy[:, None, None] + o[:, None], ix[:, None, None] + o], wy, wx)
    noise = np.sqrt((10 / 6.2) ** 2 + want / 6.2)
    check("resampling against Lanczos-3 in numpy, in units of noise", im[py, px] / noise, want / noise, 0.05)

    c = np.s_[1200:1800, 1200:1800]
    im, rf = im[c].copy(), np.where(rf[c] < 0.9 * h["SATURATE"], rf[c], np.nan).astype("f4")
    im[im > 40000] = np.nan
    sig = np.sqrt((10 / 6.2) ** 2 + np.nan_to_num(im, nan=1).clip(0) / 6.2).astype("f4")
    H, S = 3, 8
    cand = np.argsort(np.nan_to_num(rf[20:-20, 20:-20]).ravel())[::-1]
    at = []
    for q in cand[:40000]:
        yy, xx = np.unravel_index(q, (560, 560))
        yy, xx = yy + 20, xx + 20
        box = np.s_[yy - 11 : yy + 12, xx - 11 : xx + 12]
        if all((yy - b) ** 2 + (xx - a) ** 2 > 400 for a, b in at) and np.isfinite(rf[box]).all() and np.isfinite(im[box]).all():
            at.append((xx, yy))
        if len(at) == 40:
            break
    diff, ker, back, used = diffphot.match_and_subtract(im, sig, rf, [q[0] for q in at], [q[1] for q in at], H, S, 0, 4)
    # Same stamps again, dense least squares. With every stamp kept the answers must agree.
    A, B = [], []
    for xx, yy in at:
        box = np.s_[yy - S : yy + S + 1, xx - S : xx + S + 1]
        w = 1 / sig[box].astype(float).ravel()
        col = [rf[yy - S - v : yy + S + 1 - v, xx - S - u_ : xx + S + 1 - u_].astype(float).ravel() * w for v in range(-H, H + 1) for u_ in range(-H, H + 1)]
        A.append(np.array(col + [w]).T)
        B.append(im[box].astype(float).ravel() * w)
    keep = np.ones(len(A), bool)
    while True:
        q = np.linalg.lstsq(np.vstack([m for m, k in zip(A, keep) if k]), np.concatenate([m for m, k in zip(B, keep) if k]), rcond=None)[0]
        chi = np.array([((m @ q - v) ** 2).mean() for m, v in zip(A, B)])
        med = np.sort(chi[keep])[keep.sum() // 2]
        mad = 1.4826 * np.sort(np.abs(chi[keep] - med))[keep.sum() // 2]
        new = keep & (chi <= med + 5 * max(mad, 0.1 * med))
        if (new == keep).all() or keep.sum() < len(at) // 2:
            break
        keep = new
    print(f"     {used[0]} of {used[1]} stamps used, numpy {keep.sum()}")
    check("kernel against numpy.linalg.lstsq", ker, q[:-1], 1e-4)
    k2 = q[:-1].reshape(2 * H + 1, 2 * H + 1)
    model = convolve(rf.astype(float), k2, boundary=None, normalize_kernel=False, nan_treatment="fill", preserve_nan=True) + q[-1]
    want = (im - model) / k2.sum()
    near = convolve(np.isnan(rf).astype(float), np.ones((2 * H + 1, 2 * H + 1)), normalize_kernel=False) > 0.5
    k = np.s_[H:-H, H:-H]
    got, want = np.where(near, 0, diff)[k], np.where(near, 0, want)[k]
    check("difference image against astropy.convolution", got, want, 0.05)

    print("times")
    t = rng.uniform(58300, 61500, 200)
    ra, dec = rng.uniform(0, 360, 200), rng.uniform(-80, 80, 200)
    tt = Time(t, format="mjd", scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
    c = SkyCoord(ra, dec, unit="deg")
    want = (tt.tdb + tt.light_travel_time(c, "barycentric")).tdb.mjd - 55197
    got = np.array([diffphot.barycentric(*v) for v in zip(t, ra, dec)])
    check("barycentric time of ground images against astropy, s", (got - want) * 86400, np.zeros(200), 1.0)
    sys.exit(failures > 0)


main()
