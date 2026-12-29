"""Time diffphot against the astropy-ecosystem calls that do the same work, on the same arrays.

    python diffphot_bench.py --roman ROMAN_DIR --ztf ZTF_DIR
"""
import argparse
import glob
import time
import warnings

import asdf
import numpy as np
from astropy.convolution import convolve, convolve_fft
from astropy.io import fits
from astropy.stats import SigmaClip
from photutils.aperture import ApertureStats, CircularAnnulus, CircularAperture, aperture_photometry
from photutils.background import Background2D, MedianBackground
from scipy.ndimage import correlate1d

import diffphot

warnings.filterwarnings("ignore")
BAD = 0x1 | 0x2 | 0x20 | 0x400 | 0x800 | 0x8000 | 0x100000 | 0x40000000


def best(f, repeat):
    t = []
    for _ in range(repeat):
        s = time.perf_counter()
        f()
        t.append(time.perf_counter() - s)
    return min(t)


def row(task, call, theirs, ours, repeat=5, slow=1):
    a, one, many = best(theirs, slow), best(lambda: ours(1), repeat), best(lambda: ours(4), repeat)
    s = lambda t: f"{t * 1e3:.1f} ms" if t < 1 else f"{t:.2f} s"
    x = lambda t: f"{a / t:.1f}x" if a / t < 10 else f"{a / t:.0f}x"
    print(f"| {task} | {call} | {s(a)} | {s(one)} ({x(one)}) | {s(many)} ({x(many)}) |", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--roman", required=True)
    p.add_argument("--ztf", required=True)
    a = p.parse_args()
    rng = np.random.default_rng(5)
    path = sorted(glob.glob(a.roman + "/*_cal.asdf"))[0]
    print("| Task | Compared with | time | diffphot, 1 core | diffphot, 4 cores |\n| --- | --- | --- | --- | --- |")

    def read():
        with asdf.open(path) as f:
            d, q, e = (np.array(f["roman"][k]) for k in ("data", "dq", "err"))
            return np.where((q & BAD) | ~(e > 0) | ~np.isfinite(e), np.nan, d).astype("f4"), e.astype("f4")

    d, e = read()
    row("read a Roman image, mask bad pixels", "asdf, numpy", read, lambda n: diffphot.read_roman(path, n), slow=3)

    n = 20000
    xs, ys = rng.uniform(20, 4067, (2, n))
    mask = np.isnan(d)
    clean, err = np.where(mask, 0, d).astype(float), np.where(mask, 0, e).astype(float)
    pos = np.transpose([xs, ys])

    def phot():
        ap = CircularAperture(pos, 2.5)
        ring = ApertureStats(clean, CircularAnnulus(pos, 5, 9), mask=mask, sigma_clip=SigmaClip(3, maxiters=5), sum_method="center")
        t = aperture_photometry(clean, ap, error=err, mask=mask, method="exact")
        return t["aperture_sum"] - ring.median * ap.area_overlap(clean, mask=mask, method="exact"), ring.std

    row("aperture + clipped annulus, 20k stars", "photutils", phot, lambda k: diffphot.photometry(d, e, xs, ys, 2.5, 5.0, 9.0, k))

    full = d[:4064, :4064].copy()
    fm = np.isnan(full)
    fc = np.nan_to_num(full).astype(float)
    row(
        "background mesh, 32 px boxes", "photutils Background2D",
        lambda: Background2D(fc, 32, mask=fm, filter_size=1, exclude_percentile=100, sigma_clip=SigmaClip(3, maxiters=10), bkg_estimator=MedianBackground()).background_mesh,
        lambda k: diffphot.background_mesh(full, 32, k),
    )

    s = 1.5 / 2.3548200450309493
    h = int(np.ceil(3 * s))
    g = np.exp(-(np.arange(-h, h + 1) ** 2) / (2 * s * s))
    w = np.where(mask, 0, 1 / e.astype(float) ** 2)
    k2 = np.outer(g, g)
    conv = lambda v, k: convolve(v, k, boundary="fill", normalize_kernel=False)
    row("matched filter, 4088 x 4088", "astropy.convolution.convolve", lambda: conv(clean * w, k2) / np.sqrt(conv(w, k2 * k2)), lambda k: diffphot.snr_map(d, e, 1.5, k))
    sep = lambda v, g: correlate1d(correlate1d(v, g, 0, mode="constant"), g, 1, mode="constant")
    wf, cf, gf = w.astype("f4"), (clean * w).astype("f4"), g.astype("f4")
    row("matched filter, 4088 x 4088", "scipy, separable, float32", lambda: sep(cf, gf) / np.sqrt(sep(wf, gf * gf)), lambda k: diffphot.snr_map(d, e, 1.5, k), slow=3)

    n = 130
    fx, fy = rng.uniform(-0.5, 0.5, (2, n))
    basis = np.array([fx**i * fy**j for i in range(5) for j in range(5 - i)]).T
    side = 200
    stack = (rng.normal(50, 10, (side * side, 1)) + rng.normal(0, 5, (side * side, 15)) @ basis.T + rng.normal(0, 1, (side * side, n))).astype("f4")
    stack[rng.random(stack.shape) < 0.012] = np.nan

    def batched():
        """The fit for all pixels at once: normal equations and clipping with numpy arrays."""
        y = stack.astype(float)
        good = np.isfinite(y)
        z = np.nan_to_num(y)
        for _ in range(3):
            gram = np.einsum("pi,ia,ib->pab", good.astype(float), basis, basis, optimize=True)
            c = np.linalg.solve(gram, ((z * good) @ basis)[..., None])[..., 0]
            r = y - c @ basis.T
            m = 1.4826 * np.nanmedian(np.abs(np.where(good, r, np.nan)), 1)
            good = np.abs(np.nan_to_num(r, nan=np.inf)) <= 4.5 * np.maximum(m, 1)[:, None]
        return r

    cube, one = np.moveaxis(stack.reshape(side, side, n), 2, 0).copy(), np.ones((side, side), "f4")
    row("dither-phase reference, 40k pixels x 130 images", "numpy, batched", batched, lambda k: diffphot.phase_model(cube, one, fx, fy, 4, k))

    ref, sci = glob.glob(a.ztf + "/*_refimg.fits")[0], sorted(glob.glob(a.ztf + "/*_sciimg.fits"))[0]
    im, rf = diffphot.regrid(sci, ref, 4)[200:3000, 200:3000].copy(), fits.getdata(ref).astype("f4")[200:3000, 200:3000].copy()
    sig = np.sqrt(2.6 + np.nan_to_num(im).clip(0) / 6.2).astype("f4")
    H, S = 5, 12
    at = []
    for cy in range(20, 2780 - 115, 115):
        for cx in range(20, 2780 - 115, 115):
            b = rf[cy : cy + 115, cx : cx + 115]
            y, x = np.unravel_index(np.nanargmax(np.where(b < 20000, b, np.nan)), b.shape)
            at.append((cx + x, cy + y))
    x, y = [int(q[0]) for q in at], [int(q[1]) for q in at]

    def match():
        A, B = [], []
        for u, v in at:
            if min(u, v) < 17 or max(u, v) > 2782:
                continue
            box = np.s_[v - S : v + S + 1, u - S : u + S + 1]
            w = 1 / sig[box].astype(float).ravel()
            col = [rf[v - S - q : v + S + 1 - q, u - S - r : u + S + 1 - r].astype(float).ravel() * w for q in range(-H, H + 1) for r in range(-H, H + 1)]
            m = np.array(col + [w]).T
            b = im[box].astype(float).ravel() * w
            if np.isfinite(m).all() and np.isfinite(b).all():
                A.append(m)
                B.append(b)
        A, B = np.vstack(A), np.concatenate(B)
        q = np.linalg.solve(A.T @ A, A.T @ B)
        k = q[:-1].reshape(2 * H + 1, 2 * H + 1)
        return (im - convolve_fft(rf, k, normalize_kernel=False, nan_treatment="fill", allow_huge=True) - q[-1]) / k.sum()

    row(f"fit 11 x 11 kernel on {len(at)} stamps and subtract, 2800 x 2800", "numpy + astropy convolve_fft", match, lambda k: diffphot.match_and_subtract(im, sig, rf, x, y, H, S, 0, k))
    row("same, kernel varying over the field (degree 2)", "constant kernel, as above", match, lambda k: diffphot.match_and_subtract(im, sig, rf, x, y, H, S, 2, k))


main()
