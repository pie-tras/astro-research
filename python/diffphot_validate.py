"""Check diffphot against astropy, photutils, asdf, gwcs and numpy. Exits non-zero on a mismatch.

    python diffphot_validate.py --roman ROMAN_DIR --ztf ZTF_DIR
    python diffphot_validate.py --synthetic

ROMAN_DIR holds level 2 files of one field (fetch-roman). ZTF_DIR holds science images and their reference (fetch-ztf).
With --synthetic, runs all image, WCS, photometry, background, phase, resampling, kernel and time checks offline.
"""
import argparse
import glob
import os
import sys
import tempfile
import warnings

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
    worst = np.nanmax(d) if d.size and not np.all(np.isnan(d)) else 0.0
    ok = same_nan and worst <= tol
    failures += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:58s} largest difference {worst:.1e} (limit {tol:.0e}){'' if same_nan else '  NaNs differ'}")


def load(path):
    """Science and error planes with the asdf library, bad pixels as NaN."""
    import asdf

    with asdf.open(path) as f:
        r = f["roman"]
        d, q, e = (np.array(r[k]) for k in ("data", "dq", "err"))
        return np.where((q & BAD) | ~(e > 0) | ~np.isfinite(e), np.nan, d).astype("f4"), e.astype("f4"), r["meta"]["wcs"]


def stars(d, n, rng, margin=30):
    y, x = np.nonzero((d > np.nanpercentile(d, 99)) & np.isfinite(d))
    k = (x > margin) & (y > margin) & (x < d.shape[1] - margin) & (y < d.shape[0] - margin)
    i = rng.choice(np.flatnonzero(k), n)
    return x[i] + rng.uniform(-0.5, 0.5, n), y[i] + rng.uniform(-0.5, 0.5, n)


def make_synthetic_fits(tmpdir, rng):
    """Create a synthetic distorted FITS reference and shifted/blurred science frame."""
    ny, nx = 512, 512
    yy, xx = np.mgrid[:ny, :nx]
    ref = np.full((ny, nx), 200.0, dtype=np.float64)
    sx = rng.uniform(25, nx - 25, 160)
    sy = rng.uniform(25, ny - 25, 160)
    amp = 10.0 ** rng.uniform(2.5, 4.0, 160)
    for x0, y0, a in zip(sx, sy, amp):
        r2 = (xx - x0) ** 2 + (yy - y0) ** 2
        m = r2 < 225.0
        ref[m] += a * np.exp(-r2[m] / (2.0 * 1.15**2))
    ref += rng.normal(0.0, 3.0, (ny, nx))

    def header(dx, dy):
        h = fits.Header()
        h["CTYPE1"] = "RA---TPV"
        h["CTYPE2"] = "DEC--TPV"
        h["CUNIT1"] = "deg"
        h["CUNIT2"] = "deg"
        h["RADESYS"] = "ICRS"
        h["CRVAL1"] = 71.6578
        h["CRVAL2"] = -10.2264
        h["CRPIX1"] = nx / 2.0 + 1.0 + dx
        h["CRPIX2"] = ny / 2.0 + 1.0 + dy
        h["CD1_1"] = -2.8e-4
        h["CD1_2"] = 3.0e-6
        h["CD2_1"] = -3.0e-6
        h["CD2_2"] = -2.8e-4
        h["PV1_1"] = 1.00004
        h["PV1_2"] = -3.0e-4
        h["PV1_4"] = -4.0e-4
        h["PV2_1"] = 1.0001
        h["PV2_2"] = -9.0e-5
        h["PV2_12"] = 4.0e-4
        h["SATURATE"] = 60000.0
        return h

    # Blurred + shifted science image: shift sky by (1.35, -0.85) px and convolve with a known kernel.
    sci = np.full((ny, nx), 215.0, dtype=np.float64)
    for x0, y0, a in zip(sx, sy, amp):
        r2 = (xx - (x0 + 1.35)) ** 2 + (yy - (y0 - 0.85)) ** 2
        m = r2 < 324.0
        sci[m] += 0.92 * a * (1.15 / 1.55) ** 2 * np.exp(-r2[m] / (2.0 * 1.55**2))
    sci += rng.normal(0.0, np.sqrt((10.0 / 6.2) ** 2 + np.maximum(sci, 1.0) / 6.2))

    ref_path = os.path.join(tmpdir, "syn_refimg.fits")
    sci_path = os.path.join(tmpdir, "syn_sciimg.fits")
    fits.PrimaryHDU(ref.astype("f4"), header=header(0.0, 0.0)).writeto(ref_path)
    fits.PrimaryHDU(sci.astype("f4"), header=header(1.35, -0.85)).writeto(sci_path)
    return sci_path, ref_path


def run_common_checks(d, e, sci_path, ref_path, rng, crop_snr, crop_ker, n_stars):
    print(f"photometry, {n_stars} positions")
    xs, ys = stars(d, n_stars, rng)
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

    print("source finding")
    dc, ec = d[crop_snr].copy(), e[crop_snr].copy()
    w = np.where(np.isnan(dc), 0, 1 / ec.astype(float) ** 2)
    s = 1.5 / 2.3548200450309493
    h = int(np.ceil(3 * s))
    g = np.exp(-(np.arange(-h, h + 1) ** 2) / (2 * s * s))
    k = np.outer(g, g)
    conv = lambda v, k: convolve(v, k, boundary="fill", normalize_kernel=False, nan_treatment="fill")
    # Where every pixel in reach is masked, diffphot gives 0 and the formula 0 / 0.
    want = np.nan_to_num(conv(np.nan_to_num(dc) * w, k) / np.sqrt(conv(w, k * k)))
    check("matched filter against astropy.convolution, relative", diffphot.snr_map(dc, ec, 1.5, 4), want, 1e-5 * np.abs(want).max())
    ny_b, nx_b = (d.shape[0] // 32) * 32, (d.shape[1] // 32) * 32
    full = d[:ny_b, :nx_b].copy()
    b = Background2D(np.nan_to_num(full).astype(float), 32, mask=np.isnan(full), filter_size=1, exclude_percentile=100, sigma_clip=SigmaClip(3, maxiters=10), bkg_estimator=MedianBackground())
    bg_tol = 1e-6 * max(1.0, float(np.nanmax(np.abs(b.background_mesh))))
    check("background mesh against photutils Background2D", diffphot.background_mesh(full, 32, 4), b.background_mesh, bg_tol)

    print("reference from the dither phase, 60 x 60 pixels x 60 simulated frames")
    n = 60
    fx, fy = rng.uniform(-0.5, 0.5, (2, n))
    basis = np.array([fx**i * fy**j for i in range(4) for j in range(4 - i)]).T
    stack = (rng.normal(100, 30, (60, 60, 1)) + (rng.normal(0, 8, (60, 60, 10)) @ basis.T) + rng.normal(0, 1, (60, 60, n))).astype("f4")
    stack[rng.random(stack.shape) < 0.02] = np.nan
    stack[rng.random(stack.shape) < 0.01] += 300
    gr, res = diffphot.phase_model(np.moveaxis(stack, 2, 0).copy(), np.ones((60, 60), "f4"), fx, fy, 3, 4)
    wr, wres = np.empty((60, 60)), np.empty(stack.shape)
    k_terms = basis.shape[1]
    for i in np.ndindex(60, 60):
        v = stack[i].astype(float)
        finite = np.isfinite(v)
        good = finite.copy()
        for rd in range(4):
            q = np.linalg.lstsq(basis[good], v[good], rcond=None)[0]
            z = v - basis @ q
            if rd == 3:
                break
            mad = np.sort(np.abs(z[good]))[good.sum() // 2]
            new = finite & (np.abs(z) <= 4.5 * max(1.4826 * mad, 1))
            if np.array_equal(new, good):
                break
            good = new
        mad_std = np.sort(np.abs(z[good]))[good.sum() // 2]
        nf = int(finite.sum())
        if 1.4826 * mad_std > 1.5 and nf >= 2 * (k_terms + 3):
            fin_idx = np.flatnonzero(finite)
            order = fin_idx[np.argsort(z[fin_idx])]
            drop = max(1, nf // 3)
            min_keep = max(k_terms + 3, (nf * 55 + 99) // 100)
            best_q, best_z, best_mad = q, z, mad_std
            for seed_idx in (order[drop:], order[:-drop]):
                if len(seed_idx) < min_keep:
                    continue
                sg = np.zeros(n, dtype=bool)
                sg[seed_idx] = True
                ok = True
                for rd in range(4):
                    sq = np.linalg.lstsq(basis[sg], v[sg], rcond=None)[0]
                    sz = v - basis @ sq
                    smad = np.sort(np.abs(sz[sg]))[sg.sum() // 2]
                    if rd == 3:
                        break
                    snew = finite & (np.abs(sz) <= 4.5 * max(1.4826 * smad, 1))
                    if snew.sum() < min_keep:
                        ok = False
                        break
                    if np.array_equal(snew, sg):
                        break
                    sg = snew
                # Dropped frames of an event follow each other in time; those of one dither position alternate.
                out = np.pad(~sg[finite], 1)
                following = (out[1:-1] & (out[:-2] | out[2:])).sum() >= 0.6 * out.sum()
                if ok and sg.sum() >= min_keep and smad < 0.85 * best_mad and following:
                    best_q, best_z, best_mad = sq, sz, smad
            q, z = best_q, best_z
        wr[i], wres[i] = q[0], z
    check("reference against numpy.linalg.lstsq with clipping", gr, wr, 2e-4)
    check("residuals against numpy.linalg.lstsq with clipping", res.reshape(60, 60, n), wres, 2e-4)

    print("kernel matching and resampling")
    im = diffphot.regrid(sci_path, ref_path, 4)
    rf, h = fits.getdata(ref_path).astype("f4"), fits.getheader(ref_path)
    sd = fits.getdata(sci_path).astype(float)
    ny, nx = sd.shape
    px = rng.integers(15, nx - 15, 2000)
    py = rng.integers(15, ny - 15, 2000)
    sx, sy = WCS(fits.getheader(sci_path)).all_world2pix(*WCS(h).all_pix2world(px, py, 0), 0)
    ok = (sx > 5) & (sy > 5) & (sx < nx - 6) & (sy < ny - 6)
    px, py, sx, sy = (v[ok] for v in (px, py, sx, sy))
    ix, iy = np.floor(sx).astype(int), np.floor(sy).astype(int)
    lz = lambda t: np.sinc(t) * np.sinc(t / 3) * (np.abs(t) < 3)
    o = np.arange(-2, 4)
    wx, wy = lz(sx[:, None] - ix[:, None] - o), lz(sy[:, None] - iy[:, None] - o)
    wx, wy = wx / wx.sum(1, keepdims=True), wy / wy.sum(1, keepdims=True)
    want = np.einsum("nji,nj,ni->n", sd[iy[:, None, None] + o[:, None], ix[:, None, None] + o], wy, wx)
    noise = np.sqrt((10 / 6.2) ** 2 + np.maximum(want, 1.0) / 6.2)
    check("resampling against Lanczos-3 in numpy, in units of noise", im[py, px] / noise, want / noise, 0.05)

    im, rf = im[crop_ker].copy(), np.where(rf[crop_ker] < 0.9 * h["SATURATE"], rf[crop_ker], np.nan).astype("f4")
    im[im > 40000] = np.nan
    sig = np.sqrt((10 / 6.2) ** 2 + np.nan_to_num(im, nan=1).clip(0) / 6.2).astype("f4")
    H, S = 3, 8
    cand = np.argsort(np.nan_to_num(rf[20:-20, 20:-20]).ravel())[::-1]
    at = []
    inner_shape = (rf.shape[0] - 40, rf.shape[1] - 40)
    for q in cand[:40000]:
        yy, xx = np.unravel_index(q, inner_shape)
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

    print("forced ePSF photometry against photutils.psf")
    from astropy.table import QTable
    from photutils.psf import ImagePSF, PSFPhotometry, SourceGrouper
    from scipy.special import erf

    o_psf, half_psf, fwhm_psf = 4, 5, 1.4
    side_psf, cen_psf = 2 * half_psf * o_psf + 1, half_psf * o_psf
    k_erf = 2.3548200450309493 / (fwhm_psf * np.sqrt(2.0))
    g_ax = (np.arange(side_psf) - cen_psf) / o_psf
    g1 = 0.5 * (erf((g_ax + 0.5) * k_erf) - erf((g_ax - 0.5) * k_erf))
    epsf_arr = np.outer(g1, g1).astype("f4")

    ny_p, nx_p = 128, 128
    yy_p, xx_p = np.mgrid[:ny_p, :nx_p]
    psf_model = ImagePSF(epsf_arr.astype(float), oversampling=o_psf)
    psf_model.x_0.fixed = True
    psf_model.y_0.fixed = True
    # Mix of isolated stars and crowded overlapping pairs (1.8-2.6 px apart) + masked core/wing pixels.
    px_list = [20.3, 22.1, 45.7, 70.2, 72.4, 71.3, 98.4, 30.6, 85.1, 102.5, 42.2, 44.5]
    py_list = [25.4, 26.2, 40.2, 65.1, 65.9, 67.3, 92.8, 95.3, 30.7, 48.2, 100.4, 101.2]
    pf_list = [500.0, 250.0, 320.0, 600.0, 380.0, 220.0, 410.0, 290.0, 520.0, 340.0, 460.0, 190.0]
    p_img = np.zeros((ny_p, nx_p), dtype=float)
    for x0, y0, fl in zip(px_list, py_list, pf_list):
        p_img += fl * psf_model(xx_p - x0, yy_p - y0)
    p_err = np.full((ny_p, nx_p), 2.0, dtype="f4")
    p_img += rng.normal(0.0, 2.0, (ny_p, nx_p))
    p_mask = rng.random((ny_p, nx_p)) < 0.015
    p_mask[25, 20] = True  # force core pixel of crowded star 0 to be masked
    p_img_f32 = np.where(p_mask, np.nan, p_img).astype("f4")

    p_init = QTable({"x_0": px_list, "y_0": py_list, "flux_0": pf_list})
    phot_ref = PSFPhotometry(psf_model, (9, 9), grouper=SourceGrouper(5.0), local_bkg_estimator=None)
    p_res = phot_ref(p_img_f32.astype(float), error=p_err.astype(float), mask=p_mask, init_params=p_init)
    rf_flux, rf_err, _, _, _, _, _, rf_grp, rf_flag = diffphot.psf_photometry(
        p_img_f32, p_err, epsf_arr, o_psf, np.array(px_list), np.array(py_list), 4.5, 5.0, "zero", 0.0, 0.0, False, 4, 4
    )
    check("forced ePSF flux against photutils.psf, relative", rf_flux, np.asarray(p_res["flux_fit"]), 5e-3, True)
    check("forced ePSF error against photutils.psf, relative", rf_err, np.asarray(p_res["flux_err"]), 5e-3, True)
    check("forced ePSF masked core star recovered (flag == 0)", rf_flag, np.zeros_like(rf_flag), 0)
    # Also verify empirical build_epsf round-trip produces a valid unit-integral 1x1 ePSF grid.
    built_grid = diffphot.build_epsf(p_img_f32, p_err, np.array(px_list), np.array(py_list), fwhm_psf, 1, 1, half_psf, o_psf, 4)
    built_int = float(built_grid[0, 0].sum()) / (o_psf * o_psf)
    check("empirical build_epsf unit normalization", [built_int], [1.0], 5e-3)

    print("times")
    t = rng.uniform(58300, 61500, 200)
    ra, dec = rng.uniform(0, 360, 200), rng.uniform(-80, 80, 200)
    tt = Time(t, format="mjd", scale="utc", location=EarthLocation.from_geocentric(0, 0, 0, unit="m"))
    c = SkyCoord(ra, dec, unit="deg")
    want = (tt.tdb + tt.light_travel_time(c, "barycentric")).tdb.mjd - 55197
    got = np.array([diffphot.barycentric(*v) for v in zip(t, ra, dec)])
    check("barycentric time of ground images against astropy, s", (got - want) * 86400, np.zeros(200), 1.0)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--roman")
    p.add_argument("--ztf")
    p.add_argument("--synthetic", action="store_true", help="run offline on synthetic images and distorted FITS WCS")
    a = p.parse_args()
    rng = np.random.default_rng(5)

    if a.synthetic:
        with tempfile.TemporaryDirectory() as tmpdir:
            sci_path, ref_path = make_synthetic_fits(tmpdir, rng)
            print("reading synthetic distorted FITS WCS")
            x, y = rng.uniform(0, 511, 2000), rng.uniform(0, 511, 2000)
            r, dec = diffphot.pixel_to_sky(sci_path, True, x, y)
            want = SkyCoord(*WCS(fits.getheader(sci_path)).all_pix2world(x, y, 0), unit="deg")
            check("distorted TPV WCS against astropy.wcs, arcsec", SkyCoord(r, dec, unit="deg").separation(want).arcsec, np.zeros(2000), 1e-6)

            d = fits.getdata(ref_path).astype("f4")
            e = np.sqrt((10.0 / 6.2) ** 2 + np.maximum(d, 1.0) / 6.2).astype("f4")
            d[rng.random(d.shape) < 0.02] = np.nan
            run_common_checks(d, e, sci_path, ref_path, rng, np.s_[:, :], np.s_[:, :], 400)
    else:
        if not a.roman or not a.ztf:
            p.error("pass --roman ROMAN_DIR --ztf ZTF_DIR, or --synthetic")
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
        run_common_checks(d, e, sci[0], ref, rng, np.s_[1000:1600, 1000:1600], np.s_[1200:1800, 1200:1800], 2000)

    print("all checks passed" if not failures else f"{failures} checks FAILED")
    sys.exit(failures > 0)


main()
