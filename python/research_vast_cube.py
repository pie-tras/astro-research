"""One-source independent fixed-beam fits on released, compressed DR1 stamps.

Requires astropy, NumPy, pandas, pyarrow. Limited to the verified unrotated
two-dimensional SIN WCS used in this cube; fail closed otherwise.
"""
import argparse
import hashlib
import json
from pathlib import Path

import astropy
from astropy.io import fits
import numpy as np
import pandas as pd


def planes(path):
    """Read the corrected compressed image extensions using portable Astropy."""
    with fits.open(path) as hdus:
        if hdus[0].data is not None:
            raise ValueError("Expected empty primary HDU")
        for hdu in hdus[1:]:
            if not isinstance(hdu, fits.CompImageHDU) or hdu.header["NAXIS"] != 2:
                raise ValueError("Not a 2D compressed image")
            yield hdu.header.copy(), np.asarray(hdu.data, dtype=float) * 1000


def pixel(h, ra, dec):
    if (h["CTYPE1"], h["CTYPE2"], h["BUNIT"].strip()) != ("RA---SIN", "DEC--SIN", "Jy/beam"):
        raise ValueError("Unsupported axes or units")
    for k, v in {"PC1_1": 1, "PC2_2": 1, "PC1_2": 0, "PC2_1": 0,
                 "PV2_1": 0, "PV2_2": 0, "LONPOLE": 180}.items():
        if float(h[k]) != v:
            raise ValueError(f"Unsupported WCS {k}")
    if any(k.startswith("CD1_") or k.startswith("CD2_") for k in h):
        raise ValueError("Unsupported CD matrix")
    a, d, a0, d0 = np.deg2rad([ra, dec, float(h["CRVAL1"]), float(h["CRVAL2"])])
    xi = np.cos(d)*np.sin(a-a0)
    eta = np.sin(d)*np.cos(d0)-np.cos(d)*np.sin(d0)*np.cos(a-a0)
    return (np.rad2deg(xi)/float(h["CDELT1"])+float(h["CRPIX1"])-1,
            np.rad2deg(eta)/float(h["CDELT2"])+float(h["CRPIX2"])-1)


def beamfit(h, a, x, y, background="zero"):
    """Fit a signed beam amplitude; primary estimate fixes the background to zero.

    'free' reproduces the original local constant fit; 'annulus' subtracts a
    separately estimated median at 2.5–5 major FWHM. None replicates meanMap.
    """
    yy, xx = np.indices(a.shape)
    east = (xx-x)*float(h["CDELT1"])
    north = (yy-y)*float(h["CDELT2"])
    major, minor = float(h["BMAJ"]), float(h["BMIN"])
    if not np.isfinite([major, minor]).all() or not 0 < minor <= major:
        raise ValueError("Invalid restoring beam")
    pa = np.deg2rad(float(h["BPA"]))
    u = east*np.sin(pa)+north*np.cos(pa)
    v = east*np.cos(pa)-north*np.sin(pa)
    template = np.exp(-4*np.log(2)*((u/major)**2+(v/minor)**2))
    r2 = east**2+north**2
    mask = (r2 <= (2*major)**2) & np.isfinite(a)
    if mask.sum() < 30:
        raise ValueError("Insufficient finite samples")
    t, z = template[mask], a[mask]
    if background == "free":
        amplitude, offset = np.linalg.lstsq(np.column_stack([t, np.ones(len(t))]), z, rcond=None)[0]
    else:
        if background == "annulus":
            if not (x >= 5*major/abs(float(h["CDELT1"])) and
                    x <= a.shape[1]-1-5*major/abs(float(h["CDELT1"])) and
                    y >= 5*major/abs(float(h["CDELT2"])) and
                    y <= a.shape[0]-1-5*major/abs(float(h["CDELT2"]))):
                raise ValueError("Incomplete background annulus")
            annulus = (r2 >= (2.5*major)**2) & (r2 <= (5*major)**2) & np.isfinite(a)
            if annulus.sum() < 30:
                raise ValueError("Insufficient annulus pixels")
            offset = np.median(a[annulus])
        elif background == "zero":
            offset = 0.
        else:
            raise ValueError("Unknown background mode")
        amplitude = np.dot(t, z-offset)/np.dot(t, t)
    return float(amplitude), float(offset)


def robust_mad(values):
    values = np.asarray(values, float)
    if values.size < 8 or not np.isfinite(values).all():
        raise ValueError("Insufficient finite blank fits")
    return float(1.4826*np.median(abs(values-np.median(values))))


def blank_grid(h, a, x, y):
    """Zero-offset amplitude fits on a separated noncentral grid."""
    beam = float(h["BMAJ"])/min(abs(float(h["CDELT1"])), abs(float(h["CDELT2"])))
    blanks = []
    for by in np.arange(2*beam, a.shape[0]-2*beam, 3*beam):
        for bx in np.arange(2*beam, a.shape[1]-2*beam, 3*beam):
            if np.hypot(bx-x, by-y) > 4*beam:
                blanks.append(beamfit(h, a, bx, by)[0])
    return blanks, robust_mad(blanks)


def run(root):
    sid = 13766065
    cube = root/f"{sid}.fits"
    images = pd.read_csv(root/"VAST_Extragal_DR1_image_df.csv")
    m = pd.read_parquet(root/"VAST_Extragal_DR1_measurement_df.parquet", filters=[("source", "=", sid)],
                        columns=["source", "image_id", "ra", "dec", "flux_peak", "flux_peak_err", "local_rms", "forced"])
    m = m.merge(images[["image_id", "SBID"]], on="image_id", validate="one_to_one").set_index("SBID", verify_integrity=True)
    out = []
    for h, a in planes(cube):
        sb = int(h["SBID"])
        p = m.loc[sb]
        x, y = pixel(h, p.ra, p.dec)
        if not (20 < x < a.shape[1]-20 and 20 < y < a.shape[0]-20):
            raise ValueError("Target outside stamp interior")
        released, error = float(p.flux_peak), float(p.flux_peak_err)
        if not np.isfinite([released, error]).all() or error <= 0:
            raise ValueError("Invalid release flux/error")
        row = dict(sbid=sb, forced=bool(p.forced), x=x, y=y,
                   released_peak_mjy=released, released_error_mjy=error)
        for mode in ("zero", "free", "annulus"):
            amp, offset = beamfit(h, a, x, y, background=mode)
            delta = amp-released
            row[mode] = dict(peak_fit_mjy=amp, offset_mjy=offset, delta_mjy=delta,
                             abs_delta_over_released_error=float(abs(delta)/error))
        # Same underlying pixels, so do not add two correlated errors in quadrature.
        blanks, sigma = blank_grid(h, a, x, y)
        row["n_blank"] = len(blanks)
        row["zero_blank_fit_mad_mjy"] = sigma
        row["zero_abs_delta_over_blank_mad"] = abs(row["zero"]["delta_mjy"])/sigma if sigma > 0 else None
        # Descriptive review diagnostic only, not a new estimator.
        row["free_plus_offset_delta_mjy"] = row["free"]["delta_mjy"]+row["free"]["offset_mjy"]
        out.append(row)
    if len({r["sbid"] for r in out}) != len(out):
        raise ValueError("Duplicate cube SBID")
    missing = sorted(set(map(int, m.index))-set(r["sbid"] for r in out))
    forced = [r for r in out if r["forced"]]
    summary = {}
    for mode in ("zero", "free", "annulus"):
        residuals = np.array([r[mode]["delta_mjy"] for r in forced])
        normalized = np.array([r[mode]["abs_delta_over_released_error"] for r in forced])
        summary[mode] = dict(rms_residual_mjy=float(np.sqrt(np.mean(residuals**2))),
                             max_abs_delta_mjy=float(max(abs(residuals))),
                             max_abs_delta_over_released_error=float(max(normalized)),
                             n_within_one_released_error=int(sum(normalized <= 1)))
    offsets = np.array([r["free"]["offset_mjy"] for r in forced])
    residuals = np.array([r["free"]["delta_mjy"] for r in forced])
    summary["free_pedestal_diagnostic"] = dict(
        pearson_r=float(np.corrcoef(offsets, residuals)[0, 1]),
        slope=float(np.polyfit(offsets, residuals, 1)[0]),
        rms_plus_offset_mjy=float(np.sqrt(np.mean((offsets+residuals)**2))))
    with cube.open("rb") as f:
        sha256 = hashlib.file_digest(f, "sha256").hexdigest()
    return dict(source=sid, bytes=cube.stat().st_size, sha256=sha256, astropy=astropy.__version__,
                n_planes=len(out), n_forced=len(forced), missing_sbids=missing,
                primary_background="zero", forced_summary=summary, planes=out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    a.output.write_text(json.dumps(run(a.data_dir), indent=2, allow_nan=False)+"\n")
