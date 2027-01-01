#!/usr/bin/env python3
"""Full-SCA direct L2 ASDF forced-aperture photometry and slow-brightening scan for the
Nov 17 middle visit (r0101801003001, 6.85 h, 108 exposures at --every 2).

Why direct L2 forced-aperture photometry on Nov 17:
  1. During the 6.85 h Nov 17 visit, Roman smoothly rolled by 0.233 deg (~8-11 px at corners),
     exceeding diffphot's pure-translation spread <= 0.1 px guard (107/108 frames rejected).
  2. Even without roll, median-reference image subtraction absorbs a large fraction of 3-5 h
     brightenings on a ~7 h visit (calibrated via diffphot --inject in brightening_recovery.py).
  3. Direct L2 forced-aperture photometry using each exposure's GWCS polynomial tracks the
     0.233 deg roll to < 0.004 px and avoids visit-median template self-subtraction by
     construction (any aperture/sky-annulus loss is duration-independent).
"""
from __future__ import annotations

import argparse
import concurrent.futures
from datetime import datetime, timezone
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree


def parse_iso_to_mjd(iso_str: str) -> float:
    """Parse an ISO-8601 UTC timestamp string to MJD."""
    dt = datetime.fromisoformat(iso_str.replace("Z", "+00:00"))
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt.timestamp() / 86400.0 + 40587.0


def poly_design_deg5(xi: np.ndarray, eta: np.ndarray) -> np.ndarray:
    """21-term degree-5 2D polynomial design matrix in tangent-plane (xi, eta)."""
    cols = [np.ones_like(xi)]
    for deg in range(1, 6):
        for i in range(deg + 1):
            cols.append((xi ** (deg - i)) * (eta ** i))
    return np.column_stack(cols)


def fit_sky_to_pixel_poly(asdf_path: str, diffphot_mod):
    """Fit degree-5 sky->pixel polynomial from a 25x25 GWCS pixel_to_sky grid."""
    g = np.linspace(0.0, 4087.0, 25)
    gy, gx = np.meshgrid(g, g, indexing="ij")
    gx_f, gy_f = gx.ravel().astype(np.float64), gy.ravel().astype(np.float64)
    gra, gdec = diffphot_mod.pixel_to_sky(asdf_path, False, gx_f, gy_f)
    ra0 = float(np.median(gra))
    dec0 = float(np.median(gdec))
    cosd = math.cos(math.radians(dec0))
    xi = (gra - ra0) * cosd
    eta = gdec - dec0
    A = poly_design_deg5(xi, eta)
    cx, _, _, _ = np.linalg.lstsq(A, gx_f, rcond=None)
    cy, _, _, _ = np.linalg.lstsq(A, gy_f, rcond=None)
    max_res = float(np.max(np.hypot(A @ cx - gx_f, A @ cy - gy_f)))
    bounds = (
        float(gra.min()) - 0.01,
        float(gra.max()) + 0.01,
        float(gdec.min()) - 0.01,
        float(gdec.max()) + 0.01,
    )
    return ra0, dec0, cosd, cx, cy, max_res, bounds


def eval_sky_to_pixel_poly(ra: np.ndarray, dec: np.ndarray, model):
    ra0, dec0, cosd, cx, cy, _, (rmin, rmax, dmin, dmax) = model
    cand = np.where((ra >= rmin) & (ra <= rmax) & (dec >= dmin) & (dec <= dmax))[0]
    if len(cand) == 0:
        return cand, np.array([]), np.array([])
    xi = (ra[cand] - ra0) * cosd
    eta = dec[cand] - dec0
    A = poly_design_deg5(xi, eta)
    x = A @ cx
    y = A @ cy
    ok = (x >= 10.0) & (x <= 4077.0) & (y >= 10.0) & (y <= 4077.0)
    return cand[ok], x[ok], y[ok]


def parse_asdf_mjd_and_ujy(asdf_path: Path) -> tuple[float, float]:
    hdr = asdf_path.read_bytes()[:65536].decode("latin-1", errors="ignore")
    m_st = re.search(r"start_time:.*?(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?)", hdr)
    m_en = re.search(r"end_time:.*?(\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?)", hdr)
    mjd = 0.5 * (parse_iso_to_mjd(m_st.group(1)) + parse_iso_to_mjd(m_en.group(1))) if (m_st and m_en) else np.nan
    m_conv = re.search(r"conversion_megajanskys:\s*([0-9eE.+_-]+)", hdr)
    m_area = re.search(r"pixel_area:\s*([0-9eE.+_-]+)", hdr)
    ujy = float(m_conv.group(1)) * float(m_area.group(1)) * 1e12 if (m_conv and m_area) else np.nan
    return mjd, ujy


def detect_extra_nov17_stars(
    mid_asdf: Path, existing_ra: np.ndarray, existing_dec: np.ndarray, diffphot_mod, max_extra: int = 80000
) -> pd.DataFrame:
    """Detect stars in the ~22% non-overlapping strip of Nov 17 so the whole SCA is covered."""
    data, sigma = diffphot_mod.read_roman(str(mid_asdf), 2)
    finite = np.isfinite(data) & np.isfinite(sigma) & (sigma > 0)
    med = float(np.nanmedian(data[finite]))
    img = np.where(finite, data - med, -1e9).astype(np.float32)
    sig = np.where(finite, sigma, 1e9).astype(np.float32)
    snr_map = img / sig
    loc_max = maximum_filter(snr_map, size=5)
    peaks = (snr_map == loc_max) & (snr_map > 12.0)
    peaks[:12, :] = peaks[-12:, :] = peaks[:, :12] = peaks[:, -12:] = False
    py, px = np.where(peaks)
    if len(px) == 0:
        return pd.DataFrame(columns=["source_id", "ra", "dec", "ref_flux", "in_nov29"])

    x_f = px.astype(np.float64)
    y_f = py.astype(np.float64)
    w_sum = np.zeros_like(x_f)
    wx_sum = np.zeros_like(x_f)
    wy_sum = np.zeros_like(x_f)
    for dy_i in (-1, 0, 1):
        for dx_i in (-1, 0, 1):
            val = np.maximum(img[py + dy_i, px + dx_i], 0.0)
            w_sum += val
            wx_sum += val * dx_i
            wy_sum += val * dy_i
    ok_w = w_sum > 0
    x_f[ok_w] += wx_sum[ok_w] / w_sum[ok_w]
    y_f[ok_w] += wy_sum[ok_w] / w_sum[ok_w]

    pra, pdec = diffphot_mod.pixel_to_sky(str(mid_asdf), False, x_f, y_f)
    cosd = math.cos(math.radians(float(np.median(pdec))))
    tree = cKDTree(np.column_stack([existing_ra * cosd, existing_dec]))
    dists, _ = tree.query(np.column_stack([pra * cosd, pdec]))
    novel = dists * 3600.0 > 0.45
    pra, pdec, psnr = pra[novel], pdec[novel], snr_map[py[novel], px[novel]]
    if len(pra) > max_extra:
        top = np.argsort(-psnr)[:max_extra]
        pra, pdec = pra[top], pdec[top]
    sids = np.arange(len(pra), dtype=np.int64) + 9_000_000_000_000
    return pd.DataFrame({
        "source_id": sids, "ra": pra, "dec": pdec, "ref_flux": np.nan, "in_nov29": False,
    })


def run_single_events(
    keep_stars, flux_m, err_m, flag_m, mjd, x_span_ok,
    max_width: int, min_outside: int, thresh: float, gaiaphot_mod,
    scramble: bool = False, rng=None,
) -> pd.DataFrame:
    ok = (flag_m == 0) & np.isfinite(flux_m) & np.isfinite(err_m) & (err_m > 0)
    fl_k = flux_m[keep_stars]
    er_k = err_m[keep_stars]
    ok_k = ok[keep_stars]
    if scramble:
        fl_k, er_k, ok_k = fl_k.copy(), er_k.copy(), ok_k.copy()
        n_ep = fl_k.shape[1]
        for s in range(0, len(keep_stars), 256):
            e = min(s + 256, len(keep_stars))
            perm = rng.permutation(n_ep)
            fl_k[s:e] = fl_k[s:e, perm]
            er_k[s:e] = er_k[s:e, perm]
            ok_k[s:e] = ok_k[s:e, perm]

    rc = ok_k.sum(axis=1).astype(np.int64)
    groups = np.zeros(len(keep_stars) + 1, dtype=np.int64)
    np.cumsum(rc, out=groups[1:])
    sources_b = np.arange(len(keep_stars) + 1, dtype=np.int64)
    flat_f = fl_k[ok_k].astype(np.float64)
    flat_e = er_k[ok_k].astype(np.float64)
    flat_ep = np.broadcast_to(np.arange(fl_k.shape[1], dtype=np.int32), fl_k.shape)[ok_k]

    cols, err_scale = gaiaphot_mod.single_events(
        flat_f, flat_e, groups, sources_b,
        max_width=max_width, side=0, min_outside=min_outside,
        threshold=thresh, scale_errors=True, parallel=True,
    )
    li_a = np.asarray(cols[0], dtype=np.int64)
    st_a = np.asarray(cols[1], dtype=np.int64)
    wi_a = np.asarray(cols[2], dtype=np.int64)
    lv_a = np.asarray(cols[3], dtype=np.float64)
    ht_a = np.asarray(cols[4], dtype=np.float64)
    sn_a = np.asarray(cols[5], dtype=np.float64)
    oc_a = np.asarray(cols[6], dtype=np.float64)
    m = wi_a >= 3
    rows = []
    for li, sp, wi, lv, ht, sn, oc in zip(li_a[m], st_a[m], wi_a[m], lv_a[m], ht_a[m], sn_a[m], oc_a[m]):
        a = int(sp)
        b = a + int(wi)
        eps = flat_ep[a:b]
        g0, g1 = int(groups[li]), int(groups[li + 1])
        sidx = int(keep_stars[li])
        rows.append({
            "star_idx": sidx,
            "start_ep": int(eps[0]),
            "end_ep": int(eps[-1]),
            "n_pts": int(wi),
            "mjd_start": float(mjd[eps[0]]),
            "mjd_end": float(mjd[eps[-1]]),
            "dur_h": float((mjd[eps[-1]] - mjd[eps[0]]) * 24.0),
            "level": float(lv),
            "height": float(ht),
            "snr": float(sn),
            "outside_chi2": float(oc),
            "err_scale": float(err_scale[li]),
            "px_moved": bool(x_span_ok[sidx]),
            "edge_touch": bool((a <= g0 + 1) or (b >= g1 - 1)),
        })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-dir", type=Path, required=True, help="Directory of calibrated Nov 17 L2 ASDF files")
    ap.add_argument("--sources", type=Path, required=True, help="Nov 29-30 diffphot sources.parquet")
    ap.add_argument("--sca", required=True, help="Detector name (e.g., wfi06 or wfi08)")
    ap.add_argument("--out", type=Path, required=True, help="Output directory")
    ap.add_argument("--lib-dir", type=Path, default=None, help="Optional directory containing diffphot.so & gaiaphot.so")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--skip-inject", action="store_true")
    args = ap.parse_args()

    if args.lib_dir is not None:
        sys.path.insert(0, str(args.lib_dir))
    import diffphot
    import gaiaphot

    t_all = time.time()
    args.out.mkdir(parents=True, exist_ok=True)
    files = sorted(args.raw_dir.glob("*.asdf"))
    n_ep = len(files)
    assert n_ep >= 10, f"Expected >=10 ASDF files in {args.raw_dir}, got {n_ep}"

    src29 = pd.read_parquet(args.sources)[["source_id", "ra", "dec", "ref_flux"]].copy()
    src29["in_nov29"] = True
    extra = detect_extra_nov17_stars(files[n_ep // 2], src29["ra"].to_numpy(float), src29["dec"].to_numpy(float), diffphot)
    cat = pd.concat([src29, extra], ignore_index=True)
    ra_all = cat["ra"].to_numpy(dtype=np.float64)
    dec_all = cat["dec"].to_numpy(dtype=np.float64)
    n_stars = len(cat)

    flux_raw = np.full((n_stars, n_ep), np.nan, dtype=np.float32)
    err_raw = np.full((n_stars, n_ep), np.nan, dtype=np.float32)
    flag_raw = np.full((n_stars, n_ep), -1, dtype=np.int16)
    x_min = np.full(n_stars, np.inf, dtype=np.float32)
    x_max = np.full(n_stars, -np.inf, dtype=np.float32)
    y_min = np.full(n_stars, np.inf, dtype=np.float32)
    y_max = np.full(n_stars, -np.inf, dtype=np.float32)
    mjd = np.full(n_ep, np.nan, dtype=np.float64)
    max_res_arr = np.full(n_ep, np.nan, dtype=np.float64)

    def one_frame(ep_idx: int):
        p = files[ep_idx]
        mjd_i, ujy_i = parse_asdf_mjd_and_ujy(p)
        model = fit_sky_to_pixel_poly(str(p), diffphot)
        cidx, x, y = eval_sky_to_pixel_poly(ra_all, dec_all, model)
        if len(cidx) == 0:
            return ep_idx, mjd_i, ujy_i, model[5], cidx, x, y, None, None, None
        data, sigma = diffphot.read_roman(str(p), 2)
        f20, e20, _, fl20 = diffphot.photometry(data, sigma, x, y, 2.0, 5.0, 8.0, 2)
        return ep_idx, mjd_i, ujy_i, model[5], cidx, x, y, f20, e20, fl20

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as ex:
        for ep_idx, mjd_i, ujy_i, max_r, cidx, x, y, f20, e20, fl20 in ex.map(one_frame, range(n_ep)):
            mjd[ep_idx] = mjd_i
            max_res_arr[ep_idx] = max_r
            if f20 is not None and len(cidx) > 0:
                scale = ujy_i if (np.isfinite(ujy_i) and ujy_i > 0) else 1.0
                flux_raw[cidx, ep_idx] = (f20 * scale).astype(np.float32)
                err_raw[cidx, ep_idx] = (e20 * scale).astype(np.float32)
                flag_raw[cidx, ep_idx] = fl20.astype(np.int16)
                x_min[cidx] = np.minimum(x_min[cidx], x)
                x_max[cidx] = np.maximum(x_max[cidx], x)
                y_min[cidx] = np.minimum(y_min[cidx], y)
                y_max[cidx] = np.maximum(y_max[cidx], y)

    order = np.argsort(mjd)
    mjd = mjd[order]
    flux_raw = flux_raw[:, order]
    err_raw = err_raw[:, order]
    flag_raw = flag_raw[:, order]
    span_h = float((mjd[-1] - mjd[0]) * 24.0)

    ok = (flag_raw == 0) & np.isfinite(flux_raw) & np.isfinite(err_raw) & (err_raw > 0)
    n_clean = ok.sum(axis=1)
    med_raw = np.nanmedian(np.where(ok, flux_raw, np.nan), axis=1)
    mad_raw = 1.4826 * np.nanmedian(np.abs(np.where(ok, flux_raw, np.nan) - med_raw[:, None]), axis=1)
    rel_sc = mad_raw / np.maximum(med_raw, 1e-6)
    ref_cand = np.where((n_clean >= int(0.9 * n_ep)) & (med_raw > 5.0) & (med_raw < 800.0) & (rel_sc < 0.03))[0]
    if len(ref_cand) > 3000:
        ref_cand = ref_cand[np.linspace(0, len(ref_cand) - 1, 3000, dtype=int)]
    rat = flux_raw[ref_cand] / med_raw[ref_cand, None]
    zp = np.nanmedian(np.where(ok[ref_cand], rat, np.nan), axis=0)
    zp = np.where(np.isfinite(zp) & (zp > 0.5) & (zp < 2.0), zp, 1.0).astype(np.float32)

    flux_cal = flux_raw / zp[None, :]
    err_cal = err_raw / zp[None, :]
    med_cal = np.nanmedian(np.where(ok, flux_cal, np.nan), axis=1)
    mad_cal = 1.4826 * np.nanmedian(np.abs(np.where(ok, flux_cal, np.nan) - med_cal[:, None]), axis=1)

    good_base = (n_clean >= 40) & np.isfinite(med_cal) & (med_cal > 0.05)
    keep_stars = np.where(good_base)[0]
    sub_f = flux_cal[keep_stars] / med_cal[keep_stars, None]
    sub_e = err_cal[keep_stars] / med_cal[keep_stars, None]
    sub_fg = flag_raw[keep_stars]
    px_moved = np.hypot(x_max[keep_stars] - x_min[keep_stars], y_max[keep_stars] - y_min[keep_stars]) > 0.5

    local_idx = np.arange(len(keep_stars), dtype=np.int64)
    ev_all = run_single_events(local_idx, sub_f, sub_e, sub_fg, mjd, px_moved, 78, 14, 6.5, gaiaphot)
    pos_all = ev_all[ev_all["height"] > 0].copy() if len(ev_all) else ev_all
    neg_all = ev_all[ev_all["height"] < 0].copy() if len(ev_all) else ev_all
    pos_clean = pos_all[(pos_all["outside_chi2"] < 4.0) & (pos_all["px_moved"])].copy() if len(pos_all) else pos_all
    neg_clean = neg_all[(neg_all["outside_chi2"] < 4.0) & (neg_all["px_moved"])].copy() if len(neg_all) else neg_all

    ev_scr = run_single_events(
        local_idx, sub_f, sub_e, sub_fg, mjd, px_moved, 78, 14, 6.5, gaiaphot,
        scramble=True, rng=np.random.default_rng(1017),
    )
    scr_pos = ev_scr[(ev_scr["height"] > 0) & (ev_scr["outside_chi2"] < 4.0) & (ev_scr["px_moved"])] if len(ev_scr) else ev_scr

    top_pos = pos_clean.sort_values("snr", ascending=False).drop_duplicates("star_idx").head(1000).reset_index(drop=True)
    if len(top_pos):
        gidxs = keep_stars[top_pos["star_idx"].to_numpy(int)]
        meta = cat.iloc[gidxs].reset_index(drop=True)
        meta["nov17_flux_ujy"] = med_cal[gidxs]
        meta["f146_approx"] = 23.90 - 2.5 * np.log10(np.maximum(med_cal[gidxs], 1e-6))
        pd.concat([meta, top_pos], axis=1).to_csv(args.out / "nov17_brightening_candidates.csv", index=False)

    inj_summary = {}
    if not args.skip_inject:
        mag_k = 23.90 - 2.5 * np.log10(np.maximum(med_cal[keep_stars], 1e-6))
        mad_k = mad_cal[keep_stars] / np.maximum(med_cal[keep_stars], 1e-6)
        ok_k = (sub_fg == 0) & np.isfinite(sub_f) & np.isfinite(sub_e) & (sub_e > 0)
        pool = np.where((ok_k.sum(axis=1) >= int(0.9 * n_ep)) & (mag_k >= 18.5) & (mag_k <= 24.5) & (mad_k < 0.04) & px_moved)[0]
        rng_i = np.random.default_rng(20261117)
        te_grid = [0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0]
        u0_grid = [0.1, 0.3, 0.5, 0.8]
        n_per = 60
        rows_inj = []
        for mode in ("direct_zero_sub", "median_ref_attenuated"):
            f_mat = np.full((len(te_grid) * len(u0_grid) * n_per, n_ep), np.nan, dtype=np.float32)
            e_mat = np.full_like(f_mat, np.nan)
            fg_mat = np.full(f_mat.shape, -1, dtype=np.int16)
            meta_inj = []
            k = 0
            for te_h in te_grid:
                te_d = te_h / 24.0
                for u0 in u0_grid:
                    for p_li in rng_i.choice(pool, size=n_per, replace=True):
                        fl = sub_f[p_li].astype(np.float64).copy()
                        er = sub_e[p_li].astype(np.float64).copy()
                        fg = sub_fg[p_li].copy()
                        m_ok = (fg == 0) & np.isfinite(fl) & np.isfinite(er) & (er > 0)
                        margin = min(0.8 * te_d, 0.25 * (mjd[-1] - mjd[0]))
                        t0_i = float(rng_i.uniform(mjd[0] + margin, mjd[-1] - margin))
                        u_arr = np.hypot(u0, (mjd - t0_i) / te_d)
                        delta = (u_arr * u_arr + 2.0) / (u_arr * np.sqrt(u_arr * u_arr + 4.0)) - 1.0
                        if mode == "median_ref_attenuated":
                            d_eff = delta - float(np.median(delta[m_ok]))
                            retained = float(np.max(d_eff[m_ok]) / max(np.max(delta[m_ok]), 1e-9))
                        else:
                            d_eff = delta
                            retained = 1.0
                        f_mat[k] = (fl + d_eff).astype(np.float32)
                        e_mat[k] = er.astype(np.float32)
                        fg_mat[k] = fg
                        meta_inj.append({"inj_idx": k, "mode": mode, "te_h": te_h, "u0": u0, "mag": float(mag_k[p_li]), "retained": retained})
                        k += 1
            li_inj = np.arange(k, dtype=np.int64)
            det = run_single_events(li_inj, f_mat, e_mat, fg_mat, mjd, np.ones(k, dtype=bool), 78, 14, 6.5, gaiaphot)
            det_ok = det[(det["height"] > 0) & (det["outside_chi2"] < 4.0)] if len(det) else det
            det_set = set(det_ok["star_idx"].to_numpy(int).tolist()) if len(det_ok) else set()
            det_nonedge = set(det_ok[~det_ok["edge_touch"]]["star_idx"].to_numpy(int).tolist()) if len(det_ok) else set()
            for r in meta_inj:
                r["detected"] = r["inj_idx"] in det_set
                r["detected_nonedge"] = r["inj_idx"] in det_nonedge
                rows_inj.append(r)
        inj_df = pd.DataFrame(rows_inj)
        inj_df.to_csv(args.out / "nov17_injection_recovery.csv", index=False)
        for mode, g in inj_df.groupby("mode"):
            inj_summary[mode] = g.groupby("te_h").agg(
                n=("detected", "count"),
                det_frac=("detected", "mean"),
                det_nonedge_frac=("detected_nonedge", "mean"),
                med_retained=("retained", "median"),
            ).reset_index().to_dict(orient="records")

    summary = {
        "sca": args.sca, "visit": "nov17_direct", "n_epochs": n_ep, "span_h": span_h,
        "max_gwcs_poly_err_px": float(np.nanmax(max_res_arr)),
        "n_catalog": n_stars, "n_searched": int(len(keep_stars)),
        "raw_pos": int(len(pos_all)), "clean_pos": int(len(pos_clean)),
        "raw_neg": int(len(neg_all)), "clean_neg": int(len(neg_clean)),
        "scrambled_clean_pos": int(len(scr_pos)),
        "injection_summary": inj_summary, "elapsed_s": float(time.time() - t_all),
    }
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"[{args.sca} nov17] searched={len(keep_stars):,}, pos_clean={len(pos_clean)}, neg_clean={len(neg_clean)}, scr={len(scr_pos)}")


if __name__ == "__main__":
    main()
