#!/usr/bin/env python3
"""Reproducible diagnostics for the Roman Program 1018 WFI06 & WFI08 slow-brightening search:

  1. Positive-control audit: traces ALL 8 WFI06 events in Skydex slow-events.csv
     (events #2, #6, #11, #21, #23, #29, #36, #38) stage-by-stage through the
     diffphot catalog, gaiaphot.single_events (3-sigma and 6.5-sigma), multi-dither
     balance, interior-bump shortlist cut, and direct L2 stamp vetting.
  2. Dip-vs-bump symmetry control: counts raw and non-edge slow (>= 2 h) positive
     bumps vs negative dips in F146 = 21.4-22.7 across all searched WFI06 & WFI08
     stars (testing whether slow bumps occur at a comparable rate to slow dips).
  3. Periodic-wave vs single-bump model comparison: fits a 1-harmonic sinusoid
     (10-24 h on Nov 29-30; 2-12 h on Nov 17) vs a single positive Gaussian bump
     (same 4 free parameters) on every surviving slow brightening candidate.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.spatial import cKDTree


def to_xyz(ra: np.ndarray, dec: np.ndarray) -> np.ndarray:
    r, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.column_stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)])


def trace_slow_events_controls(
    slow_events_csv: Path,
    run_wfi06: Path,
    bright_wfi06_dir: Path,
    gaiaphot_mod,
) -> pd.DataFrame:
    se = pd.read_csv(slow_events_csv)
    se6 = se[se["detector"] == 6].copy().reset_index(drop=True)
    cat6 = pd.read_parquet(run_wfi06 / "sources.parquet")
    imgs6 = pd.read_parquet(run_wfi06 / "images.parquet").sort_values("epoch").reset_index(drop=True)
    mjd6 = imgs6["mjd_utc"].to_numpy(dtype=np.float64)

    tree6 = cKDTree(to_xyz(cat6["ra"].to_numpy(), cat6["dec"].to_numpy()))
    d, idx = tree6.query(to_xyz(se6["ra_deg"].to_numpy(), se6["dec_deg"].to_numpy()), k=1)
    sep = np.rad2deg(2.0 * np.arcsin(np.clip(d * 0.5, 0.0, 1.0))) * 3600.0
    sids = cat6.iloc[idx]["source_id"].to_numpy(dtype=np.int64)

    b6_raw = pd.read_csv(bright_wfi06_dir / "brightening_candidates.csv")
    b6_dith = pd.read_csv(bright_wfi06_dir / "dither_vetted.csv")
    b6_dt = pd.read_csv(bright_wfi06_dir / "direct_targets.csv")
    b6_dir = pd.read_csv(bright_wfi06_dir / "direct_vetting/direct_vetting_summary.csv")

    pf6 = pq.ParquetFile(run_wfi06 / "flux.parquet")
    want = set(int(s) for s in sids)
    chunks = []
    for rg in range(pf6.num_row_groups):
        df = pf6.read_row_group(rg, columns=["source_id", "epoch", "g_flux", "g_flux_error", "flag"]).to_pandas()
        m = df["source_id"].isin(want)
        if m.any():
            chunks.append(df[m])
    flx6 = pd.concat(chunks, ignore_index=True)

    rows = []
    for i, er in se6.iterrows():
        sid = int(sids[i])
        f146 = 23.90 - 2.5 * np.log10(max(float(cat6.iloc[idx[i]]["ref_flux"]), 1e-6))
        sub_all = flx6[flx6["source_id"] == sid]
        sub = sub_all[sub_all["flag"] == 0].sort_values("epoch")
        t = mjd6[sub["epoch"].to_numpy(int)]
        f = sub["g_flux"].to_numpy(dtype=np.float64)
        e = sub["g_flux_error"].to_numpy(dtype=np.float64)
        p95_med = float((np.percentile(f, 95) - np.median(f)) * 100.0) if len(f) else np.nan

        # Probe exact boxcar SNR even below threshold=6.5
        cols, err_sc = gaiaphot_mod.single_events(
            f, e, np.array([0, len(f)], dtype=np.int64), np.array([0, 1], dtype=np.int64),
            max_width=50, side=0, min_outside=20, threshold=3.0, scale_errors=True, parallel=False,
        )
        pos_mask = cols[4] > 0 if len(cols[0]) else np.array([], dtype=bool)
        if np.any(pos_mask):
            j = int(np.where(pos_mask)[0][np.argmax(cols[5][pos_mask])])
            snr_best = float(cols[5][j])
            w_best = int(cols[2][j])
            st_best = int(cols[1][j])
            dur_best = float((t[min(st_best + w_best - 1, len(t) - 1)] - t[st_best]) * 24.0)
            h_best = float(cols[4][j] * 100.0)
        else:
            snr_best, w_best, dur_best, h_best = np.nan, 0, np.nan, np.nan

        in_raw = b6_raw[b6_raw["source_id"] == sid]
        in_dith = b6_dith[b6_dith["source_id"] == sid]
        in_dt = b6_dt[b6_dt["source_id"] == sid]
        in_dir = b6_dir[b6_dir["source_id"] == sid]

        if len(in_dir):
            outcome = "RECOVERED (all stages incl. direct L2 + visual)"
        elif len(in_raw) == 0:
            outcome = f"LOST at raw 6.5-sigma threshold (boxcar SNR={snr_best:.2f})"
        elif len(in_dith) and not bool(in_dith.iloc[0]["interior_bump"]):
            outcome = "LOST at interior_bump shortlist gate (passed 6.5-sigma + multi-dither)"
        elif len(in_dt) == 0:
            outcome = "LOST at direct_targets shortlist cut"
        else:
            outcome = "LOST at direct vetting"

        rows.append({
            "slow_event_num": int(er["event"]),
            "source_id": sid,
            "sep_arcsec": float(sep[i]),
            "f146_ab": f146,
            "n_clean": int(len(sub)),
            "p95_minus_med_pct": p95_med,
            "boxcar_snr": snr_best,
            "boxcar_height_pct": h_best,
            "boxcar_dur_h": dur_best,
            "passed_raw_6p5": bool(len(in_raw) > 0),
            "n_pos_dithers_2sig": int(in_dith.iloc[0]["n_pos_dithers_2sig"]) if len(in_dith) else 0,
            "dither_balance": float(in_dith.iloc[0]["dither_balance"]) if len(in_dith) else np.nan,
            "interior_bump": bool(in_dith.iloc[0]["interior_bump"]) if len(in_dith) else False,
            "passed_direct_vet": bool(len(in_dir) > 0),
            "prior_in_slow_events": str(er["listed_earlier_by"]),
            "outcome": outcome,
        })
    return pd.DataFrame(rows)


def measure_dip_bump_symmetry(
    run_wfi06: Path,
    run_wfi08: Path,
    gaiaphot_mod,
    f146_min: float = 21.4,
    f146_max: float = 22.7,
) -> pd.DataFrame:
    """Count positive bumps vs negative dips in F146=[21.4, 22.7] using exact one-sided signs."""
    rows = []
    for sca, rdir in (("wfi06", run_wfi06), ("wfi08", run_wfi08)):
        cat = pd.read_parquet(rdir / "sources.parquet").reset_index(drop=True)
        cat["f146"] = 23.90 - 2.5 * np.log10(np.maximum(cat["ref_flux"], 1e-6))
        imgs = pd.read_parquet(rdir / "images.parquet").sort_values("epoch").reset_index(drop=True)
        mjd = imgs["mjd_utc"].to_numpy(dtype=np.float64)
        n_ep = len(mjd)

        in_band = (cat["f146"].to_numpy() >= f146_min) & (cat["f146"].to_numpy() <= f146_max)
        sids_list = cat.loc[in_band, "source_id"].astype(int).to_numpy()
        sid_to_idx = {int(s): i for i, s in enumerate(sids_list)}
        sids_set = set(sid_to_idx.keys())
        nb = len(sids_list)

        flux_m = np.full((nb, n_ep), np.nan, dtype=np.float32)
        err_m = np.full((nb, n_ep), np.nan, dtype=np.float32)
        pf = pq.ParquetFile(rdir / "flux.parquet")
        for rg in range(pf.num_row_groups):
            df = pf.read_row_group(rg, columns=["source_id", "epoch", "g_flux", "g_flux_error", "flag"]).to_pandas()
            m = (df["flag"] == 0) & df["source_id"].isin(sids_set)
            if not m.any():
                continue
            sub = df[m]
            ri = np.fromiter((sid_to_idx[int(s)] for s in sub["source_id"]), dtype=np.int64, count=len(sub))
            ci = sub["epoch"].to_numpy(int)
            flux_m[ri, ci] = sub["g_flux"].to_numpy(np.float32)
            err_m[ri, ci] = sub["g_flux_error"].to_numpy(np.float32)

        ok = np.isfinite(flux_m) & np.isfinite(err_m) & (err_m > 0)
        keep = np.where(ok.sum(axis=1) >= 45)[0]
        ok_k = ok[keep]
        fl_k = flux_m[keep]
        er_k = err_m[keep]
        rc = ok_k.sum(axis=1).astype(np.int64)
        groups = np.zeros(len(keep) + 1, dtype=np.int64)
        np.cumsum(rc, out=groups[1:])
        sb = np.arange(len(keep) + 1, dtype=np.int64)
        ff = fl_k[ok_k].astype(np.float64)
        fe = er_k[ok_k].astype(np.float64)
        fep = np.broadcast_to(np.arange(n_ep, dtype=np.int16), fl_k.shape)[ok_k]

        cols, _ = gaiaphot_mod.single_events(
            ff, fe, groups, sb,
            max_width=50, side=0, min_outside=25, threshold=6.5, scale_errors=True, parallel=True,
        )
        src = cols[0].astype(int)
        st = cols[1].astype(int)
        w = cols[2].astype(int)
        h = cols[4]
        out_c = cols[6]

        pos_stars, neg_stars = set(), set()
        pos_slow_stars, neg_slow_stars = set(), set()
        for s_i, st_i, w_i, h_i, oc_i in zip(src, st, w, h, out_c):
            if w_i < 3 or oc_i >= 4.0:
                continue
            g0, g1 = groups[s_i], groups[s_i + 1]
            dur_h = (mjd[fep[st_i + w_i - 1]] - mjd[fep[st_i]]) * 24.0
            edge = (st_i <= g0 + 1) or (st_i + w_i >= g1 - 1)
            if h_i > 0:
                pos_stars.add(s_i)
                if dur_h >= 2.0 and not edge:
                    pos_slow_stars.add(s_i)
            else:
                neg_stars.add(s_i)
                if dur_h >= 2.0 and not edge:
                    neg_slow_stars.add(s_i)

        rows.append({
            "sca": sca,
            "n_searched_21p4_22p7": int(len(keep)),
            "clean_pos_stars": len(pos_stars),
            "clean_neg_stars": len(neg_stars),
            "slow_nonedge_pos_stars": len(pos_slow_stars),
            "slow_nonedge_neg_stars": len(neg_slow_stars),
        })
    return pd.DataFrame(rows)


def test_wave_vs_bump(
    brightenings_csv: Path,
    direct_dirs: dict[tuple[str, str], Path],
) -> pd.DataFrame:
    """Compare a 1-harmonic periodic wave vs a single positive Gaussian bump (4 params each)."""
    br = pd.read_csv(brightenings_csv)
    cache = {}
    out = []
    for _, r in br.iterrows():
        sid = int(r["source_id"])
        sca = str(r["sca"])
        vis = str(r["discovery_visit"])
        key = (sca, vis)
        if key not in cache:
            cache[key] = pd.read_parquet(direct_dirs[key] / "direct_phot.parquet")
        p = cache[key]
        sub = p[(p["source_id"] == sid) & (p["flag20"] == 0) & np.isfinite(p["flux20_cal"])].sort_values("mjd_mid")
        t = (sub["mjd_mid"].to_numpy(dtype=np.float64) - float(sub["mjd_mid"].iloc[0])) * 24.0
        med = float(np.median(sub["flux20_cal"].to_numpy(dtype=np.float64)))
        y = sub["flux20_cal"].to_numpy(dtype=np.float64) / med
        e = np.clip(sub["err20_cal"].to_numpy(dtype=np.float64) / med, 0.002, None)
        w = 1.0 / (e ** 2)
        span_h = float(t.max() - t.min())

        # 1-harmonic sinusoid over 10-24 h (Nov 29-30) or 2-12 h (Nov 17)
        p_grid = np.linspace(10.0, 24.0, 281) if vis == "nov29" else np.linspace(2.0, 12.0, 201)
        best_cw, best_pw = np.inf, np.nan
        for P in p_grid:
            X = np.column_stack([np.ones_like(t), np.cos(2.0 * np.pi * t / P), np.sin(2.0 * np.pi * t / P)])
            b = np.linalg.lstsq((X.T * w) @ X, (X.T * w) @ y, rcond=None)[0]
            cw = float(np.sum(w * (y - X @ b) ** 2))
            if cw < best_cw:
                best_cw, best_pw = cw, float(P)

        # Single positive Gaussian bump (4 params: c, A>0, t0, sigma)
        best_cb = np.inf
        for t0 in np.linspace(0.5, span_h - 0.5, 40):
            for sig in np.geomspace(0.3, min(5.0, span_h * 0.4), 16):
                g = np.exp(-0.5 * ((t - t0) / sig) ** 2)
                X = np.column_stack([np.ones_like(t), g])
                b = np.linalg.lstsq((X.T * w) @ X, (X.T * w) @ y, rcond=None)[0]
                if b[1] <= 0:
                    continue
                cb = float(np.sum(w * (y - X @ b) ** 2))
                if cb < best_cb:
                    best_cb = cb

        diff = best_cw - best_cb
        out.append({
            "source_id": sid,
            "wave_best_p_h": best_pw,
            "dchi2_wave_minus_bump": diff,
            "wave_fits_comparable": bool(diff <= 4.0),
            "hit_max_width_cap": bool(vis == "nov29" and float(r["dur_h"]) >= 6.25),
        })
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--slow-events", type=Path, required=True)
    ap.add_argument("--run-wfi06", type=Path, required=True)
    ap.add_argument("--run-wfi08", type=Path, required=True)
    ap.add_argument("--bright-wfi06", type=Path, required=True)
    ap.add_argument("--bright-wfi08", type=Path, required=True)
    ap.add_argument("--nov17-wfi06", type=Path, required=True)
    ap.add_argument("--nov17-wfi08", type=Path, required=True)
    ap.add_argument("--brightenings-csv", type=Path, required=True)
    ap.add_argument("--gaiaphot-dir", type=Path, default=None, help="Optional directory containing gaiaphot.so")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    if args.gaiaphot_dir is not None:
        sys.path.insert(0, str(args.gaiaphot_dir))
    import gaiaphot

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ctrl_df = trace_slow_events_controls(args.slow_events, args.run_wfi06, args.bright_wfi06, gaiaphot)
    ctrl_df.to_csv(args.out_dir / "slow_events_8_trace.csv", index=False)
    print("=== 8 WFI06 slow-events.csv POSITIVE CONTROLS ===")
    print(ctrl_df[["slow_event_num", "source_id", "f146_ab", "boxcar_snr", "boxcar_height_pct", "passed_raw_6p5", "interior_bump", "passed_direct_vet", "outcome"]].to_string(index=False))

    sym_df = measure_dip_bump_symmetry(args.run_wfi06, args.run_wfi08, gaiaphot)
    sym_df.to_csv(args.out_dir / "dip_bump_symmetry.csv", index=False)
    print("\n=== SLOW DIP VS SLOW BUMP SYMMETRY (F146 21.4-22.7) ===")
    print(sym_df.to_string(index=False))
    print(f"Combined: {sym_df['n_searched_21p4_22p7'].sum():,} searched | clean pos={sym_df['clean_pos_stars'].sum()} vs neg={sym_df['clean_neg_stars'].sum()} | slow>=2h non-edge pos={sym_df['slow_nonedge_pos_stars'].sum()} vs neg={sym_df['slow_nonedge_neg_stars'].sum()}")

    direct_dirs = {
        ("wfi06", "nov29"): args.bright_wfi06 / "direct_nov29",
        ("wfi08", "nov29"): args.bright_wfi08 / "direct_nov29",
        ("wfi06", "nov17_direct"): args.nov17_wfi06 / "direct_stamps_nov17",
        ("wfi08", "nov17_direct"): args.nov17_wfi08 / "direct_stamps_nov17",
    }
    wave_df = test_wave_vs_bump(args.brightenings_csv, direct_dirs)
    wave_df.to_csv(args.out_dir / "wave_vs_bump.csv", index=False)
    print("\n=== WAVE VS BUMP SUMMARY ===")
    print(wave_df.to_string(index=False))


if __name__ == "__main__":
    main()
