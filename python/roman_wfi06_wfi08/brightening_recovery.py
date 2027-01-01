#!/usr/bin/env python3
"""Synthetic Paczynski FFP injection-recovery benchmark (with automated downstream
light-curve vetting cuts) and real-image diffphot --inject 6.96 h attenuation calibration
for Roman Program 1018 WFI06 & WFI08.

Modes:
  --mode recover      Injects synthetic Paczynski point-lens events (t_E = 0.25..8.0 h,
                      u0 in [0.1, 0.3, 0.5, 0.7]) into real quiet stars from a Nov 29-30
                      diffphot run and evaluates recovery at TWO explicit stages:
                        (1) boxcar detection (gaiaphot.single_events >= 6.5 sigma,
                            width >= 3, >= 2 dithers, outside_chi2 < 4.0)
                        (2) automated multi-dither light-curve vetting (adding
                            n_pos_dithers_2sig >= 2, dither_balance >= 0.35,
                            not edge_touch, not Block-B step artifact)
                      Note: pixel-level dual-aperture (r=1.5/2.0 px), difference-stamp
                      centering, and by-eye cutout inspection are NOT simulated here and
                      must be accounted for separately when interpreting rate limits.
  --mode attenuation  Runs diffphot build-ref --inject + subtract --inject on a 54-frame
                      (6.96 h) fixed-roll slice of real L2 ASDF exposures with 30 Gaussian
                      PSF brightenings (1-5 h) to measure median-reference absorption.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq


def load_diffphot_matrices(run_dir: Path):
    sources = pd.read_parquet(run_dir / "sources.parquet").reset_index(drop=True)
    images = pd.read_parquet(run_dir / "images.parquet").sort_values("epoch").reset_index(drop=True)
    mjd = images["mjd_utc"].to_numpy(dtype=np.float64)
    n_stars, n_ep = len(sources), len(images)

    # Identify pointing blocks (A1/B/A2) and 3-position dither index within each block
    dither_id = np.arange(n_ep, dtype=np.int16) % 3
    # Mark Block B (middle ~7-14.5 h) via epoch fraction or obs_id/time
    th = (mjd - mjd[0]) * 24.0
    block_id = np.where(th < 7.0, 0, np.where(th < 14.5, 1, 2)).astype(np.int8)
    # 6 distinct dither-pointing states (block A vs block B x 3 dither phases)
    dither_state = ((block_id == 1).astype(np.int16) * 3 + dither_id).astype(np.int16)

    sid_to_idx = {int(s): i for i, s in enumerate(sources["source_id"].to_numpy())}
    flux_m = np.full((n_stars, n_ep), np.nan, dtype=np.float32)
    err_m = np.full((n_stars, n_ep), np.nan, dtype=np.float32)
    flag_m = np.full((n_stars, n_ep), -1, dtype=np.int16)

    pf = pq.ParquetFile(run_dir / "flux.parquet")
    for rg in range(pf.num_row_groups):
        df = pf.read_row_group(rg, columns=["source_id", "epoch", "g_flux", "g_flux_error", "flag"]).to_pandas()
        ri = np.fromiter((sid_to_idx.get(int(s), -1) for s in df["source_id"]), dtype=np.int64, count=len(df))
        valid = ri >= 0
        ri = ri[valid]
        ci = df["epoch"].to_numpy(dtype=np.int32)[valid]
        flux_m[ri, ci] = df["g_flux"].to_numpy(dtype=np.float32)[valid]
        err_m[ri, ci] = df["g_flux_error"].to_numpy(dtype=np.float32)[valid]
        flag_m[ri, ci] = df["flag"].to_numpy(dtype=np.int16)[valid]

    return sources, mjd, dither_state, block_id, flux_m, err_m, flag_m


def evaluate_dither_vetting(
    fi: np.ndarray, ei: np.ndarray, epi: np.ndarray,
    start_local: int, width_pts: int, dither_state: np.ndarray, block_id: np.ndarray,
) -> tuple[bool, int, float, bool]:
    """Apply the exact automated multi-dither balance & Block-B step cuts used on real candidates."""
    n = len(fi)
    in_m = np.zeros(n, dtype=bool)
    in_m[start_local : start_local + width_pts] = True
    out_m = ~in_m
    if out_m.sum() < 15 or in_m.sum() < 3:
        return False, 0, 0.0, True

    base = float(np.median(fi[out_m]))
    mad = float(1.4826 * np.median(np.abs(fi[out_m] - base)))
    sig = max(mad, float(np.median(ei[out_m])), 1e-6)

    # Check Block-B pure step artifact: all of Block B uniformly elevated relative to A1 & A2
    b_in = block_id[epi]
    m_a1 = float(np.median(fi[b_in == 0])) if (b_in == 0).sum() >= 5 else base
    m_b = float(np.median(fi[b_in == 1])) if (b_in == 1).sum() >= 5 else base
    m_a2 = float(np.median(fi[b_in == 2])) if (b_in == 2).sum() >= 5 else base
    # Only flag as a pure step artifact if event spans nearly all of Block B (>85% of B epochs)
    # and A1 & A2 agree while B is uniformly shifted
    ev_in_b = int((in_m & (b_in == 1)).sum())
    tot_b = int((b_in == 1).sum())
    step_art = bool(
        tot_b >= 10
        and ev_in_b >= 0.85 * tot_b
        and ev_in_b >= 0.85 * int(in_m.sum())
        and abs(m_a1 - m_a2) < 1.5 * sig
        and (m_b - 0.5 * (m_a1 + m_a2)) > 2.0 * sig
    )

    # Per-dither flux balance inside the event window
    ds = dither_state[epi]
    dith_snrs = []
    dith_means = []
    for d in np.unique(ds[in_m]):
        md = in_m & (ds == d)
        if md.sum() == 0:
            continue
        dm = float(np.mean(fi[md]) - base)
        d_err = sig / math.sqrt(int(md.sum()))
        dith_snrs.append(dm / d_err)
        dith_means.append(dm)

    n_pos_2sig = sum(1 for s in dith_snrs if s >= 2.0)
    if len(dith_means) >= 2:
        s_means = sorted(dith_means, reverse=True)
        dither_balance = float(s_means[1] / max(s_means[0], 1e-9)) if s_means[0] > 0 else 0.0
    else:
        dither_balance = 0.0

    edge_touch = bool((start_local <= 1) or (start_local + width_pts >= n - 1))
    passed = (n_pos_2sig >= 2) and (dither_balance >= 0.35) and (not step_art) and (not edge_touch)
    return passed, n_pos_2sig, dither_balance, step_art


def run_recovery(run_dir: Path, sca: str, out_dir: Path, gaiaphot_mod, seed: int = 20261230):
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    sources, mjd, dither_state, block_id, flux_m, err_m, flag_m = load_diffphot_matrices(run_dir)

    ok = (flag_m == 0) & np.isfinite(flux_m) & np.isfinite(err_m) & (err_m > 0)
    counts = ok.sum(axis=1)
    f146 = 23.90 - 2.5 * np.log10(np.maximum(sources["ref_flux"].to_numpy(dtype=np.float64), 1e-6))

    rng = np.random.default_rng(seed)
    pool = np.where((counts >= int(0.85 * len(mjd))) & (f146 >= 18.5) & (f146 <= 25.0))[0]
    sample_pool = rng.choice(pool, size=min(4000, len(pool)), replace=False)
    quiet = np.array([
        idx for idx in sample_pool
        if 1.4826 * float(np.median(np.abs(flux_m[idx, ok[idx]] - np.median(flux_m[idx, ok[idx]])))) < 0.08
    ], dtype=np.int64)

    te_grid = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    u0_grid = [0.1, 0.3, 0.5, 0.7]
    n_per_cell = 80
    span_d = float(mjd[-1] - mjd[0])

    records = []
    for mode in ("direct_amp", "median_ref_attenuated"):
        t_list, f_list, e_list, ep_list = [], [], [], []
        groups, sources_b = [0], [0]
        meta = []
        k = 0
        for te_h in te_grid:
            te_d = te_h / 24.0
            for u0 in u0_grid:
                for sidx in rng.choice(quiet, size=n_per_cell, replace=True):
                    m_ok = ok[sidx]
                    ti = mjd[m_ok]
                    fi = flux_m[sidx, m_ok].astype(np.float64).copy()
                    ei = err_m[sidx, m_ok].astype(np.float64).copy()
                    epi = np.where(m_ok)[0].astype(np.int16)
                    t0_ev = mjd[0] + float(rng.uniform(0.10, 0.90)) * span_d
                    u = np.hypot(u0, (ti - t0_ev) / te_d)
                    delta = (u * u + 2.0) / (u * np.sqrt(u * u + 4.0)) - 1.0
                    raw_pk = float(np.max(delta))
                    if mode == "median_ref_attenuated":
                        delta = delta - float(np.median(delta))
                    t_list.append(ti)
                    f_list.append(fi + delta)
                    e_list.append(ei)
                    ep_list.append(epi)
                    groups.append(groups[-1] + len(ti))
                    sources_b.append(k + 1)
                    meta.append({
                        "inj_idx": k, "sca": sca, "mode": mode, "te_h": te_h, "u0": u0,
                        "f146": float(f146[sidx]),
                        "retained_frac": float(np.max(delta) / max(raw_pk, 1e-9)),
                    })
                    k += 1

        flat_f = np.concatenate(f_list)
        flat_e = np.concatenate(e_list)
        g_arr = np.asarray(groups, dtype=np.int64)
        s_arr = np.asarray(sources_b, dtype=np.int64)

        cols, _ = gaiaphot_mod.single_events(
            flat_f, flat_e, g_arr, s_arr,
            max_width=50, side=0, min_outside=25, threshold=6.5, scale_errors=True, parallel=True,
        )
        # Keep highest-SNR clean positive trigger per injected curve
        best_ev = {}
        for li, sp, wi, ht, sn, oc in zip(cols[0], cols[1], cols[2], cols[4], cols[5], cols[6]):
            li_i, sp_i, wi_i = int(li), int(sp), int(wi)
            if wi_i < 3 or ht <= 0 or oc >= 4.0:
                continue
            loc_st = sp_i - int(g_arr[li_i])
            n_dith = len(set(dither_state[ep_list[li_i][loc_st : loc_st + wi_i]].tolist()))
            if n_dith < 2:
                continue
            if li_i not in best_ev or sn > best_ev[li_i][0]:
                best_ev[li_i] = (float(sn), loc_st, wi_i)

        det_ids = sorted(best_ev.keys())
        verdict_map = {}
        if det_ids:
            mt = np.concatenate([t_list[j] for j in det_ids])
            mf = np.concatenate([f_list[j] for j in det_ids])
            me = np.concatenate([e_list[j] for j in det_ids])
            mb = [0]
            for j in det_ids:
                mb.append(mb[-1] + len(t_list[j]))
            ms = np.arange(len(det_ids) + 1, dtype=np.int64)
            ml = gaiaphot_mod.microlens(mt, mf, me, np.asarray(mb, dtype=np.int64), ms, gamma=0.0, parallel=True, difference_flux=True)
            for j, r in zip(det_ids, ml):
                verdict_map[j] = r["verdict"] if r is not None else "none"

        for r in meta:
            j = r["inj_idx"]
            if j in best_ev:
                _, loc_st, wi_i = best_ev[j]
                pass_d, nd2, dbal, step_a = evaluate_dither_vetting(
                    f_list[j], e_list[j], ep_list[j], loc_st, wi_i, dither_state, block_id
                )
                r["detected_boxcar"] = True
                r["detected_dither_vetted"] = pass_d
                r["n_pos_dithers_2sig"] = nd2
                r["dither_balance"] = dbal
                r["step_art"] = step_a
                r["ml_verdict"] = verdict_map.get(j, "none")
            else:
                r["detected_boxcar"] = False
                r["detected_dither_vetted"] = False
                r["n_pos_dithers_2sig"] = 0
                r["dither_balance"] = 0.0
                r["step_art"] = False
                r["ml_verdict"] = "missed"
            records.append(r)

    df_out = pd.DataFrame(records)
    df_out.to_csv(out_dir / f"recovery_{sca}_nov29_vetted.csv", index=False)
    for mode, g in df_out.groupby("mode"):
        tbl = g.groupby("te_h").agg(
            n=("detected_boxcar", "count"),
            boxcar=("detected_boxcar", "mean"),
            dither_vetted=("detected_dither_vetted", "mean"),
            lens=("ml_verdict", lambda s: (s == "lens").mean()),
            flare_fp=("ml_verdict", lambda s: (s == "flare").mean()),
        )
        print(f"\n=== {sca} Nov 29-30 recovery ({mode}, {time.time()-t0:.1f}s) ===")
        print(tbl.to_string())


def run_attenuation(raw_dir: Path, run_dir: Path, diffphot_bin: Path, out_dir: Path):
    """Run real-image diffphot --inject 6.96 h attenuation calibration (1-5 h durations)."""
    files = sorted(raw_dir.glob("*.asdf"))[:54]
    assert len(files) == 54, f"Expected 54 ASDF files in {raw_dir}, got {len(files)}"
    imgs = pd.read_parquet(run_dir / "images.parquet").sort_values("epoch").reset_index(drop=True)
    mjd54 = imgs["mjd_utc"].to_numpy(dtype=np.float64)[:54]
    span_h = float((mjd54[-1] - mjd54[0]) * 24.0)
    mid_mjd = 0.5 * (mjd54[0] + mjd54[-1])

    src = pd.read_parquet(run_dir / "sources.parquet")
    pool = src[
        (src["ref_flux"] > 25.0) & (src["ref_flux"] < 150.0)
        & (src["x"] > 300) & (src["x"] < 3788) & (src["y"] > 300) & (src["y"] < 3788)
    ].reset_index(drop=True)
    chosen = []
    for i in np.linspace(0, len(pool) - 1, 200, dtype=int):
        r = pool.iloc[i]
        if all(math.hypot(r["x"] - c["x"], r["y"] - c["y"]) > 40.0 for c in chosen):
            chosen.append(r)
        if len(chosen) == 30:
            break

    out_dir.mkdir(parents=True, exist_ok=True)
    inj_path = out_dir / "inject_54.csv"
    durations_h = [1.0, 2.0, 3.0, 4.0, 5.0]
    lines = []
    for idx, r in enumerate(chosen):
        dur_h = durations_h[idx % len(durations_h)]
        tc = mid_mjd + (((idx // len(durations_h)) - 2.5) * 0.25) / 24.0
        t_start = max(mjd54[0] + 0.15 / 24.0, tc - 0.5 * dur_h / 24.0)
        t_end = min(mjd54[-1] - 0.15 / 24.0, tc + 0.5 * dur_h / 24.0)
        lines.append(f"{r['ra']:.8f},{r['dec']:.8f},{float(r['ref_flux']):.4f},{t_start:.8f},{t_end:.8f}")
    inj_path.write_text("\n".join(lines) + "\n")

    mod_dir, sub_dir = out_dir / "ref_model", out_dir / "run_out"
    for d in (mod_dir, sub_dir):
        if d.exists():
            shutil.rmtree(d)
    fargs = [str(f) for f in files]
    subprocess.run([str(diffphot_bin), "build-ref", "--out", str(mod_dir), "--inject", str(inj_path), *fargs], check=True)
    subprocess.run([
        str(diffphot_bin), "subtract", "--ref-model", str(mod_dir),
        "--dataset", "attenuation-6p96h", "--out", str(sub_dir),
        "--batch-size", "4", "--max-events", "100", "--inject", str(inj_path), *fargs,
    ], check=True)
    print(f"Completed 54-frame ({span_h:.2f} h) real-image attenuation calibration -> {out_dir}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=["recover", "attenuation"], required=True)
    ap.add_argument("--run", type=Path, required=True, help="Nov 29-30 diffphot run directory")
    ap.add_argument("--sca", default="wfi06")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--raw-dir", type=Path, default=None, help="Raw L2 ASDF dir (for --mode attenuation)")
    ap.add_argument("--diffphot-bin", type=Path, default=Path("target/release/diffphot"))
    ap.add_argument("--lib-dir", type=Path, default=None, help="Optional dir containing gaiaphot.so")
    args = ap.parse_args()

    if args.mode == "recover":
        if args.lib_dir is not None:
            sys.path.insert(0, str(args.lib_dir))
        import gaiaphot
        run_recovery(args.run, args.sca, args.out, gaiaphot)
    else:
        assert args.raw_dir is not None, "--raw-dir is required for --mode attenuation"
        run_attenuation(args.raw_dir, args.run, args.diffphot_bin, args.out)


if __name__ == "__main__":
    main()
