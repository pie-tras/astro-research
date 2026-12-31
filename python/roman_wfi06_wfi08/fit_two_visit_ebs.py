#!/usr/bin/env python3
"""Joint two-visit harmonic period fitter, cycle-alias enumerator, and out-of-sample
Nov 17 predictor for Roman Program 1018 WFI06 & WFI08 eclipsing binary candidates.

For each candidate:
  1. Converts both Nov 29-30 (diffphot) and Nov 17 (direct L2 forced-aperture)
     mid-exposure UTC MJDs to a common BJD_TDB time scale.
  2. Fits a 3-harmonic model to Nov 29-30 alone to find p_nov29_d and chi2_nov29_min
     (and checks 6 harmonics at 2*P for unequal minima).
  3. Performs a dense joint frequency scan (+/- 8%, step 1 / (50 * dT)) fitting a shared
     harmonic shape + per-visit baseline offset across Nov 29-30 and Nov 17 together,
     with per-visit error scaling (sqrt(max(chi2_nu_min, 1))).
  4. Reports the exact Nov 29-30 chi-squared penalty (raw and scaled) of p_joint_d
     relative to p_nov29_d, enumerates all distinct cycle-alias local minima within
     delta_chi2_joint <= 9 and <= 25, and evaluates 2*p_joint_d (6 harmonics) to flag
     likely contact binaries (P_dip < 4.9 h) and unequal-minima systems.
  5. Evaluates out-of-sample Nov 17 prediction (verify.py convention): fits the
     harmonic template strictly to Nov 29-30 alone and scores Nov 17 with a single
     additive offset (both at p_joint_d and at 2*p_joint_d).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
import astropy.units as u


GEOCENTER = EarthLocation.from_geocentric(0.0 * u.m, 0.0 * u.m, 0.0 * u.m)


def mjd_utc_to_bjd_tdb(mjd_utc: np.ndarray, ra_deg: float, dec_deg: float) -> np.ndarray:
    """Convert MJD_UTC mid-exposure times to BJD_TDB (as MJD = BJD - 2400000.5)."""
    t = Time(mjd_utc, format="mjd", scale="utc", location=GEOCENTER)
    coord = SkyCoord(ra_deg * u.deg, dec_deg * u.deg, frame="icrs")
    ltt = t.light_travel_time(coord, kind="barycentric")
    return (t.tdb + ltt).mjd


def design_matrix(t: np.ndarray, period: float, nharm: int) -> np.ndarray:
    ph = (t / period) % 1.0
    cols = [np.ones_like(ph)]
    for k in range(1, nharm + 1):
        ang = 2.0 * np.pi * k * ph
        cols.append(np.cos(ang))
        cols.append(np.sin(ang))
    return np.column_stack(cols)


def fit_wls(X: np.ndarray, y: np.ndarray, w: np.ndarray) -> tuple[np.ndarray, float]:
    XtW = X.T * w
    beta = np.linalg.lstsq(XtW @ X + 1e-10 * np.eye(X.shape[1]), XtW @ y, rcond=None)[0]
    res = y - X @ beta
    return beta, float(np.sum(w * res * res))


def fit_joint_shared(
    t29: np.ndarray, y29: np.ndarray, w29: np.ndarray,
    t17: np.ndarray, y17: np.ndarray, w17: np.ndarray,
    period: float, nharm: int,
) -> tuple[np.ndarray, float, float, float]:
    X29 = design_matrix(t29, period, nharm)
    X17 = design_matrix(t17, period, nharm)
    n29, n17 = len(t29), len(t17)
    X = np.zeros((n29 + n17, 2 + 2 * nharm), dtype=np.float64)
    X[:n29, 0] = 1.0
    X[n29:, 1] = 1.0
    X[:n29, 2:] = X29[:, 1:]
    X[n29:, 2:] = X17[:, 1:]
    y = np.concatenate([y29, y17])
    w = np.concatenate([w29, w17])
    beta, chi2_tot = fit_wls(X, y, w)
    r29 = y29 - X[:n29] @ beta
    r17 = y17 - X[n29:] @ beta
    return beta, chi2_tot, float(np.sum(w29 * r29 * r29)), float(np.sum(w17 * r17 * r17))


def score_out_of_sample(
    t29: np.ndarray, y29: np.ndarray, w29: np.ndarray,
    t17: np.ndarray, y17: np.ndarray, w17: np.ndarray,
    period: float, nharm: int,
) -> tuple[float, float]:
    """Fit harmonic template strictly on Nov 29-30 alone; predict Nov 17 with 1 additive offset."""
    X29 = design_matrix(t29, period, nharm)
    beta29, _ = fit_wls(X29, y29, w29)
    pred17 = design_matrix(t17, period, nharm) @ beta29
    mu17 = float(np.sum(w17 * y17) / np.sum(w17))
    off17 = float(np.sum(w17 * (y17 - pred17)) / np.sum(w17))
    chi2_const = float(np.sum(w17 * (y17 - mu17) ** 2))
    chi2_mod = float(np.sum(w17 * (y17 - (pred17 + off17)) ** 2))
    r = float(np.corrcoef(y17, pred17)[0, 1]) if (np.std(y17) > 1e-9 and np.std(pred17) > 1e-9) else 0.0
    return r, chi2_const - chi2_mod


def load_visit_photometry(
    candidates: pd.DataFrame,
    run_wfi06: Path,
    run_wfi08: Path,
    nov17_wfi06: Path,
    nov17_wfi08: Path,
):
    runs = {"wfi06": run_wfi06, "wfi08": run_wfi08}
    nov17s = {"wfi06": nov17_wfi06, "wfi08": nov17_wfi08}
    mjd29_map, f29_map, p17_map = {}, {}, {}

    for sca in ("wfi06", "wfi08"):
        want = set(candidates.loc[candidates["sca"] == sca, "source_id"].astype(int))
        if not want:
            continue
        im = pd.read_parquet(runs[sca] / "images.parquet").sort_values("epoch").reset_index(drop=True)
        mjd29_map[sca] = im["mjd_utc"].to_numpy(dtype=np.float64)

        pf = pq.ParquetFile(runs[sca] / "flux.parquet")
        chunks = []
        for rg in range(pf.num_row_groups):
            df = pf.read_row_group(rg, columns=["source_id", "epoch", "g_flux", "g_flux_error", "flag"]).to_pandas()
            m = df["source_id"].isin(want) & (df["flag"] == 0)
            if m.any():
                chunks.append(df[m])
        f29_map[sca] = pd.concat(chunks, ignore_index=True)

        p17 = pd.read_parquet(nov17s[sca])
        p17_map[sca] = p17[
            p17["source_id"].isin(want) & (p17["flag20"] == 0) & np.isfinite(p17["flux20_cal"])
        ].copy()

    return mjd29_map, f29_map, p17_map


def fit_all_candidates(
    candidates: pd.DataFrame,
    run_wfi06: Path,
    run_wfi08: Path,
    nov17_wfi06: Path,
    nov17_wfi08: Path,
    max_dchi2_nov29_scaled: float = 25.0,
) -> pd.DataFrame:
    mjd29_map, f29_map, p17_map = load_visit_photometry(
        candidates, run_wfi06, run_wfi08, nov17_wfi06, nov17_wfi08
    )

    out_rows = []
    for _, row in candidates.iterrows():
        sca = str(row["sca"])
        sid = int(row["source_id"])
        ra = float(row["ra"])
        dec = float(row["dec"])
        p_seed = float(row["dip_period"])

        s29 = f29_map[sca][f29_map[sca]["source_id"] == sid].sort_values("epoch")
        t29_utc = mjd29_map[sca][s29["epoch"].to_numpy(dtype=int)]
        t29 = mjd_utc_to_bjd_tdb(t29_utc, ra, dec)
        y29 = s29["g_flux"].to_numpy(dtype=np.float64)
        e29 = np.clip(s29["g_flux_error"].to_numpy(dtype=np.float64), 0.003, None)
        w29_raw = 1.0 / (e29 ** 2)

        s17 = p17_map[sca][p17_map[sca]["source_id"] == sid].sort_values("mjd_mid")
        t17 = mjd_utc_to_bjd_tdb(s17["mjd_mid"].to_numpy(dtype=np.float64), ra, dec)
        med17 = float(np.median(s17["flux20_cal"].to_numpy(dtype=np.float64)))
        y17 = s17["flux20_cal"].to_numpy(dtype=np.float64) / med17
        e17 = np.clip(s17["err20_cal"].to_numpy(dtype=np.float64) / med17, 0.003, None)
        w17_raw = 1.0 / (e17 ** 2)

        # Dense frequency scan covering +/- 8% around the single-dip period p_seed
        f_lo = 1.0 / (p_seed * 1.08)
        f_hi = 1.0 / (p_seed * 0.92)
        dt_span = float(t29.max() - t17.min())
        dt_mid = float(np.median(t29) - np.median(t17))
        df_step = 1.0 / (50.0 * dt_span)
        freqs = np.arange(f_lo, f_hi + df_step, df_step)

        # Step 1: Single-visit fits (3 harmonics) to establish true per-visit minimum & error scale
        c29_raw = np.empty(len(freqs), dtype=np.float64)
        c17_raw = np.empty(len(freqs), dtype=np.float64)
        for i, f in enumerate(freqs):
            P = 1.0 / f
            _, c29_raw[i] = fit_wls(design_matrix(t29, P, 3), y29, w29_raw)
            _, c17_raw[i] = fit_wls(design_matrix(t17, P, 3), y17, w17_raw)

        i29_min = int(np.argmin(c29_raw))
        p_nov29 = float(1.0 / freqs[i29_min])
        c29_min = float(c29_raw[i29_min])
        c17_min = float(np.min(c17_raw))

        # Inflate errors by sqrt(max(chi2_nu_min, 1)) so neither visit dominates artificially
        dof29 = max(len(t29) - 7, 1)
        dof17 = max(len(t17) - 7, 1)
        nu29 = max(c29_min / dof29, 1.0)
        nu17 = max(c17_min / dof17, 1.0)
        w29_sc = w29_raw / nu29
        w17_sc = w17_raw / nu17

        # Step 2: Joint two-visit fit (shared 3-harmonic template + per-visit constant offset)
        cjt_sc = np.empty(len(freqs), dtype=np.float64)
        for i, f in enumerate(freqs):
            _, cjt_sc[i], _, _ = fit_joint_shared(t29, y29, w29_sc, t17, y17, w17_sc, 1.0 / f, 3)

        # Require candidate period to also remain consistent with Nov 29-30 alone
        dchi2_29_sc_grid = (c29_raw - c29_min) / nu29
        valid = dchi2_29_sc_grid <= max_dchi2_nov29_scaled
        if not np.any(valid):
            valid = np.ones(len(freqs), dtype=bool)
        masked_cjt = np.where(valid, cjt_sc, np.inf)
        ijt = int(np.argmin(masked_cjt))

        # Fine local refinement around best joint frequency
        f_ref = np.linspace(freqs[ijt] - 2.0 * df_step, freqs[ijt] + 2.0 * df_step, 81)
        cjt_ref = np.array([
            fit_joint_shared(t29, y29, w29_sc, t17, y17, w17_sc, 1.0 / f, 3)[1]
            for f in f_ref
        ])
        iref = int(np.argmin(cjt_ref))
        p_joint = float(1.0 / f_ref[iref])
        cjt_min = float(cjt_ref[iref])

        # Exact single-visit chi2s at p_joint
        _, c29_at_jt = fit_wls(design_matrix(t29, p_joint, 3), y29, w29_raw)
        _, c17_at_jt = fit_wls(design_matrix(t17, p_joint, 3), y17, w17_raw)
        dchi2_29_raw = float(c29_at_jt - c29_min)
        dchi2_29_sc = float(dchi2_29_raw / nu29)
        dchi2_17_sc = float((c17_at_jt - c17_min) / nu17)

        mu17 = float(np.sum(w17_raw * y17) / np.sum(w17_raw))
        c17_const_raw = float(np.sum(w17_raw * (y17 - mu17) ** 2))
        dchi2_17_indep = float((c17_const_raw - c17_at_jt) / nu17)

        # Step 3: Enumerate distinct cycle-alias local minima (separated by >= 0.5 / dt_mid)
        min_df_sep = 0.5 / dt_mid
        loc_min = [
            i for i in range(1, len(freqs) - 1)
            if cjt_sc[i] <= cjt_sc[i - 1] and cjt_sc[i] <= cjt_sc[i + 1]
        ]
        loc_min.sort(key=lambda idx: cjt_sc[idx])
        kept_f = [1.0 / p_joint]
        aliases_9 = []
        aliases_25 = []
        for idx in loc_min:
            f_c = float(freqs[idx])
            if any(abs(f_c - kf) < min_df_sep for kf in kept_f):
                continue
            dc = float(cjt_sc[idx] - cjt_min)
            if dc <= 25.0:
                # Locally refine each alias period
                fa_ref = np.linspace(f_c - 1.5 * df_step, f_c + 1.5 * df_step, 31)
                ca_ref = [fit_joint_shared(t29, y29, w29_sc, t17, y17, w17_sc, 1.0 / fa, 3)[1] for fa in fa_ref]
                ia = int(np.argmin(ca_ref))
                dc_ref = float(ca_ref[ia] - cjt_min)
                p_alias = float(1.0 / fa_ref[ia])
                kept_f.append(float(fa_ref[ia]))
                if dc_ref <= 9.0:
                    aliases_9.append((p_alias, dc_ref))
                if dc_ref <= 25.0:
                    aliases_25.append((p_alias, dc_ref))

        # Step 4: Verify.py-style out-of-sample Nov 17 prediction (template from Nov 29-30 alone)
        r17_oos, dc17_oos_raw = score_out_of_sample(t29, y29, w29_raw, t17, y17, w17_raw, p_joint, 3)
        dc17_oos_sc = float(dc17_oos_raw / nu17)
        r17_oos_2p, dc17_oos_2p_raw = score_out_of_sample(t29, y29, w29_raw, t17, y17, w17_raw, 2.0 * p_joint, 6)
        r17_from_nov29_only, _ = score_out_of_sample(t29, y29, w29_raw, t17, y17, w17_raw, p_nov29, 3)

        # Step 5: 2P (6 harmonics) joint check for unequal minima
        _, cjt_2p_sc, _, _ = fit_joint_shared(t29, y29, w29_sc, t17, y17, w17_sc, 2.0 * p_joint, 6)
        _, c29_2p_at_jt = fit_wls(design_matrix(t29, 2.0 * p_joint, 6), y29, w29_raw)
        dchi2_2p_gain_sc = float(cjt_min - cjt_2p_sc)

        # Format alias list (periods within dchi2_joint_scaled <= 25, sorted by dchi2)
        alias_str = ";".join(f"{pa:.6f}(+{dc:.1f})" for pa, dc in aliases_25)
        likely_2x = bool(p_joint * 24.0 < 4.9 or dchi2_2p_gain_sc > 25.0)

        out_rows.append({
            "source_id": sid,
            "sca": sca,
            "ra": ra,
            "dec": dec,
            "ab_mag": float(row["ab_mag"]),
            "p_nov29_d": p_nov29,
            "p_joint_d": p_joint,
            "p_orb_2x_d": 2.0 * p_joint,
            "likely_2x_orbital": likely_2x,
            "dchi2_nov29_raw": dchi2_29_raw,
            "dchi2_nov29_scaled": dchi2_29_sc,
            "nu_nov29": nu29,
            "dchi2_nov17_scaled": dchi2_17_sc,
            "dchi2_17_indep_scaled": dchi2_17_indep,
            "r17_oos": r17_oos,
            "dchi2_17_oos_raw": dc17_oos_raw,
            "dchi2_17_oos_scaled": dc17_oos_sc,
            "r17_oos_2p": r17_oos_2p,
            "r17_from_nov29_only": r17_from_nov29_only,
            "dchi2_2p_gain_scaled": dchi2_2p_gain_sc,
            "n_aliases_dchi9": len(aliases_9),
            "n_aliases_dchi25": len(aliases_25),
            "alias_periods_d": alias_str,
            "n17": int(len(t17)),
            "dip_snr": float(row["dip_snr"]),
            "dip_depth": float(row["dip_depth"]),
            "nov17_dip": float(row["nov17_dip"]),
            "prior_status": str(row["prior_status"]),
            "min_prior_sep_arcsec": float(row["min_prior_sep_arcsec"]),
        })

    return pd.DataFrame(out_rows).sort_values(["sca", "r17_oos"], ascending=[True, False]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in-csv", type=Path, required=True, help="Input EB candidate CSV")
    ap.add_argument("--run-wfi06", type=Path, required=True, help="diffphot run directory for WFI06 Nov 29-30")
    ap.add_argument("--run-wfi08", type=Path, required=True, help="diffphot run directory for WFI08 Nov 29-30")
    ap.add_argument("--nov17-wfi06", type=Path, required=True, help="Direct L2 Nov 17 parquet for WFI06")
    ap.add_argument("--nov17-wfi08", type=Path, required=True, help="Direct L2 Nov 17 parquet for WFI08")
    ap.add_argument("--out-csv", type=Path, required=True, help="Output jointly-fitted CSV")
    args = ap.parse_args()

    cands = pd.read_csv(args.in_csv)
    res = fit_all_candidates(cands, args.run_wfi06, args.run_wfi08, args.nov17_wfi06, args.nov17_wfi08)
    args.out_csv.parent.mkdir(parents=True, exist_ok=True)
    res.to_csv(args.out_csv, index=False)

    print(f"Wrote {len(res)} jointly-fitted EBs -> {args.out_csv}")
    print(f"  dchi2_nov29_raw:    median={res['dchi2_nov29_raw'].median():.2f}, >9: {(res['dchi2_nov29_raw']>9).sum()}, >25: {(res['dchi2_nov29_raw']>25).sum()}, max={res['dchi2_nov29_raw'].max():.2f}")
    print(f"  dchi2_nov29_scaled: median={res['dchi2_nov29_scaled'].median():.2f}, >9: {(res['dchi2_nov29_scaled']>9).sum()}, >25: {(res['dchi2_nov29_scaled']>25).sum()}, max={res['dchi2_nov29_scaled'].max():.2f}")
    print(f"  r17_oos (3h):       min={res['r17_oos'].min():.3f}, median={res['r17_oos'].median():.3f}, max={res['r17_oos'].max():.3f}")
    print(f"  dchi2_17_oos_sc:    min={res['dchi2_17_oos_scaled'].min():.1f}, median={res['dchi2_17_oos_scaled'].median():.1f}")
    print(f"  r17_from_nov29_only: >=0.5: {(res['r17_from_nov29_only']>=0.5).sum()}/{len(res)}, median={res['r17_from_nov29_only'].median():.3f}")
    print(f"  aliases (dchi<=9):  >=1 for {(res['n_aliases_dchi9']>=1).sum()}/{len(res)}; (dchi<=25): >=1 for {(res['n_aliases_dchi25']>=1).sum()}/{len(res)}")
    print(f"  p_joint < 4.9 h:    {(res['p_joint_d']*24 < 4.9).sum()}/{len(res)} (median {res['p_joint_d'].median()*24:.2f} h)")
    print(f"  likely_2x_orbital:  {res['likely_2x_orbital'].sum()}/{len(res)} (2P gain > 25: {(res['dchi2_2p_gain_scaled']>25).sum()})")


if __name__ == "__main__":
    main()
