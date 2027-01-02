"""Offline unit and end-to-end tests for python/bulge_vet.py."""

from __future__ import annotations

import contextlib
import io
import json
import math
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

import bulge_vet as bv


class TestCoordinateAndTimeHelpers(unittest.TestCase):
    def test_sexagesimal_and_negative_zero_dec(self) -> None:
        ra = bv.parse_ra_scalar("17:48:00.00")
        self.assertAlmostEqual(ra, 267.0, places=9)
        self.assertAlmostEqual(bv.parse_ra_scalar("00 00 00.24"), 0.001, places=9)
        self.assertAlmostEqual(bv.parse_dec_scalar("-00:12:34.5"), -(12 / 60 + 34.5 / 3600), places=9)
        self.assertAlmostEqual(bv.parse_dec_scalar("-29:30:00.0"), -29.5, places=9)
        self.assertTrue(math.isnan(bv.parse_ra_scalar("25:00:00")))
        self.assertTrue(math.isnan(bv.parse_dec_scalar("-95:00:00")))

    def test_time_normalization_gaia_mjd_jd(self) -> None:
        mjd = np.array([bv.GAIA_EPOCH_MJD + 6250.25])
        gaia = np.array([6250.25])
        jd = np.array([bv.JD_MJD_OFFSET + bv.GAIA_EPOCH_MJD + 6250.25])
        np.testing.assert_allclose(bv.normalize_time_to_gaia_days(mjd, col_name="mjd_utc"), gaia)
        np.testing.assert_allclose(bv.normalize_time_to_gaia_days(gaia, col_name="time"), gaia)
        np.testing.assert_allclose(bv.normalize_time_to_gaia_days(jd, col_name="jd"), gaia)


class TestCatalogParsing(unittest.TestCase):
    def test_ogle_ident_with_companion_period_table_and_comments(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            ident = d / "ident.dat"
            ident.write_text(
                "\n".join(
                    [
                        "# OGLE-IV bulge test catalog",
                        "",
                        "  ; another comment",
                        "OGLE-BLG-RRLYR-00001  RRab  17:52:09.60  -29:42:00.0  BLG500.01.1234",
                        "OGLE-BLG-RRLYR-00002  17:52:10.00  -29:42:05.0  RRc  0.31234",
                        "OGLE-BLG-RRLYR-00003  RRd   268.050000   -29.705000",
                        "OGLE-BLG-ECL-00004    0.85432  17:52:12.00  -29:42:10.0",
                        "BADLINE_TOO_SHORT 123",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            # Standard OGLE companion table: ID I_mag V_mag Period ...
            (d / "rrlyr.dat").write_text(
                "\n".join(
                    [
                        "# companion table",
                        "OGLE-BLG-RRLYR-00001  16.234  -  0.5432100  0.000001  6000.1  0.85",
                        "OGLE-BLG-RRLYR-00003  17.010  18.220  0.4120000",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            df = bv.load_ogle_catalog(ident, "ogle_rrlyr")
            self.assertEqual(len(df), 4)
            by_name = df.set_index("name")

            r1 = by_name.loc["OGLE-BLG-RRLYR-00001"]
            self.assertAlmostEqual(r1["ra"], (17 + 52 / 60 + 9.6 / 3600) * 15.0, places=6)
            self.assertAlmostEqual(r1["dec"], -(29 + 42 / 60), places=6)
            self.assertEqual(r1["var_type"], "RRab")
            self.assertAlmostEqual(r1["period_d"], 0.54321, places=7)
            self.assertAlmostEqual(r1["mag"], 16.234, places=3)
            self.assertEqual(r1["catalog"], "ogle_rrlyr")

            r2 = by_name.loc["OGLE-BLG-RRLYR-00002"]
            self.assertEqual(r2["var_type"], "RRc")
            self.assertAlmostEqual(r2["period_d"], 0.31234, places=5)

            r3 = by_name.loc["OGLE-BLG-RRLYR-00003"]
            self.assertAlmostEqual(r3["ra"], 268.05, places=6)
            self.assertAlmostEqual(r3["dec"], -29.705, places=6)
            self.assertEqual(r3["var_type"], "RRd")
            self.assertAlmostEqual(r3["period_d"], 0.412, places=6)

            r4 = by_name.loc["OGLE-BLG-ECL-00004"]
            self.assertEqual(r4["var_type"], "ECL")  # inferred from OGLE-BLG-ECL prefix
            self.assertAlmostEqual(r4["period_d"], 0.85432, places=5)

    def test_vvv_vivace_vsx_csv_tsv_parquet_aliases_and_empty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)

            # VizieR-style TSV with comments, unit row, dashed separator, sexagesimal RA/Dec
            vsx_tsv = d / "vsx.tsv"
            vsx_tsv.write_text(
                "\n".join(
                    [
                        "# VizieR whole table export",
                        "Name\tRAJ2000\tDEJ2000\tType\tPeriod",
                        "string\thms\tdms\tchar\td",
                        "----\t---\t---\t----\t------",
                        "V1234 Sgr\t17:52:00.00\t-29:42:00.0\tEA\t1.2345",
                        "V5678 Sgr\t268.012345\t-29.710000\tRRAB\t0.512",
                    ]
                )
                + "\n",
                encoding="utf-8",
            )
            df_vsx = bv.load_catalog(bv.parse_catalog_spec(f"{vsx_tsv}:vsx"))
            self.assertEqual(len(df_vsx), 2)
            self.assertEqual(df_vsx.iloc[0]["name"], "V1234 Sgr")
            self.assertEqual(df_vsx.iloc[0]["var_type"], "EA")
            self.assertAlmostEqual(df_vsx.iloc[0]["ra"], 268.0, places=6)
            self.assertAlmostEqual(df_vsx.iloc[0]["period_d"], 1.2345, places=6)

            # VVV/VIVACE CSV with case-insensitive aliases & missing optional columns
            vvv_csv = d / "vivace_sample.csv"
            vvv_csv.write_text(
                "STAR_ID,_RAJ2000,_DEJ2000,CLASSIFICATION,KS_MAG\n"
                "VVV-001,268.0005,-29.7005,EW,14.8\n",
                encoding="utf-8",
            )
            df_vvv = bv.load_catalog(bv.parse_catalog_spec(str(vvv_csv)))
            self.assertEqual(len(df_vvv), 1)
            self.assertEqual(df_vvv.iloc[0]["catalog"], "vivace")
            self.assertEqual(df_vvv.iloc[0]["var_type"], "EW")
            self.assertTrue(math.isnan(df_vvv.iloc[0]["period_d"]))
            self.assertAlmostEqual(df_vvv.iloc[0]["mag"], 14.8, places=6)

            # Parquet table with source_id, ra, dec, type, period
            pq_path = d / "cat.parquet"
            pd.DataFrame(
                {
                    "source_id": [101, 102],
                    "ra": [268.1, 268.2],
                    "dec": [-29.5, -29.6],
                    "Type": ["M", "SR"],
                    "P": [210.0, 95.5],
                }
            ).to_parquet(pq_path, index=False)
            df_pq = bv.load_catalog(bv.parse_catalog_spec(f"{pq_path}:vvv:vvv_pq"))
            self.assertEqual(len(df_pq), 2)
            self.assertEqual(df_pq.iloc[0]["name"], "101")
            self.assertEqual(df_pq.iloc[0]["catalog"], "vvv_pq")
            self.assertAlmostEqual(df_pq.iloc[1]["period_d"], 95.5, places=6)

            # Empty CSV and comment-only file
            empty_csv = d / "empty.csv"
            empty_csv.write_text("ra,dec,name\n", encoding="utf-8")
            self.assertTrue(bv.load_catalog(bv.parse_catalog_spec(str(empty_csv))).empty)
            comment_only = d / "comments.dat"
            comment_only.write_text("# empty OGLE file\n\n", encoding="utf-8")
            self.assertTrue(bv.load_ogle_catalog(comment_only, "ogle").empty)


class TestSphericalAndProperMotionMatching(unittest.TestCase):
    def test_ra_wraparound_and_pole_safety(self) -> None:
        cat_df = pd.DataFrame(
            {
                "name": ["WRAP_STAR", "POLE_STAR"],
                "ra": [359.9999, 10.0],
                "dec": [-29.0, -89.9999],
                "var_type": ["RRab", "LPV"],
                "period_d": [0.55, 300.0],
                "pm_ra": [np.nan, np.nan],
                "pm_dec": [np.nan, np.nan],
                "ref_epoch": [np.nan, np.nan],
                "mag": [16.0, 14.0],
                "catalog": ["test", "test"],
            }
        )
        spec = bv.CatalogSpec(path=Path("mem"), fmt="generic", label="test")
        cand_ra = np.array([0.0001, 190.0])  # opposite side across RA=0 and across south pole
        cand_dec = np.array([-29.0, -89.9999])
        cand_xyz = bv.radec_to_unit(cand_ra, cand_dec)

        # True separation at dec=-29 for delta_RA=0.0002 deg is ~0.63".
        # True separation across south pole for dec=-89.9999 is 0.0002 deg = 0.72".
        res, stats = bv.match_known_variables(
            cand_xyz,
            np.array([True, True]),
            [(spec, cat_df)],
            radius_arcsec=1.0,
            target_epoch=None,
        )
        self.assertEqual(res["known_var_name"], ["WRAP_STAR", "POLE_STAR"])
        self.assertAlmostEqual(res["known_var_sep_arcsec"][0], 0.0002 * 3600.0 * math.cos(math.radians(-29.0)), delta=1e-3)
        self.assertAlmostEqual(res["known_var_sep_arcsec"][1], 0.72, delta=1e-3)
        self.assertEqual(stats[0]["matches"], 2)

    def test_proper_motion_propagation_11_years(self) -> None:
        # Star at (268.0, -29.7) at epoch 2016.0 moving (+200, -150) mas/yr.
        # Over 11.0 yr -> (+2.2", -1.65"), total shift ~2.75" (well outside 1.0" radius).
        ra0, dec0 = 268.0, -29.7
        pm_ra, pm_dec = 200.0, -150.0
        ref_ep, target_ep = 2016.0, 2027.0
        ra_2027, dec_2027 = bv.propagate_radec(
            np.array([ra0]),
            np.array([dec0]),
            np.array([pm_ra]),
            np.array([pm_dec]),
            np.array([ref_ep]),
            target_ep,
        )
        cat_df = pd.DataFrame(
            {
                "name": ["FAST_VAR", "NO_PM_VAR"],
                "ra": [ra0, 268.01],
                "dec": [dec0, -29.7],
                "var_type": ["CV", "EW"],
                "period_d": [0.08, 0.35],
                "pm_ra": [pm_ra, np.nan],
                "pm_dec": [pm_dec, np.nan],
                "ref_epoch": [ref_ep, np.nan],
                "mag": [19.0, 17.5],
                "catalog": ["vvv", "vvv"],
            }
        )
        spec = bv.CatalogSpec(path=Path("mem"), fmt="vvv", label="vvv")
        cands_xyz = bv.radec_to_unit(
            np.array([ra_2027[0], ra0, 268.01]),
            np.array([dec_2027[0], dec0, -29.7]),
        )

        # With target_epoch=2027.0: matches propagated position, NOT old 2016.0 position; row without PM stays put.
        res_prop, stats_prop = bv.match_known_variables(
            cands_xyz, np.array([True, True, True]), [(spec, cat_df)], radius_arcsec=1.0, target_epoch=2027.0
        )
        self.assertEqual(res_prop["known_var_name"], ["FAST_VAR", None, "NO_PM_VAR"])
        self.assertLess(res_prop["known_var_sep_arcsec"][0], 0.01)
        self.assertEqual(stats_prop[0]["proper_motion_propagated"], 1)

        # Without target_epoch: matches old 2016.0 position, NOT 2027.0 position.
        res_raw, _ = bv.match_known_variables(
            cands_xyz, np.array([True, True, True]), [(spec, cat_df)], radius_arcsec=1.0, target_epoch=None
        )
        self.assertEqual(res_raw["known_var_name"], [None, "FAST_VAR", "NO_PM_VAR"])


class TestMoverMatching(unittest.TestCase):
    def test_track_interpolation_and_time_coincidence(self) -> None:
        # Asteroid moves linearly from (268.0000, -29.7000) at t=6250.0 to (268.0020, -29.7020) at t=6250.4.
        # At t=6250.2 it passes through (268.0010, -29.7010).
        times = np.array([6250.0, 6250.4])
        xyz = bv.radec_to_unit(np.array([268.0000, 268.0020]), np.array([-29.7000, -29.7020]))
        track = bv.MoverTrack(event_id="9001", times=times, xyz=xyz)

        # 0: coincident with interpolated midpoint at t=6250.2 (0" away)
        # 1: exact same pixel as t=6250.0 detection, but 4 days later -> must NOT match
        # 2: endpoint at t=6250.4, candidate at t=6252.0 with te=1.0 d (pad=max(0.5, 2.0)=2.0 d) -> matches
        # 3: endpoint at t=6250.4, candidate at t=6253.0 with te=1.0 d (outside pad=2.0 d) -> must NOT match
        # 4: exact same pixel, missing timestamp -> must NOT fabricate coincidence
        cand_xyz = bv.radec_to_unit(
            np.array([268.0010, 268.0000, 268.0020, 268.0020, 268.0000]),
            np.array([-29.7010, -29.7000, -29.7020, -29.7020, -29.7000]),
        )
        cand_time = np.array([6250.2, 6254.0, 6252.0, 6253.0, np.nan])
        cand_te = np.array([np.nan, np.nan, 1.0, 1.0, np.nan])

        res = bv.match_moving_objects(
            cand_xyz,
            np.ones(5, dtype=bool),
            cand_time,
            cand_te,
            [track],
            radius_arcsec=1.5,
            dt_days=0.5,
            time_pad_days=0.5,
        )
        self.assertEqual(res["mover_event_id"], ["9001", None, "9001", None, None])
        self.assertLess(res["mover_sep_arcsec"][0], 0.05)
        self.assertAlmostEqual(res["mover_dt_days"][0], 0.0, places=9)
        self.assertAlmostEqual(res["mover_dt_days"][2], 1.6, places=6)

    def test_zero_movers(self) -> None:
        cand_xyz = bv.radec_to_unit(np.array([268.0]), np.array([-29.7]))
        res = bv.match_moving_objects(
            cand_xyz,
            np.array([True]),
            np.array([6250.0]),
            np.array([np.nan]),
            [],
            radius_arcsec=1.5,
            dt_days=0.5,
            time_pad_days=0.5,
        )
        self.assertEqual(res["mover_event_id"], [None])
        self.assertTrue(np.isnan(res["mover_sep_arcsec"][0]))


class TestEndToEndCLI(unittest.TestCase):
    def test_vet_end_to_end_all_four_statuses_and_summary_json(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            run = root / "run"
            run.mkdir()

            # Synthetic Roman bulge run (Gaia-epoch TDB days around 2027-02-15 ~ 6250).
            t0_ep = 6250.0
            images = pd.DataFrame(
                {
                    "epoch": np.array([0, 1, 2, 3], dtype=np.int32),
                    "name": ["img0", "img1", "img2", "img3"],
                    "time": np.array([t0_ep, t0_ep + 0.2, t0_ep + 0.4, t0_ep + 5.0]),
                    "mjd_utc": np.array([t0_ep, t0_ep + 0.2, t0_ep + 0.4, t0_ep + 5.0]) + bv.GAIA_EPOCH_MJD,
                    "used": [True, True, True, True],
                }
            )
            images.to_parquet(run / "images.parquet", index=False)

            # 5 candidate sources:
            # 1: pass (clean star, stationary)
            # 2: known_variable (matches OGLE RRab)
            # 3: moving_object (coincident with interpolated track at t0+0.2)
            # 4: known_variable+moving_object (matches VVV var at 2027.1 AND mover at t0+0.4)
            # 5: pass (sits on mover pixel at t0+5.0, well past mover [t0, t0+0.4])
            sources = pd.DataFrame(
                {
                    "source_id": np.array([1, 2, 3, 4, 5], dtype=np.int64),
                    "ra": [268.0000, 268.0100, 268.0210, 268.0220, 268.0200],
                    "dec": [-29.7000, -29.7000, -29.7010, -29.7020, -29.7000],
                    "x": [100.0, 200.0, 300.0, 310.0, 290.0],
                    "y": [100.0, 200.0, 300.0, 310.0, 290.0],
                    "ref_flux": [100.0] * 5,
                }
            )
            sources.to_parquet(run / "sources.parquet", index=False)

            # Moving event 7777 crosses (268.0200,-29.7000) -> (268.0220,-29.7020) over epochs 0..2.
            # Epoch 3 is far away and marked detected=False (extrapolated non-detection).
            events = pd.DataFrame(
                {
                    "event_id": np.array([7777, 8888], dtype=np.int64),
                    "kind": ["moving", "variable"],
                    "ra": [268.0210, 268.0100],
                    "dec": [-29.7010, -29.7000],
                    "peak_epoch": np.array([1, 0], dtype=np.int32),
                    "source_id": pd.array([pd.NA, 2], dtype="Int64"),
                }
            )
            events.to_parquet(run / "events.parquet", index=False)

            event_epochs = pd.DataFrame(
                {
                    "event_id": np.array([7777, 7777, 7777], dtype=np.int64),
                    "epoch": np.array([0, 2, 3], dtype=np.int32),
                    "time": np.array([t0_ep, t0_ep + 0.4, t0_ep + 5.0]),
                    "mjd_utc": np.array([t0_ep, t0_ep + 0.4, t0_ep + 5.0]) + bv.GAIA_EPOCH_MJD,
                    "ra": [268.0200, 268.0220, 268.0200],
                    "dec": [-29.7000, -29.7020, -29.7000],
                    "detected": [True, True, False],
                    "flag": np.array([0, 0, 0], dtype=np.int32),
                }
            )
            event_epochs.to_parquet(run / "event_epochs.parquet", index=False)

            # lenses.parquet (no ra/dec; joins onto sources.parquet)
            lenses_path = root / "lenses.parquet"
            lenses = pd.DataFrame(
                {
                    "source_id": np.array([1, 2, 3, 4, 5], dtype=np.int64),
                    "verdict": ["lens", "lens", "lens", "lens", "lens"],
                    "t0": [t0_ep + 0.2, t0_ep + 0.2, t0_ep + 0.2, t0_ep + 0.4, t0_ep + 5.0],
                    "te": [0.1, 0.1, 0.1, 0.1, 0.1],
                    "u0": [0.2, 0.3, 0.1, 0.25, 0.4],
                }
            )
            lenses.to_parquet(lenses_path, index=False)

            # OGLE ident.dat + companion rrlyr.dat matching source 2 (268.0100, -29.7000)
            # 268.0100 deg = 17h 52m 02.40s, -29.7000 deg = -29:42:00.0
            ogle_dir = root / "ogle_rrlyr"
            ogle_dir.mkdir()
            ident_path = ogle_dir / "ident.dat"
            ident_path.write_text(
                "# OGLE bulge\nOGLE-BLG-RRLYR-99999  RRab  17:52:02.40  -29:42:00.0  BLG501.01.99\n",
                encoding="utf-8",
            )
            (ogle_dir / "rrlyr.dat").write_text(
                "OGLE-BLG-RRLYR-99999  16.10  17.30  0.57891\n",
                encoding="utf-8",
            )

            # VVV CSV matching source 4 after PM propagation 2016.1 -> 2027.1 (11.0 yr)
            # Offset at 2016.1 so that +100 mas/yr RA*, +100 mas/yr Dec lands on source 4.
            ra4_2016, dec4_2016 = bv.propagate_radec(
                np.array([268.0220]),
                np.array([-29.7020]),
                np.array([100.0]),
                np.array([100.0]),
                np.array([2027.1]),
                2016.1,
            )
            vvv_path = root / "vvv.csv"
            vvv_path.write_text(
                "id,ra,dec,type,period,pmra,pmdec,ref_epoch\n"
                f"VVV-BLG-42,{ra4_2016[0]:.9f},{dec4_2016[0]:.9f},EW,0.34,100.0,100.0,2016.1\n",
                encoding="utf-8",
            )

            out_pq = root / "vetted.parquet"
            summary_json = root / "summary.json"
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = bv.main(
                    [
                        "vet",
                        "--candidates",
                        str(lenses_path),
                        "--run",
                        str(run),
                        "--catalog",
                        f"{ident_path}:ogle:ogle_rrlyr",
                        "--catalog",
                        f"{vvv_path}:vvv",
                        "--target-epoch",
                        "2027.1",
                        "--out",
                        str(out_pq),
                        "--summary-json",
                        str(summary_json),
                    ]
                )
            self.assertEqual(rc, 0)

            tbl = pq.read_table(out_pq)
            for col in bv.ADDED_COLUMNS:
                self.assertIn(col, tbl.column_names)
            res = tbl.to_pandas().set_index("source_id")
            self.assertEqual(res.loc[1, "bulge_vet_status"], "pass")
            self.assertEqual(res.loc[2, "bulge_vet_status"], "known_variable")
            self.assertEqual(res.loc[3, "bulge_vet_status"], "moving_object")
            self.assertEqual(res.loc[4, "bulge_vet_status"], "known_variable+moving_object")
            self.assertEqual(res.loc[5, "bulge_vet_status"], "pass")

            # Verify metadata & true nulls in Parquet.
            self.assertEqual(res.loc[2, "known_var_name"], "OGLE-BLG-RRLYR-99999")
            self.assertEqual(res.loc[2, "known_var_catalog"], "ogle_rrlyr")
            self.assertAlmostEqual(res.loc[2, "known_var_period_d"], 0.57891, places=5)
            self.assertEqual(res.loc[3, "mover_event_id"], "7777")
            self.assertEqual(res.loc[4, "known_var_name"], "VVV-BLG-42")
            self.assertEqual(res.loc[4, "mover_event_id"], "7777")
            self.assertTrue(tbl.column("known_var_name")[0].as_py() is None)
            self.assertTrue(tbl.column("mover_event_id")[0].as_py() is None)
            self.assertTrue(tbl.column("bulge_vet_reasons")[0].as_py() is None)

            summary = json.loads(summary_json.read_text(encoding="utf-8"))
            self.assertEqual(summary["candidates"], 5)
            self.assertEqual(
                summary["counts"],
                {
                    "pass": 2,
                    "known_variable": 1,
                    "moving_object": 1,
                    "known_variable+moving_object": 1,
                },
            )
            self.assertEqual(summary["movers_loaded"], 1)

            # Also test events.parquet input using peak_epoch -> images.parquet mapping & CSV output.
            out_csv = root / "events_vetted.csv"
            with contextlib.redirect_stdout(io.StringIO()):
                rc2 = bv.main(
                    [
                        "vet",
                        "--candidates",
                        str(run / "events.parquet"),
                        "--run",
                        str(run),
                        "--catalog",
                        f"{ident_path}:ogle",
                        "--out",
                        str(out_csv),
                    ]
                )
            self.assertEqual(rc2, 0)
            ev_res = pd.read_csv(out_csv).set_index("event_id")
            self.assertEqual(ev_res.loc[7777, "bulge_vet_status"], "moving_object")
            self.assertEqual(ev_res.loc[8888, "bulge_vet_status"], "known_variable")

            # Also test standalone --movers CSV with mjd_utc column + photdata Events time_peak input.
            movers_csv = root / "movers.csv"
            movers_csv.write_text(
                "mover_id,ra,dec,mjd_utc\n"
                f"M1,268.0000,-29.7000,{t0_ep + bv.GAIA_EPOCH_MJD}\n",
                encoding="utf-8",
            )
            phot_events = root / "phot_events.parquet"
            pd.DataFrame(
                {
                    "event_id": [501, 502],
                    "ra": [268.0000, 268.0000],
                    "dec": [-29.7000, -29.7000],
                    "time_peak": [t0_ep, t0_ep + 3.0],
                }
            ).to_parquet(phot_events, index=False)
            out_phot = root / "phot_vetted.parquet"
            with contextlib.redirect_stdout(io.StringIO()):
                rc3 = bv.main(
                    [
                        "vet",
                        "--candidates",
                        str(phot_events),
                        "--movers",
                        str(movers_csv),
                        "--out",
                        str(out_phot),
                    ]
                )
            self.assertEqual(rc3, 0)
            pr = pq.read_table(out_phot).to_pandas().set_index("event_id")
            self.assertEqual(pr.loc[501, "bulge_vet_status"], "moving_object")
            self.assertEqual(pr.loc[501, "mover_event_id"], "M1")
            self.assertEqual(pr.loc[502, "bulge_vet_status"], "pass")

    def test_fetch_whole_catalog_and_cache(self) -> None:
        seen_urls: list[str] = []

        class FakeResp:
            def __init__(self, body: bytes) -> None:
                self._buf = io.BytesIO(body)

            def read(self, n: int = -1) -> bytes:
                return self._buf.read(n)

            def __enter__(self) -> "FakeResp":
                return self

            def __exit__(self, *args: object) -> bool:
                return False

        def fake_urlopen(req: object, timeout: int = 120) -> FakeResp:
            url = req.full_url  # type: ignore[attr-defined]
            seen_urls.append(url)
            if url.endswith("ident.dat"):
                return FakeResp(b"OGLE-BLG-RRLYR-00001 RRab 17:52:00.00 -29:42:00.0\n")
            if url.endswith("rrlyr.dat"):
                return FakeResp(b"OGLE-BLG-RRLYR-00001 16.0 17.0 0.5\n")
            raise bv.urllib.error.HTTPError(url, 404, "Not Found", None, None)  # type: ignore[arg-type]

        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch.object(bv.urllib.request, "urlopen", side_effect=fake_urlopen):
                with contextlib.redirect_stdout(io.StringIO()):
                    rc = bv.main(["fetch", "--out", tmp, "--source", "ogle", "--ogle-collections", "rrlyr"])
                self.assertEqual(rc, 0)
                first_count = len(seen_urls)
                self.assertGreaterEqual(first_count, 2)
                for u in seen_urls:
                    self.assertIn("ftp.astrouw.edu.pl/ogle/ogle4/OCVS/blg/rrlyr/", u)
                    self.assertNotIn("ra=", u.lower())
                    self.assertNotIn("dec=", u.lower())
                # Second call uses cache for existing files (ident.dat, rrlyr.dat).
                seen_urls.clear()
                with contextlib.redirect_stdout(io.StringIO()):
                    rc2 = bv.main(["fetch", "--out", tmp, "--source", "ogle", "--ogle-collections", "rrlyr"])
                self.assertEqual(rc2, 0)
                self.assertTrue(all(not u.endswith(("ident.dat", "rrlyr.dat")) for u in seen_urls))


if __name__ == "__main__":
    unittest.main()
