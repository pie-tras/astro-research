"""Offline fixture tests for quiet_dips.py: python -m unittest discover -s python -p test_quiet_dips.py"""
import csv
import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import quiet_dips as qd


def flux_for_mag(mag):
    return 10.0 ** (0.4 * (qd.G_ZERO - mag))


def make_curves(
    n_visits=24,
    dip_indices=(10, 11, 12),
    depth=0.25,
    bp_depth=None,
    rp_depth=None,
    g_mag=15.0,
    start_day=1760.0,
    step_days=35.0,
    err_frac=0.004,
    scatter_frac=0.0,
    points_per_visit=2,
    seed=7,
):
    """Build synthetic G/BP/RP curves with a clean multi-visit dip."""
    rng = np.random.default_rng(seed)
    bp_depth = depth if bp_depth is None else bp_depth
    rp_depth = depth if rp_depth is None else rp_depth
    dip_set = set(dip_indices)
    visit_times = start_day + np.arange(n_visits, dtype=float) * step_days
    offsets = np.linspace(0.0, 0.08, points_per_visit)

    curves = {}
    for band, base, band_depth in (
        ("G", flux_for_mag(g_mag), depth),
        ("BP", flux_for_mag(g_mag + 0.4), bp_depth),
        ("RP", flux_for_mag(g_mag - 0.3), rp_depth),
    ):
        t_list, f_list, e_list = [], [], []
        for idx, tv in enumerate(visit_times):
            scale = 1.0 - band_depth if idx in dip_set else 1.0
            noise = rng.normal(0.0, scatter_frac * base) if scatter_frac > 0 else 0.0
            for dt in offsets:
                t_list.append(tv + dt)
                f_list.append(base * scale + noise)
                e_list.append(base * err_frac)
        curves[band] = (np.array(t_list), np.array(f_list), np.array(e_list))
    when = visit_times[dip_indices[len(dip_indices) // 2]]
    return curves, when, visit_times


def write_section(run, section, events_rows, curves_by_source):
    epath = run / "store" / "events" / "gaia_dr4" / f"{section}.parquet"
    mpath = run / "store" / "measurements" / "gaia_dr4" / f"{section}.parquet"
    epath.parent.mkdir(parents=True, exist_ok=True)
    mpath.parent.mkdir(parents=True, exist_ok=True)

    eschema = pa.schema([
        ("source_id", pa.int64()),
        ("kind", pa.string()),
        ("time_peak", pa.float64()),
        ("snr", pa.float64()),
        ("vet_status", pa.string()),
        ("vet_reasons", pa.string()),
    ])
    ecols = {f.name: [r[f.name] for r in events_rows] for f in eschema}
    pq.write_table(pa.table(ecols, schema=eschema), epath)

    m_sid, m_band, m_t, m_f, m_e = [], [], [], [], []
    for sid, curves in curves_by_source.items():
        for band, (t, f, e) in curves.items():
            m_sid.extend([sid] * len(t))
            m_band.extend([band] * len(t))
            m_t.extend(t.tolist())
            m_f.extend(f.tolist())
            m_e.extend(e.tolist())
    mschema = pa.schema([
        ("source_id", pa.int64()),
        ("band", pa.string()),
        ("time", pa.float64()),
        ("flux", pa.float64()),
        ("flux_err", pa.float64()),
    ])
    pq.write_table(
        pa.table({"source_id": m_sid, "band": m_band, "time": m_t, "flux": m_f, "flux_err": m_e}, schema=mschema),
        mpath,
    )
    return epath, mpath


def run_cli(args):
    argv, buf = sys.argv, io.StringIO()
    sys.argv = ["quiet_dips.py", *args]
    try:
        with redirect_stdout(buf):
            qd.main()
    finally:
        sys.argv = argv
    return buf.getvalue()


class Visits(unittest.TestCase):
    def test_groups_within_half_day_and_filters_invalid(self):
        t = np.array([100.0, 100.1, 100.2, 105.0, 105.1, np.nan])
        f = np.array([10.0, 14.0, np.nan, 20.0, 30.0, 15.0])
        e = np.array([1.0, 2.0, 1.0, 1.0, 0.0, 1.0])
        vt, vf, ve = qd.visits(t, f, e)
        self.assertEqual(len(vt), 2)
        # First visit: weights 1 and 0.25 -> weighted mean (10 + 3.5) / 1.25 = 10.8.
        self.assertAlmostEqual(vt[0], (100.0 * 1.0 + 100.1 * 0.25) / 1.25)
        self.assertAlmostEqual(vf[0], 10.8)
        self.assertAlmostEqual(ve[0], 1.25**-0.5)
        # Second visit: second point has err == 0 and is filtered out.
        self.assertAlmostEqual(vt[1], 105.0)
        self.assertAlmostEqual(vf[1], 20.0)
        self.assertAlmostEqual(ve[1], 1.0)

    def test_empty_input(self):
        vt, vf, ve = qd.visits(np.array([1.0]), np.array([np.nan]), np.array([1.0]))
        self.assertEqual((len(vt), len(vf), len(ve)), (0, 0, 0))


class Examine(unittest.TestCase):
    def test_strong_and_weak_dips_pass(self):
        curves, when, vt = make_curves(dip_indices=(10, 11, 12), depth=0.25, g_mag=15.0)
        row, why = qd.examine(curves, when)
        self.assertIsNone(why)
        self.assertEqual(row["grade"], "strong")
        self.assertEqual(row["visits"], 3)
        self.assertAlmostEqual(row["g_mag"], 15.0, places=3)
        self.assertAlmostEqual(row["depth"], 0.25, places=3)
        self.assertAlmostEqual(row["bp_ratio"], 1.0, places=2)
        self.assertAlmostEqual(row["rp_ratio"], 1.0, places=2)
        self.assertAlmostEqual(row["days_low"], vt[12] - vt[10], places=1)
        self.assertAlmostEqual(row["days_at_most"], vt[13] - vt[9], places=1)

        curves_w, when_w, _ = make_curves(dip_indices=(10, 11), depth=0.20, step_days=5.0)
        row_w, why_w = qd.examine(curves_w, when_w)
        self.assertIsNone(why_w)
        self.assertEqual(row_w["grade"], "weak")
        self.assertEqual(row_w["visits"], 2)

    def test_single_colour_band_is_sufficient(self):
        curves, when, _ = make_curves(dip_indices=(10, 11, 12), depth=0.25)
        # Drop BP completely; RP still confirms the dip.
        curves["BP"] = (np.array([]), np.array([]), np.array([]))
        row, why = qd.examine(curves, when)
        self.assertIsNone(why)
        self.assertTrue(np.isnan(row["bp_ratio"]))
        self.assertAlmostEqual(row["rp_ratio"], 1.0, places=2)

    def test_rejection_reasons(self):
        # few visits (total)
        curves, when, _ = make_curves(n_visits=10, dip_indices=(4, 5))
        self.assertEqual(qd.examine(curves, when), (None, "few visits"))

        # few visits (enough total, too few outside the dip)
        curves, when, _ = make_curves(n_visits=14, dip_indices=(5, 6, 7), step_days=10.0)
        self.assertEqual(qd.examine(curves, when), (None, "few visits"))

        # faint
        curves, when, _ = make_curves(g_mag=19.2)
        self.assertEqual(qd.examine(curves, when), (None, "faint"))

        # not low
        curves, _, vt = make_curves(dip_indices=(10, 11, 12))
        self.assertEqual(qd.examine(curves, vt[2]), (None, "not low"))

        # at the end (start and end)
        curves, when, _ = make_curves(dip_indices=(0, 1, 2))
        self.assertEqual(qd.examine(curves, when), (None, "at the end"))
        curves, when, _ = make_curves(dip_indices=(21, 22, 23))
        self.assertEqual(qd.examine(curves, when), (None, "at the end"))

        # one visit (single low visit, and two visits < 1 day apart)
        curves, when, _ = make_curves(dip_indices=(10,))
        self.assertEqual(qd.examine(curves, when), (None, "one visit"))
        curves, when, _ = make_curves(n_visits=24, dip_indices=(10, 11), step_days=0.7)
        self.assertEqual(qd.examine(curves, when), (None, "one visit"))

        # long (> 200 days)
        curves, when, _ = make_curves(dip_indices=(6, 7, 8, 9, 10, 11, 12), step_days=40.0)
        self.assertEqual(qd.examine(curves, when), (None, "long"))

        # first months (t[a] < 1735)
        curves, when, _ = make_curves(start_day=1600.0, dip_indices=(2, 3, 4), step_days=20.0)
        self.assertEqual(qd.examine(curves, when), (None, "first months"))

        # shallow (< min_depth=0.08, yet > 3 * noise)
        curves, when, _ = make_curves(depth=0.05, err_frac=0.002)
        self.assertEqual(qd.examine(curves, when), (None, "shallow"))

        # not quiet (scatter outside too high relative to depth)
        curves, when, _ = make_curves(depth=0.12, scatter_frac=0.025, seed=11)
        self.assertEqual(qd.examine(curves, when), (None, "not quiet"))

        # other dips (single low point outside the dip)
        curves, when, _ = make_curves(depth=0.25)
        t, f, e = curves["G"]
        f = f.copy()
        f[2] *= 0.80  # 20% drop on one point outside the dip
        curves["G"] = (t, f, e)
        self.assertEqual(qd.examine(curves, when), (None, "other dips"))

        # too fast (large flux swing within a single low visit)
        curves, when, _ = make_curves(depth=0.25, points_per_visit=2)
        t, f, e = curves["G"]
        f = f.copy()
        f[2 * 10] *= 1.15
        f[2 * 10 + 1] *= 0.85
        curves["G"] = (t, f, e)
        self.assertEqual(qd.examine(curves, when), (None, "too fast"))

        # other changes (too many rising stray visits outside)
        curves, when, _ = make_curves(n_visits=24, depth=0.25)
        t, f, e = curves["G"]
        f = f.copy()
        for idx in (3, 4):
            f[2 * idx : 2 * idx + 2] *= 1.15
        curves["G"] = (t, f, e)
        self.assertEqual(qd.examine(curves, when), (None, "other changes"))

        # drift (baseline shifts in last mission third without failing quiet or strays)
        curves, when, _ = make_curves(n_visits=24, depth=0.40, err_frac=0.002)
        t, f, e = curves["G"]
        f = f.copy()
        f[-16:] *= 1.09
        curves["G"] = (t, f, e)
        self.assertEqual(qd.examine(curves, when), (None, "drift"))

        # colour (BP depth far below G depth)
        curves, when, _ = make_curves(depth=0.25, bp_depth=0.02, rp_depth=0.25)
        self.assertEqual(qd.examine(curves, when), (None, "colour"))

        # no colour (neither BP nor RP covers the dip)
        curves, when, _ = make_curves(depth=0.25)
        curves["BP"] = (np.array([]), np.array([]), np.array([]))
        curves["RP"] = (np.array([]), np.array([]), np.array([]))
        self.assertEqual(qd.examine(curves, when), (None, "no colour"))

    def test_nonfinite_time_and_inf_err_ignored(self):
        curves, when, _ = make_curves(dip_indices=(10, 11, 12), depth=0.25, g_mag=15.0)
        t, f, e = curves["G"]
        # NaN time with low flux and +inf error outside the dip must be ignored cleanly.
        curves["G"] = (
            np.append(t, [np.nan, t[2] + 0.01]),
            np.append(f, [f[0] * 0.5, f[0] * 0.5]),
            np.append(e, [e[0], np.inf]),
        )
        row, why = qd.examine(curves, when)
        self.assertIsNone(why)
        self.assertEqual(row["grade"], "strong")

    def test_unsorted_g_band_sorted_in_visits_and_catches_fast_swing(self):
        curves, when, vt = make_curves(dip_indices=(10, 11, 12), depth=0.25, points_per_visit=1)
        t, f, e = curves["G"]
        base_f, base_e = float(f[11]), float(e[11])
        mask = np.ones(len(t), dtype=bool)
        mask[11] = False
        # Unsorted pair 1.4 d apart must be sorted in visits() and split into two separate dip visits (4 total).
        curves_split = dict(curves)
        curves_split["G"] = (
            np.insert(t[mask], 11, [vt[11] + 0.7, vt[11] - 0.7]),
            np.insert(f[mask], 11, [base_f, base_f]),
            np.insert(e[mask], 11, [base_e, base_e]),
        )
        row, why = qd.examine(curves_split, when)
        self.assertIsNone(why)
        self.assertEqual(row["grade"], "strong")
        self.assertEqual(row["visits"], 4)

        # Unsorted pair within < 0.5 d with a large flux swing (mean stays at 0.75 * usual) must be caught as "too fast".
        usual = base_f / 0.75
        curves_fast = dict(curves)
        curves_fast["G"] = (
            np.insert(t[mask], 11, [vt[11] + 0.08, vt[11]]),
            np.insert(f[mask], 11, [usual, usual * 0.5]),
            np.insert(e[mask], 11, [base_e, base_e]),
        )
        self.assertEqual(qd.examine(curves_fast, when), (None, "too fast"))


class EndToEnd(unittest.TestCase):
    def test_section_and_cli_ranking_and_filters(self):
        strong_c, strong_t, strong_vt = make_curves(dip_indices=(10, 11, 12), depth=0.30, g_mag=14.5)
        weak_c, weak_t, _ = make_curves(dip_indices=(10, 11), depth=0.20, g_mag=15.5)
        one_visit_c, one_visit_t, _ = make_curves(dip_indices=(10,), depth=0.30)

        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            out = Path(tmp) / "dips.csv"

            # Section 0000: strong (with a decoy lower-SNR dip at a non-dip time), weak, one-visit fail, rejected, brightening.
            write_section(
                run,
                "0000",
                [
                    dict(source_id=1001, kind="dip", time_peak=float(strong_vt[2]), snr=8.0, vet_status="pass", vet_reasons=""),
                    dict(source_id=1001, kind="dip", time_peak=float(strong_t), snr=25.0, vet_status="pass", vet_reasons=""),
                    dict(source_id=1002, kind="dip", time_peak=float(weak_t), snr=15.0, vet_status="unconfirmed", vet_reasons="colour_unclear"),
                    dict(source_id=1003, kind="dip", time_peak=float(one_visit_t), snr=18.0, vet_status="pass", vet_reasons="one_visit"),
                    dict(source_id=1004, kind="dip", time_peak=float(strong_t), snr=30.0, vet_status="reject", vet_reasons="bright_star"),
                    dict(source_id=1005, kind="brightening", time_peak=float(strong_t), snr=30.0, vet_status="pass", vet_reasons=""),
                ],
                {1001: strong_c, 1002: weak_c, 1003: one_visit_c, 1004: strong_c, 1005: strong_c},
            )
            # Section 0001: no non-rejected dips at all.
            write_section(
                run,
                "0001",
                [dict(source_id=2001, kind="dip", time_peak=float(strong_t), snr=20.0, vet_status="reject", vet_reasons="busy_star")],
                {2001: strong_c},
            )
            # Section 0002: unfinished (events file only, no measurements file) -> skipped cleanly.
            epath_unfin = run / "store" / "events" / "gaia_dr4" / "0002.parquet"
            pq.write_table(
                pa.table({
                    "source_id": pa.array([3001], type=pa.int64()),
                    "kind": pa.array(["dip"]),
                    "time_peak": pa.array([float(strong_t)]),
                    "snr": pa.array([20.0]),
                    "vet_status": pa.array(["pass"]),
                    "vet_reasons": pa.array([""]),
                }),
                epath_unfin,
            )
            # Hidden staging file -> ignored.
            write_section(
                run,
                ".staging",
                [dict(source_id=9999, kind="dip", time_peak=float(strong_t), snr=99.0, vet_status="pass", vet_reasons="")],
                {9999: strong_c},
            )

            stdout = run_cli([str(run), "-o", str(out), "--threads", "1"])
            with out.open(newline="") as f:
                rows = list(csv.DictReader(f))

        self.assertEqual([(int(r["source_id"]), r["grade"], r["section"]) for r in rows], [
            (1001, "strong", "0000"),
            (1002, "weak", "0000"),
        ])
        self.assertIn("2 sections, 3 stars with a dip", stdout)
        self.assertIn("1 strong, 1 weak", stdout)

    def test_empty_result_writes_header_and_no_sections_errors(self):
        from contextlib import redirect_stderr

        one_visit_c, one_visit_t, _ = make_curves(dip_indices=(10,), depth=0.30)
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            out = Path(tmp) / "dips.csv"
            write_section(
                run,
                "0000",
                [dict(source_id=1003, kind="dip", time_peak=float(one_visit_t), snr=18.0, vet_status="pass", vet_reasons="one_visit")],
                {1003: one_visit_c},
            )
            run_cli([str(run), "-o", str(out), "--threads", "1"])
            self.assertEqual(out.read_text().strip(), "source_id")

            empty_run = Path(tmp) / "empty"
            err = io.StringIO()
            with redirect_stderr(err), self.assertRaises(SystemExit) as ctx:
                run_cli([str(empty_run), "-o", str(out), "--threads", "1"])
            self.assertEqual(ctx.exception.code, 2)
            self.assertIn("no finished sections", err.getvalue())


if __name__ == "__main__":
    unittest.main()
