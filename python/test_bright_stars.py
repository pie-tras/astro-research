"""Offline fixture tests for bright_stars.py: python -m unittest discover -s python -p test_bright_stars.py"""
import csv
import io
import re
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

import bright_stars as bs

ROOT = Path(__file__).resolve().parent.parent


def transit_id(row, ticks, fov=0, low=1000):
    """Build a synthetic Gaia transit_id with detector row (1..7) and 0.2048 ms ticks."""
    return (int(ticks) << 17) | ((int(fov) & 1) << 15) | ((int(row) & 7) << 12) | (int(low) & 0xFFF)


def write_bright(run, section, transits):
    path = run / "store" / "bright" / "gaia_dr4" / f"{section}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table({"transit_id": pa.array(transits, type=pa.int64())}), path)
    return path


def write_events(run, section, rows):
    path = run / "store" / "events" / "gaia_dr4" / f"{section}.parquet"
    path.parent.mkdir(parents=True, exist_ok=True)
    schema = pa.schema([
        ("event_id", pa.int64()),
        ("source_id", pa.int64()),
        ("kind", pa.string()),
        ("amplitude", pa.float64()),
        ("baseline", pa.float64()),
        ("transit_ids", pa.list_(pa.int64())),
        ("vet_status", pa.string()),
        ("vet_reasons", pa.string()),
    ])
    cols = {field.name: [r[field.name] for r in rows] for field in schema}
    pq.write_table(pa.table(cols, schema=schema), path)
    return path


def run_cli(run_dir, out_path):
    argv, buf = sys.argv, io.StringIO()
    sys.argv = ["bright_stars.py", str(run_dir), "-o", str(out_path)]
    try:
        with redirect_stdout(buf):
            bs.main()
    finally:
        sys.argv = argv
    return buf.getvalue()


class BrightStars(unittest.TestCase):
    def test_constants_match_rust_vet_limits(self):
        """REACH and DEEPEST must stay in sync with crates/gaiaphot/src/vet.rs."""
        vet_rs = (ROOT / "crates" / "gaiaphot" / "src" / "vet.rs").read_text(encoding="utf-8")
        ms_match = re.search(r"bright_ms:\s*([0-9.]+)", vet_rs)
        dip_match = re.search(r"bright_dip:\s*([0-9.]+)", vet_rs)
        self.assertIsNotNone(ms_match)
        self.assertIsNotNone(dip_match)
        self.assertEqual(bs.REACH, int(float(ms_match.group(1)) / 0.2048))
        self.assertAlmostEqual(bs.DEEPEST, float(dip_match.group(1)))

    def test_key_orders_by_row_then_time_and_ignores_fov(self):
        a = transit_id(row=5, ticks=10_000, fov=0, low=10)
        b = transit_id(row=5, ticks=10_000, fov=1, low=999)
        c = transit_id(row=5, ticks=10_001, fov=0, low=0)
        d = transit_id(row=6, ticks=1_000, fov=0, low=0)
        self.assertEqual(bs.key(a), bs.key(b))
        self.assertLess(bs.key(a), bs.key(c))
        self.assertLess(bs.key(c), bs.key(d))
        # Vectorized numpy path agrees with scalar.
        arr = np.array([a, b, c, d], dtype=np.int64)
        self.assertEqual(bs.key(arr).tolist(), [bs.key(x) for x in (a, b, c, d)])

    def test_cross_section_classification_and_boundaries(self):
        base_ticks = 100_000
        bright_s0 = transit_id(row=6, ticks=base_ticks, fov=0, low=111)
        bright_s1 = transit_id(row=3, ticks=base_ticks + 5_000, fov=0, low=222)

        def ev(eid, sid, frac, tids, status="pass", reasons=None, kind="dip"):
            return dict(
                event_id=eid,
                source_id=sid,
                kind=kind,
                amplitude=frac * 1000.0,
                baseline=1000.0,
                transit_ids=tids,
                vet_status=status,
                vet_reasons=reasons,
            )

        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "run"
            out = Path(tmp) / "bright-stars.csv"

            # Section 0 holds a bright star on row 6; section 1 holds one on row 3; section 2 has an empty bright table.
            write_bright(run, "0000", [bright_s0])
            write_bright(run, "0001", [bright_s1])
            write_bright(run, "0002", [])
            # Hidden/staging files must be ignored by [!._]*.parquet.
            write_bright(run, ".staging", [transit_id(row=2, ticks=base_ticks)])
            write_bright(run, "_scratch", [transit_id(row=2, ticks=base_ticks)])

            write_events(run, "0000", [
                # 1. Rejected event (null transit_ids, as written by survey) -> skipped.
                ev(1, 101, -0.04, None, status="reject", reasons="bright_star"),
                # 2. Bright star itself at its own transit_id -> must NOT disturb itself.
                ev(2, 102, -0.04, [bright_s0], status="pass", reasons="one_visit"),
                # 3. Single-row-per-section test happens in section 0002; here test maybe_bright_star cleared.
                ev(3, 103, -0.03, [transit_id(row=2, ticks=base_ticks)], status="unconfirmed", reasons="maybe_bright_star,one_visit"),
                # 4. maybe_bright_star with another reason -> must NOT be cleared.
                ev(4, 104, -0.03, [transit_id(row=2, ticks=base_ticks + 500)], status="unconfirmed", reasons="maybe_bright_star,colour_unclear,one_visit"),
            ])

            write_events(run, "0001", [
                # 5. Cross-section shallow dip in other FOV within REACH -> bright_star.
                ev(5, 201, -0.04, [transit_id(row=6, ticks=base_ticks + 10, fov=1)], status="pass", reasons="one_visit"),
                # 6. Exact REACH tick boundary -> bright_star.
                ev(6, 202, -0.04, [transit_id(row=6, ticks=base_ticks + bs.REACH, fov=0)], status="pass", reasons="one_visit"),
                # 7. One tick outside REACH -> unchanged.
                ev(7, 203, -0.04, [transit_id(row=6, ticks=base_ticks + bs.REACH + 1, fov=0)], status="pass", reasons="one_visit"),
                # 8. Different detector row at exact same time -> unchanged.
                ev(8, 204, -0.04, [transit_id(row=5, ticks=base_ticks, fov=0)], status="pass", reasons="one_visit"),
                # 9. Deep dip (-0.15 <= -DEEPEST) beside bright star -> exempt, unchanged.
                ev(9, 205, -0.15, [transit_id(row=6, ticks=base_ticks + 2, fov=0)], status="pass", reasons="one_visit"),
                # 10. Exact -DEEPEST (-0.10) is NOT > -DEEPEST -> exempt, unchanged.
                ev(10, 206, -0.10, [transit_id(row=6, ticks=base_ticks + 2, fov=0)], status="pass", reasons="one_visit"),
                # 11. Multi-point event with only 1 of 2 transits beside a bright star -> unchanged.
                ev(11, 207, -0.04, [transit_id(row=6, ticks=base_ticks + 3), transit_id(row=6, ticks=base_ticks + 9_000)], status="pass", reasons=None),
                # 12. Multi-point event with ALL transits beside bright stars from different sections -> bright_star.
                ev(12, 208, -0.05, [transit_id(row=6, ticks=base_ticks - 5), transit_id(row=3, ticks=base_ticks + 5_000 + 5)], status="pass", reasons=None),
                # 13. maybe_bright_star that IS beside a cross-section bright star -> bright_star (not cleared).
                ev(13, 209, -0.04, [transit_id(row=6, ticks=base_ticks - 10)], status="unconfirmed", reasons="maybe_bright_star,one_visit"),
            ])

            # Section 0002: single non-rejected event (exercises 1-row reduceat indexing) + hidden event file ignored.
            write_events(run, "0002", [
                ev(14, 301, -0.04, [transit_id(row=3, ticks=base_ticks + 5_000 - 1)], status="pass", reasons="one_visit"),
            ])
            # Section 0003: only rejected events (exercises empty filtered table).
            write_events(run, "0003", [
                ev(15, 401, -0.04, None, status="reject", reasons="busy_star"),
            ])
            write_events(run, ".inprogress", [
                ev(99, 999, -0.04, [transit_id(row=6, ticks=base_ticks)], status="pass", reasons="one_visit"),
            ])

            stdout = run_cli(run, out)
            with out.open(newline="") as f:
                rows = list(csv.DictReader(f))

        by_id = {int(r["event_id"]): r["result"] for r in rows}
        self.assertEqual(
            by_id,
            {
                3: "cleared",
                5: "bright_star",
                6: "bright_star",
                12: "bright_star",
                13: "bright_star",
                14: "bright_star",
            },
        )
        self.assertIn("2 transits of bright stars in 3 sections", stdout)
        self.assertIn("4 of 10 pass events: bright_star", stdout)
        self.assertIn("1 of 3 unconfirmed events: bright_star", stdout)
        self.assertIn("1 of 3 unconfirmed events: cleared", stdout)

    def test_missing_bright_tables_exits_nonzero(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "empty_run"
            out = Path(tmp) / "out.csv"
            with self.assertRaises(SystemExit) as ctx:
                run_cli(run, out)
            self.assertIn("no bright tables", str(ctx.exception))


if __name__ == "__main__":
    unittest.main()
