"""Offline tests of precovery.py and decam_relay.py: python python/test_precovery.py"""
import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np
import pandas as pd

import decam_relay
import precovery as p

T0 = 61399.0
TRUE = np.array([0.0, 0.0, 1 / 39.7, 6.0e-5, 2.5e-5, -1e-6])  # the frame of Body: outwards is towards (35.8, -6.45)


def arc(error=0.0, seed=1):
    """Eight positions over four days from a place near the Earth, of an orbit that Body is then asked for."""
    t = np.linspace(T0 - 2, T0 + 2, 8)
    a, d = np.radians(35.8), np.radians(-6.45)
    out, east = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)]), np.array([-np.sin(a), np.cos(a), 0])
    axes = np.array([east, np.cross(out, east), out])
    r, v = np.array([[TRUE[0], TRUE[1], 1]]) / TRUE[2] @ axes, TRUE[None, 3:] / TRUE[2] @ axes
    where = p.blanco(t)
    far = np.linalg.norm(r[0] - where.mean(0))
    rows, rng = [], np.random.default_rng(seed)
    for x, o in zip(t, where):
        y = p.kepler(r, v, np.array([x - t.mean()])) - o
        y = p.kepler(r, v, np.array([x - t.mean() - (np.linalg.norm(y) - far) / p.LIGHT])) - o
        y = (y / np.linalg.norm(y))[0]
        rows.append((x, np.degrees(np.arctan2(y[1], y[0])) + rng.normal(0, error) / 3600, np.degrees(np.arcsin(y[2])) + rng.normal(0, error) / 3600, 5.0, *o))
    return pd.DataFrame(rows, columns=["mjd_utc", "ra_deg", "dec_deg", "error_mas", "roman_x_au", "roman_y_au", "roman_z_au"]), r, v


def season(maps, weight=2.0):
    """A Season of one image per night, 200 pixels wide, without files."""
    s = object.__new__(p.Season)
    n, size = len(maps), maps[0].shape[0]
    s.centre, s.year, s.px = (35.8, -6.45), 2025, 0.25
    s.maps = np.concatenate([np.rint(m * 10).astype("i1").ravel() for m in maps])
    s.meta = np.array([(-size // 2, -size // 2, size, size, k * size * size) for k in range(n)], np.int64)
    s.weight, s.fwhm = np.full(n, weight, "f4"), [1.0] * n
    s.t, s.first, s.night = T0 + np.arange(n), np.arange(n + 1), np.arange(n)
    return s


class Orbits(unittest.TestCase):
    def test_kepler_goes_round(self):
        r, v = np.array([[30.0, 5, 2]]), np.array([[-0.0005, 0.0029, 0.0004]])
        e = p.elements(r, v)
        period = 2 * np.pi * np.sqrt(e.a[0] ** 3 / p.GM)
        np.testing.assert_allclose(p.kepler(r, v, np.array([period])), r, atol=1e-6)
        half = p.elements(p.kepler(r, v, np.array([period / 3])), (p.kepler(r, v, np.array([period / 3 + 1])) - p.kepler(r, v, np.array([period / 3 - 1]))) / 2)
        np.testing.assert_allclose(half[["a", "e", "i", "node", "peri"]], e[["a", "e", "i", "node", "peri"]], rtol=1e-4)

    def test_tangent_and_back(self):
        x = np.array([-3000.0, 0, 4000]), np.array([2500.0, 0, -100])
        np.testing.assert_allclose(p.tangent(*p.untangent(*x, (0.2, -13)), (0.2, -13)), x, atol=1e-5)

    def test_sample_holds_the_truth(self):
        t, r, v = arc(0.007)
        b = p.Body(t)
        q = b.sample(5000)
        self.assertLess(b.chi2(q).min(), 25)
        self.assertTrue((p.elements(*b.state(q)).e < 1).all())
        for when in (T0 - 100, T0 - 700):
            o = p.blanco(np.array([when]))[0]
            ra, dec = b.sky(q, when, o)
            y = p.kepler(r, v, np.array([when - b.t0])) - o
            y = (y / np.linalg.norm(y))[0]
            true = np.degrees(np.arctan2(y[1], y[0])), np.degrees(np.arcsin(y[2]))
            for sample, x in zip((ra, dec), true):
                lo, hi = np.percentile(sample, [0.5, 99.5])
                self.assertTrue(lo < x < hi, (when, lo, x, hi))


class Scores(unittest.TestCase):
    def test_still_sources_are_masked_and_movers_kept(self):
        maps = [np.zeros((60, 60)) for _ in range(5)]
        for k, m in enumerate(maps):
            m[10, 12] = 4  # a star
            m[30, 5 + 10 * k] = 4  # something that moves
        s = season(maps)
        out = p.without_still(s.maps, s.meta, s.weight, s.night).reshape(5, 60, 60)
        self.assertTrue((out[:, 10, 12] == p.MASKED).all())
        self.assertTrue(all(out[k, 30, 5 + 10 * k] == 40 for k in range(5)))

    def test_paths_apart(self):
        paths = np.array([[0.0, 0, 0, 0], [0, 1, 1, 0], [0, 0, 9, 0]])
        self.assertEqual(p.rows_apart(paths, 1.5), [0, 2])

    def test_a_good_path_is_followed_into_another_season(self):
        b = p.Body(arc(0.007)[0])
        rng, seasons = np.random.default_rng(5), []
        q = b.sample(200, seed=3)[7]
        for year in (1, 2):
            s = season([rng.normal(0, 1, (400, 400)).clip(-5, 5) for _ in range(20)], weight=2.0)
            s.t = T0 - 365 * year + np.arange(20) / 24
            s.observer = p.blanco(s.t)
            ra, dec = b.sky(q, s.t[10], s.observer[10])
            s.centre = float(ra[0]), float(dec[0])
            seasons.append(s)
        f = p.Family(b, seasons[0], n=20000)
        follow = p.Follower(b, seasons, f, n=20000)
        follow.limit, follow.least = 60, 1
        true = [b.path(q, s)[0] for s in seasons]
        maps = [s.planted(t) for s, t in zip(seasons, true)]
        score, orbit, each = follow.best(true[0] + 0.3, maps)
        self.assertGreater(score, 8)
        self.assertLess(np.abs(b.path(orbit, seasons[1])[0] - true[1]).max(), 2)

    def test_one_bright_night_is_limited(self):
        m = [np.zeros((200, 200)) for _ in range(4)]
        m[0][:] = 12
        s = season(m)
        self.assertAlmostEqual(p.ratio(s.score(np.zeros((1, 8))))[0], p.CLIP / 2, places=5)

    def test_planted_body_is_found_and_masked(self):
        rng = np.random.default_rng(2)
        s = season([rng.normal(0, 1, (200, 200)).clip(-5, 5) for _ in range(16)], weight=2.5)
        path = np.tile([3.1, -4.3], 16)
        maps = s.planted(path)
        self.assertGreater(p.ratio(s.score(path[None], maps))[0], 6)
        self.assertLess(abs(p.ratio(s.score(path[None] + 8, maps))[0]), 4)
        self.assertEqual(s.score(path[None], s.masked(path))[0, 1], 0)

    def test_doubled_doubles(self):
        rng = np.random.default_rng(3)
        cloud = rng.normal(size=(3000, 6)) * [1e-9, 1e-9, 1e-6, 1e-8, 1e-8, 1e-7] + TRUE
        np.testing.assert_allclose(p.doubled(cloud, 20000).std(0) / cloud.std(0), np.sqrt(4 + 0.16), rtol=0.04)


class Relay(unittest.TestCase):
    def test_seasons_cover_the_grid(self):
        s = decam_relay.seasons([56800, 57400])  # 2014-05-23 to 2016-01-13
        self.assertEqual((s[0][0], s[-1][1]), ("2014-05-23", "2016-01-13"))
        self.assertTrue(all(a <= b for a, b in s))
        self.assertTrue(all(decam_relay.mjd(b) + 1 == decam_relay.mjd(c) for (_, b), (c, _) in zip(s, s[1:])))

    def test_shallow_exposures_are_left_out(self):
        rows = [dict(caldat="2025-10-01", mjd=str(k), band="r", depth=d) for k, d in enumerate([24.0, 24.0, 24.0, 21.0, None])]
        kept = [r["mjd"] for r in decam_relay.deepest(rows, 0.95)]
        self.assertEqual(kept, ["0", "1", "2", "4"])
        self.assertEqual(len(decam_relay.deepest(rows, 1)), 5)

    def test_listing_keeps_what_covers_the_path(self):
        def row(ra, version=1, exposure=90, band="r", md5="a"):
            return {"md5sum": md5, "dateobs_center": "2025-09-10T05:00:00.5Z", "caldat": "2025-09-09", "ifilter": f"{band} DECam", "exposure": exposure, "proposal": "x",
                    "archive_filename": f"c4d_ooi_{band}_v{version}.fits.fz", "release_date": "2025-09-10", "depth": 24, "seeing": 1,
                    "hdu:hdu_idx": 3, "hdu:ra_min": ra, "hdu:ra_max": ra + .3, "hdu:dec_min": -7.1, "hdu:dec_max": -6.9}
        import json
        rows = [[], row(34.9), row(36.0), row(34.9, 2, md5="b")]
        old, decam_relay.http = decam_relay.http, lambda *a, **k: json.dumps(rows).encode()
        try:
            got = decam_relay.listing("X", [60900.0, 60950.0], {"ra": [[35.0], [35.0]], "dec": [[-7.0], [-7.0]]}, ("2025-09-01", "2025-10-31"))
        finally:
            decam_relay.http = old
        self.assertEqual([(g["md5sum"], g["ra_min"]) for g in got], [("b", 34.9)])


class Files(unittest.TestCase):
    def test_start_and_paths(self):
        from argparse import Namespace
        with tempfile.TemporaryDirectory() as d:
            w = Path(d) / "work"
            arc(0.007)[0].assign(object="X").to_csv(Path(d) / "a.csv", index=False)
            p.start(w, Namespace(positions=Path(d) / "a.csv", object="X", mag=24.5, pixel=0.25, still=False))
            p.paths(w, p.Body(pd.read_csv(w / "positions.csv")), Namespace(first="2025-06-01", last="2025-07-01", frozen=False))
            self.assertTrue((w / "paths.json.gz").exists())

    def test_joint_memo_includes_search_params(self):
        from argparse import Namespace
        base = dict(blind=False, season=[2025, 2024], threshold=4.5, most=400, spacing=0.8, floor=4.0)
        w = Path("/tmp/w")
        ref = p.joint_memo(w, Namespace(**base))
        for key, val in [("blind", True), ("season", [2025, 2023]), ("threshold", 5.0), ("most", 100), ("spacing", 1.2), ("floor", 3.0)]:
            self.assertNotEqual(p.joint_memo(w, Namespace(**(base | {key: val}))), ref, key)

    def test_joint_null_real_sky(self):
        """A real-sky joint() run with zero paths above threshold must not crash on won[1] is None."""
        from argparse import Namespace
        b = p.Body(arc(0.007)[0])
        q = b.sample(100, seed=3)[0]
        seasons = {}
        for year in (2025, 2024):
            s = season([np.zeros((80, 80)) for _ in range(4)], weight=2.0)
            s.year = year
            s.t = T0 - 365 * (2026 - year) + np.arange(4) / 24
            s.observer = p.blanco(s.t)
            ra, dec = b.sky(q, s.t[2], s.observer[2])
            s.centre = float(ra[0]), float(dec[0])
            s.rows = [None] * len(s.t)
            seasons[year] = s
        with tempfile.TemporaryDirectory() as d:
            w = Path(d)
            old_load = p.Season.load
            p.Season.load = staticmethod(lambda _work, y: seasons[y])
            buf = io.StringIO()
            try:
                args = Namespace(season=[2025, 2024], threshold=99.0, most=5, spacing=2.0, controls=0, plants=0, floor=0.0, blind=False)
                with redirect_stdout(buf):
                    p.joint(w, b, args)
            finally:
                p.Season.load = old_load
            self.assertIn("best joint score -9.00; 0 paths followed", buf.getvalue())
            self.assertTrue(p.joint_memo(w, args).exists())
            self.assertFalse((w / "joint.pkl").exists())
            self.assertFalse((w / "joint_images.csv").exists())


if __name__ == "__main__":
    unittest.main()
