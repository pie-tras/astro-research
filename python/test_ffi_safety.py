"""Offline FFI safety, GIL release, parallel parity, new bindings, and stub consistency tests."""

import ast
import inspect
from pathlib import Path
import threading
import time
import unittest

import numpy as np

import diffphot
import gaiaphot
import photdata

PYTHON_DIR = Path(__file__).resolve().parent


def assert_value_error(tc: unittest.TestCase, fn, *args, **kwargs):
    """Verify invalid FFI input raises ValueError (never a PyO3 panic / BaseException)."""
    with tc.assertRaises(ValueError) as ctx:
        fn(*args, **kwargs)
    tc.assertIs(type(ctx.exception), ValueError)


class TestDiffphotValidation(unittest.TestCase):
    def setUp(self):
        self.data = np.ones((16, 16), dtype=np.float32)
        self.sigma = np.ones((16, 16), dtype=np.float32)
        self.x = np.array([8.0], dtype=np.float64)
        self.y = np.array([8.0], dtype=np.float64)
        self.epsf = np.full((9, 9), 1.0 / 16.0, dtype=np.float32)  # half_size=2, oversample=2

    def test_photometry_guards(self):
        empty = np.zeros((0, 0), dtype=np.float32)
        assert_value_error(self, diffphot.photometry, empty, empty, self.x, self.y, 1.5, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, np.ones((16, 15), dtype=np.float32), self.x, self.y, 1.5, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, np.array([1.0, 2.0]), 1.5, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, self.y, 0.0, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, self.y, np.nan, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, self.y, 3.0, 2.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, self.y, 1.5, 4.0, 4.0, 1)
        assert_value_error(self, diffphot.photometry, self.data, self.sigma, self.x, self.y, 1.5, 2.0, np.inf, 1)

    def test_photometry_thread_modes(self):
        r0 = diffphot.photometry(self.data, self.sigma, self.x, self.y, 1.5, 2.0, 4.0, 0)
        r1 = diffphot.photometry(self.data, self.sigma, self.x, self.y, 1.5, 2.0, 4.0, 1)
        r2a = diffphot.photometry(self.data, self.sigma, self.x, self.y, 1.5, 2.0, 4.0, 2)
        r2b = diffphot.photometry(self.data, self.sigma, self.x, self.y, 1.5, 2.0, 4.0, 2)
        for a, b in zip(r0, r1):
            np.testing.assert_array_equal(a, b)
        for a, b in zip(r1, r2a):
            np.testing.assert_array_equal(a, b)
        for a, b in zip(r2a, r2b):
            np.testing.assert_array_equal(a, b)

    def test_psf_photometry_guards(self):
        empty = np.zeros((0, 0), dtype=np.float32)
        assert_value_error(self, diffphot.psf_photometry, empty, empty, self.epsf, 2, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, np.ones((15, 16), dtype=np.float32), self.epsf, 2, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, np.ones((8, 9), dtype=np.float32), 2, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 0, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, np.array([1.0, 2.0]), 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 0.0, 4.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 3.0, -1.0, "zero", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 3.0, 4.0, "bogus", 0.0, 0.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 3.0, 4.0, "annulus", 3.0, 2.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 3.0, 4.0, "annulus", 0.0, 5.0, False, None, 1)
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, self.epsf, 2, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, 10**18, 1)
        bad_epsf = self.epsf.copy()
        bad_epsf[0, 0] = np.nan
        assert_value_error(self, diffphot.psf_photometry, self.data, self.sigma, bad_epsf, 2, self.x, self.y, 3.0, 4.0, "zero", 0.0, 0.0, False, None, 1)

    def test_build_epsf_guards(self):
        empty = np.zeros((0, 0), dtype=np.float32)
        assert_value_error(self, diffphot.build_epsf, empty, empty, self.x, self.y, 1.5, 1, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, np.ones((16, 15), dtype=np.float32), self.x, self.y, 1.5, 1, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, np.array([1.0, 2.0]), 1.5, 1, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 0.0, 1, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, np.nan, 1, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 1.5, 0, 1, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 1.5, 1, 0, 2, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 1.5, 1, 1, 0, 2, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 1.5, 1, 1, 2, 0, 1)
        assert_value_error(self, diffphot.build_epsf, self.data, self.sigma, self.x, self.y, 1.5, 1, 1, 10**10, 10**10, 1)

    def test_other_diffphot_guards(self):
        empty = np.zeros((0, 0), dtype=np.float32)
        assert_value_error(self, diffphot.snr_map, empty, empty, 1.5, 1)
        assert_value_error(self, diffphot.snr_map, self.data, np.ones((15, 16), dtype=np.float32), 1.5, 1)
        assert_value_error(self, diffphot.snr_map, self.data, self.sigma, 0.0, 1)
        assert_value_error(self, diffphot.snr_map, self.data, self.sigma, np.inf, 1)

        assert_value_error(self, diffphot.background_mesh, empty, 4, 1)
        assert_value_error(self, diffphot.background_mesh, self.data, 0, 1)

        stack = np.ones((4, 8, 8), dtype=np.float32)
        sig8 = np.ones((8, 8), dtype=np.float32)
        fx = np.zeros(4, dtype=np.float64)
        fy = np.zeros(4, dtype=np.float64)
        assert_value_error(self, diffphot.phase_model, np.zeros((0, 8, 8), dtype=np.float32), sig8, np.zeros(0), np.zeros(0), 1, 1)
        assert_value_error(self, diffphot.phase_model, stack, np.ones((7, 8), dtype=np.float32), fx, fy, 1, 1)
        assert_value_error(self, diffphot.phase_model, stack, sig8, fx, np.zeros(5), 1, 1)
        assert_value_error(self, diffphot.phase_model, stack, sig8, np.zeros(3), fy, 1, 1)
        # diffphot::phase uses MAX_TERMS = 21 (degree 5).
        assert_value_error(self, diffphot.phase_model, stack, sig8, fx, fy, 6, 1)

        assert_value_error(self, diffphot.match_and_subtract, empty, empty, empty, [], [], 2, 4, 0, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, np.ones((16, 15), dtype=np.float32), self.data, [8], [8], 2, 4, 0, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, self.sigma, np.ones((15, 16), dtype=np.float32), [8], [8], 2, 4, 0, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, self.sigma, self.data, [8, 9], [8], 2, 4, 0, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, self.sigma, self.data, [8], [8], 4, 2, 0, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, self.sigma, self.data, [8], [8], 2, 4, 7, 1)
        assert_value_error(self, diffphot.match_and_subtract, self.data, self.sigma, self.data, [8], [8], 2, 4, 0, 1)

        assert_value_error(self, diffphot.pixel_to_sky, "nonexistent.fits", True, self.x, np.array([1.0, 2.0]))
        assert_value_error(self, diffphot.barycentric, np.nan, 0.0, 0.0)
        assert_value_error(self, diffphot.barycentric, 60000.0, np.inf, 0.0)
        assert_value_error(self, diffphot.barycentric, 60000.0, 0.0, np.nan)


class TestGaiaphotValidation(unittest.TestCase):
    def test_guards(self):
        t = np.linspace(0.0, 10.0, 20)
        y = np.ones(20)
        dy = np.full(20, 0.1)
        off = np.array([0, 20], dtype=np.int64)
        empty_f = np.zeros(0, dtype=np.float64)
        empty_i32 = np.zeros(0, dtype=np.int32)
        empty_i64 = np.zeros(0, dtype=np.int64)

        assert_value_error(self, gaiaphot.flux_to_mag, y, dy, np.nan)
        assert_value_error(self, gaiaphot.flux_to_mag, y, dy[:10], 25.0)

        assert_value_error(self, gaiaphot.sigma_clipped_stats, np.ones((2, 5)), 0.0)
        assert_value_error(self, gaiaphot.sigma_clipped_stats, np.ones((2, 5)), np.nan)
        for shape in ((0, 5), (3, 0), (0, 0)):
            res = gaiaphot.sigma_clipped_stats(np.zeros(shape, dtype=np.float64))
            self.assertEqual(len(res), 4)
            for arr in res:
                self.assertEqual(arr.shape, (0,))

        assert_value_error(self, gaiaphot.lombscargle, t, y, dy, np.nan, 0.1, 10)
        assert_value_error(self, gaiaphot.lombscargle, t, y, dy, 0.1, 0.0, 10)
        assert_value_error(self, gaiaphot.lombscargle, t, y, dy, 0.1, np.inf, 10)
        assert_value_error(self, gaiaphot.lombscargle, t, y, dy, 0.1, 1e308, 10)
        assert_value_error(self, gaiaphot.lombscargle, t, y[:5], dy, 0.1, 0.1, 10)
        self.assertEqual(gaiaphot.lombscargle(t, y, dy, 0.1, 0.1, 0).shape, (0,))

        assert_value_error(self, gaiaphot.fap_baluev, -0.1, 2.0, t, dy)
        assert_value_error(self, gaiaphot.fap_baluev, 1.5, 2.0, t, dy)
        assert_value_error(self, gaiaphot.fap_baluev, np.nan, 2.0, t, dy)
        assert_value_error(self, gaiaphot.fap_baluev, 0.5, 0.0, t, dy)
        assert_value_error(self, gaiaphot.fap_baluev, 0.5, 2.0, t[:3], dy[:3])
        assert_value_error(self, gaiaphot.fap_baluev, 0.5, 2.0, t, dy[:10])
        bad_dy = dy.copy()
        bad_dy[0] = 0.0
        assert_value_error(self, gaiaphot.fap_baluev, 0.5, 2.0, t, bad_dy)

        assert_value_error(self, gaiaphot.ls_grid, t, 0.0)
        assert_value_error(self, gaiaphot.ls_grid, t, 2.0, 0.0)
        assert_value_error(self, gaiaphot.ls_grid, t[:1], 2.0)
        assert_value_error(self, gaiaphot.ls_grid, np.array([0.0, np.nan, 2.0]), 2.0)

        p = np.array([1.0, 2.0])
        d = np.array([0.1])
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, p, d, objective="invalid")
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, empty_f, d)
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, p, empty_f)
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, np.array([1.0, np.nan]), d)
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, p, np.array([0.1, np.nan]))
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, p, np.array([-0.1]))
        assert_value_error(self, gaiaphot.box_least_squares, t, y, dy, p, d, oversample=0)

        assert_value_error(self, gaiaphot.fast_fold, t, y, dy, 0.0, 2.0, d)
        assert_value_error(self, gaiaphot.fast_fold, t, y, dy, 3.0, 2.0, d)
        assert_value_error(self, gaiaphot.fast_fold, t, y, dy, 1.0, 2.0, d, dt=0.0)
        assert_value_error(self, gaiaphot.fast_fold, t, y, dy, 1.0, 2.0, empty_f)
        assert_value_error(self, gaiaphot.fast_fold, t, y, dy[:5], 1.0, 2.0, d)

        assert_value_error(self, gaiaphot.summarize, t, y, dy, np.array([-1, 20], dtype=np.int64), 25.0, 2.0)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, np.array([10, 5], dtype=np.int64), 25.0, 2.0)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, np.array([0, 25], dtype=np.int64), 25.0, 2.0)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, off, np.nan, 2.0)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, off, 25.0, 0.0)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, off, 25.0, np.inf)
        assert_value_error(self, gaiaphot.summarize, t, y, dy, off, 25.0, 2.0, 0.0)

        assert_value_error(self, gaiaphot.single_events, y, dy, np.array([-1, 20], dtype=np.int64), np.array([0, 1], dtype=np.int64))
        assert_value_error(self, gaiaphot.single_events, y, dy, off, np.array([0, 1], dtype=np.int64), max_width=0)
        assert_value_error(self, gaiaphot.single_events, y, dy, off, np.array([0, 1], dtype=np.int64), min_outside=0)
        assert_value_error(self, gaiaphot.single_events, y, dy, off, np.array([0, 1], dtype=np.int64), threshold=np.nan)

        assert_value_error(self, gaiaphot.lens_magnification, np.array([0.5]), -0.1)
        assert_value_error(self, gaiaphot.lens_magnification, np.array([0.5]), np.nan)
        assert_value_error(self, gaiaphot.lens_magnification, np.array([0.5]), 0.1, gamma=np.inf)

        assert_value_error(self, gaiaphot.microlens, t, y, dy, off, np.array([0, 1], dtype=np.int64), gamma=np.nan)
        assert_value_error(self, gaiaphot.microlens, t, y, dy, np.array([-1, 20], dtype=np.int64), np.array([0, 1], dtype=np.int64))

        assert_value_error(self, gaiaphot.vetted_events, np.array([-1, 20], dtype=np.int64), t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, np.array([1, 20], dtype=np.int64), t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, np.ones(5), empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, np.ones(5), empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, np.ones(5), empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, np.ones(5), empty_i32, empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, np.zeros(5, dtype=np.int32), empty_i32, empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, np.zeros(5, dtype=np.int32), empty_i64, 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, np.zeros(5, dtype=np.int64), 5.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 0.0, 3, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 0, 2, 7.0)
        assert_value_error(self, gaiaphot.vetted_events, off, t, y, dy, empty_f, empty_f, empty_f, empty_f, empty_i32, empty_i32, empty_i64, 5.0, 3, 2, np.nan)

        assert_value_error(self, gaiaphot.separation, np.nan, 0.0, np.array([1.0]), np.array([0.0]))
        assert_value_error(self, gaiaphot.separation, 0.0, np.inf, np.array([1.0]), np.array([0.0]))
        assert_value_error(self, gaiaphot.separation, 0.0, 0.0, np.array([1.0, 2.0]), np.array([0.0]))


class TestPhotdataValidation(unittest.TestCase):
    def test_guards(self):
        ra = np.array([10.0, 20.0])
        dec = np.array([0.0, 1.0])
        pm = np.zeros(2)
        ep = np.full(2, 2020.0)
        flux = np.full(2, 100.0)

        assert_value_error(self, photdata.pairs, ra, dec, ra, dec, 0.0)
        assert_value_error(self, photdata.pairs, ra, dec, ra, dec, np.nan)
        assert_value_error(self, photdata.pairs, ra, dec, ra, dec, np.inf)
        assert_value_error(self, photdata.pairs, ra, dec[:1], ra, dec, 0.1)

        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, radius=0.0)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, radius=61.0)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, accept=-0.1)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, accept=1.1)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, radius=1.0, blend=1.5)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, ep, blend=-0.1)
        assert_value_error(self, photdata.matched, ra, dec[:1], ep, pm, pm, flux, ra, dec, ep)
        assert_value_error(self, photdata.matched, ra, np.array([0.0, 91.0]), ep, pm, pm, flux, ra, dec, ep)
        assert_value_error(self, photdata.matched, ra, dec, np.array([np.nan, 2020.0]), pm, pm, flux, ra, dec, ep)
        assert_value_error(self, photdata.matched, ra, dec, ep, pm, pm, flux, ra, dec, np.array([np.nan, np.nan]))

        assert_value_error(self, photdata.propagate, ra, dec, pm, pm, np.nan)
        assert_value_error(self, photdata.propagate, ra, dec, pm, pm, np.inf)
        assert_value_error(self, photdata.propagate, ra, dec[:1], pm, pm, 1.0)

        assert_value_error(self, photdata.healpix29, np.array([0.0]), np.array([90.1]))
        assert_value_error(self, photdata.healpix29, np.array([0.0]), np.array([-90.1]))
        assert_value_error(self, photdata.healpix29, np.array([np.nan]), np.array([0.0]))
        assert_value_error(self, photdata.healpix29, np.array([0.0]), np.array([np.inf]))
        assert_value_error(self, photdata.healpix29, ra, dec[:1])

        assert_value_error(self, photdata.heliocentric_to_tdb, np.array([59000.0]), np.nan, 0.0)
        assert_value_error(self, photdata.heliocentric_to_utc, np.array([59000.0]), 0.0, np.inf)


class TestParallelParity(unittest.TestCase):
    def test_gaiaphot_parallel_vs_serial(self):
        rng = np.random.default_rng(7)
        flux = rng.lognormal(7.0, 1.0, 50_000)
        err = flux * 0.01
        a = gaiaphot.flux_to_mag(flux, err, 25.6, parallel=False)
        b = gaiaphot.flux_to_mag(flux, err, 25.6, parallel=True)
        for x, y in zip(a, b):
            np.testing.assert_array_equal(x, y)

        mat = rng.normal(10.0, 0.1, (200, 40))
        mat[rng.random(mat.shape) < 0.05] += 2.0
        ca = gaiaphot.sigma_clipped_stats(mat, parallel=False)
        cb = gaiaphot.sigma_clipped_stats(mat, parallel=True)
        for x, y in zip(ca, cb):
            np.testing.assert_allclose(x, y, rtol=1e-13, atol=1e-13)

        t = np.sort(rng.uniform(0.0, 50.0, 120))
        y = 10.0 + 0.1 * np.sin(2.0 * np.pi * t / 3.2) + rng.normal(0.0, 0.01, t.size)
        dy = np.full(t.size, 0.01)
        f0, df, n = gaiaphot.ls_grid(t, 3.0)
        pa = gaiaphot.lombscargle(t, y, dy, f0, df, n, parallel=False)
        pb = gaiaphot.lombscargle(t, y, dy, f0, df, n, parallel=True)
        np.testing.assert_allclose(pa, pb, rtol=1e-11, atol=1e-11)

        periods = np.linspace(1.0, 5.0, 200)
        durations = np.array([0.1, 0.2])
        ba = gaiaphot.box_least_squares(t, y, dy, periods, durations, parallel=False)
        bb = gaiaphot.box_least_squares(t, y, dy, periods, durations, parallel=True)
        for x, z in zip(ba, bb):
            np.testing.assert_array_equal(x, z)

        tu = np.arange(500, dtype=np.float64) * 0.02
        yu = 1.0 - 0.02 * ((tu % 2.0) < 0.1) + rng.normal(0.0, 0.002, tu.size)
        dyu = np.full(tu.size, 0.002)
        fa = gaiaphot.fast_fold(tu, yu, dyu, 0.5, 4.0, np.array([0.08, 0.12]), parallel=False)
        fb = gaiaphot.fast_fold(tu, yu, dyu, 0.5, 4.0, np.array([0.08, 0.12]), parallel=True)
        self.assertEqual(fa.keys(), fb.keys())
        np.testing.assert_array_equal(fa["periods"], fb["periods"])
        np.testing.assert_array_equal(fa["snr"], fb["snr"])
        self.assertEqual(fa["best_period"], fb["best_period"])

        ef = np.ones(100) + rng.normal(0.0, 0.01, 100)
        ef[40] -= 0.2
        ee = np.full(100, 0.01)
        g = np.array([0, 50, 100], dtype=np.int64)
        s = np.array([0, 1, 2], dtype=np.int64)
        ea, sa = gaiaphot.single_events(ef, ee, g, s, parallel=False)
        eb, sb = gaiaphot.single_events(ef, ee, g, s, parallel=True)
        for x, z in zip(ea, eb):
            np.testing.assert_array_equal(x, z)
        np.testing.assert_array_equal(sa, sb)

        u = np.linspace(0.01, 2.0, 500)
        la = gaiaphot.lens_magnification(u, 0.1, gamma=0.4, parallel=False)
        lb = gaiaphot.lens_magnification(u, 0.1, gamma=0.4, parallel=True)
        np.testing.assert_array_equal(la, lb)

        lt = np.linspace(-20.0, 20.0, 80)
        uu = np.hypot(0.4, lt / 5.0)
        lf = 100.0 + 100.0 * ((uu * uu + 2.0) / (uu * np.sqrt(uu * uu + 4.0)) - 1.0)
        le = np.full(lt.size, 1.0)
        ma = gaiaphot.microlens(lt, lf, le, np.array([0, 80], dtype=np.int64), np.array([0, 1], dtype=np.int64), parallel=False)
        mb = gaiaphot.microlens(lt, lf, le, np.array([0, 80], dtype=np.int64), np.array([0, 1], dtype=np.int64), parallel=True)
        self.assertEqual(ma[0]["verdict"], mb[0]["verdict"])
        self.assertAlmostEqual(ma[0]["point"]["t0"], mb[0]["point"]["t0"], places=12)


class TestNewBindings(unittest.TestCase):
    def test_ls_grid_and_fap_baluev(self):
        rng = np.random.default_rng(1)
        t = np.sort(rng.uniform(100.0, 200.0, 60))
        y = 15.0 + 0.3 * np.sin(2.0 * np.pi * 0.4 * t) + rng.normal(0.0, 0.02, t.size)
        dy = np.full(t.size, 0.02)
        f0, df, n = gaiaphot.ls_grid(t, 2.0, samples_per_peak=5.0)
        want_df = 1.0 / (t[-1] - t[0]) / 5.0
        self.assertAlmostEqual(df, want_df, places=15)
        self.assertAlmostEqual(f0, 0.5 * want_df, places=15)
        self.assertGreater(n, 500)

        p = gaiaphot.lombscargle(t, y, dy, f0, df, n)
        fmax = f0 + df * (n - 1)
        fap_high = gaiaphot.fap_baluev(float(p.max()), fmax, t, dy)
        fap_low = gaiaphot.fap_baluev(0.05, fmax, t, dy)
        self.assertTrue(0.0 <= fap_high <= fap_low <= 1.0)
        self.assertLess(fap_high, 1e-10)

    def test_photdata_matched(self):
        rng = np.random.default_rng(11)
        n = 1500
        side = np.sqrt(n / 0.15) / 3600.0
        ra = (270.0 + (rng.random(n) - 0.5) * side) % 360.0
        dec = -29.0 + (rng.random(n) - 0.5) * side
        pm_ra = rng.normal(0.0, 8.0, n)
        pm_dec = rng.normal(0.0, 8.0, n)
        flux = 10.0 ** (3.0 * rng.random(n))
        ep1 = np.full(n, 2017.5)
        ep2 = np.full(n, 2026.9)

        ra2, dec2 = photdata.propagate(ra, dec, pm_ra, pm_dec, 9.4)
        shift_e = (0.3 + rng.normal(0.0, 0.02, n)) / 3600.0
        shift_n = (-0.2 + rng.normal(0.0, 0.02, n)) / 3600.0
        ra2 = (ra2 + shift_e / np.cos(np.radians(dec2))) % 360.0
        dec2 = dec2 + shift_n

        out = photdata.matched(ra, dec, ep1, pm_ra, pm_dec, flux, ra2, dec2, ep2)
        expected_keys = {
            "anchor", "other", "separation", "probability", "relation",
            "anchors", "matched", "expected_false", "shifted_false", "offset", "median",
        }
        self.assertEqual(set(out.keys()), expected_keys)
        self.assertGreater(out["matched"], int(0.9 * n))
        self.assertAlmostEqual(out["offset"][0], 0.3, delta=0.03)
        self.assertAlmostEqual(out["offset"][1], -0.2, delta=0.03)
        self.assertEqual(len(out["anchor"]), len(out["relation"]))
        self.assertTrue(all(r in ("match", "blend") for r in out["relation"]))

        empty = np.zeros(0, dtype=np.float64)
        out_empty = photdata.matched(ra, dec, ep1, pm_ra, pm_dec, flux, empty, empty, empty)
        self.assertEqual(out_empty["matched"], 0)
        self.assertEqual(len(out_empty["anchor"]), 0)


class TestGilRelease(unittest.TestCase):
    def _check_gil_released(self, work):
        stop = threading.Event()
        counter = [0]

        def spin():
            while not stop.is_set():
                counter[0] += 1
                time.sleep(0)

        th = threading.Thread(target=spin)
        th.start()
        try:
            # Give the background thread a slice, then snapshot right before native call.
            time.sleep(0.002)
            before = counter[0]
            work()
            after = counter[0]
        finally:
            stop.set()
            th.join(timeout=2.0)
        self.assertFalse(th.is_alive())
        self.assertGreater(after, before, "Python thread did not advance while Rust call executed")

    def test_gil_released_across_extensions(self):
        rng = np.random.default_rng(3)

        t = np.sort(rng.uniform(0.0, 2000.0, 400))
        y = np.sin(2.0 * np.pi * 0.7 * t) + rng.normal(0.0, 0.1, t.size)
        dy = np.full(t.size, 0.1)
        f0, df, n = gaiaphot.ls_grid(t, 20.0, samples_per_peak=8.0)
        self._check_gil_released(lambda: gaiaphot.lombscargle(t, y, dy, f0, df, n, parallel=False))

        ra = rng.uniform(10.0, 12.0, 4000)
        dec = rng.uniform(-1.0, 1.0, 4000)
        self._check_gil_released(lambda: photdata.pairs(ra, dec, ra, dec, 0.05))

        img = rng.normal(0.0, 1.0, (1024, 1024)).astype(np.float32)
        sig = np.ones((1024, 1024), dtype=np.float32)
        self._check_gil_released(lambda: diffphot.snr_map(img, sig, 3.0, 2))


class TestStubConsistency(unittest.TestCase):
    def test_pyi_matches_compiled_modules(self):
        for name, mod in (("gaiaphot", gaiaphot), ("diffphot", diffphot), ("photdata", photdata)):
            stub_path = PYTHON_DIR / f"{name}.pyi"
            tree = ast.parse(stub_path.read_text(encoding="utf-8"), filename=str(stub_path))
            stub_funcs = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}
            mod_funcs = {
                attr for attr in dir(mod)
                if not attr.startswith("_") and callable(getattr(mod, attr))
            }
            self.assertEqual(set(stub_funcs.keys()), mod_funcs, f"stub mismatch for {name}")
            for fn_name, node in stub_funcs.items():
                sig = inspect.signature(getattr(mod, fn_name))
                stub_params = [a.arg for a in node.args.args]
                mod_params = list(sig.parameters.keys())
                self.assertEqual(stub_params, mod_params, f"parameter mismatch for {name}.{fn_name}")
                stub_defaults = len(node.args.defaults)
                mod_defaults = sum(1 for p in sig.parameters.values() if p.default is not inspect.Parameter.empty)
                self.assertEqual(stub_defaults, mod_defaults, f"default count mismatch for {name}.{fn_name}")


if __name__ == "__main__":
    unittest.main()
