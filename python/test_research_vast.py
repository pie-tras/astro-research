"""Fast, offline synthetic checks for the radio pilot arithmetic and FITS fits."""
import tempfile
import unittest
from pathlib import Path

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from research_vast_r1a import sep, metrics, reference
from research_vast_cube import pixel, beamfit, blank_grid, robust_mad, planes


def header():
    return fits.Header(dict(CTYPE1="RA---SIN", CTYPE2="DEC--SIN", BUNIT="Jy/beam",
        CRPIX1=61., CRPIX2=61., CRVAL1=46., CRVAL2=-12.,
        CDELT1=-.0005, CDELT2=.0005, PC1_1=1., PC1_2=0., PC2_1=0., PC2_2=1.,
        PV2_1=0., PV2_2=0., LONPOLE=180., BMAJ=.004, BMIN=.002, BPA=35.))


def gaussian(h, x=60.3, y=59.2):
    """Construct via pixel-space covariance, not the fitting code's projection."""
    yy, xx = np.indices((121, 121))
    angle = np.deg2rad(h["BPA"])
    # In array coordinates east is left (negative x), north is increasing y.
    direction = np.array([-np.sin(angle), np.cos(angle)])
    normal = np.array([np.cos(angle), np.sin(angle)])
    scale = abs(h["CDELT1"])*np.sqrt(8*np.log(2))
    cov = (h["BMAJ"]/scale)**2*np.outer(direction, direction) + (
           h["BMIN"]/scale)**2*np.outer(normal, normal)
    offsets = np.stack([xx-x, yy-y], axis=-1)
    squared = np.einsum("...i,ij,...j->...", offsets, np.linalg.inv(cov), offsets)
    return np.exp(-.5*squared)


class TestVAST(unittest.TestCase):
    def test_separation(self):
        np.testing.assert_allclose(sep(np.array([359., 0., 180.]), 0., 1., 0.),
                                   [2., 1., 179.], atol=1e-10)
        self.assertAlmostEqual(float(sep(12., 90., 270., 90.)), 0., places=10)
        self.assertAlmostEqual(float(sep(0., 0., 180., 0.)), 180.)

    def test_metrics_signed_and_weighted(self):
        # Unequal uncertainties, negative and zero fluxes, positive mean.
        x, e = [-2., 0., 3., 7.], [1., 1.5, 2., 3.]
        expected_v = np.sqrt(46./3.)/2.
        # Explicit rational weighted mean and residual formula.
        w = [1., 4./9., 1./4., 1./9.]
        wm = (-2.+3./4.+7./9.)/sum(w)
        expected_eta = sum(wi*(xi-wm)**2 for wi, xi in zip(w, x))/3.
        for estimator in (metrics, reference):
            np.testing.assert_allclose(estimator(x, e), [expected_v, expected_eta], rtol=1e-12)
            np.testing.assert_allclose(estimator([3., 3., 3.], [1., 2., 3.]), [0., 0.], atol=1e-12)
        np.testing.assert_allclose(metrics(x, e), reference(x, e), rtol=1e-12)

    def test_metric_invalid_inputs(self):
        cases = [([], []), ([1.], [1.]), ([1., 2.], [1.]), ([1., -1.], [1., 1.]),
                 ([1., 2.], [0., 1.]), ([1., 2.], [-1., 1.]),
                 ([1., np.nan], [1., 1.]), ([1., 2.], [1., np.inf])]
        for estimator in (metrics, reference):
            for x, e in cases:
                with self.subTest(estimator=estimator.__name__, x=x, e=e), self.assertRaises(ValueError):
                    estimator(x, e)

    def test_sin_pixel(self):
        h = header()
        # Off-axis reference and negative RA pixel scale, including RA wrap.
        for ra, dec in [(46., -12.), (46.0123, -11.985), (45.97, -12.025)]:
            expected = WCS(h).world_to_pixel_values(ra, dec)
            np.testing.assert_allclose(pixel(h, ra, dec), expected, atol=1e-8)
        self.assertLess(pixel(h, 46.002, -12.)[0], 60.)
        h["CRVAL1"] = 359.99
        np.testing.assert_allclose(pixel(h, .003, -12.01),
                                   WCS(h).world_to_pixel_values(.003, -12.01), atol=1e-8)
        h["PC1_2"] = .1
        with self.assertRaises(ValueError):
            pixel(h, 46., -12.)

    def test_rotated_elliptical_beam(self):
        h = header()
        t = gaussian(h)
        for amplitude in [-2.3, 3.7]:
            np.testing.assert_allclose(beamfit(h, amplitude*t, 60.3, 59.2),
                                       [amplitude, 0.], atol=1e-12)
            np.testing.assert_allclose(beamfit(h, amplitude*t+.25, 60.3, 59.2, "free"),
                                       [amplitude, .25], atol=1e-12)
            np.testing.assert_allclose(beamfit(h, amplitude*t+.25, 60.3, 59.2, "annulus"),
                                       [amplitude, .25], atol=1e-5)
        with self.assertRaises(ValueError):
            beamfit(h, t, 10., 10., "annulus")

    def test_blank_grid_mad(self):
        self.assertAlmostEqual(robust_mad([-4., -3., -2., -1., 1., 2., 3., 999.]), 1.4826*2.5)
        with self.assertRaises(ValueError):
            robust_mad([1., 2.])
        h = header()
        a = np.random.default_rng(61).normal(0., 1., (121, 121))
        blanks, sigma = blank_grid(h, a, 60., 60.)
        # A very bright central pixel must not contaminate any blank fit.
        a[60, 60] += 1e6
        after, after_sigma = blank_grid(h, a, 60., 60.)
        np.testing.assert_array_equal(blanks, after)
        self.assertGreaterEqual(len(blanks), 8)
        self.assertGreater(sigma, 0.)
        self.assertEqual(sigma, after_sigma)

    def test_compressed_fits(self):
        # Actual Rice-compressed FITS read, offline, without libcfitsio bindings.
        h = header()
        data = np.arange(36, dtype=np.int16).reshape(6, 6)
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"compressed.fits"
            fits.HDUList([fits.PrimaryHDU(), fits.CompImageHDU(data, header=h,
                         compression_type="RICE_1")]).writeto(path)
            (actual_header, actual_data), = list(planes(path))
            self.assertEqual(actual_header["CTYPE1"], "RA---SIN")
            np.testing.assert_array_equal(actual_data, data*1000.)


if __name__ == "__main__":
    unittest.main()
