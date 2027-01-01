import math
import unittest

from research_collapse_transfer_toy import transfer, timing_table, packet_fluence


class TestTransferToy(unittest.TestCase):
    def test_frequency_is_inverse_derivative(self):
        for family in ("power", "inverse_log", "stretched_log"):
            for s in (0.8, 0.1, 1e-4, 1e-10):
                d = s * 1e-5
                g, f = transfer(s, family)
                numerical = (transfer(s+d, family)[0] -
                             transfer(s-d, family)[0]) / (2*d)
                self.assertGreater(g, 0)
                self.assertAlmostEqual(numerical*f, 1, places=7)

    def test_timing_exponents(self):
        for r in timing_table():
            if r["family"] == "power":
                self.assertAlmostEqual(r["gap_log_slope"], .5)
                self.assertAlmostEqual(r["adjacent_interval_ratio"], math.exp(-.5))
            elif r["n"] == 64:
                self.assertLess(r["gap_log_slope"], .12)
                self.assertLess(abs(1-r["redshift_log_slope"]), .16)
                self.assertGreater(r["adjacent_interval_ratio"], .85)

    def test_fluence_closed_form(self):
        self.assertEqual(packet_fluence(.5, 0, 16), 2**16-1)
        self.assertEqual(packet_fluence(.5, .5, 16), 16)
        self.assertAlmostEqual(packet_fluence(.5, 1, 16), 2*(1-.5**16))

    def test_fluence_quadrature(self):
        # Direct midpoint integration of squared derivative of sin^2 form,
        # on each physical packet, versus geometric series.
        q, alpha, n, steps = .6, .8, 7, 2048
        integral = 0
        for j in range(n):
            w, a = q**j, q**(alpha*j)
            integral += math.fsum((a*math.pi/w*math.sin(2*math.pi*(k+.5)/steps))**2
                                  *w/steps for k in range(steps))
        self.assertAlmostEqual(integral/(math.pi**2/2),
                               packet_fluence(q,alpha,n), places=11)


if __name__ == "__main__":
    unittest.main()
