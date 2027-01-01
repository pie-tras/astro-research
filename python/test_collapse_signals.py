"""Offline checks of the reference signals: python3 -m unittest discover -s python -p test_collapse_signals.py"""
import unittest

import numpy as np

import collapse_signals as s


def swings(name):
    """Times and sizes of the swings of a shape."""
    t, h = s.raw(name)
    i = np.flatnonzero(np.diff(np.sign(np.diff(h)))) + 1
    return t[i], np.abs(h[i])


class Signals(unittest.TestCase):
    def test_pitch_and_centre(self):
        """The spectrum times frequency peaks at the pitch asked for; the loudest swing is in the middle."""
        for name in s.SHAPES:
            for pitch in (80, 300):
                x = s.sample(name, pitch, 32768)
                f = np.fft.rfftfreq(len(x), 1 / 4096)
                peak = f[np.argmax(f * np.abs(np.fft.rfft(x)))]
                self.assertLess(abs(peak / pitch - 1), 0.03, (name, pitch, peak))
                self.assertLess(abs(int(np.abs(x).argmax()) - 16384), 4, name)

    def test_arrival_steps(self):
        """Steps between swings: shrink by a fixed factor, shrink ever less, or stay equal."""
        ratio = {k: (lambda g: g[1:] / g[:-1])(np.diff(swings(k)[0][4:16])) for k in ("fast", "slow", "even")}
        self.assertTrue(np.allclose(ratio["fast"], np.exp(-s.ECHO / 2), atol=0.01))
        self.assertTrue((np.diff(ratio["slow"]) > 0).all() and ratio["slow"][-1] < 1)
        self.assertTrue(np.allclose(ratio["even"], 1, atol=0.01))

    def test_computed_echoes(self):
        """The computed wave repeats 5.6 times faster and weaker with each half period of 3.44."""
        t, h = swings("scalar")
        steps = np.diff(t[:5])
        self.assertTrue(np.allclose(np.log(steps[1:-1] / steps[2:]), 1.72, atol=0.1), steps)


if __name__ == "__main__":
    unittest.main()
