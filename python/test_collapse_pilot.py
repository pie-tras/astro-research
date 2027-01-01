"""Offline checks of collapse_pilot.py with made-up data: python -m unittest discover -s python -p test_collapse_pilot.py"""
import unittest

import numpy as np

import collapse_pilot as c

FLAT = np.full(c.SEG // 2 + 1, 1e-46)
MID = np.exp(-2j * np.pi * np.fft.rfftfreq(c.SEG, 1 / c.FS) * c.SEG / 2 / c.FS)


def series(f0, ratio=0, lag=0.1):
    """Noise-free SNR series of a burst or train, first burst at the middle with SNR 10."""
    h = c.train(f0, lag, ratio, 0.3, 1.0)
    one = c.wavelet(f0)
    h = h * 10 / np.sqrt(4 * np.sum(np.abs(one) ** 2 / FLAT) * c.FS / c.SEG)
    return c.snr(np.fft.irfft(h * MID, c.SEG) * c.FS, c.templates(FLAT))


class Pilot(unittest.TestCase):
    def test_snr_is_normalized(self):
        self.assertAlmostEqual(series(c.BANK[4])[4].max(), 10, places=1)

    def test_single_burst_is_no_echo(self):
        """A burst must not be counted again as its own copy, at any pitch."""
        at = np.array([c.SEG // 2])
        for k, f0 in enumerate(c.BANK):
            z = series(f0)
            plain, *echo = c.score(z, z, k, at, at)
            self.assertLess(max(echo)[0], plain[0], f0)

    def test_train_gains(self):
        at = np.array([c.SEG // 2])
        z = series(c.BANK[4], 0.7)
        plain, equal, _ = c.score(z, z, 4, at, at)
        self.assertGreater(equal[0], 1.5 * plain[0])

    def test_uneven_pair_is_dropped(self):
        at = np.array([c.SEG // 2])
        z = series(c.BANK[4])
        self.assertEqual(c.score(z, z / 3, 4, at, at).max(), 0)

    def test_flagged_copy_cannot_help(self):
        """No first burst may sit where any searched copy, or the half second around it, is flagged."""
        bad = np.zeros(c.SEG, bool)
        bad[20000] = True
        good = c.usable(bad)
        first, last = 20000 - 2 * c.LAGS[-1] - c.PAD, 20000 + c.PAD
        self.assertFalse(good[first:last + 1].any())
        self.assertTrue(good[first - 1] and good[last + 1])
        z = np.zeros((1, c.SEG), np.float32)
        z[0, 19871], z[0, 20000] = 5, 20
        self.assertEqual(len(c.peaks(z, good)[0]), 0)

    def test_shifted_pairs(self):
        i, j = c.pairs(np.array([1000]), np.array([400]), 590, 5000)
        self.assertEqual((i.tolist(), j.tolist()), ([1000], [400]))


if __name__ == "__main__":
    unittest.main()
