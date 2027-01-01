"""Offline checks of the burst comparison, on made-up noise: python3 -m unittest discover -s python -p test_collapse_bursts.py"""
import importlib.util
import unittest

import numpy as np

HAVE = all(importlib.util.find_spec(m) for m in ("scipy", "h5py", "lalsimulation"))


@unittest.skipUnless(HAVE, "needs scipy, h5py and lalsuite")
class Bursts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import collapse_bursts as b

        cls.b = b
        rows, spectra = b.library()
        keep = [i for i, r in enumerate(rows) if r[0] != "merger" or r[2] == 1.01]  # fewer, for speed
        cls.rows = [rows[i] for i in keep]
        f = np.fft.rfftfreq(b.LONG, 1 / b.FS)
        psd = np.where((f < b.LOW) | (f > b.HIGH), np.inf, 1 + (60 / np.maximum(f, 1)) ** 4)
        cls.banks = [b.Bank(spectra[keep], psd), b.Bank(spectra[keep], psd * 2)]
        cls.judge = b.Judge(cls.rows)

    def found(self, row, size, shift, seed):
        b, rng = self.b, np.random.default_rng(seed)
        y = [rng.normal(size=b.N) + b.made(k, row, s, at) for k, s, at in zip(self.banks, size, shift)]
        return b.fit(self.banks, y, 0.011, 200)

    def test_unit_size(self):
        """A signal of SNR 12 without noise is found with SNR 12, where it was put."""
        b = self.b
        for kind in b.ORDINARY + b.COLLAPSE:
            i = [r[0] for r in self.rows].index(kind) + 40
            s = self.banks[0].snr2(b.made(self.banks[0], i, 12, 30), 100)[i]
            self.assertAlmostEqual(np.sqrt(s.max()), 12, delta=0.1, msg=kind)
            self.assertLessEqual(abs(int(s.argmax()) - 130), 1, kind)

    def test_kinds_are_told_apart(self):
        """In two detectors at SNR 20 each, the lead has the right sign."""
        at = lambda kind, pitch: min((i for i, r in enumerate(self.rows) if r[0] == kind), key=lambda i: abs(self.rows[i][1] - pitch))
        for kind, pitch, collapse in (("pulse", 150, False), ("merger", 60, False), ("fast", 120, True), ("slow", 120, True)):
            s, size, _ = self.found(at(kind, pitch), (20, 20), (0, 20), 3)
            self.assertEqual(self.judge.lead(s) > 0, collapse, kind)
            self.assertLess(abs(size[1][s.argmax()] - 20), 4)

    def test_light_travel_time(self):
        """A copy that arrives 60 ms later in the second detector does not count as the same wave."""
        i = [r[0] for r in self.rows].index("pulse") + 400
        near, far = (self.found(i, (15, 15), (0, x), 5)[0].max() for x in (30, 246))
        self.assertGreater(near, 340)  # 450 on average, give or take 42
        self.assertLess(far, 300)

    def test_twin(self):
        """A copy at half the strength is recognized at its full SNR, another shape is not."""
        b, k = self.b, self.banks[0]
        kind = [r[0] for r in self.rows]
        i, j = kind.index("pulse") + 700, kind.index("even") + 60
        noise = np.random.default_rng(7).normal(size=b.N)
        same = b.twin(noise + b.made(k, i, 60, -1000) + b.made(k, i, 30, 1000), -1000, 1000)
        other = b.twin(noise + b.made(k, i, 60, -1000) + b.made(k, j, 30, 1000), -1000, 1000)
        self.assertGreater(same[0], 27)
        self.assertLess(other[0], 26)


if __name__ == "__main__":
    unittest.main()
