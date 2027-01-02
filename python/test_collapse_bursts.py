"""Offline checks of the burst comparison, on made-up noise: python3 -m unittest discover -s python -p test_collapse_bursts.py"""
import importlib.util
import tempfile
import unittest
from pathlib import Path

import numpy as np

HAVE_CORE = all(importlib.util.find_spec(m) for m in ("scipy", "h5py"))
HAVE_LAL = HAVE_CORE and importlib.util.find_spec("lalsimulation") is not None


@unittest.skipUnless(HAVE_CORE, "needs scipy and h5py")
class Bursts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import collapse_bursts as b

        cls.b = b
        rows, spectra = b.library(include_merger=False)
        cls.rows = rows
        f = np.fft.rfftfreq(b.LONG, 1 / b.FS)
        psd = np.where((f < b.LOW) | (f > b.HIGH), np.inf, 1 + (60 / np.maximum(f, 1)) ** 4)
        cls.banks = [b.Bank(spectra, psd), b.Bank(spectra, psd * 2)]
        cls.judge = b.Judge(cls.rows)

    def found(self, row, size, shift, seed):
        b, rng = self.b, np.random.default_rng(seed)
        y = [rng.normal(size=b.N) + b.made(k, row, s, at) for k, s, at in zip(self.banks, size, shift)]
        return b.fit(self.banks, y, 0.011, 200)

    def test_unit_size(self):
        """A signal of SNR 12 without noise is found with SNR 12, where it was put."""
        b = self.b
        for kind in ("pulse", "ringing") + b.COLLAPSE:
            i = [r[0] for r in self.rows].index(kind) + 40
            s = self.banks[0].snr2(b.made(self.banks[0], i, 12, 30), 100)[i]
            self.assertAlmostEqual(np.sqrt(s.max()), 12, delta=0.1, msg=kind)
            self.assertLessEqual(abs(int(s.argmax()) - 130), 1, kind)

    def test_kinds_are_told_apart(self):
        """In two detectors at SNR 20 each, the lead has the right sign."""
        at = lambda kind, pitch: min((i for i, r in enumerate(self.rows) if r[0] == kind), key=lambda i: abs(self.rows[i][1] - pitch))
        for kind, pitch, collapse in (("pulse", 150, False), ("fast", 120, True), ("slow", 120, True)):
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

    def test_strain_masks_dq_and_hw_injections(self):
        """DATA, CAT1/CAT2, and CBC/BURST/DETCHAR HW injections are masked; NO_CW_HW_INJ=0 stays good."""
        import h5py

        b = self.b
        n_sec = 20
        dq_names = [b"DATA", b"CBC_CAT1", b"BURST_CAT1", b"BURST_CAT2"]
        inj_names = [b"NO_CBC_HW_INJ", b"NO_BURST_HW_INJ", b"NO_DETCHAR_HW_INJ", b"NO_CW_HW_INJ"]
        dq_all = (1 << len(dq_names)) - 1
        inj_all = (1 << len(inj_names)) - 1
        dq = np.full(n_sec, dq_all, dtype=np.int32)
        inj = np.full(n_sec, inj_all, dtype=np.int32)
        # Clear one distinct flag per second 0..6 (must be masked), and NO_CW_HW_INJ at second 7 (kept good).
        for s in range(4):
            dq[s] &= ~(1 << s)
        for s in range(4):
            inj[4 + s] &= ~(1 << s)
        rng = np.random.default_rng(11)
        strain = rng.normal(scale=1e-21, size=n_sec * b.FS)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "H1.hdf5"
            with h5py.File(path, "w") as f:
                f.create_dataset("meta/GPSstart", data=1000)
                f.create_dataset("meta/Detector", data=b"H1")
                f.create_dataset("strain/Strain", data=strain)
                f.create_dataset("quality/simple/DQmask", data=dq)
                f.create_dataset("quality/simple/DQShortnames", data=dq_names)
                f.create_dataset("quality/injections/Injmask", data=inj)
                f.create_dataset("quality/injections/InjShortnames", data=inj_names)
            det = b.Strain("H1", path)
        for s in range(7):
            self.assertFalse(det.good[s * b.FS:(s + 1) * b.FS].any(), f"second {s} should be masked")
        self.assertTrue(det.good[7 * b.FS:].all(), "NO_CW_HW_INJ=0 and clean seconds should remain good")


@unittest.skipUnless(HAVE_LAL, "needs lalsuite")
class MergerTemplates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import collapse_bursts as b

        cls.b = b
        rows, spectra = b.library(include_merger=True)
        keep = [i for i, r in enumerate(rows) if r[0] != "merger" or r[2] == 1.01]
        cls.rows = [rows[i] for i in keep]
        f = np.fft.rfftfreq(b.LONG, 1 / b.FS)
        psd = np.where((f < b.LOW) | (f > b.HIGH), np.inf, 1 + (60 / np.maximum(f, 1)) ** 4)
        cls.banks = [b.Bank(spectra[keep], psd), b.Bank(spectra[keep], psd * 2)]
        cls.judge = b.Judge(cls.rows)

    def test_merger_unit_size_and_separation(self):
        b = self.b
        i = [r[0] for r in self.rows].index("merger") + 40
        s1 = self.banks[0].snr2(b.made(self.banks[0], i, 12, 30), 100)[i]
        self.assertAlmostEqual(np.sqrt(s1.max()), 12, delta=0.1)
        self.assertLessEqual(abs(int(s1.argmax()) - 130), 1)
        at = min((k for k, r in enumerate(self.rows) if r[0] == "merger"), key=lambda k: abs(self.rows[k][1] - 60))
        rng = np.random.default_rng(3)
        y = [rng.normal(size=b.N) + b.made(k, at, 20, sh) for k, sh in zip(self.banks, (0, 20))]
        s, size, _ = b.fit(self.banks, y, 0.011, 200)
        self.assertFalse(self.judge.lead(s) > 0)
        self.assertLess(abs(size[1][s.argmax()] - 20), 4)


if __name__ == "__main__":
    unittest.main()
