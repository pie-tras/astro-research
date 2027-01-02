"""Do LIGO's unexplained bursts look like the reference signals of collapse_signals.py?

For each burst, every shape is fitted to both detectors and compared with ordinary events: a plain pulse,
a ringing black hole and a merger. Made-up copies of the best ordinary and the best collapse fit, hidden in
quiet stretches of the same data, show how much the comparison can be trusted.
Method and result: docs/collapse-bursts.md. Needs numpy, scipy, h5py and lalsuite.

    python3 python/collapse_bursts.py 200114_020818 1263002916.2 H1=H.hdf5 L1=L.hdf5 [--glitches H1.csv L1.csv]

The files are 4096 s at 4 kHz from gwosc.org; --glitches takes Gravity Spy lists (zenodo.org/records/5649212).
"""
import argparse
import csv
import json

import h5py
import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d

import collapse_signals as signals

FS = 4096
LOW, HIGH = 20, 1500  # Hz
N = 2 * FS  # samples of a cut-out
F = np.fft.rfftfreq(N, 1 / FS)
LONG = 8 * FS  # samples for the noise spectrum
FLIGHT = {"H1L1": 0.011, "H1V1": 0.028, "L1V1": 0.028}  # s, longest travel time between the sites, and a bit more
ORDINARY, COLLAPSE = ("pulse", "ringing", "merger"), tuple(signals.SHAPES)


class Strain:
    def __init__(self, name, path):
        with h5py.File(path) as f:
            self.start = int(f["meta/GPSstart"][()])
            x = f["strain/Strain"][:]
            dq, names = f["quality/simple/DQmask"][:], [n.decode() for n in f["quality/simple/DQShortnames"][:]]
            has_inj_mask = "quality/injections/Injmask" in f
            has_inj_names = "quality/injections/InjShortnames" in f
            assert has_inj_mask == has_inj_names
            has_inj = has_inj_mask
            inj = f["quality/injections/Injmask"][:] if has_inj else None
            inames = [n.decode() for n in f["quality/injections/InjShortnames"][:]] if has_inj else []
            assert f["meta/Detector"][()].decode() == name and len(x) == len(dq) * FS
            if has_inj:
                assert len(x) == len(inj) * FS
        good = np.isfinite(x) & np.repeat((dq >> names.index("DATA")) & 1 == 1, FS)
        for flag in ("CBC_CAT1", "BURST_CAT1", "BURST_CAT2"):
            if flag in names:
                good &= np.repeat((dq >> names.index(flag)) & 1 == 1, FS)
        if has_inj:
            for flag in ("NO_CBC_HW_INJ", "NO_BURST_HW_INJ", "NO_DETCHAR_HW_INJ"):
                if flag in inames:
                    good &= np.repeat((inj >> inames.index(flag)) & 1 == 1, FS)
        self.name, self.good, self.x = name, good, np.where(good, x, 0.0)
        w = np.hanning(LONG)
        p = [np.abs(np.fft.rfft(w * self.x[i:i + LONG])) ** 2 for i in range(0, len(x) - LONG, LONG // 2)
             if good[i:i + LONG].all()]
        s = np.median(p, axis=0) / np.log(2) * 2 / (FS * np.sum(w**2))
        f = np.fft.rfftfreq(LONG, 1 / FS)
        self.psd = np.where((f < LOW) | (f > HIGH), np.inf, s)

    def white(self, gps, add=None):
        """Whitened cut-out centred on gps, in units of its noise; `add` is a whitened signal."""
        c = round((gps - self.start) * FS)
        a = max(0, min(len(self.x) - LONG, c - LONG // 2))
        if not (N <= c - a <= LONG - N // 2 and self.good[a:a + LONG].all()):
            return None
        edge = np.minimum(1, np.minimum(np.arange(LONG), np.arange(LONG)[::-1]) / FS * 2)
        y = np.fft.irfft(np.fft.rfft(self.x[a:a + LONG] * np.sin(np.pi / 2 * edge) ** 2) / np.sqrt(self.psd * FS / 2), LONG)
        y = y[c - a - N // 2:c - a + N // 2]
        return y if add is None else y + add


def merger(mass, ratio, spin):
    import lal
    import lalsimulation as sim

    m2 = mass / (1 + ratio) * lal.MSUN_SI
    h = sim.SimInspiralChooseFDWaveform(m2 * ratio, m2, 0, 0, spin, 0, 0, spin, 1e25, 0, 0, 0, 0, 0,
                                        FS / N, LOW, FS / 2, LOW, None, sim.IMRPhenomD)[0]
    out = np.zeros(len(F), complex)
    out[:len(h.data.data)] = h.data.data[:len(F)]
    return out


def library(include_merger=True):
    """Names, settings and spectra (one-sided, any size) of every signal that is tried."""
    rows, spectra = [], []
    pitches = np.geomspace(LOW, 1300, 130)  # 3% steps
    late = np.arange(N) / FS
    for name in COLLAPSE:
        for p in pitches:
            rows.append((name, p, 0, 0))
            spectra.append(np.fft.rfft(np.roll(signals.sample(name, p, N), N // 2)))
    for p in pitches:
        for q in np.geomspace(0.5, 24, 11):
            tau = q / (np.sqrt(2) * np.pi * p)
            rows.append(("pulse", p, q, 0))
            spectra.append(np.exp(-((np.pi * tau * (F - p)) ** 2)))
            if q > 0.7:
                rows.append(("ringing", p, q, 0))
                spectra.append(np.fft.rfft(np.exp(-np.pi * p * late / q + 2j * np.pi * p * late).real))
    if include_merger:
        for m in np.geomspace(15, 600, 90):
            for ratio in (1.01, 2, 4, 7):
                for spin in (-0.8, -0.4, 0, 0.4, 0.8):
                    rows.append(("merger", m, ratio, spin))
                    spectra.append(merger(m, ratio, spin))
    return rows, np.array([s / np.abs(s).max() for s in spectra], np.complex64)


class Bank:
    """The library as one detector would see it, whitened and of unit size."""

    def __init__(self, spectra, psd):
        w = spectra / np.sqrt(psd[::LONG // N])
        self.w = (w / np.sqrt(2 * np.sum(np.abs(w) ** 2, axis=1, keepdims=True) / N)).astype(np.complex64)

    def snr2(self, y, reach):
        """Squared SNR of each signal (free phase) at every sample within `reach` of the middle."""
        d = np.fft.rfft(y)
        k = np.arange(N // 2 - reach, N // 2 + reach + 1)
        out = np.empty((len(self.w), len(k)), np.float32)
        full = np.zeros((256, N), np.complex64)
        for i in range(0, len(self.w), 256):
            b = self.w[i:i + 256]
            full[:len(b), :len(F)] = d * b.conj()
            z = np.fft.ifft(full[:len(b)], axis=1)
            out[i:i + 256] = np.abs(2 * z[:, k]) ** 2
        return out


def fit(banks, cuts, flight, reach):
    """Best squared SNR of each signal over arrival times that light allows; with the SNR in each detector."""
    a = banks[0].snr2(cuts[0], reach)
    if len(cuts) == 1:
        i = a.argmax(1)
        return a.max(1), [np.sqrt(a.max(1))], [i - reach]
    m = int(flight * FS)
    b = banks[1].snr2(cuts[1], reach + m)
    r = np.arange(len(a))
    i = (a + maximum_filter1d(b, 2 * m + 1, axis=1, mode="constant")[:, m:m + a.shape[1]]).argmax(1)
    j = i + b[r[:, None], i[:, None] + np.arange(2 * m + 1)].argmax(1)
    x, y = a[r, i], b[r, j]
    return x + y, [np.sqrt(x), np.sqrt(y)], [i - reach, j - reach - m]


class Judge:
    def __init__(self, rows):
        self.kind = np.array([r[0] for r in rows])
        self.rows = rows

    def best(self, s, kinds):
        i = np.flatnonzero(np.isin(self.kind, kinds))
        return i[s[i].argmax()]

    def lead(self, s):
        """Squared SNR of the best collapse shape minus that of the best ordinary event."""
        return s[self.best(s, COLLAPSE)] - s[self.best(s, ORDINARY)]


def made(bank, row, size, shift):
    """Whitened signal of the given SNR, `shift` samples from the middle."""
    return size * np.fft.irfft(bank.w[row] * np.exp(-2j * np.pi * F * (N // 2 + shift) / FS), N)


def twin(y, other, burst):
    """SNR of the burst when another event in the same whitened cut-out is the template (sign and phase kept).

    Times are samples from the middle. Also gives the stretch of time that fits best."""
    best = (0, 0)
    for width in (0.02, 0.03, 0.045):
        n = int(width * FS)
        x = np.arange(-n, n + 1)
        cut = y[N // 2 + other - 2 * n:N // 2 + other + 2 * n + 1]
        for stretch in np.geomspace(0.5, 2, 29):
            g = gaussian_filter1d(np.interp(x / stretch, np.arange(-2 * n, 2 * n + 1), cut) * np.hanning(2 * n + 1) ** 0.25, 3)
            around = y[N // 2 + burst - n - 120:N // 2 + burst + n + 121]
            best = max(best, (float(np.correlate(around, g).max() / np.sqrt(np.sum(g**2))), round(float(stretch), 2)))
    return best


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("name")
    p.add_argument("gps", type=float)
    p.add_argument("files", nargs=2, help="detector=file")
    p.add_argument("--within", type=float, default=0.3, help="s around gps in which the burst is looked for, at most 0.9")
    p.add_argument("--above", type=float, default=0, help="least pitch in Hz of the pulse used to find the burst")
    p.add_argument("--trials", type=int, default=200)
    p.add_argument("--glitches", nargs="*", default=[], help="Gravity Spy lists, in the order of the files")
    p.add_argument("--twin", type=float, help="GPS time of another event in the first detector, used as a template")
    p.add_argument("--out", help="JSON file for the numbers")
    a = p.parse_args()
    rng = np.random.default_rng(1)
    det = [Strain(*f.split("=", 1)) for f in a.files]
    flight = FLIGHT["".join(d.name for d in det)]
    rows, spectra = library()
    judge, banks = Judge(rows), [Bank(spectra, d.psd) for d in det]

    cuts = [d.white(a.gps) for d in det]
    s, _, at = fit(banks, cuts, flight, int(a.within * FS))
    first = np.array([r[0] == "pulse" and r[1] >= a.above for r in rows]) if a.above else np.ones(len(rows), bool)
    gps = a.gps + at[0][np.where(first, s, 0).argmax()] / FS  # found; now centre on it
    cuts = [d.white(gps) for d in det]
    near = int(0.06 * FS)
    s, size, at = fit(banks, cuts, flight, near)
    out = {"name": a.name, "gps": round(gps, 3), "detectors": [d.name for d in det], "fits": {}}
    print(f"{a.name}: strongest at {gps:.3f}")
    for k in ORDINARY + COLLAPSE:
        i = judge.best(s, [k])
        out["fits"][k] = [round(float(np.sqrt(s[i])), 2), *(round(float(z[i]), 1) for z in size),
                          *(round(float(v), 2) for v in rows[i][1:])]
        print(f"  {k:<12} SNR {np.sqrt(s[i]):5.1f}  ({', '.join(f'{d.name} {z[i]:.1f}' for d, z in zip(det, size))})  "
              f"{[round(float(v), 2) for v in rows[i][1:]]}")
    lead = judge.lead(s)
    plain, shape = judge.best(s, ORDINARY), judge.best(s, COLLAPSE)

    quiet = []
    while len(quiet) < a.trials:
        t = det[0].start + rng.uniform(20, 4076)
        y = [d.white(t) for d in det]
        if abs(t - gps) > 16 and all(v is not None and np.abs(v[N // 2 - FS // 4:N // 2 + FS // 4]).max() < 5.5 for v in y):
            quiet.append(y)

    def leads(row):
        """Lead found for copies of a fit, put back at the strengths and times it had."""
        r = []
        for y in quiet:
            z = [v + made(b, row, size[j][row], at[j][row]) for j, (v, b) in enumerate(zip(y, banks))]
            r.append(judge.lead(fit(banks, z, flight, near)[0]))
        return np.array(r)

    as_plain, as_shape = leads(plain), leads(shape)
    out |= {"lead": round(float(lead), 1), "ordinary": rows[plain][0], "collapse": rows[shape][0],
            "ordinary_reaches": round(float((as_plain >= lead).mean()), 2),
            "collapse_below": round(float((as_shape <= lead).mean()), 2),
            "ordinary_range": [round(float(v), 1) for v in np.quantile(as_plain, (0.05, 0.5, 0.95))],
            "collapse_range": [round(float(v), 1) for v in np.quantile(as_shape, (0.05, 0.5, 0.95))]}
    print(f"  lead of {rows[shape][0]} over {rows[plain][0]}: {lead:+.1f} in squared SNR. "
          f"Copies of the ordinary fit give {out['ordinary_range']}, {out['ordinary_reaches']:.0%} as much or more; "
          f"copies of the collapse fit give {out['collapse_range']}, {out['collapse_below']:.0%} as little or less")

    # is the weaker detector seeing the burst at all? Noise alone also gives it some SNR at the best time
    j = int(size[0][plain] > size[1][plain])
    one = Bank(spectra[[plain]], det[j].psd)
    chance = np.array([np.sqrt(one.snr2(y[j], int(flight * FS)).max()) for y in quiet])
    out["weaker"] = [det[j].name, round(float(size[j][plain]), 1), round(float((chance >= size[j][plain]).mean()), 3)]
    print(f"  {det[j].name} sees SNR {size[j][plain]:.1f}; noise alone gives that much in {out['weaker'][2]:.1%} of quiet stretches")

    # what is left after the best fit, in the 0.1 s around it, against the quiet stretches
    mid = slice(N // 2 - FS // 20, N // 2 + FS // 20)
    for j, d in enumerate(det):
        usual = np.array([np.sum(y[j][mid] ** 2) for y in quiet])
        rest = np.sum(cuts[j][mid] ** 2)
        for i in (plain, shape):
            left = rest - size[j][i] ** 2
            out.setdefault("left", {}).setdefault(d.name, []).append(round(float((left - np.median(usual)) / usual.std()), 1))
    print(f"  left over after the ordinary / collapse fit, in sigma: {out['left']}")

    if a.twin:
        middle = (gps + a.twin) / 2
        snr, stretch = twin(det[0].white(middle), round((a.twin - middle) * FS), round((gps - middle) * FS))
        out["twin"] = [round(snr, 1), stretch]
        print(f"  the event at {a.twin} as template: SNR {snr:.1f} in {det[0].name}, stretched {stretch} times")

    for j, path in enumerate(a.glitches):
        alone, _, _ = fit([banks[j]], [cuts[j]], 0, near)
        mine, found = judge.lead(alone), {}
        with open(path) as fh:
            listed = {round(float(g["event_time"]), 2): g for g in csv.DictReader(fh)}  # some are listed many times
        for t, g in listed.items():
            if det[j].start + 20 < t < det[j].start + 4076 and float(g["ml_confidence"]) > 0.9 and abs(t - gps) > 1 \
                    and 7.5 < float(g["snr"]) < 50:
                y = det[j].white(t)
                if y is not None:
                    v = fit([banks[j]], [y], 0, near)[0]
                    found.setdefault(g["ml_label"], []).append((round(float(np.sqrt(v.max())), 1), round(float(judge.lead(v)), 1)))
        every = [x for k in found.values() for x in k]
        out.setdefault("glitches", {})[det[j].name] = {"lead_alone": round(float(mine), 1), "found": found}
        print(f"  {det[j].name} alone: lead {mine:+.1f}; {len(every)} listed glitches in the file, "
              f"{sum(x[1] > 0 for x in every)} fit a collapse shape better than an ordinary event, "
              f"{sum(x[1] >= mine for x in every)} by as much as this one. "
              + ", ".join(f"{k} {sum(x[1] > 0 for x in v)}/{len(v)}" for k, v in sorted(found.items())))
    if a.out:
        with open(a.out, "w") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
