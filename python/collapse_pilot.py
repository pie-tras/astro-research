"""Pilot: would an echo test find a collapse better than a plain burst search in real LIGO noise?

Method and result: docs/naked-singularities.md. Needs numpy and h5py, and one 4096 s file at 4 kHz
of each LIGO detector from https://gwosc.org, covering the same time.

    python python/collapse_pilot.py H.hdf5 L.hdf5 [--known GPS] [--slides 1000] [--trials 300]

--known is the time of a merger in the files: it is recovered first and then kept out of the noise.
"""
import argparse
import itertools

import h5py
import numpy as np

FS = 4096
Q = 3.0  # short bursts: about one cycle either side of the peak
BANK = 60 * 1.35 ** np.arange(9)  # Hz, 60 to 660
LAGS = np.arange(int(0.012 * FS), int(0.180 * FS), 4)  # tried spacing of the copies, 1 ms steps
SHRINKS = (1.0,)  # tried length of the second gap relative to the first; see --shrink
RATIOS = (0.35, 0.5, 0.7)  # tried strength of each copy relative to the one before
FLOOR = 3.5  # least SNR of the first burst in each detector
UNEVEN = 2.5  # the two detectors are alike, so a much louder one means a glitch
LIGHT = int(0.010 * FS) + 2  # travel time between the sites, in samples
SEG = 8 * FS
TAPER = np.minimum(1, np.minimum(np.arange(SEG), np.arange(SEG)[::-1]) / FS)
TAPER = np.sin(np.pi / 2 * TAPER) ** 2  # strong noise below 35 Hz would leak in without it


def read(path):
    with h5py.File(path) as f:
        x = f["strain/Strain"][:]
        start = int(f["meta/GPSstart"][()])
        dq = f["quality/simple/DQmask"][:]
        inj = f["quality/injections/Injmask"][:]
        names = [n.decode() for n in f["quality/simple/DQShortnames"][:]]
        inames = [n.decode() for n in f["quality/injections/InjShortnames"][:]]
    bad = ~np.isfinite(x)
    for i, n in enumerate(names):
        if n in ("DATA", "CBC_CAT1", "BURST_CAT1", "BURST_CAT2"):
            bad |= np.repeat((dq >> i) & 1 == 0, FS)
    for i, n in enumerate(inames):  # a set bit means: no test signal of this kind
        if "CW" in n or "STOCH" in n:  # too weak and steady to look like a burst
            continue
        bad |= np.repeat((inj >> i) & 1 == 0, FS)
    return np.where(np.isfinite(x), x, 0.0), bad, start


def noise_power(x):
    """Median of overlapping spectra, one-sided, for segments of SEG samples."""
    w = np.hanning(SEG)
    p = [np.abs(np.fft.rfft(w * x[i:i + SEG])) ** 2 for i in range(0, len(x) - SEG, SEG // 2)]
    s = np.median(p, axis=0) / np.log(2) * 2 / (FS * np.sum(w**2))
    f = np.fft.rfftfreq(SEG, 1 / FS)
    s[(f < 35) | (f > 1600)] = np.inf
    return s


def wavelet(f0):
    """Spectrum of a one-sided (complex) sine-Gaussian centred on time 0."""
    f = np.fft.rfftfreq(SEG, 1 / FS)
    tau = Q / (np.sqrt(2) * np.pi * f0)
    return np.exp(-((np.pi * tau * (f - f0)) ** 2)).astype(complex)


def templates(psd):
    out = []
    for f0 in BANK:
        h = wavelet(f0)
        out.append(h / np.sqrt(4 * np.sum(np.abs(h) ** 2 / psd) * FS / SEG) / psd)
    return np.array(out)


def snr(x, tmpl):
    """SNR series |z| for every template; x has SEG samples."""
    full = np.zeros((len(tmpl), SEG), complex)
    full[:, :SEG // 2 + 1] = np.fft.rfft(x * TAPER) / FS * tmpl
    return np.abs(np.fft.ifft(full, axis=1) * SEG * 4 * FS / SEG).astype(np.float32)


def long_snr(x, tmpl):
    out = np.zeros((len(tmpl), len(x)), np.float32)
    q = SEG // 4
    for i in range(0, len(x) - SEG + 1, SEG // 2):
        out[:, i + q:i + 3 * q] = snr(x[i:i + SEG], tmpl)[:, q:3 * q]
    return out


def peaks(z, bad):
    """Local maxima above FLOOR, one per 20 ms and template."""
    out = []
    w = int(0.01 * FS)
    for row in z:
        r = np.where(bad, 0, row)
        i = np.flatnonzero((r[1:-1] > FLOOR) & (r[1:-1] >= r[:-2]) & (r[1:-1] > r[2:])) + 1
        keep = [j for j in i if r[j] >= r[max(0, j - w):j + w + 1].max()]
        out.append(np.array([j for j in keep if w < j < len(r) - 3 * LAGS[-1]], int))
    return out


def score(zh, zl, k, i, j):
    """Plain and echo statistic for first bursts at sample i (H) and j (L), template k."""
    plain = zh[k, i] ** 2 + zl[k, j] ** 2
    best = np.zeros(len(i))
    for r, k2 in itertools.product(RATIOS, SHRINKS):
        second = LAGS + (LAGS * k2).astype(int)
        s = 0
        for z, t in ((zh, i), (zl, j)):
            first = z[k][t][:, None]
            # a copy louder than it should be (by 2 in SNR) is another glitch, so it counts no more
            b = np.minimum(z[k][t[:, None] + LAGS], r * first + 2)
            c = np.minimum(z[k][t[:, None] + second], r * r * first + 2)
            a = first + r * b + r * r * c
            s = s + a**2 / (1 + r**2 + r**4)
        best = np.maximum(best, s.max(1))
    x = zh[k, i] / zl[k, j]
    even = (x < UNEVEN) & (x > 1 / UNEVEN)
    return plain * even, best * even


def pairs(ph, pl, shift, n):
    """Peaks of H and (shifted) L within the light travel time."""
    l = np.sort((pl + shift) % n)
    a, b = np.searchsorted(l, ph - LIGHT), np.searchsorted(l, ph + LIGHT, "right")
    i = np.repeat(ph, b - a)
    j = np.concatenate([l[x:y] for x, y in zip(a, b)]) if len(i) else np.array([], int)
    return i, (j - shift) % n


def train(f0, lag, ratio, phase, shrink):
    """Burst followed by weaker copies (ratio 0: a single burst)."""
    f = np.fft.rfftfreq(SEG, 1 / FS)
    h, t, a = 0, 0.0, 1.0
    for n in range(5 if ratio else 1):
        h = h + a * np.exp(-2j * np.pi * f * t)
        t, lag, a = t + lag, lag * shrink, a * ratio
    return h * wavelet(f0) * np.exp(1j * phase)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("h1")
    p.add_argument("l1")
    p.add_argument("--known", type=float)
    p.add_argument("--slides", type=int, default=1000)
    p.add_argument("--trials", type=int, default=300)
    p.add_argument("--shrink", type=float, default=0.97, help="each gap of the fakes relative to the one before")
    a = p.parse_args()
    if a.shrink < 0.95:  # then search for shrinking gaps as well
        global SHRINKS
        SHRINKS = (1.0, 0.9, 0.8, 0.7, 0.6)
    rng = np.random.default_rng(1)
    (xh, badh, t0), (xl, badl, t1) = read(a.h1), read(a.l1)
    assert t0 == t1 and len(xh) == len(xl)
    n = len(xh)
    sh, sl = noise_power(xh), noise_power(xl)
    th, tl = templates(sh), templates(sl)
    zh, zl = long_snr(xh, th), long_snr(xl, tl)
    for z, bad in ((zh, badh), (zl, badl)):
        bad[:SEG // 4] = bad[-SEG // 2:] = True
    print(f"usable seconds: H {(~badh).sum() / FS:.0f}, L {(~badl).sum() / FS:.0f}; "
          f"typical SNR against pure noise: H {np.sqrt(np.median(zh[3]**2) / np.log(4)):.2f}, "
          f"L {np.sqrt(np.median(zl[3]**2) / np.log(4)):.2f}")

    if a.known:
        c = int((a.known - t0) * FS)
        cut = slice(c - FS // 2, c + FS // 2)
        k, i = np.unravel_index(zh[:, cut].argmax(), zh[:, cut].shape)
        i += cut.start
        j = i - LIGHT + zl[k, i - LIGHT:i + LIGHT].argmax()
        pl, ec = score(zh, zl, k, np.array([i]), np.array([j]))
        print(f"known event: H SNR {zh[k, i]:.1f} at {t0 + i / FS:.3f}, L SNR {zl[k, j]:.1f}, "
              f"{(i - j) / FS * 1e3:+.1f} ms after L, {BANK[k]:.0f} Hz; "
              f"plain {pl[0]**.5:.1f}, echo {ec[0]**.5:.1f}")
        for bad in (badh, badl):
            bad[c - 8 * FS:c + 8 * FS] = True

    ph, pk = peaks(zh, badh), peaks(zl, badl)
    bg = []  # loudest plain and echo score in each half second with a chance pair
    live = 0.0
    for s in range(1, a.slides + 1):
        shift = int(s * n / (a.slides + 1))
        live += (~badh & ~np.roll(badl, shift)).sum() / FS if s <= 20 else 0
        got = []
        for k in range(len(BANK)):
            i, j = pairs(ph[k], pk[k], shift, n)
            if len(i):
                q, e = score(zh, zl, k, i, j)
                got.append(np.column_stack([i // (FS // 2), q, e]))
        if got:
            g = np.concatenate(got)
            for cell in np.unique(g[:, 0]):
                m = g[g[:, 0] == cell]
                bg.append((m[:, 1].max(), m[:, 2].max()))
    live = live / min(20, a.slides) * a.slides / 86400
    bg = np.sqrt(np.array(bg))
    print(f"background: {live:.1f} days from {a.slides} time shifts, {len(bg)} chance pairs")
    nfa = max(1, int(live))  # one false alarm per day
    cutp, cute = np.sort(bg[:, 0])[-nfa], np.sort(bg[:, 1])[-nfa]
    print(f"threshold for 1 false alarm a day: plain {cutp:.2f}, echo {cute:.2f}")
    print(f"loudest by chance: plain {bg[:, 0].max():.1f}, echo {bg[:, 1].max():.1f}")

    free = np.flatnonzero(~(badh | badl))
    free = free[(free > SEG) & (free < n - SEG)]

    def trial(ratio, level):
        """One fake at network SNR `level` (first burst alone). Returns plain, echo, echo gain."""
        c = rng.choice(free)
        f0 = np.exp(rng.uniform(np.log(70), np.log(600)))
        h = train(f0, rng.uniform(0.015, 0.150), ratio, rng.uniform(0, 2 * np.pi), a.shrink)
        one = wavelet(f0)
        f = np.fft.rfftfreq(SEG, 1 / FS)
        rel = rng.uniform(0.7, 1.4)
        dt = rng.uniform(-0.01, 0.01)
        nh = 4 * np.sum(np.abs(one) ** 2 / sh) * FS / SEG
        nl = 4 * np.sum(np.abs(one) ** 2 / sl) * FS / SEG * rel**2
        g = level / np.sqrt(nh + nl)
        mid = np.exp(-2j * np.pi * f * SEG / 2 / FS)
        z = []
        for x, t, amp, d in ((xh, th, g, 0.0), (xl, tl, -g * rel, dt)):
            seg = x[c - SEG // 2:c + SEG // 2] + np.fft.irfft(h * mid * amp * np.exp(-2j * np.pi * f * d), SEG) * FS
            z.append(snr(seg, t))
        bestp = beste = 0.0
        quiet = np.ones(SEG, bool)
        quiet[SEG // 2 - FS // 20:SEG // 2 + FS // 20] = False
        phs, pls = peaks(z[0], quiet), peaks(z[1], quiet)
        gain = 0.0
        for k in range(len(BANK)):
            i, j = pairs(phs[k], pls[k], 0, SEG)
            if len(i):
                q, e = score(z[0], z[1], k, i, j)
                m = q.argmax()
                if q[m] > bestp:
                    bestp, gain = q[m], e[m] - q[m]
                beste = max(beste, e.max())
        return bestp**0.5, beste**0.5, gain

    levels = (8, 9, 10, 11, 12, 15, 20, 30)
    single = {v: np.array([trial(0, v) for _ in range(a.trials)]) for v in levels}
    print("\nFound at 1 false alarm a day, % (plain / echo), and % of found trains told from a single burst")
    print("(at most 1% of single bursts mistaken for a train)")
    print("SNR of first burst " + "".join(f"{v:>16}" for v in levels))
    for ratio in (0, 0.35, 0.5, 0.7):
        row = ""
        for v in levels:
            r = single[v] if ratio == 0 else np.array([trial(ratio, v) for _ in range(a.trials)])
            fp, fe = r[:, 0] > cutp, r[:, 1] > cute
            lim = np.quantile(single[v][:, 2], 0.99)
            told = np.mean(r[fp | fe, 2] > lim) * 100 if (fp | fe).sum() > 10 else np.nan
            row += f"{fp.mean() * 100:5.0f}/{fe.mean() * 100:3.0f} {told:5.0f}%"
        print(f"copies x {ratio:<9} {row}")


if __name__ == "__main__":
    main()
