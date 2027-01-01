"""Pilot: would an echo test find a collapse better than a plain burst search in real LIGO noise?

Both searches rank pairs of excess power in the two detectors. They do not test whether the
waves agree in phase, as a real coherent search does. Method and result: docs/naked-singularities.md. Needs numpy and h5py, and one 4096 s file at 4 kHz
of each LIGO detector from https://gwosc.org, covering the same time.

    python3 python/collapse_pilot.py H.hdf5 L.hdf5 [--known GPS] [--shrink 0.75] [--shapes]

--known is the time of a merger in the files: it is recovered first and then kept out of the noise.
"""
import argparse
import hashlib

import h5py
import numpy as np

import collapse_signals

FS = 4096
Q = 3.0  # short bursts: about one cycle either side of the peak
BANK = 60 * 1.35 ** np.arange(9)  # Hz, 60 to 660
LAGS = np.arange(int(0.012 * FS), int(0.180 * FS), 4)  # tried spacing of the copies, 1 ms steps
BANKS = ((1.0,), (1.0, 0.875, 0.75, 0.625))  # two echo tests: second gap as long as the first, or also shorter
RATIOS = (0.35, 0.5, 0.7)  # tried strength of each copy relative to the one before
FLOOR = 3.5  # least SNR of the first burst in each detector
UNEVEN = 2.5  # the two detectors are alike, so a much louder one means a glitch
LIGHT = int(0.010 * FS) + 2  # travel time between the sites, in samples
SEG = 8 * FS
PAD = FS // 2  # distance kept from flagged data
TAPER = np.minimum(1, np.minimum(np.arange(SEG), np.arange(SEG)[::-1]) / FS)
TAPER = np.sin(np.pi / 2 * TAPER) ** 2  # strong noise below 35 Hz would leak in without it


def read(path, detector):
    """Strain, samples to leave out, and GPS start. Refuses files that lack a flag we rely on."""
    with h5py.File(path) as f:
        x = f["strain/Strain"][:]
        step = f["strain/Strain"].attrs["Xspacing"]
        start, length = int(f["meta/GPSstart"][()]), int(f["meta/Duration"][()])
        name = f["meta/Detector"][()].decode()
        dq = f["quality/simple/DQmask"][:]
        inj = f["quality/injections/Injmask"][:]
        names = [n.decode() for n in f["quality/simple/DQShortnames"][:]]
        inames = [n.decode() for n in f["quality/injections/InjShortnames"][:]]
    if name != detector or abs(step * FS - 1) > 1e-9 or not len(x) / FS == length == len(dq) == len(inj):
        raise SystemExit(f"{path}: expected {detector} at {FS} Hz with one flag a second")
    bad = ~np.isfinite(x)
    for need, have, mask in ((("DATA", "CBC_CAT1", "BURST_CAT1", "BURST_CAT2"), names, dq),
                             (("NO_CBC_HW_INJ", "NO_BURST_HW_INJ", "NO_DETCHAR_HW_INJ"), inames, inj)):
        for n in need:  # a set bit means good; .index fails if the flag is missing
            bad |= np.repeat((mask >> have.index(n)) & 1 == 0, FS)
    for n in ("NO_CW_HW_INJ", "NO_STOCH_HW_INJ"):  # kept: far too weak and steady to look like a burst
        k = int(((inj >> inames.index(n)) & 1 == 0).sum())
        if k:
            print(f"{detector}: {k} s with {n} unset are kept")
    with open(path, "rb") as f:
        print(f"{detector}: {path} sha256 {hashlib.file_digest(f, 'sha256').hexdigest()}")
    return np.where(np.isfinite(x), x, 0.0), bad, start


def noise_power(x, bad):
    """Median of overlapping spectra without flagged samples, one-sided, for SEG samples."""
    w = np.hanning(SEG)
    p = [np.abs(np.fft.rfft(w * x[i:i + SEG])) ** 2 for i in range(0, len(x) - SEG, SEG // 2)
         if not bad[i:i + SEG].any()]
    s = np.median(p, axis=0) / np.log(2) * 2 / (FS * np.sum(w**2))
    f = np.fft.rfftfreq(SEG, 1 / FS)
    s[(f < 35) | (f > 1600)] = np.inf
    return s


def usable(bad, pad=PAD):
    """Samples where a first burst may sit: no flag from `pad` before it to `pad` after its last copy."""
    c = np.concatenate([[0], np.cumsum(bad)])
    i = np.arange(len(bad))
    a, b = np.maximum(i - pad, 0), np.minimum(i + 2 * LAGS[-1] + pad + 1, len(bad))
    return (c[b] == c[a]) & (i >= pad) & (i + 2 * LAGS[-1] + pad < len(bad))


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


def peaks(z, good):
    """Local maxima above FLOOR, one per 20 ms and template."""
    out = []
    w = int(0.01 * FS)
    for row in z:
        r = np.where(good, row, 0)
        i = np.flatnonzero((r[1:-1] > FLOOR) & (r[1:-1] >= r[:-2]) & (r[1:-1] > r[2:])) + 1
        keep = [j for j in i if r[j] >= r[max(0, j - w):j + w + 1].max()]
        out.append(np.array([j for j in keep if w < j < len(r) - 3 * LAGS[-1]], int))
    return out


def clear(k):
    """Least gap, in samples, at which a burst no longer overlaps its own copy: 3 widths."""
    return int(np.ceil(3 * Q / (np.sqrt(2) * np.pi * BANK[k]) * FS))


def score(zh, zl, k, i, j):
    """Squared plain score, then one echo score per bank, for first bursts at i (H) and j (L), template k."""
    x = zh[k, i] / zl[k, j]
    even = (x < UNEVEN) & (x > 1 / UNEVEN)
    out = [zh[k, i] ** 2 + zl[k, j] ** 2]
    seen = {}
    for shrink in BANKS[-1]:
        lags = LAGS[LAGS * shrink >= clear(k)]
        second = lags + (lags * shrink).astype(int)
        z1 = [(z[k][t][:, None], z[k][t[:, None] + lags], z[k][t[:, None] + second]) for z, t in ((zh, i), (zl, j))]
        best = np.zeros(len(i))
        for r in RATIOS:
            s = 0
            for first, b, c in z1:
                # a copy louder than it should be (by 2 in SNR) is another glitch, so it counts no more
                a = first + r * np.minimum(b, r * first + 2) + r * r * np.minimum(c, r * r * first + 2)
                s = s + a**2 / (1 + r**2 + r**4)
            best = np.maximum(best, s.max(1))
        seen[shrink] = best
    out += [np.max([seen[x] for x in bank], axis=0) for bank in BANKS]
    return np.array(out) * even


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
    p.add_argument("--slides", type=int, default=200)
    p.add_argument("--trials", type=int, default=150)
    p.add_argument("--controls", type=int, default=800, help="single bursts to set the second look, and as many to test it")
    p.add_argument("--shrink", type=float, default=0.97, help="each gap of the fakes relative to the one before")
    p.add_argument("--shapes", action="store_true", help="also hide the reference signals of collapse_signals.py")
    a = p.parse_args()
    rng = np.random.default_rng(1)
    (xh, badh, t0), (xl, badl, t1) = read(a.h1, "H1"), read(a.l1, "L1")
    assert t0 == t1 and len(xh) == len(xl)
    n = len(xh)
    flagged = [b.copy() for b in (badh, badl)]
    if a.known:
        c = int((a.known - t0) * FS)
        for bad in flagged:
            bad[c - 8 * FS:c + 8 * FS] = True
    sh, sl = noise_power(xh, flagged[0]), noise_power(xl, flagged[1])
    th, tl = templates(sh), templates(sl)
    zh, zl = long_snr(xh, th), long_snr(xl, tl)
    for bad in flagged:
        bad[:SEG // 4] = bad[-SEG // 2:] = True
    oh, ol = usable(flagged[0]), usable(flagged[1])
    print(f"usable seconds: H {oh.sum() / FS:.0f}, L {ol.sum() / FS:.0f}, both {(oh & ol).sum() / FS:.0f}; "
          f"typical SNR against pure noise: H {np.sqrt(np.median(zh[3]**2) / np.log(4)):.2f}, "
          f"L {np.sqrt(np.median(zl[3]**2) / np.log(4)):.2f}")

    if a.known:
        cut = slice(c - FS // 2, c + FS // 2)
        k, i = np.unravel_index(zh[:, cut].argmax(), zh[:, cut].shape)
        i += cut.start
        j = i - LIGHT + zl[k, i - LIGHT:i + LIGHT].argmax()
        pl, ec, _ = score(zh, zl, k, np.array([i]), np.array([j]))
        print(f"known event: H SNR {zh[k, i]:.1f} at {t0 + i / FS:.3f}, L SNR {zl[k, j]:.1f}, "
              f"{(i - j) / FS * 1e3:+.1f} ms after L, {BANK[k]:.0f} Hz; "
              f"plain {pl[0]**.5:.1f}, echo {ec[0]**.5:.1f}")

    ph, pk = peaks(zh, oh), peaks(zl, ol)
    bg = []  # slide, loudest plain and echo scores of each cluster of chance pairs
    live = 0
    for s in range(1, a.slides + 1):
        shift = int(s * n / (a.slides + 1))
        live += np.count_nonzero(oh & np.roll(ol, shift))
        got = []
        for k in range(len(BANK)):
            i, j = pairs(ph[k], pk[k], shift, n)
            if len(i):
                got.append(np.column_stack([i, score(zh, zl, k, i, j).T]))
        if got:
            g = np.concatenate(got)
            g = g[g[:, 0].argsort()]
            while len(g):  # a cluster is everything within 0.5 s of its first pair
                m = np.searchsorted(g[:, 0], g[0, 0] + FS // 2, "right")
                bg.append((s, *g[:m, 1:].max(0)))
                g = g[m:]
    live = live / FS / 86400
    bg = np.array(bg)
    bg[:, 1:] **= 0.5
    print(f"background: {live:.2f} days in {a.slides} time shifts of the same {(oh & ol).sum() / FS / 3600:.2f} h, "
          f"{len(bg)} chance clusters")

    def cut_at(col, rows, days):  # exactly round(days) clusters are louder
        return np.sort(rows[:, col])[-round(days) - 1]

    cuts = np.array([cut_at(c, bg, live) for c in (1, 2, 3)])
    print("threshold for 1 false alarm a day (from even / odd shifts alone):")
    for c, name in enumerate(("plain", "echo, equal gaps", "echo, also shrinking gaps")):
        half = [cut_at(c + 1, bg[bg[:, 0] % 2 == x], live / 2) for x in (0, 1)]
        print(f"  {name:<26}{cuts[c]:6.2f} ({half[0]:.2f} / {half[1]:.2f})")

    free = np.flatnonzero(usable(flagged[0], 2 * PAD) & usable(flagged[1], 2 * PAD))
    free = free[(free > SEG) & (free < n - SEG)]

    def trial(ratio, level, name=None):
        """One fake at network SNR `level` (first burst alone, or all of the named reference signal).

        Returns the loudest plain and echo scores, and the echo score (equal gaps) of the loudest
        plain pair minus its plain score, both squared, which is what a second look can use.
        """
        c = rng.choice(free)
        f0 = np.exp(rng.uniform(np.log(70), np.log(600)))
        h = train(f0, rng.uniform(max(0.015, 3 * Q / (np.sqrt(2) * np.pi * f0) / a.shrink), 0.150), ratio, rng.uniform(0, 2 * np.pi), a.shrink)
        one = wavelet(f0)
        if name:  # sample() puts the strongest swing in the middle; move it to time 0 as in train()
            one = h = np.fft.rfft(np.roll(collapse_signals.sample(name, f0, SEG), SEG // 2)) / FS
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
        near = np.zeros(SEG, bool)
        near[SEG // 2 - FS // 20:SEG // 2 + FS // 20] = True
        phs, pls = peaks(z[0], near), peaks(z[1], near)
        best, gain = np.zeros(3), 0.0
        for k in range(len(BANK)):
            i, j = pairs(phs[k], pls[k], 0, SEG)
            if len(i):
                q = score(z[0], z[1], k, i, j)
                m = q[0].argmax()
                if q[0, m] > best[0]:
                    gain = q[1, m] - q[0, m]
                best = np.maximum(best, q.max(1))
        return *np.sqrt(best), gain

    levels = (9, 10, 12, 15, 20)
    bins = np.array([0, 12, 14, 17, 21, np.inf])  # measured plain score, known for a real burst too

    def singles(count):
        r = np.array([trial(0, rng.uniform(9, 24)) for _ in range(count)])
        return r[r[:, 0] > cuts[0]]

    tune = singles(a.controls)
    limit = np.array([np.quantile(g, 0.99) if len(g) >= 50 else np.inf for g in
                      (tune[(tune[:, 0] >= x) & (tune[:, 0] < y), 3] for x, y in zip(bins, bins[1:]))])

    def told(r):  # as a train, among bursts that the plain search found
        r = r[r[:, 0] > cuts[0]]
        return (r[:, 3] > limit[np.searchsorted(bins, r[:, 0], "right") - 1]).sum(), len(r)

    wrong, seen = told(singles(a.controls))
    print(f"second look: {wrong} of {seen} fresh single bursts mistaken for a train (aim 1%)")
    print("\nFound at 1 false alarm a day, %: plain / echo, equal gaps / echo, also shrinking gaps;")
    print("then trains recognized by the second look / found by the plain search")
    print("SNR of first burst " + "".join(f"{v:>22}" for v in levels))
    wins = np.zeros(2, int)
    for ratio in (0, 0.35, 0.5, 0.7):
        row = ""
        for v in levels:
            r = np.array([trial(ratio, v) for _ in range(a.trials)])
            hit = r[:, :3] > cuts
            if ratio:
                wins += (hit[:, 2] & ~hit[:, 1]).sum(), (hit[:, 1] & ~hit[:, 2]).sum()
            x, y = told(r)
            row += "{:7.0f}/{:3.0f}/{:3.0f}".format(*hit.mean(0) * 100) + f" {x:3}/{y:<3}"
        print(f"copies x {ratio:<9} {row}")
    print(f"same trains: {wins[0]} found only when shrinking gaps are searched too, {wins[1]} only without")
    if a.shapes:
        print("\nReference signals, by total SNR: found by the plain search, % / taken for a train / found")
        for name in collapse_signals.SHAPES:
            row = ""
            for v in levels:
                r = np.array([trial(0, v, name) for _ in range(a.trials)])
                row += f"{(r[:, 0] > cuts[0]).mean() * 100:10.0f}" + " {:3}/{:<3}".format(*told(r))
            print(f"{name:<12}{row}")


if __name__ == "__main__":
    main()
