"""Reference signals for a collapse whose singularity stays visible: plausible shapes, not predictions.

Nobody has calculated the gravitational waves of such an event. Each shape below combines known facts
with a stated guess: see docs/naked-singularities.md. Needs numpy.

    python3 python/collapse_signals.py export slow --pitch 120 --out slow.csv     # one shape, 4096 Hz
    python3 python/collapse_signals.py plot docs/assets/collapse-signals.png      # needs matplotlib
    python3 python/collapse_signals.py compare H.hdf5                             # needs h5py, scipy, lalsuite

`compare` asks how well a plain pulse, a ringing black hole or a merger can imitate each shape in the
noise of a LIGO file (4096 s at 4 kHz from gwosc.org).
"""
import argparse
import functools
import json
import pathlib

import numpy as np

ECHO = 0.55  # shrinking per cycle, as exp(-ECHO): simulations of vacuum collapse give 0.5 to 0.6
RING = 0.3737 / (2 * 0.0890)  # quality factor of a ringing black hole without spin

SHAPES = {
    "scalar": "computed: a collapse of a scalar field at the edge of a black hole",
    "scalar-hole": "computed: the same, 1% stronger, so a black hole hides the end",
    "fast": "echoes arrive as they are sent: rising pitch, falling strength",
    "slow": "echoes arrive in ever more equal steps (paper I, most directions)",
    "even": "echoes arrive in equal steps (paper VI, at the edge of being hidden)",
    "slow-hole": "three echoes as in slow, then a black hole rings",
}


def raw(name):
    """Time and wave, in the shape's own units. The wave is as strong as the source is small."""
    if name.startswith("scalar"):
        data = json.loads(pathlib.Path(__file__).with_name("collapse_scalar.json").read_text())
        t, h = np.array(data["edge" if name == "scalar" else "above"]["wave"]).T
        return t, h
    age = np.linspace(0, 12, 40001)  # log of how much the source has shrunk
    cycle = age / ECHO
    h = np.exp(-age) * np.cos(2 * np.pi * cycle) * np.sin(np.pi / 2 * np.minimum(cycle, 1)) ** 2
    t = {"fast": -np.exp(-age), "slow": -1 / (1 + age), "even": age}[name.removesuffix("-hole")]
    if name.endswith("-hole"):
        i = np.searchsorted(cycle, 3)
        pitch = (1 / ECHO) / ((t[i + 1] - t[i]) / (age[i + 1] - age[i]))  # the hole rings on at the pitch reached
        after = np.linspace(0, 8, 4000)[1:] / pitch
        ring = h[i] * np.cos(2 * np.pi * pitch * after) * np.exp(-np.pi * pitch * after / RING)
        t, h = np.concatenate([t[:i + 1], t[i] + after]), np.concatenate([h[:i + 1], ring])
    return t, h


@functools.cache
def shape(name):
    """Wave with its strongest swing at time 0, scaled so that its pitch is 1 Hz.

    Pitch is where frequency times spectrum peaks. That is also where a flat-noise detector would put it.
    """
    t, h = raw(name)
    span = t[-1] - t[0]
    n = 1 << 18
    x = np.interp(np.arange(n) * 8 * span / n + t[0], t, h, right=h[-1])
    x = np.diff(x)  # the same as weighting by frequency, and it drops a lasting offset
    pitch = np.argmax(np.abs(np.fft.rfft(x))) / (8 * span)
    return (t - t[np.abs(h).argmax()]) * pitch, h / np.abs(h).max()


def sample(name, pitch, n, rate=4096):
    """Wave at `rate` Hz with the strongest swing at sample n // 2, without anything above rate / 2."""
    t, h = shape(name)
    over = 16
    x = np.interp((np.arange(n * over) / over - n // 2) * pitch / rate, t, h, left=0, right=h[-1])
    if h[-1]:  # a small lasting offset: let it fade far from the signal
        x[n * over * 3 // 4:] *= np.cos(np.linspace(0, np.pi / 2, n * over - n * over * 3 // 4)) ** 2
    return np.fft.irfft(np.fft.rfft(x)[:n // 2 + 1], n) / over


def match(a, b, psd):
    """Best agreement of wave spectrum a with template b over arrival time and phase, 0 to 1."""
    w = np.zeros(2 * (len(psd) - 1), complex)
    w[:len(psd)] = a.conj() * b / psd
    return np.abs(np.fft.ifft(w)).max() * len(w) / np.sqrt(np.sum(np.abs(a) ** 2 / psd) * np.sum(np.abs(b) ** 2 / psd))


def compare(path):
    import collapse_pilot as pilot
    import lal
    import lalsimulation as sim
    from scipy.optimize import minimize

    strain, bad, _ = pilot.read(path, "H1")
    full = pilot.noise_power(strain, bad)
    n, rate = 2 * pilot.FS, pilot.FS
    f = np.fft.rfftfreq(n, 1 / rate)
    psd = full[::(len(full) - 1) // (n // 2)]
    late = np.arange(n) / rate

    def pulse(p):
        f0, q = np.exp(p)
        tau = q / (np.sqrt(2) * np.pi * f0)
        return np.exp(-((np.pi * tau * (f - f0)) ** 2)) if 20 < f0 < 2000 and 0.3 < q < 40 else None

    def ring(p):
        f0, q = np.exp(p)
        if not (20 < f0 < 2000 and 0.5 < q < 40):
            return None
        return np.fft.rfft(np.exp(-np.pi * f0 * late / q) * np.cos(2 * np.pi * f0 * late)), \
            np.fft.rfft(np.exp(-np.pi * f0 * late / q) * np.sin(2 * np.pi * f0 * late))

    def merger(p):
        mass, ratio, spin = np.exp(p[0]), np.exp(abs(p[1])), p[2]
        if not (4 < mass < 600 and ratio < 8 and abs(spin) < 0.95):
            return None
        m2 = mass / (1 + ratio) * lal.MSUN_SI
        h, _ = sim.SimInspiralChooseFDWaveform(m2 * ratio, m2, 0, 0, spin, 0, 0, spin, 1e25, 0, 0, 0, 0, 0,
                                               rate / n, 20, rate / 2, 20, None, sim.IMRPhenomD)
        out = np.zeros(len(f), complex)
        out[:len(h.data.data)] = h.data.data[:len(f)]
        return out

    grids = {
        "pulse": (pulse, [(np.log(x), np.log(q)) for x in np.geomspace(30, 900, 18) for q in (0.5, 1, 2, 4, 8, 16)]),
        "ringing": (ring, [(np.log(x), np.log(q)) for x in np.geomspace(30, 900, 18) for q in (1, 2, 4, 8, 16)]),
        "merger": (merger, [(np.log(m), r, s) for m in np.geomspace(8, 500, 14) for r in (0.01, 1) for s in (-0.8, 0, 0.8)]),
    }

    def agree(a, made):
        if made is None:
            return 0.0
        if isinstance(made, tuple):  # free phase of a damped wave: best mix of its two halves
            x, y = (np.fft.irfft(a.conj() * b / psd) for b in made)
            xx, yy, xy = (np.sum((u.conj() * v).real / psd) for u, v in
                          ((made[0], made[0]), (made[1], made[1]), made))
            top = ((x**2 * yy + y**2 * xx - 2 * x * y * xy) / (xx * yy - xy**2)).max()
            return np.sqrt(top / np.sum(np.abs(a) ** 2 / psd)) * n / 2
        return match(a, made, psd)

    made = {k: [(p, make(p)) for p in grid] for k, (make, grid) in grids.items()}
    print("best agreement with the shape, and SNR needed to tell them apart")
    print(f"{'shape':<12}{'pitch':>6}" + "".join(f"{k:>18}" for k in grids))
    for name in SHAPES:
        for pitch in (60, 120, 240, 480):
            a = np.fft.rfft(sample(name, pitch, n))
            row = ""
            for k, (make, _) in grids.items():
                start = sorted(((agree(a, t), p) for p, t in made[k]), reverse=True)[:3]
                best = max(-minimize(lambda p: -agree(a, make(p)), p, method="Nelder-Mead",
                                     options={"maxfev": 120}).fun for _, p in start)
                # a wrong shape fits worse by SNR^2 (1 - match^2) / 2 in log-likelihood; ask for 8
                row += f"{best:>10.3f}{4 / np.sqrt(max(1 - best**2, 1e-6)):>8.0f}"
            print(f"{name:<12}{pitch:>6}{row}", flush=True)
    print("\nagreement of each shape at 120 Hz (rows) with the others at any pitch nearby")
    print(" " * 12 + "".join(f"{k:>13}" for k in SHAPES))
    near = {k: [np.fft.rfft(sample(k, x, n)) for x in np.geomspace(70, 200, 40)] for k in SHAPES}
    for name in SHAPES:
        a = np.fft.rfft(sample(name, 120, n))
        # the real part: a shape has no free phase, only its sign
        print(f"{name:<12}" + "".join(
            f"{max(np.abs(np.fft.irfft(a.conj() * b / psd)).max() * n / 2 / np.sqrt(np.sum(np.abs(a)**2 / psd) * np.sum(np.abs(b)**2 / psd)) for b in near[k]):>13.2f}"
            for k in SHAPES))


def plot(path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 2, figsize=(10, 8.4), sharey=True, layout="constrained")
    for ax, (name, text) in zip(axes.T.flat, sorted(SHAPES.items(), key=lambda x: not x[0].startswith("s") or "slow" in x[0])):
        x = sample(name, 100, 4096 * 4, 4096 * 4)
        t = (np.arange(len(x)) - len(x) // 2) / (4096 * 4) * 1e3
        ax.axhline(0, color="#c9ccd1", lw=0.8)
        ax.plot(t, x / np.abs(x).max(), color="#2a5db0" if name.startswith("scalar") else "#b5541c", lw=1.6)
        ax.set_title(f"{name}\n{text}", loc="left", fontsize=9.5)
        ax.set_xlim(-25, 45)
        ax.spines[["top", "right"]].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("Milliseconds, for a pitch of 100 Hz")
    axes[1, 0].set_ylabel("Strength relative to the loudest swing")
    fig.savefig(path, dpi=150)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="do", required=True)
    e = sub.add_parser("export")
    e.add_argument("name", choices=SHAPES)
    e.add_argument("--pitch", type=float, default=100)
    e.add_argument("--out", required=True)
    sub.add_parser("plot").add_argument("out")
    sub.add_parser("compare").add_argument("file")
    a = p.parse_args()
    if a.do == "plot":
        plot(a.out)
    elif a.do == "compare":
        compare(a.file)
    else:
        x = sample(a.name, a.pitch, 4096)
        np.savetxt(a.out, np.column_stack([(np.arange(4096) - 2048) / 4096, x]), fmt="%.6e", delimiter=",",
                   header="seconds,strain_over_peak", comments="")


if __name__ == "__main__":
    main()
