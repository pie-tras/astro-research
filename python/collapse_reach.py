"""How long, how high-pitched and how far: gravitational waves from a collapse of mass M.

Order-of-magnitude arithmetic for docs/naked-singularities.md. The papers behind it give no
waveform, so two numbers are assumed and can be changed: the share of the mass radiated, and
the frequency in units of c^3/GM (0.06 is roughly the ringing of a black hole of that mass).
The expansion of the universe is ignored, so reaches beyond about 1,000 Mpc are too simple.

    python3 python/collapse_reach.py [--share 0.01] [--pitch 0.06]
"""
import argparse
import math

T_SUN = 4.925490947e-6  # GM_sun/c^3 in seconds
KPC_S = 3.0856775814913673e19 / 299792458.0  # one kiloparsec in light-seconds

# LIGO's search of 2023-24 for short bursts of any shape (arXiv:2507.12374v1, tables I and II,
# sine-Gaussians with Q = 9, 2G+XGB): frequency in Hz, strain in 1e-22 per sqrt(Hz), and energy
# in 1e-10 solar masses that is found half of the time at 10 kpc.
LIGO = [(36, 4.6, 2.3), (48, 2.2, 0.9), (235, 0.6, 1.7), (554, 0.9, 21), (849, 1.2, 88),
        (1304, 1.7, 420), (1615, 2.1, 980), (2477, 3.0, 4700)]


def energy_at_10kpc(f, strain):
    """Equation 3 of that paper, in solar masses. Used to check the copied table."""
    return 0.4 * (math.pi * 10 * KPC_S * f * strain) ** 2 / T_SUN


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--share", type=float, default=0.01)
    p.add_argument("--pitch", type=float, default=0.06)
    a = p.parse_args()
    for f, strain, energy in LIGO:
        assert abs(energy_at_10kpc(f, strain * 1e-22) / (energy * 1e-10) - 1) < 0.25, f

    print("LIGO, 50% found")
    print(f"{'f [Hz]':>8} {'mass [Msun]':>12} {'GM/c^3 [ms]':>12} {'reach [Mpc]':>12}")
    for f, _, energy in LIGO:
        mass = a.pitch / (f * T_SUN)
        reach = 0.01 * math.sqrt(a.share * mass / (energy * 1e-10))
        print(f"{f:8} {mass:12.3g} {mass * T_SUN * 1e3:12.3g} {reach:12.3g}")

    print("\nHeavier collapses. Memory: at most G E/(c^4 D), zero if equal in every direction")
    print(f"{'mass [Msun]':>12} {'GM/c^3 [s]':>11} {'f [Hz]':>9} {'memory at 100 Mpc':>18}")
    for mass in (1e5, 1e6, 1e8, 1e9, 1e10):
        t = mass * T_SUN
        print(f"{mass:12.0e} {t:11.3g} {a.pitch / t:9.2g} {a.share * t / (1e5 * KPC_S):18.2g}")


if __name__ == "__main__":
    main()
