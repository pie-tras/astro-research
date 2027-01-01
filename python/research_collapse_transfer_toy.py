"""Illustrative timing and fluence checks; NOT a collapse waveform generator.

Paper I, Theorem 9.1 / Corollary 9.3 constrain first-arrival gaps and
redshift. They do not prescribe escaping strain. These three maps merely
illustrate the limiting exponents. Local repeated marks are an imposed
experiment, not a claim that Paper I and Paper V describe one spacetime.
"""
import argparse
import json
import math


def transfer(s, family):
    """Return gap g and frequency ratio f=1/g'(s) in fixed toy units."""
    if not 0 < s <= 1:
        raise ValueError("remaining parameter must be in (0,1]")
    ell = -math.log(s)
    if family == "power":
        # Illustrative exceptional exponent k0=1/2, NOT measured/predicted.
        g = math.sqrt(s)
        f = 2 * math.sqrt(s)
    elif family == "inverse_log":
        g = 1 / (1 + ell)
        f = s * (1 + ell) ** 2
    elif family == "stretched_log":
        root = math.sqrt(1 + ell)
        g = math.exp(1 - root)
        f = 2 * s * root / g
    else:
        raise ValueError(family)
    return g, f


def timing_table():
    """Impose unit-spaced marks in log source time, not physical GW pulses."""
    rows = []
    for family in ("power", "inverse_log", "stretched_log"):
        for n in (4, 8, 16, 32, 64):
            s = math.exp(-n)
            g, f = transfer(s, family)
            g1 = transfer(math.exp(-n - 1), family)[0]
            g2 = transfer(math.exp(-n - 2), family)[0]
            rows.append(dict(family=family, n=n, gap=g, redshift=f,
                             gap_log_slope=math.log(g) / math.log(s),
                             redshift_log_slope=math.log(f) / math.log(s),
                             adjacent_interval_ratio=(g1-g2)/(g-g1)))
    return rows


def packet_fluence(q, alpha, n):
    """Relative fluence sum for disjoint smooth sin^2 strain packets.

    Widths w_j=w0*q^j; strain amplitudes A_j=A0*q^(alpha*j).
    Integral of squared time derivative is (pi^2/2)*A_j^2/w_j.
    Return fluence relative to the first packet; angular energy not modeled.
    """
    if not 0 < q < 1 or n < 1:
        raise ValueError("q in (0,1), n >= 1")
    return math.fsum(q**((2*alpha-1)*j) for j in range(n))


def diagnostics():
    return dict(note="Toy maps and imposed pulse train; no astrophysical strain or event",
                timing=timing_table(),
                fluence=[dict(alpha=a, q=0.5, n=n,
                              relative_fluence=packet_fluence(0.5,a,n))
                         for a in (0,0.5,1) for n in (4,8,16)])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", help="Optional JSON path; otherwise print")
    a = p.parse_args()
    result = json.dumps(diagnostics(), indent=2, allow_nan=False) + "\n"
    if a.output:
        with open(a.output, "w") as dest:
            dest.write(result)
    else:
        print(result, end="")
