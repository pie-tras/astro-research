"""Places on an orbit around the Sun."""
import numpy as np


def on_ellipse(a, e, i, node, peri, anomaly):
    """Places on an orbit for eccentric anomalies, all angles in degrees but the anomaly."""
    i, node, peri = np.radians([i, node, peri])
    x, y = a * (np.cos(anomaly) - e), a * np.sqrt(1 - e * e) * np.sin(anomaly)
    u, v = x * np.cos(peri) - y * np.sin(peri), x * np.sin(peri) + y * np.cos(peri)
    return np.stack([u * np.cos(node) - v * np.sin(node) * np.cos(i), u * np.sin(node) + v * np.cos(node) * np.cos(i), v * np.sin(i)], -1)


def eccentric(mean, e):
    """Kepler's equation, radians."""
    x = mean + e * np.sin(mean)
    for _ in range(60):
        x = x - (x - e * np.sin(x) - mean) / (1 - e * np.cos(x))
    return x


def on_day(w, mjd):
    """Mean anomaly in radians and place in au, from a row of an `orbits` table: a, e, i, om, w, ma and epoch, a Julian date."""
    m = np.radians(w.ma) + 0.01720209895 / w.a**1.5 * (mjd + 2400000.5 - w.epoch)
    return m, on_ellipse(w.a, w.e, w.i, w.om, w.w, eccentric(m, w.e))


def distance_error(at, epoch, cov, mjd):
    """One standard error of the distance from the Sun on each day, from a, e and ma (au, degrees) at an epoch (MJD) and their covariance."""
    days = np.asarray(mjd, float) - epoch

    def far(a, e, ma):
        return a * (1 - e * np.cos(eccentric(np.radians(ma) + 0.01720209895 / a**1.5 * days, e)))

    at = np.array(at, float)
    change = np.stack([(far(*(at + h)) - far(*(at - h))) / (2 * h.sum()) for h in np.diag([1e-4, 1e-6, 1e-4])], -1)
    return np.sqrt(np.einsum("ni,ij,nj->n", change, np.asarray(cov), change))
