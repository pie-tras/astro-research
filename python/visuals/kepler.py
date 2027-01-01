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


def line_error(w, cov, anomaly):
    """How far the line of an orbit could be off to the side, one standard error, as a vector at each anomaly.

    cov is the covariance of a, e, i, om, w in au and degrees. An error along the line does not move the line, so it is left out. Of what remains
    the larger direction counts, which for our orbits lies in their plane."""
    at = np.array([w.a, w.e, w.i, w.om, w.w], float)
    step = np.array([1e-4, 1e-6, 1e-4, 1e-4, 1e-4])
    change = np.stack([(on_ellipse(*(at + h), anomaly) - on_ellipse(*(at - h), anomaly)) / (2 * h.sum()) for h in np.diag(step)], -1)
    along = on_ellipse(*at, anomaly + 1e-5) - on_ellipse(*at, anomaly - 1e-5)
    along /= np.linalg.norm(along, axis=1)[:, None]
    change -= along[:, :, None] * np.einsum("ni,nik->nk", along, change)[:, None]
    size, way = np.linalg.eigh(change @ np.asarray(cov) @ change.transpose(0, 2, 1))
    out = way[:, :, -1] * np.sqrt(size[:, -1:])
    # The sign of each is free: point all of them outward.
    return out * np.where((out * on_ellipse(*at, anomaly)).sum(1) < 0, -1, 1)[:, None]
