"""First-principles synthetic light-curve generators for anomalous microlensing
and astrophysical confounders.

Models implemented:
  1. Exact 2L1S binary / planetary microlensing via Witt's (1990) 5th-degree complex
     polynomial for point sources, upgraded to exact surface-brightness-conserving
     localized inverse ray shooting (with optional linear limb darkening) whenever
     a finite source passes near a caustic or lens.
  2. Exact time-varying-mass (truncated / mass-loss) microlensing where the lens
     mass transitions smoothly M0 -> f_rem * M0 on timescale tau_drop, scaling
     both u(t) and rho(t) by 1 / sqrt(M(t) / M0).
  3. Paczynski envelope + short localized caustic / echo substructure.
  4. Confounders: single-lens finite-source planets (1L1S), single-peak and
     multi-peak Davenport (2014) stellar flares, periodic variables, and quiet noise.

Run Level-1 arithmetic verification:
    python python/anomalous_lens_sim.py --verify
"""
from __future__ import annotations

import argparse
import sys
import numpy as np


def _witt_roots_origin(zeta_w: np.ndarray, s: float, m1: float, m2: float):
    """Solve Witt's exact 5th-degree complex lens polynomial with the lighter lens
    (mass m2) at the origin w = 0 and heavier lens (mass m1) at w = -s (m1 + m2 = 1).

    Centering on the lighter lens eliminates catastrophic cancellation on the tiny
    planetary image root down to q ~ 1e-12 (Skowron & Gould 2012).
    Returns (w_all, true_mask, det_j) each of shape (N, 5).
    """
    zeta_w = np.asarray(zeta_w, dtype=np.complex128)
    n = zeta_w.size
    if n == 0:
        empty_c = np.empty((0, 5), dtype=np.complex128)
        empty_b = np.empty((0, 5), dtype=bool)
        empty_f = np.empty((0, 5), dtype=np.float64)
        return empty_c, empty_b, empty_f

    # Guard against leading coefficient vanishing when zb == 0 or zb == -s (dead-on a lens).
    zb = np.conj(zeta_w)
    deg_lead = (np.abs(zb) < 1e-11) | (np.abs(zb + s) < 1e-11)
    if np.any(deg_lead):
        zeta_w = zeta_w.copy()
        zeta_w[deg_lead] += 1e-9 + 1e-9j
        zb = np.conj(zeta_w)

    # Q(w) = w^2 + s*w
    # P(w) = zb*w^2 + (s*zb + 1)*w + m2*s
    p2 = zb
    p1 = s * zb + 1.0
    p0 = np.full(n, m2 * s, dtype=np.complex128)

    # A(w) = P(w) + s*Q(w) = (zb + s)*w^2 + (s*zb + 1 + s^2)*w + m2*s
    a2 = zb + s
    a1 = p1 + s * s
    a0 = p0

    # R(w) = P(w) * A(w)  (degree 4)
    r4 = p2 * a2
    r3 = p2 * a1 + p1 * a2
    r2 = p2 * a0 + p1 * a1 + p0 * a2
    r1 = p1 * a0 + p0 * a1
    r0 = p0 * a0

    # (zeta_w - w) * R(w)  (degree 5)
    c5 = -r4
    c4 = zeta_w * r4 - r3
    c3 = zeta_w * r3 - r2
    c2 = zeta_w * r2 - r1
    c1 = zeta_w * r1 - r0
    c0 = zeta_w * r0

    # + Q(w) * (P(w) + m2*s*Q(w))
    # B(w) = P(w) + m2*s*Q(w) = (zb + m2*s)*w^2 + (p1 + m2*s^2)*w + m2*s
    b2 = p2 + m2 * s
    b1 = p1 + m2 * s * s
    b0 = p0
    # Q(w)*B(w) = (w^2 + s*w)*(b2*w^2 + b1*w + b0)
    c4 = c4 + b2
    c3 = c3 + b1 + s * b2
    c2 = c2 + b0 + s * b1
    c1 = c1 + s * b0

    inv = 1.0 / c5
    b4 = c4 * inv
    b3 = c3 * inv
    b2m = c2 * inv
    b1m = c1 * inv
    b0m = c0 * inv

    comp = np.zeros((n, 5, 5), dtype=np.complex128)
    comp[:, 1, 0] = 1.0
    comp[:, 2, 1] = 1.0
    comp[:, 3, 2] = 1.0
    comp[:, 4, 3] = 1.0
    comp[:, 0, 4] = -b0m
    comp[:, 1, 4] = -b1m
    comp[:, 2, 4] = -b2m
    comp[:, 3, 4] = -b3
    comp[:, 4, 4] = -b4

    w = np.linalg.eigvals(comp)  # (n, 5)
    # 3 vectorized Newton steps on the monic polynomial for full 53-bit precision on tiny roots
    for _ in range(3):
        val = ((((w + b4[:, None]) * w + b3[:, None]) * w + b2m[:, None]) * w + b1m[:, None]) * w + b0m[:, None]
        der = (((5.0 * w + 4.0 * b4[:, None]) * w + 3.0 * b3[:, None]) * w + 2.0 * b2m[:, None]) * w + b1m[:, None]
        step = np.where(np.abs(der) > 1e-30, val / der, 0.0)
        w = w - step

    w_bar = np.conj(w)
    d1 = w_bar + s
    d2 = w_bar
    with np.errstate(divide="ignore", invalid="ignore"):
        f_w = w - m1 / d1 - m2 / d2
        err = np.abs(f_w - zeta_w[:, None])
        df_dwbar = m1 / (d1 * d1) + m2 / (d2 * d2)
        det_j = 1.0 - (df_dwbar.real * df_dwbar.real + df_dwbar.imag * df_dwbar.imag)

    err = np.where(np.isfinite(err), err, np.inf)
    scale = np.maximum(1.0, np.abs(zeta_w)[:, None] + s)
    rel_err = err / scale
    true_mask = rel_err < 1e-5

    counts = true_mask.sum(axis=1)
    bad = (counts != 3) & (counts != 5)
    if np.any(bad):
        for i in np.flatnonzero(bad):
            order = np.argsort(rel_err[i])
            if rel_err[i, order[4]] < 1e-2:
                true_mask[i] = True
            else:
                true_mask[i] = False
                true_mask[i, order[:3]] = True

    return w, true_mask, det_j


def _canonical_binary(s: float, q: float):
    """Return (m1, m2, shift_to_origin, flip) so m2 <= m1 sits at w = 0 and m1 at w = -s."""
    if q <= 1.0:
        m1 = 1.0 / (1.0 + q)
        m2 = q / (1.0 + q)
        # In CM coords: m1 at -m2*s, m2 at +m1*s. Shift w = z_cm - m1*s puts m2 at 0, m1 at -s.
        return m1, m2, -m1 * s, 1.0
    else:
        q_inv = 1.0 / q
        m1 = 1.0 / (1.0 + q_inv)  # heavier lens (originally lens 2 at +m1_orig*s)
        m2 = q_inv / (1.0 + q_inv)
        # Reflect z -> -z so heavier lens is on the left at -s and lighter at 0
        return m1, m2, -m1 * s, -1.0


def binary_lens_ps(zeta: np.ndarray, s: float, q: float):
    """Exact point-source 2L1S magnification in center-of-mass coordinates.

    Lens 1 has mass m1 = 1/(1+q) at z1 = -m2*s; lens 2 has mass m2 = q/(1+q) at z2 = +m1*s.
    Returns (A_ps, min_abs_det_j, n_images).
    """
    zeta = np.asarray(zeta, dtype=np.complex128)
    m1, m2, shift, flip = _canonical_binary(s, q)
    _, true_mask, det_j = _witt_roots_origin(flip * zeta + shift, s, m1, m2)
    abs_det = np.abs(det_j)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv_det = np.where(true_mask, 1.0 / np.maximum(abs_det, 1e-12), 0.0)
    amp = inv_det.sum(axis=1)
    min_det = np.where(true_mask, abs_det, np.inf).min(axis=1)
    return amp, min_det, true_mask.sum(axis=1)


def _merge_boxes(boxes: list[tuple[float, float, float, float]]) -> list[tuple[float, float, float, float]]:
    """Merge overlapping 2D axis-aligned rectangles into disjoint bounding boxes."""
    merged = list(boxes)
    changed = True
    while changed:
        changed = False
        out = []
        used = [False] * len(merged)
        for i in range(len(merged)):
            if used[i]:
                continue
            x0, x1, y0, y1 = merged[i]
            used[i] = True
            for j in range(i + 1, len(merged)):
                if used[j]:
                    continue
                ax0, ax1, ay0, ay1 = merged[j]
                if not (ax1 < x0 or ax0 > x1 or ay1 < y0 or ay0 > y1):
                    x0, x1 = min(x0, ax0), max(x1, ax1)
                    y0, y1 = min(y0, ay0), max(y1, ay1)
                    used[j] = True
                    changed = True
            out.append((x0, x1, y0, y1))
        merged = out
    return merged


def _binary_lens_fs_single(
    zeta0_w: complex, s: float, m1: float, m2: float, rho: float, gamma: float = 0.0, grid_n: int = 96
) -> float:
    """Exact finite-source 2L1S magnification for one epoch via localized inverse ray shooting.

    Operates in lighter-lens-at-origin coordinates (m2 at 0, m1 at -s).
    """
    ang_outer = np.linspace(0.0, 2.0 * np.pi, 36, endpoint=False)
    ang_inner = np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False)
    probes = np.concatenate([
        np.array([zeta0_w], dtype=np.complex128),
        zeta0_w + 0.5 * rho * np.exp(1j * ang_inner),
        zeta0_w + rho * np.exp(1j * ang_outer),
    ])
    w_all, tmask, _ = _witt_roots_origin(probes, s, m1, m2)
    pts = w_all[tmask]
    if pts.size == 0:
        return 1.0

    xs, ys = pts.real, pts.imag
    n_pts = pts.size
    visited = np.zeros(n_pts, dtype=bool)
    dist_sq = (xs[:, None] - xs[None, :]) ** 2 + (ys[:, None] - ys[None, :]) ** 2
    np.fill_diagonal(dist_sq, np.inf)
    nn_dist = np.sqrt(dist_sq.min(axis=1))
    link_r = max(3.0 * float(np.median(nn_dist)), 2.5 * rho)
    link_r2 = link_r * link_r

    boxes = []
    for i in range(n_pts):
        if visited[i]:
            continue
        stack = [i]
        visited[i] = True
        comp = []
        while stack:
            cur = stack.pop()
            comp.append(cur)
            nbrs = np.flatnonzero((~visited) & (dist_sq[cur] <= link_r2))
            visited[nbrs] = True
            stack.extend(nbrs.tolist())
        cx = xs[comp]
        cy = ys[comp]
        span = max(float(np.ptp(cx)), float(np.ptp(cy)), rho)
        margin = max(0.20 * span, 0.5 * rho, 0.005)
        boxes.append((float(cx.min() - margin), float(cx.max() + margin),
                      float(cy.min() - margin), float(cy.max() + margin)))

    boxes = _merge_boxes(boxes)
    rho2 = rho * rho
    total_weighted_area = 0.0

    for x0, x1, y0, y1 in boxes:
        dx_span, dy_span = x1 - x0, y1 - y0
        aspect = dx_span / max(dy_span, 1e-12)
        if aspect >= 1.0:
            nx = grid_n
            ny = max(24, min(grid_n, int(round(grid_n / aspect))))
        else:
            ny = grid_n
            nx = max(24, min(grid_n, int(round(grid_n * aspect))))
        if min(dx_span / nx, dy_span / ny) > 0.25 * rho:
            scale = min(4.0, (min(dx_span / nx, dy_span / ny) / (0.20 * rho)))
            nx = min(256, int(np.ceil(nx * scale)))
            ny = min(256, int(np.ceil(ny * scale)))

        gx = np.linspace(x0 + 0.5 * dx_span / nx, x1 - 0.5 * dx_span / nx, nx)
        gy = np.linspace(y0 + 0.5 * dy_span / ny, y1 - 0.5 * dy_span / ny, ny)
        ww = gx[None, :] + 1j * gy[:, None]
        w_bar = np.conj(ww)
        with np.errstate(divide="ignore", invalid="ignore"):
            fw = ww - m1 / (w_bar + s) - m2 / w_bar
        diff = fw - zeta0_w
        r2 = diff.real * diff.real + diff.imag * diff.imag
        hit = r2 < rho2
        if np.any(hit):
            pix_area = (dx_span / nx) * (dy_span / ny)
            if gamma == 0.0:
                total_weighted_area += float(hit.sum()) * pix_area
            else:
                mu = np.sqrt(np.maximum(0.0, 1.0 - r2[hit] / rho2))
                w_ld = 1.0 - gamma * (1.0 - 1.5 * mu)
                total_weighted_area += float(w_ld.sum()) * pix_area

    return total_weighted_area / (np.pi * rho2)


def binary_lens_magnification(
    t: np.ndarray,
    t0: float,
    te: float,
    u0: float,
    s: float,
    q: float,
    alpha: float,
    rho: float = 0.01,
    gamma: float = 0.0,
    irs_grid: int = 96,
) -> np.ndarray:
    """Exact 2L1S finite-source magnification light curve.

    Parameters
    ----------
    t : 1D array of times (same unit as t0, te)
    t0, te, u0 : standard trajectory parameters relative to the lens center of mass
    s : projected binary separation in Einstein radii
    q : mass ratio m2 / m1 (> 0)
    alpha : trajectory angle in radians
    rho : source angular radius in Einstein radii
    gamma : linear limb-darkening coefficient (0 = uniform disc)
    """
    t = np.asarray(t, dtype=np.float64)
    tau = (t - t0) / te
    ca, sa = np.cos(alpha), np.sin(alpha)
    zeta = (tau * ca - u0 * sa) + 1j * (tau * sa + u0 * ca)

    m1, m2, shift, flip = _canonical_binary(s, q)
    zeta_w = flip * zeta + shift

    # Far from both lenses (|zeta| > max(6, 2*s + 4)), 2L1S agrees with single-lens PSPL
    # to better than 1e-4 (O(s^2 / |zeta|^6)), so only solve Witt's 5th-degree polynomial
    # on the inner region where binary perturbations are non-negligible.
    r_cm = np.abs(zeta)
    near_cut = max(6.0, 2.0 * s + 4.0)
    inner = r_cm <= near_cut
    amp = pspl_point(r_cm)
    min_det = np.ones(len(t), dtype=np.float64)
    n_img = np.full(len(t), 3, dtype=np.int64)
    if np.any(inner):
        in_idx = np.flatnonzero(inner)
        a_in, d_in, n_in = binary_lens_ps(zeta[in_idx], s, q)
        amp[in_idx] = a_in
        min_det[in_idx] = d_in
        n_img[in_idx] = n_in

    if rho <= 0.0:
        return amp

    d1 = np.abs(zeta_w + s)
    d2 = np.abs(zeta_w)
    check_mask = inner & ((amp > 2.5) | (min_det < 0.45) | (d1 < 4.0 * rho) | (d2 < 4.0 * rho) | (n_img == 5))
    need_fs = np.zeros(len(t), dtype=bool)
    if np.any(check_mask):
        idx = np.flatnonzero(check_mask)
        z_sub = zeta[idx]
        a_l, d_l, n_l = binary_lens_ps(z_sub + rho, s, q)
        a_r, d_r, n_r = binary_lens_ps(z_sub - rho, s, q)
        a_u, d_u, n_u = binary_lens_ps(z_sub + 1j * rho, s, q)
        a_d, d_d, n_d = binary_lens_ps(z_sub - 1j * rho, s, q)
        limb_diff = np.maximum.reduce([
            np.abs(a_l - amp[idx]),
            np.abs(a_r - amp[idx]),
            np.abs(a_u - amp[idx]),
            np.abs(a_d - amp[idx]),
        ])
        caustic_hit = (n_l != n_img[idx]) | (n_r != n_img[idx]) | (n_u != n_img[idx]) | (n_d != n_img[idx])
        near_sing = np.minimum.reduce([min_det[idx], d_l, d_r, d_u, d_d]) < 0.12
        need_fs[idx] = caustic_hit | near_sing | (limb_diff > 0.005 * amp[idx])

    out = amp.copy()
    for i in np.flatnonzero(need_fs):
        out[i] = _binary_lens_fs_single(zeta_w[i], s, m1, m2, rho, gamma=gamma, grid_n=irs_grid)
    return out


def pspl_point(u: np.ndarray) -> np.ndarray:
    u = np.maximum(np.abs(u), 1e-12)
    s = u * u
    return (s + 2.0) / (u * np.sqrt(s + 4.0))


def mass_drop_magnification(
    t: np.ndarray,
    t0: float,
    te: float,
    u0: float,
    t_drop: float,
    tau_drop: float,
    f_rem: float = 0.0,
    rho: float = 0.0,
    gamma: float = 0.0,
    gaiaphot_mod=None,
) -> np.ndarray:
    """Time-varying-mass (truncated / mass-loss) microlensing magnification.

    Lens mass evolves smoothly as:
        m(t) = f_rem + (1 - f_rem) / (1 + exp((t - t_drop) / tau_drop))
    scaling Einstein radius R_E(t) = R_E0 * sqrt(m(t)), so
        u_eff(t) = u(t) / sqrt(m(t)),  rho_eff(t) = rho / sqrt(m(t)).
    """
    t = np.asarray(t, dtype=np.float64)
    u_base = np.hypot((t - t0) / te, u0)
    arg = np.clip((t - t_drop) / max(tau_drop, 1e-9), -60.0, 60.0)
    m = f_rem + (1.0 - f_rem) / (1.0 + np.exp(arg))

    out = np.ones_like(t)
    pos = m > 1e-8
    if not np.any(pos):
        return out

    sqrt_m = np.sqrt(m[pos])
    u_eff = u_base[pos] / sqrt_m
    if rho <= 0.0 or gaiaphot_mod is None:
        out[pos] = pspl_point(u_eff)
    else:
        # Evaluate per-point finite-source magnification when rho_eff is significant
        rho_eff = rho / sqrt_m
        # Where rho_eff / u_eff < 0.05, point-source is accurate to < 1e-4
        fs_mask = (rho_eff > 0.05 * u_eff) & (u_eff < 20.0)
        vals = pspl_point(u_eff)
        for j in np.flatnonzero(fs_mask):
            vals[j] = float(gaiaphot_mod.lens_magnification(np.array([u_eff[j]]), float(rho_eff[j]), gamma, False)[0])
        out[pos] = vals
    return out


def caustic_echo_magnification(
    t: np.ndarray,
    t0: float,
    te: float,
    u0: float,
    t_echo: float,
    dt_echo: float,
    amp_echo: float,
    n_echoes: int = 2,
    echo_ratio: float = 0.55,
    rho: float = 0.0,
    gamma: float = 0.0,
    gaiaphot_mod=None,
) -> np.ndarray:
    """Smooth Paczynski envelope plus localized sharp caustic/echo spike(s) inside the event.

    Models short strong-field substructure (such as high-frequency caustic crossings or
    log-spaced sub-spikes) superposed on an isolated lensing envelope.
    """
    t = np.asarray(t, dtype=np.float64)
    u = np.hypot((t - t0) / te, u0)
    if rho > 0.0 and gaiaphot_mod is not None:
        base = gaiaphot_mod.lens_magnification(u, rho, gamma, False)
    else:
        base = pspl_point(u)
    extra = np.zeros_like(t)
    cur_t = t_echo
    cur_dt = dt_echo
    cur_amp = amp_echo
    for k in range(max(1, n_echoes)):
        # Sharp fold-caustic-like skewed or symmetric spike
        x = (t - cur_t) / max(cur_dt, 1e-6)
        extra += cur_amp * np.exp(-0.5 * x * x)
        cur_t = cur_t + 2.5 * cur_dt
        cur_dt *= echo_ratio
        cur_amp *= 0.72
    return base + extra


def davenport_flare(x: np.ndarray) -> np.ndarray:
    """Davenport et al. (2014) GJ 1243 empirical flare template."""
    x = np.asarray(x, dtype=np.float64)
    rise = 1.0 + x * (1.941 + x * (-0.175 + x * (-2.246 - 1.125 * x)))
    y = np.clip(x, 0.0, None)
    return np.where(x <= -1.0, 0.0, np.where(x <= 0.0, rise, 0.6890 * np.exp(-1.6 * y) + 0.3030 * np.exp(-0.2783 * y)))


def multi_peak_flare(
    t: np.ndarray,
    peaks: list[float],
    widths: list[float],
    rises: list[float],
    amps: list[float],
) -> np.ndarray:
    """Superposition of multiple Davenport flares (key real-world confounder)."""
    t = np.asarray(t, dtype=np.float64)
    out = np.zeros_like(t)
    for pk, w, r, a in zip(peaks, widths, rises, amps):
        x = (t - pk) / w
        y = np.where(x < 0.0, x / max(r, 1e-3), x)
        out += a * davenport_flare(y)
    return out


def verify_level1() -> int:
    """Level-1 arithmetic verification of the synthetic models."""
    failures = 0

    def check(label: str, val: float, limit: float):
        nonlocal failures
        ok = np.isfinite(val) and val <= limit
        failures += int(not ok)
        print(f"{'ok  ' if ok else 'FAIL'} {label:<62} err={val:.2e} (lim {limit:.1e})")

    # 1. Exact Witt polynomial root residuals across caustic and non-caustic points
    rng = np.random.default_rng(42)
    z_test = rng.uniform(-1.5, 1.5, 500) + 1j * rng.uniform(-1.5, 1.5, 500)
    for s, q in [(0.8, 0.5), (1.1, 0.01), (1.1, 1e-4), (1.5, 1.0), (2.2, 0.2)]:
        m1, m2, shift, flip = _canonical_binary(s, q)
        zw = flip * z_test + shift
        roots, tmask, _ = _witt_roots_origin(zw, s, m1, m2)
        wb = np.conj(roots)
        fw = roots - m1 / (wb + s) - m2 / wb
        max_res = np.abs(fw[tmask] - np.repeat(zw, tmask.sum(axis=1))).max()
        check(f"Witt 5th-deg lens eq residual (s={s}, q={q})", float(max_res), 1e-10)

    # 2. Single-lens limit q -> 0 matches exact analytic Paczynski PSPL
    t = np.linspace(-2.0, 2.0, 401)
    u0 = 0.25
    a_2l = binary_lens_magnification(t, 0.0, 1.0, u0, s=1.0, q=1e-9, alpha=0.3, rho=0.0)
    a_ps = pspl_point(np.hypot(t, u0))
    check("2L1S q=1e-9 point-source vs analytic PSPL", float(np.max(np.abs(a_2l / a_ps - 1.0))), 1e-7)

    # 3. Single-lens finite-source IRS limit q -> 0 vs gaiaphot.lens_magnification
    try:
        import gaiaphot

        u_vals = np.array([0.0, 0.05, 0.12, 0.20, 0.35, 0.70])
        rho = 0.15
        for gamma in (0.0, 0.36):
            ref = gaiaphot.lens_magnification(u_vals, rho, gamma, False)
            # Heavier lens m1 ~ 1 sits at w = -s = -1.0; source at distance u from m1 is w = -1.0 + u
            irs = np.array([
                _binary_lens_fs_single(complex(-1.0 + u, 0.0), 1.0, 1.0 - 1e-10, 1e-10, rho, gamma=gamma, grid_n=240)
                for u in u_vals
            ])
            rel = float(np.max(np.abs(irs / ref - 1.0)))
            check(f"2L1S finite-source IRS (q=1e-10, gamma={gamma}) vs gaiaphot", rel, 5e-3)
    except ImportError:
        print("skip gaiaphot comparison (gaiaphot module not on PYTHONPATH)")

    # 4. Caustic-crossing smoothness & finiteness (finite source vs divergent point source)
    t_c = np.linspace(-1.5, 1.5, 301)
    a_fs = binary_lens_magnification(t_c, 0.0, 1.0, 0.15, s=1.0, q=0.5, alpha=0.7, rho=0.03)
    check("2L1S caustic crossing finite & >= 1", float(0.0 if (np.all(np.isfinite(a_fs)) and a_fs.min() >= 0.999 and a_fs.max() > 5.0) else 1.0), 0.0)

    # 5. Mass-drop lens limits: f_rem=1 -> exact PSPL; f_rem=0, t >> t_drop -> A=1
    a_same = mass_drop_magnification(t, 0.0, 1.0, 0.3, t_drop=0.2, tau_drop=0.05, f_rem=1.0)
    a_ps2 = pspl_point(np.hypot(t, 0.3))
    check("mass_drop f_rem=1 vs analytic PSPL", float(np.max(np.abs(a_same / a_ps2 - 1.0))), 1e-12)
    a_vanish = mass_drop_magnification(t, 0.0, 1.0, 0.3, t_drop=0.0, tau_drop=0.02, f_rem=0.0)
    check("mass_drop f_rem=0 late tail -> 1.0", float(np.max(np.abs(a_vanish[t > 0.5] - 1.0))), 1e-6)
    check("mass_drop f_rem=0 early rise matches PSPL", float(np.max(np.abs(a_vanish[t < -0.5] / a_ps2[t < -0.5] - 1.0))), 1e-6)

    print("Level-1 verification PASSED" if failures == 0 else f"Level-1 verification FAILED ({failures})")
    return failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true", help="Run Level-1 arithmetic verification checks")
    args = parser.parse_args()
    if args.verify:
        sys.exit(bool(verify_level1()))
    parser.print_help()
