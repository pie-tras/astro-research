//! Subtraction-residual (dipole) vetting ported from `python/diffphot_residuals.py`.

/// Default number of strongest detected epochs combined in [`median_opposite_share`].
pub const TOP_EPOCHS: usize = 7;

/// Median of `values` using NumPy's even-length midpoint convention.
/// Returns `f64::NAN` if `values` is empty.
pub(crate) fn median_f64(values: &mut [f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    values.sort_unstable_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len() % 2 == 1 {
        values[mid]
    } else {
        0.5 * (values[mid - 1] + values[mid])
    }
}

/// Opposite-sign light within `2.2 * r_ap` as a fraction of the main-sign light.
///
/// Matches `opposite_share` in `python/diffphot_residuals.py`:
/// 1. Collect finite pixels with `r > 3.0 * r_ap`; if more than 20 exist, subtract their median.
/// 2. Over finite pixels with `r < 2.2 * r_ap`, multiply by `sign` (`>= 0` -> `+1.0`, `< 0` -> `-1.0`).
/// 3. Return `-sum(v[v < 0]) / sum(v[v > 0]).max(1e-9)`.
pub fn opposite_share(image: &[f32], nx: usize, ny: usize, x: f64, y: f64, r_ap: f64, sign: f64) -> f64 {
    if nx == 0 || ny == 0 || image.len() < nx * ny || !(r_ap > 0.0 && r_ap.is_finite()) {
        return f64::NAN;
    }
    let s = if sign >= 0.0 { 1.0 } else { -1.0 };
    let far_r = 3.0 * r_ap;
    let inner_r = 2.2 * r_ap;

    let mut far = Vec::new();
    for j in 0..ny {
        let dy = j as f64 - y;
        let row = &image[j * nx..(j + 1) * nx];
        for (i, &val) in row.iter().enumerate() {
            let v = val as f64;
            if v.is_finite() && (i as f64 - x).hypot(dy) > far_r {
                far.push(v);
            }
        }
    }
    let bg = if far.len() > 20 { median_f64(&mut far) } else { 0.0 };

    let mut pos = 0.0f64;
    let mut neg = 0.0f64;
    for j in 0..ny {
        let dy = j as f64 - y;
        let row = &image[j * nx..(j + 1) * nx];
        for (i, &val) in row.iter().enumerate() {
            let v = val as f64;
            if v.is_finite() && (i as f64 - x).hypot(dy) < inner_r {
                let sv = (v - bg) * s;
                if sv > 0.0 {
                    pos += sv;
                } else if sv < 0.0 {
                    neg += sv;
                }
            }
        }
    }
    if neg == 0.0 {
        0.0
    } else {
        -neg / pos.max(1e-9)
    }
}

/// Median [`opposite_share`] over up to the [`TOP_EPOCHS`] (7) strongest detected epochs of a fixed event.
///
/// Each entry is `(abs_snr, share)`. Non-finite entries are ignored; returns `f64::NAN` if none remain.
pub fn median_opposite_share(samples: &[(f64, f64)]) -> f64 {
    let mut valid: Vec<(f64, f64)> = samples.iter().copied().filter(|&(snr, share)| snr.is_finite() && share.is_finite()).collect();
    if valid.is_empty() {
        return f64::NAN;
    }
    valid.sort_by(|a, b| b.0.total_cmp(&a.0));
    valid.truncate(TOP_EPOCHS);
    let mut shares: Vec<f64> = valid.into_iter().map(|(_, s)| s).collect();
    median_f64(&mut shares)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gaussian(nx: usize, ny: usize, cx: f64, cy: f64, sigma: f64, amp: f64, bg: f64) -> Vec<f32> {
        let mut out = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            for i in 0..nx {
                let r2 = (i as f64 - cx).powi(2) + (j as f64 - cy).powi(2);
                out.push((bg + amp * (-r2 / (2.0 * sigma * sigma)).exp()) as f32);
            }
        }
        out
    }

    #[test]
    fn pure_gaussian_has_zero_opposite_share() {
        let (nx, ny) = (41, 41);
        let pos = gaussian(nx, ny, 20.0, 20.0, 1.5, 100.0, 0.0);
        let share_pos = opposite_share(&pos, nx, ny, 20.0, 20.0, 2.5, 1.0);
        assert!(share_pos.abs() < 1e-9, "got {share_pos}");

        let neg = gaussian(nx, ny, 20.0, 20.0, 1.5, -100.0, 0.0);
        let share_neg = opposite_share(&neg, nx, ny, 20.0, 20.0, 2.5, -1.0);
        assert!(share_neg.abs() < 1e-9, "got {share_neg}");
    }

    #[test]
    fn shifted_star_dipole_has_unit_opposite_share() {
        let (nx, ny) = (41, 41);
        let a = gaussian(nx, ny, 20.5, 20.0, 1.5, 100.0, 0.0);
        let b = gaussian(nx, ny, 19.5, 20.0, 1.5, 100.0, 0.0);
        let dipole: Vec<f32> = a.iter().zip(&b).map(|(u, v)| u - v).collect();
        let share = opposite_share(&dipole, nx, ny, 20.0, 20.0, 2.5, 1.0);
        assert!((share - 1.0).abs() < 1e-5, "got {share}");
    }

    #[test]
    fn background_offset_is_subtracted() {
        let (nx, ny) = (41, 41);
        let plain = gaussian(nx, ny, 20.0, 20.0, 1.5, 100.0, 0.0);
        let shifted_bg = gaussian(nx, ny, 20.0, 20.0, 1.5, 100.0, -50.0);
        let s0 = opposite_share(&plain, nx, ny, 20.0, 20.0, 2.5, 1.0);
        let s1 = opposite_share(&shifted_bg, nx, ny, 20.0, 20.0, 2.5, 1.0);
        assert!(s0.abs() < 1e-6 && s1.abs() < 1e-6, "s0={s0} s1={s1}");

        let a = gaussian(nx, ny, 20.5, 20.0, 1.5, 100.0, 25.0);
        let b = gaussian(nx, ny, 19.5, 20.0, 1.5, 100.0, 0.0);
        let dipole_bg: Vec<f32> = a.iter().zip(&b).map(|(u, v)| u - v).collect();
        let sd = opposite_share(&dipole_bg, nx, ny, 20.0, 20.0, 2.5, 1.0);
        assert!((sd - 1.0).abs() < 1e-4, "got {sd}");
    }

    #[test]
    fn median_uses_seven_strongest_epochs() {
        // 7 strongest have shares [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7] -> median 0.4.
        // Weaker epochs carry large shares that must be ignored.
        let samples = vec![
            (5.0, 10.0),
            (50.0, 0.7),
            (10.0, 0.1),
            (30.0, 0.4),
            (2.0, 20.0),
            (40.0, 0.6),
            (20.0, 0.3),
            (15.0, 0.2),
            (35.0, 0.5),
            (f64::NAN, 99.0),
            (100.0, f64::NAN),
        ];
        assert!((median_opposite_share(&samples) - 0.4).abs() < 1e-12);
        assert!(median_opposite_share(&[]).is_nan());
        // Even count uses midpoint average.
        assert!((median_opposite_share(&[(10.0, 0.2), (20.0, 0.6)]) - 0.4).abs() < 1e-12);
    }
}
