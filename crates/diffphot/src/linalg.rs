//! Dense symmetric positive definite solves, row-major, lower triangle.

use gaiaphot::dispatch;
use gaiaphot::simd::fma;

/// Factor `a` (n x n) in place into L, with L Lᵀ = a. Returns false if it is not positive definite.
pub fn cholesky(a: &mut [f64], n: usize) -> bool {
    let mut ok = false;
    cholesky_dispatch(a, n, &mut ok);
    ok
}

dispatch! {
    fn cholesky_dispatch(a: &mut [f64], n: usize, ok: &mut bool) => cholesky_dispatch_body
}

#[inline(always)]
fn cholesky_dispatch_body<const FMA: bool>(a: &mut [f64], n: usize, ok: &mut bool) {
    *ok = cholesky_body::<FMA>(a, n);
}

#[inline(always)]
pub(crate) fn cholesky_body<const FMA: bool>(a: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let (head, tail) = a.split_at_mut((j + 1) * n);
        let rj = &mut head[j * n..];
        let d = rj[j] - dot_body::<FMA>(&rj[..j], &rj[..j]);
        // The negated test also catches NaN.
        if !(d > rj[j].abs() * 1e-13) {
            return false;
        }
        let l = d.sqrt();
        rj[j] = l;
        let rj = &rj[..j];
        for r in tail.chunks_exact_mut(n) {
            r[j] = (r[j] - dot_body::<FMA>(&r[..j], rj)) / l;
        }
    }
    true
}

dispatch! {
    pub fn solve_factored(l: &[f64], n: usize, b: &mut [f64]) => solve_factored_body
}

#[inline(always)]
pub(crate) fn solve_factored_body<const FMA: bool>(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        b[i] = (b[i] - dot_body::<FMA>(&l[i * n..i * n + i], &b[..i])) / l[i * n + i];
    }
    for i in (0..n).rev() {
        let x = b[i] / l[i * n + i];
        b[i] = x;
        let row = &l[i * n..i * n + i];
        for (bj, &lij) in b[..i].iter_mut().zip(row) {
            *bj = fma::<FMA>(-lij, x, *bj);
        }
    }
}

/// Solve `a x = b` in place. `a` is destroyed.
pub fn solve_spd(a: &mut [f64], n: usize, b: &mut [f64]) -> bool {
    let mut ok = false;
    solve_spd_dispatch(a, n, b, &mut ok);
    ok
}

dispatch! {
    fn solve_spd_dispatch(a: &mut [f64], n: usize, b: &mut [f64], ok: &mut bool) => solve_spd_body
}

#[inline(always)]
fn solve_spd_body<const FMA: bool>(a: &mut [f64], n: usize, b: &mut [f64], ok: &mut bool) {
    if !cholesky_body::<FMA>(a, n) {
        *ok = false;
        return;
    }
    solve_factored_body::<FMA>(a, n, b);
    *ok = true;
}

#[inline(always)]
pub(crate) fn dot_body<const FMA: bool>(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut s = [0.0; 8];
    let k = n / 8 * 8;
    for (x, y) in a[..k].as_chunks::<8>().0.iter().zip(b[..k].as_chunks::<8>().0) {
        for i in 0..8 {
            s[i] = fma::<FMA>(x[i], y[i], s[i]);
        }
    }
    let mut acc = (s[0] + s[1]) + (s[2] + s[3]) + ((s[4] + s[5]) + (s[6] + s[7]));
    for (&x, &y) in a[k..].iter().zip(&b[k..]) {
        acc = fma::<FMA>(x, y, acc);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves() {
        let mut a = vec![4.0, 0.0, 0.0, 2.0, 5.0, 0.0, 1.0, 3.0, 6.0];
        let mut b = vec![4.0 + 4.0 + 3.0, 2.0 + 10.0 + 9.0, 1.0 + 6.0 + 18.0];
        assert!(solve_spd(&mut a, 3, &mut b));
        for (x, y) in b.iter().zip([1.0, 2.0, 3.0]) {
            assert!((x - y).abs() < 1e-12);
        }
        assert!(!cholesky(&mut [1.0, 0.0, 1.0, 1.0], 2));
    }

    #[test]
    fn larger_spd_matches_scalar_fma() {
        let n = 35;
        let mut base = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..=i {
                let v = if i == j { n as f64 + 1.0 } else { ((i * 7 + j * 13) % 11) as f64 * 0.05 };
                base[i * n + j] = v;
                base[j * n + i] = v;
            }
        }
        let want: Vec<f64> = (0..n).map(|i| (i as f64 * 0.37).sin()).collect();
        let rhs: Vec<f64> = (0..n).map(|i| dot_body::<false>(&base[i * n..(i + 1) * n], &want)).collect();
        let (mut a1, mut b1) = (base.clone(), rhs.clone());
        let (mut a2, mut b2) = (base, rhs);
        assert!(solve_spd(&mut a1, n, &mut b1));
        assert!(cholesky_body::<false>(&mut a2, n));
        solve_factored_body::<false>(&a2, n, &mut b2);
        for i in 0..n {
            assert!((b1[i] - want[i]).abs() < 1e-12 && (b1[i] - b2[i]).abs() < 1e-13);
        }
    }
}
