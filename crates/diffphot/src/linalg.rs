//! Dense symmetric positive definite solves, row-major, lower triangle.

/// Factor `a` (n x n) in place into L, with L Lᵀ = a. Returns false if it is not positive definite.
pub fn cholesky(a: &mut [f64], n: usize) -> bool {
    for j in 0..n {
        let (head, tail) = a.split_at_mut((j + 1) * n);
        let rj = &mut head[j * n..];
        let d = rj[j] - dot(&rj[..j], &rj[..j]);
        // The negated test also catches NaN.
        if !(d > rj[j].abs() * 1e-13) {
            return false;
        }
        let l = d.sqrt();
        rj[j] = l;
        let rj = &rj[..j];
        for r in tail.chunks_exact_mut(n) {
            r[j] = (r[j] - dot(&r[..j], rj)) / l;
        }
    }
    true
}

pub fn solve_factored(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        b[i] = (b[i] - dot(&l[i * n..i * n + i], &b[..i])) / l[i * n + i];
    }
    for i in (0..n).rev() {
        let x = b[i] / l[i * n + i];
        b[i] = x;
        for j in 0..i {
            b[j] -= l[i * n + j] * x;
        }
    }
}

/// Solve `a x = b` in place. `a` is destroyed.
pub fn solve_spd(a: &mut [f64], n: usize, b: &mut [f64]) -> bool {
    if !cholesky(a, n) {
        return false;
    }
    solve_factored(a, n, b);
    true
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut s = [0.0; 8];
    let k = n / 8 * 8;
    for (x, y) in a[..k].as_chunks::<8>().0.iter().zip(b[..k].as_chunks::<8>().0) {
        for i in 0..8 {
            s[i] += x[i] * y[i];
        }
    }
    s.iter().sum::<f64>() + a[k..].iter().zip(&b[k..]).map(|(x, y)| x * y).sum::<f64>()
}

#[cfg(test)]
mod tests {
    #[test]
    fn solves() {
        let mut a = vec![4.0, 0.0, 0.0, 2.0, 5.0, 0.0, 1.0, 3.0, 6.0];
        let mut b = vec![4.0 + 4.0 + 3.0, 2.0 + 10.0 + 9.0, 1.0 + 6.0 + 18.0];
        assert!(super::solve_spd(&mut a, 3, &mut b));
        for (x, y) in b.iter().zip([1.0, 2.0, 3.0]) {
            assert!((x - y).abs() < 1e-12);
        }
        assert!(!super::cholesky(&mut [1.0, 0.0, 1.0, 1.0], 2));
    }
}
