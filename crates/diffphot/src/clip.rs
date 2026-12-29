//! Sigma-clipped statistics of single-precision pixels. Same definition and results as `gaiaphot::clip`, which follows
//! astropy, but sorting the values as integers is about twice as fast.

use gaiaphot::clip::Clipped;

/// Order-preserving map between f32 and i32.
fn key(v: f32) -> i32 {
    let b = v.to_bits() as i32;
    b ^ (((b >> 31) as u32) >> 1) as i32
}

/// Statistics of the finite values pushed into `keys` with [`push`]. Empties `keys`.
pub fn stats(keys: &mut Vec<i32>, values: &mut Vec<f32>, sigma: f64, maxiters: usize) -> Clipped {
    keys.sort_unstable();
    values.clear();
    values.extend(keys.drain(..).map(|k| f32::from_bits((k ^ (((k >> 31) as u32) >> 1) as i32) as u32)));
    let all = &values[..];
    if all.is_empty() {
        return Clipped { mean: f64::NAN, median: f64::NAN, std: f64::NAN, n: 0 };
    }
    let median = |s: &[f32]| {
        let m = s.len() / 2;
        if s.len() % 2 == 1 { s[m] as f64 } else { 0.5 * (s[m - 1] as f64 + s[m] as f64) }
    };
    let spread = |s: &[f32]| {
        let n = s.len() as f64;
        let mean = sum(s, |x| x) / n;
        (mean, (sum(s, |x| (x - mean) * (x - mean)) / n).sqrt())
    };
    let (mut a, mut b) = (0, all.len());
    for _ in 0..maxiters {
        let (mid, std) = (median(&all[a..b]), spread(&all[a..b]).1);
        let (lo, hi) = (mid - sigma * std, mid + sigma * std);
        let (na, nb) = (all.partition_point(|&x| (x as f64) < lo), all.partition_point(|&x| x as f64 <= hi));
        if (na, nb) == (a, b) || na >= nb {
            break;
        }
        (a, b) = (na, nb);
    }
    let (mean, std) = spread(&all[a..b]);
    Clipped { mean, median: median(&all[a..b]), std, n: b - a }
}

pub fn push(keys: &mut Vec<i32>, v: f32) {
    if v.is_finite() {
        keys.push(key(v));
    }
}

fn sum(s: &[f32], f: impl Fn(f64) -> f64) -> f64 {
    let (chunks, tail) = s.as_chunks::<8>();
    let mut acc = [0.0; 8];
    for c in chunks {
        for l in 0..8 {
            acc[l] += f(c[l] as f64);
        }
    }
    acc.iter().sum::<f64>() + tail.iter().map(|&x| f(x as f64)).sum::<f64>()
}

#[cfg(test)]
mod tests {
    #[test]
    fn same_as_double_precision() {
        let v: Vec<f32> = (0..501).map(|i| ((i * 7919 % 1009) as f32 - 500.0) * if i % 50 == 0 { 40.0 } else { 0.1 }).collect();
        let (mut k, mut s) = (Vec::new(), Vec::new());
        v.iter().for_each(|&v| super::push(&mut k, v));
        let got = super::stats(&mut k, &mut s, 3.0, 5);
        let want = gaiaphot::clip::sigma_clipped_stats(&v.iter().map(|&v| v as f64).collect::<Vec<_>>(), 3.0, 5, &mut Vec::new());
        assert_eq!((got.median, got.n), (want.median, want.n));
        assert!((got.std - want.std).abs() < 1e-12 && (got.mean - want.mean).abs() < 1e-12);
    }
}
