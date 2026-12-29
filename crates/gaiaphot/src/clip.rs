//! Sigma-clipped statistics with the semantics of `astropy.stats.sigma_clipped_stats`
//! (median centre, population standard deviation).

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clipped {
    pub mean: f64,
    pub median: f64,
    pub std: f64,
    /// Values that survived the clipping.
    pub n: usize,
}

fn median_sorted(s: &[f64]) -> f64 {
    let m = s.len() / 2;
    if s.len() % 2 == 1 { s[m] } else { 0.5 * (s[m - 1] + s[m]) }
}

fn sum(s: &[f64], f: impl Fn(f64) -> f64) -> f64 {
    let (chunks, tail) = s.as_chunks::<8>();
    let mut acc = [0.0; 8];
    for c in chunks {
        for l in 0..8 {
            acc[l] += f(c[l]);
        }
    }
    acc.iter().sum::<f64>() + tail.iter().map(|&x| f(x)).sum::<f64>()
}

fn mean_std(s: &[f64]) -> (f64, f64) {
    let n = s.len() as f64;
    let mean = sum(s, |x| x) / n;
    (mean, (sum(s, |x| (x - mean) * (x - mean)) / n).sqrt())
}

/// `scratch` is reused between calls so that a batch does not allocate. Non-finite values are
/// ignored. Once the values are sorted, clipping only moves the two ends of a slice.
pub fn sigma_clipped_stats(data: &[f64], sigma: f64, maxiters: usize, scratch: &mut Vec<f64>) -> Clipped {
    scratch.clear();
    scratch.extend(data.iter().copied().filter(|x| x.is_finite()));
    if scratch.is_empty() {
        return Clipped { mean: f64::NAN, median: f64::NAN, std: f64::NAN, n: 0 };
    }
    scratch.sort_unstable_by(f64::total_cmp);
    let all = &scratch[..];
    let (mut a, mut b) = (0, all.len());
    for _ in 0..maxiters {
        let s = &all[a..b];
        let (med, std) = (median_sorted(s), mean_std(s).1);
        let (lo, hi) = (med - sigma * std, med + sigma * std);
        // astropy applies the final bounds to the whole input, so search all of it, not just `s`.
        let (na, nb) = (all.partition_point(|&x| x < lo), all.partition_point(|&x| x <= hi));
        if (na, nb) == (a, b) || na >= nb {
            break;
        }
        (a, b) = (na, nb);
    }
    let s = &all[a..b];
    let (mean, std) = mean_std(s);
    Clipped { mean, median: median_sorted(s), std, n: s.len() }
}
