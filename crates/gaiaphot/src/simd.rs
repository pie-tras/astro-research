//! Run-time CPU dispatch and branch-free math that the compiler can vectorise.
//!
//! Kernels are written once as `#[inline(always)] fn body<const FMA: bool>(..)` over fixed-size
//! lanes. `dispatch!` compiles that body for AVX-512, AVX2+FMA and the baseline target, and picks
//! one at run time, so a portable binary still uses the widest vectors the machine has.

// Verbatim fdlibm polynomial coefficients intentionally retain their published digits.
#![allow(clippy::excessive_precision)]

#[inline(always)]
pub fn fma<const FMA: bool>(a: f64, b: f64, c: f64) -> f64 {
    if FMA { a.mul_add(b, c) } else { a * b + c }
}

#[macro_export]
macro_rules! dispatch {
    ($(#[$m:meta])* $vis:vis fn $name:ident($($a:ident : $t:ty),* $(,)?) => $body:ident) => {
        $(#[$m])*
        $vis fn $name($($a: $t),*) {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx512f,avx512dq,avx512vl,avx512bw,avx2,fma")]
                fn avx512($($a: $t),*) { $body::<true>($($a),*) }
                #[target_feature(enable = "avx2,fma")]
                fn avx2($($a: $t),*) { $body::<true>($($a),*) }
                if is_x86_feature_detected!("avx512f")
                    && is_x86_feature_detected!("avx2")
                    && is_x86_feature_detected!("avx512dq")
                    && is_x86_feature_detected!("avx512vl")
                    && is_x86_feature_detected!("avx512bw")
                    && is_x86_feature_detected!("fma")
                {
                    // SAFETY: every enabled feature was detected just above.
                    return unsafe { avx512($($a),*) };
                }
                if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
                    // SAFETY: every enabled feature was detected just above.
                    return unsafe { avx2($($a),*) };
                }
            }
            // FMA is part of the aarch64 baseline; elsewhere `mul_add` may be a slow libm call.
            #[cfg(target_arch = "aarch64")]
            return $body::<true>($($a),*);
            #[cfg(not(target_arch = "aarch64"))]
            $body::<false>($($a),*)
        }
    };
}

/// `(sin, cos)` of `2π·turns` for `|turns| <= 0.5`, to about 1 ulp of the result's scale.
#[inline(always)]
pub fn sincos_turns<const FMA: bool>(turns: f64) -> (f64, f64) {
    let x = turns * 4.0;
    // Round to nearest without a call: adding 1.5·2^52 leaves the integer in the low mantissa bits.
    const SHIFT: f64 = 6755399441055744.0;
    let shifted = x + SHIFT;
    let q = shifted.to_bits();
    let r = (x - (shifted - SHIFT)) * std::f64::consts::FRAC_PI_2;
    let z = r * r;
    // fdlibm kernel polynomials on [-π/4, π/4].
    let mut p = 1.58969099521155010221e-10;
    p = fma::<FMA>(p, z, -2.50507602534068634195e-08);
    p = fma::<FMA>(p, z, 2.75573137070700676789e-06);
    p = fma::<FMA>(p, z, -1.98412698298579493134e-04);
    p = fma::<FMA>(p, z, 8.33333333332248946124e-03);
    p = fma::<FMA>(p, z, -1.66666666666666324348e-01);
    let s = fma::<FMA>(p, z * r, r);
    let mut p = -1.13596475577881948265e-11;
    p = fma::<FMA>(p, z, 2.08757232129817482790e-09);
    p = fma::<FMA>(p, z, -2.75573143513906633035e-07);
    p = fma::<FMA>(p, z, 2.48015872894767294178e-05);
    p = fma::<FMA>(p, z, -1.38888888888741095749e-03);
    p = fma::<FMA>(p, z, 4.16666666666666019037e-02);
    let c = fma::<FMA>(p, z * z, fma::<FMA>(-0.5, z, 1.0));
    // Quadrant fix-up done on the bits, so there is no branch.
    let swap = (q & 1).wrapping_neg();
    let (sb, cb) = (s.to_bits(), c.to_bits());
    let sin = (sb & !swap) | (cb & swap);
    let cos = (cb & !swap) | (sb & swap);
    let sin_sign = (q & 2) << 62;
    let cos_sign = ((q.wrapping_add(1)) & 2) << 62;
    (f64::from_bits(sin ^ sin_sign), f64::from_bits(cos ^ cos_sign))
}

/// Natural logarithm for positive, finite, normal input. Everything else is the caller's job.
#[inline(always)]
pub fn ln_normal<const FMA: bool>(x: f64) -> f64 {
    const LN2_HI: f64 = 6.93147180369123816490e-01;
    const LN2_LO: f64 = 1.90821492927058770002e-10;
    // Split x = 2^k · m with m in [sqrt(1/2), sqrt(2)).
    const SQRT_HALF_BITS: u64 = 0x3FE6A09E667F3BCD;
    let bits = x.to_bits();
    let tmp = bits.wrapping_sub(SQRT_HALF_BITS);
    // Exponent to f64 through the mantissa trick; it vectorises on every target.
    const MAGIC: f64 = 4503599627370496.0; // 2^52
    let k = f64::from_bits((tmp.wrapping_add(1024 << 52) >> 52) | MAGIC.to_bits()) - MAGIC - 1024.0;
    let m = f64::from_bits(bits.wrapping_sub(tmp & 0xFFF0_0000_0000_0000));
    let f = m - 1.0;
    let s = f / (2.0 + f);
    let z = s * s;
    let mut p = 1.479819860511658591e-01;
    p = fma::<FMA>(p, z, 1.531383769920937332e-01);
    p = fma::<FMA>(p, z, 1.818357216161805012e-01);
    p = fma::<FMA>(p, z, 2.222219843214978396e-01);
    p = fma::<FMA>(p, z, 2.857142874366239149e-01);
    p = fma::<FMA>(p, z, 3.999999999940941908e-01);
    p = fma::<FMA>(p, z, 6.666666666666735130e-01);
    let r = p * z;
    let hfsq = 0.5 * f * f;
    k * LN2_HI - ((hfsq - (s * (hfsq + r) + k * LN2_LO)) - f)
}

/// `e^x` for `|x| < 700`.
#[inline(always)]
pub fn exp_small<const FMA: bool>(x: f64) -> f64 {
    const SHIFT: f64 = 6755399441055744.0;
    let shifted = x * std::f64::consts::LOG2_E + SHIFT;
    let k = shifted - SHIFT;
    let r = (x - k * 6.93147180369123816490e-01) - k * 1.90821492927058770002e-10;
    // Taylor series on |r| <= ln(2)/2; the first omitted term is below 1e-17.
    let mut p = 1.0 / 6227020800.0;
    for c in [
        1.0 / 479001600.0, 1.0 / 39916800.0, 1.0 / 3628800.0, 1.0 / 362880.0, 1.0 / 40320.0, 1.0 / 5040.0,
        1.0 / 720.0, 1.0 / 120.0, 1.0 / 24.0, 1.0 / 6.0, 0.5, 1.0, 1.0,
    ] {
        p = fma::<FMA>(p, r, c);
    }
    p * f64::from_bits(shifted.to_bits().wrapping_add(1023) << 52)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sincos_matches_std() {
        for i in -50_000..=50_000 {
            let turns = i as f64 / 100_000.0;
            let (s, c) = sincos_turns::<false>(turns);
            let (es, ec) = (turns * std::f64::consts::TAU).sin_cos();
            assert!((s - es).abs() < 4e-16 && (c - ec).abs() < 4e-16, "{turns}: {s} {es} {c} {ec}");
        }
    }

    #[test]
    fn exp_matches_std() {
        for i in -6000..=6000 {
            let x = i as f64 * 0.1137;
            assert!((exp_small::<false>(x) / x.exp() - 1.0).abs() < 1e-15, "{x}");
        }
    }

    #[test]
    fn ln_matches_std() {
        let mut x = 1e-300;
        while x < 1e300 {
            let (a, b) = (ln_normal::<false>(x), x.ln());
            assert!((a - b).abs() <= 4e-16 * b.abs().max(1e-3), "{x}: {a} {b}");
            x *= 1.01734;
        }
    }
}
