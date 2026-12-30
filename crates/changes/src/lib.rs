//! Searches Gaia DR4 for changes that last: eclipses that stop, start or change depth, stars that
//! Gaia no longer sees, and stars that fade or brighten once and stay so. See docs/changes.md.

pub mod check;
pub mod eclipses;
pub mod levels;
pub mod run;
pub mod tables;
pub mod vanished;

/// Raise when the same input gives other results. Sections made by another version are done again.
pub const VERSION: u32 = 1;

/// Vega zero point of G for fluxes in e-/s.
const G_ZERO: f64 = gaiaphot::mag::DR4.g;

fn magnitude(flux: f64) -> f64 {
    if flux > 0.0 { G_ZERO - 2.5 * flux.log10() } else { f64::INFINITY }
}

fn median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    let (low, &mut hi, _) = v.select_nth_unstable_by(n / 2, f64::total_cmp);
    if n % 2 == 1 { hi } else { 0.5 * (hi + low.iter().copied().fold(f64::NEG_INFINITY, f64::max)) }
}

/// Standard deviation estimated from the median absolute deviation, which a few outliers do not disturb.
fn spread(v: &[f64]) -> f64 {
    let m = median(&mut v.to_vec());
    1.4826 * median(&mut v.iter().map(|x| (x - m).abs()).collect::<Vec<_>>())
}

/// Uniform in [0, 1), fixed by the star and `salt`, so that a repeated section gives the same result.
fn random(source: i64, salt: u64) -> f64 {
    let mut z = (source as u64).wrapping_add((salt + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15));
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}
