//! Time scales. The tables use TDB days since JD 2455197.5.

/// MJD of time 0.
pub const EPOCH_MJD: f64 = 55197.0;
/// Rate of TCB minus TDB, and the date at which they agreed (IAU 2006 resolution B3).
const L_B: f64 = 1.550519768e-8;
const T0_MJD: f64 = 43144.0003725;
const TDB0_DAYS: f64 = -6.55e-5 / 86400.0;

/// TCB to TDB, both in days since JD 2455197.5.
pub fn tcb_to_tdb(t: f64) -> f64 {
    t - (L_B * (t + (EPOCH_MJD - T0_MJD)) - TDB0_DAYS)
}

/// Julian year, such as 2016.0, of a time.
pub fn julian_year(t: f64) -> f64 {
    2000.0 + (t + EPOCH_MJD - 51544.5) / 365.25
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaia_epoch() {
        // 2016.0 is JD 2457388.5, less half a day.
        assert!((julian_year(2191.0 - 0.5) - 2016.0).abs() < 0.003);
        let late = -86400.0 * (tcb_to_tdb(2500.0) - 2500.0);
        assert!((late - 19.4959).abs() < 1e-3, "{late}");
    }
}
