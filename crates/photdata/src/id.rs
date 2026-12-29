//! Identifiers that come out the same in every run.

/// 64-bit FNV-1a of a text, with the top bit cleared so that it is never negative.
pub fn hash(text: &str) -> i64 {
    let h = text.bytes().fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3));
    (h & i64::MAX as u64) as i64
}

pub fn exposure(dataset: &str, name: &str) -> i64 {
    hash(&format!("{dataset}|{name}"))
}

/// `place` is the source_id, or healpix29 for an event without a source.
pub fn event(dataset: &str, search: &str, band: &str, place: i64, time_peak: f64) -> i64 {
    hash(&format!("{dataset}|{search}|{band}|{place}|{}", (time_peak * 86_400_000.0).round() as i64))
}

pub fn object(dataset: &str, source_id: i64) -> i64 {
    hash(&format!("{dataset}|{source_id}"))
}

pub fn link(hypothesis: &str, events: &[i64]) -> i64 {
    let mut e = events.to_vec();
    e.sort_unstable();
    hash(&format!("{hypothesis}|{}", e.iter().map(i64::to_string).collect::<Vec<_>>().join(",")))
}

#[cfg(test)]
mod tests {
    #[test]
    fn known_hashes() {
        // Published FNV-1a test vectors.
        assert_eq!(super::hash("") as u64, 0xcbf2_9ce4_8422_2325 & (u64::MAX >> 1));
        assert_eq!(super::hash("foobar") as u64, 0x8594_4171_f739_67e8 & (u64::MAX >> 1));
        assert_eq!(super::link("a", &[2, 1]), super::link("a", &[1, 2]));
    }
}
