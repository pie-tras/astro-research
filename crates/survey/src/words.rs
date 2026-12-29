//! Numbers as people write them.

pub fn duration(seconds: f64) -> String {
    match seconds {
        s if s < 90.0 => format!("{s:.0} seconds"),
        s if s < 5400.0 => format!("{:.0} minutes", s / 60.0),
        s if s < 172_800.0 => format!("{:.1} hours", s / 3600.0),
        s => format!("{:.1} days", s / 86_400.0),
    }
}

/// Bytes.
pub fn amount(bytes: f64) -> String {
    match bytes / 1e9 {
        g if g < 1.0 => format!("{:.0} MB", g * 1e3),
        g if g < 10.0 => format!("{g:.1} GB"),
        g if g < 1000.0 => format!("{g:.0} GB"),
        g => format!("{:.1} TB", g / 1e3),
    }
}

/// With commas between thousands.
pub fn count(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

pub fn plural(n: u64, what: &str) -> String {
    format!("{} {what}{}", count(n), if n == 1 { "" } else { "s" })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!((count(7), count(33_470), count(1_000_000)), ("7".into(), "33,470".into(), "1,000,000".into()));
        assert_eq!((amount(4.7e9), amount(3.9e12), amount(2e7)), ("4.7 GB".into(), "3.9 TB".into(), "20 MB".into()));
        assert_eq!((duration(600.0), duration(8.0 * 86400.0)), ("10 minutes".into(), "8.0 days".into()));
        assert_eq!((plural(1, "file"), plural(2, "file")), ("1 file".into(), "2 files".into()));
    }
}
