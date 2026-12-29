//! Listing of the public bucket.

use anyhow::Result;
use gaiaphot::remote::get;

pub const URL: &str = "https://stpubdata.s3.amazonaws.com/";

fn pages(prefix: &str, delimiter: &str, open: &str, close: &str) -> Result<Vec<String>> {
    let mut out: Vec<String> = Vec::new();
    loop {
        let after = out.last().map(|k| format!("&start-after={k}{}", if delimiter.is_empty() { "" } else { "~" })).unwrap_or_default();
        let page = String::from_utf8(get(&format!("{URL}?list-type=2&prefix={prefix}{delimiter}{after}"))?)?;
        let n = out.len();
        let body = page.split_once("<KeyCount>").map_or("", |p| p.1);
        out.extend(body.split(open).skip(1).filter_map(|s| s.split(close).next()).map(str::to_string));
        if out.len() == n || !page.contains("<IsTruncated>true") {
            return Ok(out);
        }
    }
}

/// Every name that starts with a prefix.
pub fn files(prefix: &str) -> Result<Vec<String>> {
    pages(prefix, "", "<Key>", "</Key>")
}

/// The directories that start with a prefix, each ending in `/`.
pub fn directories(prefix: &str) -> Result<Vec<String>> {
    pages(prefix, "&delimiter=/", "<CommonPrefixes><Prefix>", "</Prefix>")
}
