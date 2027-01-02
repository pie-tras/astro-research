//! Download public images: Roman level 2 from STScI's bucket on AWS, ZTF from IRSA.

use crate::asdf;
use crate::frame::{self, RomanMeta};
use anyhow::{Context, Result, ensure};
use gaiaphot::remote::{get, get_range, in_io_pool};
use rayon::prelude::*;
use std::path::{Path, PathBuf};

const ROMAN: &str = "https://stpubdata.s3.amazonaws.com/";
const ZTF: &str = "https://irsa.ipac.caltech.edu/ibe";

/// Names in the public bucket starting with a prefix.
fn list(prefix: &str) -> Result<Vec<String>> {
    let mut keys: Vec<String> = Vec::new();
    loop {
        let after = keys.last().map(|k| format!("&start-after={k}")).unwrap_or_default();
        let page = String::from_utf8(get(&format!("{ROMAN}?list-type=2&prefix={prefix}{after}"))?)?;
        let n = keys.len();
        keys.extend(page.split("<Key>").skip(1).filter_map(|s| s.split("</Key>").next()).map(str::to_string));
        if keys.len() == n || !page.contains("<IsTruncated>true") {
            return Ok(keys);
        }
    }
}

/// Calibrated images of one Roman program, detector and filter whose name starts with `prefix`, every `every`-th one.
/// Keeps the science, quality and error planes, which are the first half of each file.
pub fn roman(program: &str, prefix: &str, detector: &str, filter: &str, every: usize, limit: usize, dir: &Path) -> Result<Vec<PathBuf>> {
    let keys = roman_keys(program, prefix, detector, filter)?;
    let keys: Vec<&str> = keys.iter().map(String::as_str).step_by(every.max(1)).take(limit).collect();
    ensure!(!keys.is_empty(), "no level 2 images of program {program} match");
    roman_files(&keys, dir)
}

/// Names in the bucket of all calibrated images of one program, detector and filter.
pub fn roman_keys(program: &str, prefix: &str, detector: &str, filter: &str) -> Result<Vec<String>> {
    let tail = format!("_{}_{}_cal.asdf", detector.to_lowercase(), filter.to_lowercase());
    let mut keys = list(&format!("roman/public/{program}/L2/{prefix}"))?;
    keys.retain(|k| k.ends_with(&tail));
    Ok(keys)
}

/// Headers of images in the bucket, without their pixels.
pub fn roman_headers(keys: &[String]) -> Result<Vec<RomanMeta>> {
    let one = |k: &String| -> Result<RomanMeta> {
        let url = format!("{ROMAN}{k}");
        let (mut head, _) = get_range(&url, "0-99999")?;
        if asdf::tree_end(&head).is_err() {
            head = get_range(&url, "0-5999999")?.0;
        }
        let tree = asdf::parse_yaml(std::str::from_utf8(&head[..asdf::tree_end(&head)?])?)?;
        frame::roman_meta_from_tree(&tree, k.rsplit('/').next().unwrap().to_string())
    };
    in_io_pool(|| keys.par_iter().map(|k| one(k).with_context(|| k.clone())).collect())
}

/// Download images of the bucket, unless they are in `dir` already.
pub fn roman_files(keys: &[&str], dir: &Path) -> Result<Vec<PathBuf>> {
    std::fs::create_dir_all(dir)?;
    in_io_pool(|| {
        keys.par_iter()
            .map(|k| {
                let out = dir.join(k.rsplit('/').next().unwrap());
                if !out.exists() {
                    save(&out, &roman_planes(&format!("{ROMAN}{k}"))?)?;
                }
                Ok(out)
            })
            .collect()
    })
}

fn save(out: &Path, bytes: &[u8]) -> Result<()> {
    // Written under another name first, so that an interrupted download is not taken for a whole file.
    let part = out.with_extension("part");
    std::fs::write(&part, bytes).and_then(|_| std::fs::rename(&part, out)).with_context(|| out.display().to_string())
}

/// The start of a Roman file, through the last of the data, dq and err planes.
fn roman_planes(url: &str) -> Result<Vec<u8>> {
    let (head, _) = get_range(url, "0-6000000")?;
    let mut at = asdf::tree_end(&head)?;
    let tree = asdf::parse_yaml(std::str::from_utf8(&head[..at])?)?;
    let mut last = 0;
    for p in ["data", "dq", "err"] {
        last = last.max(tree.at(&format!("roman.{p}.source"))?.str()?.parse::<usize>()?);
    }
    for _ in 0..=last {
        at = if at + 54 <= head.len() {
            asdf::block(&head, at)?.end
        } else {
            let (h, _) = get_range(url, &format!("{at}-{}", at + 53))?;
            at + asdf::block(&h, 0)?.end
        };
    }
    let mut out = head.to_vec();
    if at > out.len() {
        out.extend_from_slice(&get_range(url, &format!("{}-{}", out.len(), at - 1))?.0);
    }
    out.truncate(at);
    Ok(out)
}

/// ZTF science images that cover a position, and the reference image of the same field and quadrant. Takes the field
/// with the most images. `every` thins the images outside the range `dense` (MJD).
#[allow(clippy::too_many_arguments)]
pub fn ztf(ra: f64, dec: f64, filter: &str, max_seeing: f64, every: usize, dense: Option<(f64, f64)>, dir: &Path) -> Result<(PathBuf, Vec<PathBuf>)> {
    let q = "COLUMNS=field,ccdid,qid,filtercode,filefracday,obsjd,seeing,infobits";
    let table = String::from_utf8(get(&format!("{ZTF}/search/ztf/products/sci?POS={ra},{dec}&SIZE=0&ct=csv&{q}"))?)?;
    let mut rows = table.lines();
    let names: Vec<&str> = rows.next().context("empty reply from IRSA")?.split(',').collect();
    let col = |n: &str| names.iter().position(|c| *c == n).with_context(|| format!("IRSA reply has no {n}"));
    let (cf, cc, cq, cb, cd, cj, cs, ci) = (col("field")?, col("ccdid")?, col("qid")?, col("filtercode")?, col("filefracday")?, col("obsjd")?, col("seeing")?, col("infobits")?);
    let mut by_field: std::collections::BTreeMap<(u32, u32, u32), Vec<(f64, String)>> = Default::default();
    for r in rows {
        let c: Vec<&str> = r.split(',').collect();
        // Bits 25 and up of infobits mark images with bad calibration.
        // A few rows have empty cells; without a seeing or a flag word the image cannot be judged, so skip it.
        let judged = |k: usize| c.get(k).is_some_and(|v| !v.is_empty() && *v != "null");
        if c.len() != names.len() || !judged(cs) || !judged(ci) {
            continue;
        }
        if c[cb] == filter && c[cs].parse::<f64>()? < max_seeing && c[ci].parse::<u64>()? < 1 << 25 {
            by_field.entry((c[cf].parse()?, c[cc].parse()?, c[cq].parse()?)).or_default().push((c[cj].parse::<f64>()? - 2400000.5, c[cd].to_string()));
        }
    }
    let ((field, ccd, quad), mut images) = by_field.into_iter().max_by_key(|(_, v)| v.len()).context("no ZTF images there")?;
    images.sort_by(|a, b| a.0.total_cmp(&b.0));
    std::fs::create_dir_all(dir)?;
    let one = |url: String| -> Result<PathBuf> {
        let out = dir.join(url.rsplit('/').next().unwrap());
        if !out.exists() {
            save(&out, &get(&url)?)?;
        }
        Ok(out)
    };
    let reference = one(ztf_ref_url(field, filter, ccd, quad))?;
    let urls: Vec<String> = images
        .iter()
        .enumerate()
        .filter(|(i, (t, _))| i % every.max(1) == 0 || dense.is_some_and(|(a, b)| *t >= a && *t <= b))
        .map(|(_, (_, d))| ztf_sci_url(d, field, filter, ccd, quad))
        .collect::<Result<_>>()?;
    // IRSA is one public server, so go easy on it.
    let pool = rayon::ThreadPoolBuilder::new().num_threads(6).build()?;
    let files = pool.install(|| urls.into_par_iter().map(one).collect::<Result<Vec<_>>>())?;
    Ok((reference, files))
}

pub(crate) fn ztf_ref_url(field: u32, filter: &str, ccd: u32, quad: u32) -> String {
    format!(
        "{ZTF}/data/ztf/products/ref/{:03}/field{field:06}/{filter}/ccd{ccd:02}/q{quad}/ztf_{field:06}_{filter}_c{ccd:02}_q{quad}_refimg.fits",
        field / 1000
    )
}

pub(crate) fn ztf_sci_url(filefracday: &str, field: u32, filter: &str, ccd: u32, quad: u32) -> Result<String> {
    ensure!(
        filefracday.len() >= 9 && filefracday.is_ascii() && filefracday.bytes().all(|b| b.is_ascii_digit()),
        "malformed ZTF filefracday {filefracday:?}"
    );
    Ok(format!(
        "{ZTF}/data/ztf/products/sci/{}/{}/{}/ztf_{filefracday}_{field:06}_{filter}_c{ccd:02}_o_q{quad}_sciimg.fits",
        &filefracday[..4],
        &filefracday[4..8],
        &filefracday[8..],
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ztf_url_formatting_and_date_guard() {
        let r1500 = ztf_ref_url(1500, "zr", 3, 2);
        assert!(r1500.contains("/ref/001/field001500/zr/ccd03/q2/ztf_001500_zr_c03_q2_refimg.fits"), "{r1500}");
        let r500 = ztf_ref_url(500, "zg", 1, 1);
        assert!(r500.contains("/ref/000/field000500/"), "{r500}");

        let sci = ztf_sci_url("20201025123456", 1500, "zr", 3, 2).unwrap();
        assert!(sci.contains("/sci/2020/1025/123456/ztf_20201025123456_001500_zr_c03_o_q2_sciimg.fits"), "{sci}");
        assert!(ztf_sci_url("202010", 1500, "zr", 3, 2).is_err());
        assert!(ztf_sci_url("20201025", 1500, "zr", 3, 2).is_err());
    }
}
