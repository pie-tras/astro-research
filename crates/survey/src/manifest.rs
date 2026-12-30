//! The list of sections, and what became of each.
//!
//! `plan.tsv` holds the sections in the order they are worked on. Each section that finished or
//! failed has one small file in `manifest/`, written after its results. There is no shared log or
//! database, so several machines can write to one store without getting in each other's way.

use crate::store::Store;
use anyhow::{Context, Result, ensure};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    pub id: String,
    pub url: String,
    pub bytes: u64,
}

pub const PLAN: &str = "plan.tsv";

/// Sections from ESA's file list, whose lines are `./path<tab>size`.
///
/// The files are sorted by sky position. The order here jumps around the sky by the golden ratio, so
/// that the first 1% of a run, or the first 10%, is an even sample of the whole.
pub fn sections(listing: &str, base: &str) -> Result<Vec<Section>> {
    let mut all = Vec::new();
    for line in listing.lines().filter(|l| !l.trim().is_empty()) {
        let bad = || format!("unexpected line in the file list: {line}");
        let (path, bytes) = line.split_once(char::is_whitespace).with_context(bad)?;
        let path = path.trim_start_matches("./");
        let name = path.rsplit('/').next().and_then(|n| n.strip_suffix(".parquet")).with_context(bad)?;
        // Region, sector and file number: these names become file names, so take nothing else.
        let id = name.split_once('_').with_context(bad)?.1.to_string();
        ensure!(id.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_'), bad());
        all.push(Section { id, url: format!("{base}/{path}"), bytes: bytes.trim().parse().with_context(bad)? });
    }
    ensure!(!all.is_empty(), "the file list is empty");
    let distinct: std::collections::HashSet<_> = all.iter().map(|s| &s.id).collect();
    ensure!(distinct.len() == all.len(), "two files in the list have the same name");
    const GOLDEN: f64 = 0.618_033_988_749_894_9;
    let mut keyed: Vec<(f64, Section)> =
        all.into_iter().enumerate().map(|(i, s)| ((i as f64 * GOLDEN).fract(), s)).collect();
    keyed.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(keyed.into_iter().map(|k| k.1).collect())
}

pub fn write_plan(store: &dyn Store, sections: &[Section]) -> Result<()> {
    let text: String = sections.iter().map(|s| format!("{}\t{}\t{}\n", s.id, s.bytes, s.url)).collect();
    store.put(PLAN, text.as_bytes())
}

pub fn read_plan(store: &dyn Store) -> Result<Vec<Section>> {
    let text = String::from_utf8(store.get(PLAN)?.context("no plan.tsv here; start with `survey init`")?)?;
    text.lines()
        .map(|l| {
            let mut f = l.split('\t');
            let (Some(id), Some(bytes), Some(url), None) = (f.next(), f.next(), f.next(), f.next()) else {
                anyhow::bail!("unexpected line in plan.tsv: {l}");
            };
            Ok(Section { id: id.into(), url: url.into(), bytes: bytes.parse()? })
        })
        .collect()
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "lowercase")]
pub enum State {
    Done,
    Failed,
}

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct Counts {
    pub stars: u64,
    pub points: u64,
    pub events: u64,
    pub events_passed: u64,
    pub events_unconfirmed: u64,
    pub fake_dips: u64,
    pub fake_dips_found: u64,
    /// What the filter said of those found. The rest could not be confirmed.
    #[serde(default)]
    pub fake_dips_passed: u64,
    #[serde(default)]
    pub fake_dips_rejected: u64,
    pub fake_periods: u64,
    pub fake_periods_found: u64,
}

impl std::ops::AddAssign for Counts {
    fn add_assign(&mut self, o: Counts) {
        self.stars += o.stars;
        self.points += o.points;
        self.events += o.events;
        self.events_passed += o.events_passed;
        self.events_unconfirmed += o.events_unconfirmed;
        self.fake_dips += o.fake_dips;
        self.fake_dips_found += o.fake_dips_found;
        self.fake_dips_passed += o.fake_dips_passed;
        self.fake_dips_rejected += o.fake_dips_rejected;
        self.fake_periods += o.fake_periods;
        self.fake_periods_found += o.fake_periods_found;
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Entry {
    pub section: String,
    pub state: State,
    pub input: String,
    pub input_bytes: u64,
    pub recipe: String,
    pub code: String,
    /// Seconds since 1970, UTC.
    pub finished: u64,
    pub download_s: f64,
    pub compute_s: f64,
    /// Result files and their sizes.
    pub outputs: Vec<(String, u64)>,
    pub counts: Counts,
    pub error: Option<String>,
}

const DIR: &str = "manifest";

impl Entry {
    pub fn write(&self, store: &dyn Store) -> Result<()> {
        store.put(&format!("{DIR}/{}.json", self.section), &serde_json::to_vec_pretty(self)?)
    }

    pub fn output_bytes(&self) -> u64 {
        self.outputs.iter().map(|o| o.1).sum()
    }
}

pub fn read(store: &dyn Store) -> Result<HashMap<String, Entry>> {
    let names: Vec<String> = store.list(DIR)?.into_iter().filter(|n| n.ends_with(".json")).collect();
    names
        .par_iter()
        .map(|n| {
            let name = format!("{DIR}/{n}");
            let e: Entry = serde_json::from_slice(&store.get(&name)?.with_context(|| format!("{name} disappeared"))?)
                .with_context(|| format!("{name} is damaged; delete it to redo that section"))?;
            Ok((e.section.clone(), e))
        })
        .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Todo {
    Done,
    /// Never finished, or its result files are missing or damaged.
    New,
    Failed,
    /// Finished with other settings, or from an input file that has since been replaced.
    Outdated,
}

pub fn todo(store: &dyn Store, s: &Section, e: Option<&Entry>, recipe: &str) -> Result<Todo> {
    let Some(e) = e else { return Ok(Todo::New) };
    if e.state == State::Failed {
        return Ok(Todo::Failed);
    }
    if e.recipe != recipe || e.input_bytes != s.bytes || e.input != s.url {
        return Ok(Todo::Outdated);
    }
    for (name, bytes) in &e.outputs {
        if store.size(name)? != Some(*bytes) {
            return Ok(Todo::New);
        }
    }
    Ok(Todo::Done)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn any_prefix_samples_the_whole_sky() {
        let list: String = (0..10_000).map(|i| format!("./data/region=000/F_{i:05}.parquet\t{}\n", 100 + i)).collect();
        let s = sections(&list, "http://x").unwrap();
        assert_eq!(s.len(), 10_000);
        for n in [100, 335, 1000] {
            let mut p: Vec<u64> = s[..n].iter().map(|s| s.bytes - 100).collect();
            p.sort_unstable();
            let gap = p.windows(2).map(|w| w[1] - w[0]).max().unwrap();
            assert!(gap < 3 * 10_000 / n as u64, "{n}: {gap}");
        }
        assert!(s.iter().any(|s| s.id == "00042" && s.url == "http://x/data/region=000/F_00042.parquet"));
    }

    #[test]
    fn strange_file_lists_are_refused() {
        for l in ["", "x", "./a/F_1.txt 5", "./a/F_1..parquet 5", "./a/F_1.parquet five"] {
            assert!(sections(l, "http://x").is_err(), "{l}");
        }
    }
}
