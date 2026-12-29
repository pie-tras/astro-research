//! What a run has done, what it found, and how long the rest will take. Written so that it can be pasted to others.

use crate::config::{Checks, Config};
use crate::machine::{Machine, SHARE_READ};
use crate::manifest::{self, Counts, Entry, Section};
use crate::progress::{pace, self_check};
use crate::run::{self, Share};
use crate::store::Store;
use crate::words::{amount, count, duration, plural};
use anyhow::Result;
use std::collections::HashMap;

/// The first sections of a plan are an even sample of the sky, so the test is the start of the full run.
pub fn test_size(plan: &[Section]) -> usize {
    plan.len().div_ceil(100)
}

/// Bytes of results per section, before any was measured.
const OUTPUT: f64 = 13e6;

/// Mean bytes of results per finished section.
pub fn output_per_section(done: &[&Entry]) -> f64 {
    if done.is_empty() { OUTPUT } else { done.iter().map(|e| e.output_bytes() as f64).sum::<f64>() / done.len() as f64 }
}

/// Seconds per section over the newest ones.
pub fn measured_pace(done: &[&Entry]) -> Option<f64> {
    let mut ends: Vec<u64> = done.iter().map(|e| e.finished).collect();
    ends.sort_unstable();
    let ends = &ends[ends.len().saturating_sub(100)..];
    pace(&ends.windows(2).map(|w| (w[1] - w[0]) as f64).collect::<Vec<_>>())
}

/// What does not look like an ordinary run.
fn oddities(c: &Counts, limits: &Checks) -> Vec<String> {
    let mut out = Vec::new();
    let mut low = |what: &str, found: u64, all: u64, least: f64| {
        if all >= 50 && (found as f64) < least * all as f64 {
            out.push(format!("only {:.0}% of hidden test {what} were found", 100.0 * found as f64 / all as f64));
        }
    };
    low("dips", c.fake_dips_found, c.fake_dips, limits.min_dips_found);
    low("periods", c.fake_periods_found, c.fake_periods, limits.min_periods_found);
    let passed = 1e6 * c.events_passed as f64 / c.points.max(1) as f64;
    if c.points > 20_000_000 && !(5.0..=60.0).contains(&passed) {
        out.push(format!("{passed:.0} events per million points passed the filter, where 10 to 40 are usual"));
    }
    out
}

pub fn report(store: &dyn Store, cfg: &Config, share: Share) -> Result<String> {
    let plan = manifest::read_plan(store)?;
    let entries = manifest::read(store)?;
    let recipe = cfg.recipe();
    let test = run::work(store, &recipe, &plan, &entries, Some(test_size(&plan)), Share::ALL)?;
    let full = run::work(store, &recipe, &plan, &entries, None, Share::ALL)?;
    let find = |s: &[&Section]| entries_of(s, &entries);
    let done = find(&full.done);

    let mut out = String::from("Gaia survey\n");
    let mut line = |name: &str, value: String| out.push_str(&format!("  {name:<12}{value}\n"));
    let of = |a: usize, b: usize| format!("{} of {} files done", count(a as u64), count(b as u64));
    line("1% test", of(test.done.len(), test_size(&plan)));
    line("Full run", of(full.done.len(), plan.len()));
    let mut left = full.new.len() + full.failed.len() + full.outdated.len();
    if share != Share::ALL {
        let mine = run::work(store, &recipe, &plan, &entries, None, share)?;
        left = mine.new.len() + mine.failed.len() + mine.outdated.len();
        line("Your share", format!("{share}: {}", of(mine.done.len(), mine.done.len() + left)));
    }
    if !done.is_empty() {
        let mut c = Counts::default();
        done.iter().for_each(|e| c += e.counts);
        let million = c.points.max(1) as f64 / 1e6;
        line("Searched", format!("{} stars, {} measurements", count(c.stars), count(c.points)));
        line("Events", format!(
            "{} found ({:.0} per million measurements). {} passed the filter ({:.1} per million), {} could not be confirmed, the rest were rejected",
            count(c.events), c.events as f64 / million, count(c.events_passed), c.events_passed as f64 / million, count(c.events_unconfirmed)
        ));
        line("Self-check", self_check(&c));
        let odd = oddities(&c, &cfg.checks);
        line("Looks", if odd.is_empty() { "normal".into() } else { format!("unusual: {}", odd.join("; ")) });
        line("Disk", format!("{} written", amount(done.iter().map(|e| e.output_bytes() as f64).sum())));
        if let Some(per) = measured_pace(&done) {
            line("Speed", format!("{per:.0} s per file"));
            if left > 0 {
                let mean = plan.iter().map(|s| s.bytes as f64).sum::<f64>() / plan.len() as f64;
                line("Left", format!(
                    "about {}, {} to download and {} of disk for all {}",
                    duration(left as f64 * per), amount(left as f64 * mean * SHARE_READ), amount(left as f64 * output_per_section(&done)), plural(left as u64, "file")
                ));
            }
        }
    }
    let mut problems = Vec::new();
    if !full.outdated.is_empty() {
        problems.push(format!("{} made with other settings or another version", plural(full.outdated.len() as u64, "file")));
    }
    if !full.failed.is_empty() {
        problems.push(format!("{} failed, and will be tried again next time", plural(full.failed.len() as u64, "file")));
    }
    line("Problems", if problems.is_empty() { "none".into() } else { problems.join("; ") });
    for e in find(&full.failed).iter().take(5) {
        line("", format!("{}: {}", e.section, e.error.as_deref().unwrap_or_default().lines().next().unwrap_or_default()));
    }
    let m = Machine::look();
    line("Computer", format!("{}, {} threads, {} of memory", m.cpu, m.threads, m.memory_text()));
    line("Version", format!("{}, settings {recipe}", env!("SURVEY_COMMIT")));
    Ok(out)
}

/// Entries of the given sections.
pub fn entries_of<'a>(sections: &[&Section], entries: &'a HashMap<String, Entry>) -> Vec<&'a Entry> {
    sections.iter().filter_map(|s| entries.get(&s.id)).collect()
}
