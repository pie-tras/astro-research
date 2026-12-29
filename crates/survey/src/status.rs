//! What a run has done, what it found, and how long the rest will take.

use crate::config::Config;
use crate::manifest::{self, Counts, Entry, State, Todo};
use crate::store::Store;
use anyhow::Result;
use std::fmt::Write;

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    if v.is_empty() { f64::NAN } else { v[v.len() / 2] }
}

fn duration(seconds: f64) -> String {
    match seconds {
        s if s < 5400.0 => format!("{:.0} minutes", s / 60.0),
        s if s < 172_800.0 => format!("{:.1} hours", s / 3600.0),
        s => format!("{:.1} days", s / 86_400.0),
    }
}

pub fn report(store: &dyn Store, cfg: &Config, downloads: usize) -> Result<String> {
    let plan = manifest::read_plan(store)?;
    let entries = manifest::read(store)?;
    let recipe = cfg.recipe();
    let (mut done, mut failed, mut outdated, mut bytes_done) = (Vec::<&Entry>::new(), Vec::<&Entry>::new(), 0, 0);
    for s in &plan {
        let e = entries.get(&s.id);
        match (manifest::todo(store, s, e, &recipe)?, e) {
            (Todo::Done, Some(e)) => {
                done.push(e);
                bytes_done += s.bytes;
            }
            (Todo::Failed, Some(e)) => failed.push(e),
            (Todo::Outdated, _) => outdated += 1,
            _ => {}
        }
    }
    let total: u64 = plan.iter().map(|s| s.bytes).sum();
    let mut out = String::new();
    writeln!(out, "Sections  {} of {} done ({:.2}% of the data), {} failed, {outdated} outdated", done.len(), plan.len(), 100.0 * bytes_done as f64 / total as f64, failed.len())?;
    if !done.is_empty() {
        let mut c = Counts::default();
        done.iter().for_each(|e| c += e.counts);
        let output: u64 = done.iter().map(|e| e.output_bytes()).sum();
        let scale = total as f64 / bytes_done as f64;
        writeln!(out, "Searched  {} stars, {} points", c.stars, c.points)?;
        writeln!(out, "Events    {}, of which {} passed the filter, {} could not be confirmed and the rest were rejected; {:.0} per million points", c.events, c.events_passed, c.events_unconfirmed, 1e6 * c.events as f64 / c.points.max(1) as f64)?;
        for (what, found, all) in [("dips", c.fake_dips_found, c.fake_dips), ("periods", c.fake_periods_found, c.fake_periods)] {
            if all > 0 {
                writeln!(out, "Check     {found} of {all} fake {what} found ({:.1}%)", 100.0 * found as f64 / all as f64)?;
            }
        }
        writeln!(out, "Disk      {:.2} GB of results, about {:.0} GB when complete", output as f64 / 1e9, output as f64 * scale / 1e9)?;
        // Medians, over the newest sections, so that a night asleep or a change of --threads does not distort them.
        done.sort_by_key(|e| std::cmp::Reverse(e.finished));
        let recent = &done[..done.len().min(50)];
        let per_byte = |g: fn(&Entry) -> f64| median(recent.iter().map(|e| g(e) / e.input_bytes as f64).collect());
        let left = (total - bytes_done) as f64;
        let (compute, download) = (left * per_byte(|e| e.compute_s), left * per_byte(|e| e.download_s) / downloads.max(1) as f64);
        if left > 0.0 {
            writeln!(out, "Left      about {} of computing, or {} of downloading if that is longer, on one machine at the recent speed", duration(compute), duration(download))?;
        }
    }
    for e in failed.iter().take(10) {
        debug_assert_eq!(e.state, State::Failed);
        writeln!(out, "Failed    {}: {}", e.section, e.error.as_deref().unwrap_or_default())?;
    }
    if failed.len() > 10 {
        writeln!(out, "          and {} more, in manifest/", failed.len() - 10)?;
    }
    Ok(out)
}
