//! Work through Gaia's light curve files, one at a time, and restart where a run was stopped.
//!
//! A finished file leaves one small JSON file in `sections/`, with its candidates. It is written whole or
//! not at all, so a run can be stopped at any moment.

use crate::eclipses::{self, Change, Outcome, Shape};
use crate::levels::{self, Step};
use crate::vanished::{self, Lost, Star};
use crate::{VERSION, magnitude, median};
use anyhow::{Context, Result, bail, ensure};
use gaiaphot::remote::{self, RemoteParquet};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::sync::mpsc::sync_channel;
use std::time::{Duration, Instant};
use survey::manifest::{self, Section};
use survey::steps::Curves;
use survey::store::{Local, Store};

const FILES: &str = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry";
const TABLE: &str = "eclipsing.parquet";
const DIR: &str = "sections";
const COLUMNS: [&str; 4] = ["source_id", "g_obs_time", "g_flux", "g_flux_error"];
const FAKE_ONE_IN: f64 = 100.0;

#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize)]
pub struct Counts {
    pub stars: u64,
    /// Eclipsing binaries in the file, those with enough points, and those
    /// marked strong after the eclipses of the second half were erased, or halved.
    pub pairs: u64,
    pub pairs_tested: u64,
    pub pairs_erased_found: u64,
    pub pairs_halved_found: u64,
    /// Stars tested for having vanished, and fakes.
    pub watched: u64,
    pub fakes: u64,
    pub fakes_found: u64,
}

impl std::ops::AddAssign for Counts {
    fn add_assign(&mut self, o: Counts) {
        self.stars += o.stars;
        self.pairs += o.pairs;
        self.pairs_tested += o.pairs_tested;
        self.pairs_erased_found += o.pairs_erased_found;
        self.pairs_halved_found += o.pairs_halved_found;
        self.watched += o.watched;
        self.fakes += o.fakes;
        self.fakes_found += o.fakes_found;
    }
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Found {
    pub section: String,
    pub input_bytes: u64,
    pub version: u32,
    pub download_s: f64,
    pub compute_s: f64,
    pub counts: Counts,
    pub eclipses: Vec<Change>,
    pub lost: Vec<Lost>,
    pub steps: Vec<Step>,
}

pub struct Limits {
    pub sections: Option<usize>,
    pub time: Option<Duration>,
    pub downloads: usize,
}

/// Search one file.
pub fn process(c: &Curves, shapes: &[Shape]) -> Found {
    let range = |i: usize| c.offsets[i]..c.offsets[i + 1];
    let mags: Vec<f64> = (0..c.sources.len())
        .into_par_iter()
        .map(|i| {
            let m = median(&mut c.flux[range(i)].iter().copied().filter(|f| f.is_finite()).collect::<Vec<_>>());
            if m.is_nan() { f64::INFINITY } else { magnitude(m) }
        })
        .collect();
    let mut counts = Counts { stars: c.sources.len() as u64, ..Default::default() };

    let pairs: Vec<(usize, &Shape)> = c
        .sources
        .iter()
        .enumerate()
        .filter_map(|(i, id)| shapes.binary_search_by_key(id, |s| s.source).ok().map(|k| (i, &shapes[k])))
        .collect();
    let results: Vec<(Outcome, [bool; 2])> = pairs
        .par_iter()
        .map(|&(i, s)| {
            let r = range(i);
            let run = |keep| eclipses::test(s, &c.time[r.clone()], &c.flux[r.clone()], &c.err[r.clone()], keep);
            (run(1.0), [0.0, 0.5].map(|k| matches!(run(k), Outcome::Changed(c) if c.grade == eclipses::Grade::Strong)))
        })
        .collect();
    counts.pairs = pairs.len() as u64;
    let mut changes = Vec::new();
    for (outcome, [erased, halved]) in results {
        if matches!(outcome, Outcome::Untested) {
            continue;
        }
        counts.pairs_tested += 1;
        counts.pairs_erased_found += erased as u64;
        counts.pairs_halved_found += halved as u64;
        if let Outcome::Changed(x) = outcome {
            changes.push(x);
        }
    }

    let stars: Vec<Star> = (0..c.sources.len())
        .map(|i| Star { source: c.sources[i], g_mag: mags[i], time: &c.time[range(i)], flux: &c.flux[range(i)] })
        .collect();
    let (lost, tested) = vanished::search(&stars, FAKE_ONE_IN);
    (counts.watched, counts.fakes, counts.fakes_found) = (tested.stars, tested.fakes, tested.fakes_found);

    let mut steps: Vec<Step> = stars.par_iter().filter_map(|s| levels::find(s.source, s.time, s.flux)).collect();
    levels::count_shared(&mut steps);
    Found { counts, eclipses: changes, lost, steps, version: VERSION, ..Default::default() }
}

fn read(s: &Section) -> Result<Curves> {
    let size = remote::get_range(&s.url, "0-0")?.1;
    ensure!(size == s.bytes, "{} has {size} bytes and not the {} in the plan; delete plan.tsv to fetch the list again", s.url, s.bytes);
    let file = RemoteParquet::open(&s.url, COLUMNS[0], &COLUMNS)?;
    let all = [(i64::MIN, i64::MAX)];
    Curves::new(file.prune(&all).into_iter().map(|g| file.read(g, &all)).collect::<Result<Vec<_>>>()?)
}

/// None if asked to stop. Waits while the server cannot be reached.
fn fetch(s: &Section, stop: &dyn Fn() -> bool) -> Option<Result<Curves>> {
    let (mut wait, mut attempt) = (5, 1);
    while !stop() {
        let e = match read(s) {
            Ok(c) => return Some(Ok(c)),
            Err(e) => e,
        };
        if remote::get_range(&format!("{FILES}/_data_file_sizes.txt"), "0-0").is_ok() {
            if attempt == 3 {
                return Some(Err(e));
            }
            attempt += 1;
        } else {
            eprintln!("no connection, trying again in {wait} s: {e:#}");
        }
        let end = Instant::now() + Duration::from_secs(wait);
        while !stop() && Instant::now() < end {
            std::thread::sleep(Duration::from_millis(200));
        }
        wait = (wait * 2).min(600);
    }
    None
}

pub fn plan(store: &Local) -> Result<Vec<Section>> {
    if store.size(manifest::PLAN)?.is_none() {
        let list = String::from_utf8(remote::get(&format!("{FILES}/_data_file_sizes.txt"))?)?;
        manifest::write_plan(store, &manifest::sections(&list, FILES)?)?;
    }
    manifest::read_plan(store)
}

/// Finished files, without those that an older version made or whose input has been replaced.
pub fn finished(store: &Local, plan: &[Section]) -> Result<Vec<Found>> {
    let bytes: HashMap<&str, u64> = plan.iter().map(|s| (s.id.as_str(), s.bytes)).collect();
    let names: Vec<String> = store.list(DIR)?.into_iter().filter(|n| n.ends_with(".json")).collect();
    let all = names
        .par_iter()
        .map(|n| {
            let name = format!("{DIR}/{n}");
            let data = store.get(&name)?.with_context(|| format!("{name} disappeared"))?;
            serde_json::from_slice(&data).with_context(|| format!("{name} is damaged; delete it to redo that file"))
        })
        .collect::<Result<Vec<Found>>>()?;
    Ok(all.into_iter().filter(|f| f.version == VERSION && bytes.get(f.section.as_str()) == Some(&f.input_bytes)).collect())
}

/// Gaia's eclipsing binaries, sorted by number. Downloaded the first time.
pub fn shapes(store: &Local) -> Result<Vec<Shape>> {
    let table = match store.get(TABLE)? {
        Some(t) => t,
        None => {
            eprintln!("downloading Gaia's table of eclipsing binaries, 0.4 GB ...");
            let t = eclipses::download()?;
            store.put(TABLE, &t)?;
            t
        }
    };
    eclipses::read(table)
}

/// Returns how many files could not be read.
pub fn run(store: &Local, limits: &Limits, asked: &AtomicBool) -> Result<usize> {
    let plan = plan(store)?;
    let shapes = shapes(store)?;
    let done: std::collections::HashSet<String> = finished(store, &plan)?.into_iter().map(|f| f.section).collect();
    let mut jobs: Vec<&Section> = plan.iter().filter(|s| !done.contains(&s.id)).collect();
    let left = jobs.len();
    jobs.truncate(limits.sections.unwrap_or(usize::MAX));
    println!("{} of {} files done, {} now", done.len(), plan.len(), if jobs.len() < left { jobs.len().to_string() } else { "the rest".into() });

    let halt = AtomicBool::new(false);
    let start = Instant::now();
    let stop = || halt.load(Relaxed) || asked.load(Relaxed) || limits.time.is_some_and(|t| start.elapsed() >= t);
    let next = Mutex::new(jobs.iter());
    // Holding at most one finished download per thread bounds the memory.
    let (send, receive) = sync_channel(0);
    let (mut ended, mut failures, mut in_a_row) = (0usize, 0usize, 0usize);
    let result = std::thread::scope(|scope| {
        for _ in 0..limits.downloads.max(1) {
            let (send, next, stop) = (send.clone(), &next, &stop);
            scope.spawn(move || {
                while !stop() {
                    let Some(&s) = next.lock().unwrap().next() else { return };
                    let begin = Instant::now();
                    let Some(c) = fetch(s, stop) else { return };
                    if send.send((s, c, begin.elapsed().as_secs_f64())).is_err() {
                        return;
                    }
                }
            });
        }
        drop(send);
        let mut work = || -> Result<()> {
            for (s, curves, download_s) in &receive {
                if stop() {
                    break;
                }
                ended += 1;
                let begin = Instant::now();
                let c = match curves {
                    Ok(c) => c,
                    Err(e) => {
                        eprintln!("{}: {e:#}", s.id);
                        (failures, in_a_row) = (failures + 1, in_a_row + 1);
                        if in_a_row == 10 {
                            bail!("ten files in a row failed");
                        }
                        continue;
                    }
                };
                in_a_row = 0;
                let mut f = process(&c, &shapes);
                (f.section, f.input_bytes, f.download_s, f.compute_s) = (s.id.clone(), s.bytes, download_s, begin.elapsed().as_secs_f64());
                store.put(&format!("{DIR}/{}.json", s.id), &serde_json::to_vec(&f)?)?;
                let per = start.elapsed().as_secs_f64() / ended as f64;
                println!(
                    "{}: {} stars, {} changed eclipses, {} vanished or appeared, {} steps ({ended} of {}, {} left)",
                    s.id, f.counts.stars, f.eclipses.len(), f.lost.len(), f.steps.len(), jobs.len(),
                    survey::words::duration(per * (jobs.len() - ended) as f64)
                );
            }
            Ok(())
        };
        let r = work();
        halt.store(true, Relaxed);
        drop(receive);
        r
    });
    result?;
    Ok(failures)
}
