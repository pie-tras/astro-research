//! Work through the sections that are not done yet.
//!
//! Some threads download, one section at a time is computed on all cores, and its results are
//! written before the next begins. A section counts as done only once its manifest file exists, which is written
//! last. So a run may be stopped at any moment, by any means, and loses only the sections in progress.

use crate::config::{Checks, Config};
use crate::manifest::{self, Counts, Entry, Section, State, Todo};
use crate::steps::{self, Curves};
use crate::store::Store;
use crate::tables;
use anyhow::{Context, Result, bail};
use photdata::gaia;
use photdata::store::Origin;
use std::collections::{HashMap, VecDeque};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};
use std::sync::mpsc::sync_channel;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// How fast to work. None of this changes the results.
pub struct Limits {
    /// Sections downloaded at the same time.
    pub downloads: usize,
    /// Stop after this many sections.
    pub sections: Option<usize>,
    /// Start no new section after this long.
    pub time: Option<Duration>,
    /// Bytes to leave free on the disk.
    pub min_free: u64,
    /// Most bytes of results in the store.
    pub max_output: Option<u64>,
    /// Look only at this many sections from the start of the plan.
    pub first: Option<usize>,
    /// Work on a share of the plan.
    pub share: Share,
    /// Replace the results of outdated sections.
    pub redo: bool,
    /// First wait after a download failed. Doubles up to ten minutes.
    pub retry_wait: Duration,
}

/// Every section whose place in the plan, divided by `of`, leaves `from` to `to` (counted from 0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Share {
    pub from: usize,
    pub to: usize,
    pub of: usize,
}

impl Share {
    pub const ALL: Share = Share { from: 0, to: 0, of: 1 };

    fn holds(self, place: usize) -> bool {
        (self.from..=self.to).contains(&(place % self.of))
    }
}

/// Written `2/3` for the second of three equal shares, or `1-7/10` for seven tenths.
impl std::str::FromStr for Share {
    type Err = String;
    fn from_str(s: &str) -> Result<Share, String> {
        let read = || {
            let (range, of) = s.trim().split_once('/')?;
            let (a, b) = range.split_once('-').unwrap_or((range, range));
            let (a, b, of): (usize, usize, usize) = (a.parse().ok()?, b.parse().ok()?, of.parse().ok()?);
            (1 <= a && a <= b && b <= of).then(|| Share { from: a - 1, to: b - 1, of })
        };
        read().ok_or("write a share as 2/3 for the second of three, or 1-7/10 for the first seven of ten".into())
    }
}

impl std::fmt::Display for Share {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "{}", self.from + 1)?;
        if self.to > self.from {
            write!(f, "-{}", self.to + 1)?;
        }
        write!(f, "/{}", self.of)
    }
}

/// What happens during a run, for whoever shows it.
pub enum News<'a> {
    /// Sections done already, still to do, and to do in this session.
    Start { done: usize, todo: usize, now: usize },
    Downloading(&'a str),
    /// The server cannot be reached; the next attempt follows after `wait`.
    Offline { section: &'a str, error: String, wait: Duration },
    /// A download has ended, well or not.
    Arrived(&'a str),
    Computing(&'a str),
    /// A section is done or has failed.
    Ended(&'a Entry),
    /// Seconds spent waiting for downloads, and in all.
    Stop { waited: f64, total: f64 },
}

pub trait Observer: Sync {
    fn tell(&self, news: News);
}

/// Where light curves come from.
pub trait Input: Sync {
    fn read(&self, s: &Section) -> Result<Curves>;
    /// Whether the server can be reached at all, which tells a broken file from a lost connection.
    fn online(&self) -> bool;
}

#[derive(Debug, PartialEq, Eq)]
pub enum End {
    /// Nothing is left to do in this part of the plan.
    Finished,
    /// Everything was tried, and this many sections failed.
    WithFailures(usize),
    /// Stopped by the checks in `run.toml`, with what looked wrong.
    Unusual(String),
    /// Stopped early, on request or at a limit.
    Stopped(String),
}

const ATTEMPTS: usize = 3;
/// This many failures in a row mean that something general is wrong.
const FAILURES_IN_A_ROW: usize = 10;

fn sleep(time: Duration, stop: &dyn Fn() -> bool) {
    let end = Instant::now() + time;
    while !stop() && Instant::now() < end {
        std::thread::sleep((end - Instant::now()).min(Duration::from_millis(200)));
    }
}

/// Download with retries. Waits for as long as the connection is down. None if asked to stop.
fn fetch(input: &dyn Input, s: &Section, first_wait: Duration, stop: &dyn Fn() -> bool, observer: &dyn Observer) -> Option<(Result<Curves>, f64)> {
    let (mut wait, mut attempt) = (first_wait, 1);
    while !stop() {
        let start = Instant::now();
        // A damaged file may make the Parquet reader panic; that must not end the run.
        let r = catch_unwind(AssertUnwindSafe(|| input.read(s))).unwrap_or_else(|p| Err(panic_error(&*p)));
        let e = match r {
            Ok(c) => return Some((Ok(c), start.elapsed().as_secs_f64())),
            Err(e) => e,
        };
        if input.online() {
            if attempt == ATTEMPTS {
                return Some((Err(e), start.elapsed().as_secs_f64()));
            }
            attempt += 1;
        } else {
            observer.tell(News::Offline { section: &s.id, error: format!("{e:#}"), wait });
        }
        sleep(wait, stop);
        wait = (wait * 2).min(Duration::from_secs(600));
    }
    None
}

fn panic_error(p: &(dyn std::any::Any + Send)) -> anyhow::Error {
    let text = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string()));
    anyhow::anyhow!("crashed: {}", text.unwrap_or_default())
}

/// None while the recent sections look normal.
fn unusual(recent: &VecDeque<Counts>, c: &Checks) -> Option<String> {
    if recent.len() < c.window {
        return None;
    }
    let mut t = Counts::default();
    recent.iter().for_each(|r| t += *r);
    let share = |a: u64, b: u64| if b == 0 { 1.0 } else { a as f64 / b as f64 };
    let (dips, periods) = (share(t.fake_dips_found, t.fake_dips), share(t.fake_periods_found, t.fake_periods));
    let rate = |n: u64| if t.points == 0 { 0.0 } else { 1e6 * n as f64 / t.points as f64 };
    let (events, passed) = (rate(t.events), rate(t.events_passed));
    let what = if dips < c.min_dips_found {
        format!("only {:.1}% of fake dips were found", 100.0 * dips)
    } else if periods < c.min_periods_found {
        format!("only {:.1}% of fake periods were found", 100.0 * periods)
    } else if events > c.max_events_per_million_points {
        format!("{events:.0} events per million points")
    } else if passed > c.max_passed_per_million_points {
        format!("{passed:.0} events per million points passed the filter")
    } else {
        return None;
    };
    Some(format!("in the last {} files, {what}", recent.len()))
}

fn save(
    store: &dyn Store, s: &Section, c: &Curves, cfg: &Config, recipe: &str, gpu: Option<&gaiaphot::ls_gpu::GpuLs>, counts: &mut Counts,
) -> Result<Result<Vec<(String, u64)>>> {
    let work = catch_unwind(AssertUnwindSafe(|| {
        let r = steps::process_with_gpu(c, cfg, gpu)?;
        *counts = r.counts;
        let origin = Origin {
            dataset: gaia::DR4.into(),
            section: s.id.clone(),
            software: format!("survey {}", env!("SURVEY_COMMIT")),
            more: vec![("inputs".into(), s.url.clone()), ("recipe".into(), recipe.into())],
        };
        tables::encode(c, &r, cfg, &origin)
    }));
    let files = match work.unwrap_or_else(|p| Err(panic_error(&*p))) {
        Ok(f) => f,
        Err(e) => return Ok(Err(e)),
    };
    for old in tables::paths(&s.id) {
        if !files.iter().any(|f| f.0 == old) {
            store.remove(&old)?;
        }
    }
    let mut sizes = Vec::new();
    for (name, data) in files {
        store.put(&name, &data)?;
        sizes.push((name, data.len() as u64));
    }
    Ok(Ok(sizes))
}

/// The sections of a share, by what is left to do.
#[derive(Default)]
pub struct Work<'a> {
    pub done: Vec<&'a Section>,
    pub new: Vec<&'a Section>,
    pub failed: Vec<&'a Section>,
    pub outdated: Vec<&'a Section>,
}

pub fn work<'a>(
    store: &dyn Store, recipe: &str, plan: &'a [Section], entries: &HashMap<String, Entry>, first: Option<usize>, share: Share,
) -> Result<Work<'a>> {
    let mut w = Work::default();
    let sections = plan.iter().take(first.unwrap_or(usize::MAX)).enumerate();
    for (_, s) in sections.filter(|x| share.holds(x.0)) {
        match manifest::todo(store, s, entries.get(&s.id), recipe)? {
            Todo::Done => w.done.push(s),
            Todo::New => w.new.push(s),
            Todo::Failed => w.failed.push(s),
            Todo::Outdated => w.outdated.push(s),
        }
    }
    Ok(w)
}

/// `asked` turns true when the user wants to stop; the section being computed is still finished.
pub fn run(store: &dyn Store, cfg: &Config, plan: &[Section], limits: &Limits, input: &dyn Input, asked: &AtomicBool, observer: &dyn Observer) -> Result<End> {
    run_with_gpu(store, cfg, plan, limits, input, asked, observer, None)
}

/// Like [`run`], using `gpu` to accelerate per-star Lomb-Scargle period searches when provided.
#[allow(clippy::too_many_arguments)]
pub fn run_with_gpu(
    store: &dyn Store, cfg: &Config, plan: &[Section], limits: &Limits, input: &dyn Input, asked: &AtomicBool,
    observer: &dyn Observer, gpu: Option<&gaiaphot::ls_gpu::GpuLs>,
) -> Result<End> {
    let recipe = cfg.recipe();
    let entries = manifest::read(store)?;
    let mut output: u64 = entries.values().map(Entry::output_bytes).sum();
    let Work { done, new, failed, outdated } = work(store, &recipe, plan, &entries, limits.first, limits.share)?;
    if !outdated.is_empty() && !limits.redo {
        bail!(
            "{} finished sections were made with other settings, another version of the program or an older input file. \
             Undo the change to keep them, start a new run directory, or add --redo to replace them",
            outdated.len()
        );
    }
    // Failed ones last, so that a broken file does not hold up the rest.
    let mut jobs: Vec<&Section> = outdated.into_iter().chain(new).chain(failed).collect();
    let total = jobs.len();
    jobs.truncate(limits.sections.unwrap_or(usize::MAX));
    observer.tell(News::Start { done: done.len(), todo: total, now: jobs.len() });

    let halt = AtomicBool::new(false);
    let start = Instant::now();
    let stop = || halt.load(Relaxed) || asked.load(Relaxed) || limits.time.is_some_and(|t| start.elapsed() >= t);
    let next = Mutex::new(jobs.iter());
    // Holding at most one finished download per thread bounds the memory.
    let (send, receive) = sync_channel(0);
    let waiting = AtomicU64::new(0);

    std::thread::scope(|scope| {
        for _ in 0..limits.downloads.max(1) {
            let (send, next, stop) = (send.clone(), &next, &stop);
            scope.spawn(move || {
                while !stop() {
                    let Some(&s) = next.lock().unwrap().next() else { return };
                    observer.tell(News::Downloading(&s.id));
                    let Some((r, seconds)) = fetch(input, s, limits.retry_wait, stop, observer) else { return };
                    observer.tell(News::Arrived(&s.id));
                    if send.send((s, r, seconds)).is_err() {
                        return;
                    }
                }
            });
        }
        drop(send);
        let mut work = || -> Result<End> {
            let mut recent: VecDeque<Counts> = VecDeque::new();
            let (mut finished, mut failures, mut in_a_row) = (0usize, 0usize, 0usize);
            let mut idle = Instant::now();
            // The loop ends when every download thread has.
            for (s, curves, download_s) in &receive {
                waiting.fetch_add(idle.elapsed().as_millis() as u64, Relaxed);
                if stop() {
                    break;
                }
                if let Some(free) = store.free()?.filter(|&f| f < limits.min_free) {
                    return Ok(End::Stopped(format!("since only {:.1} GB of disk space are left", free as f64 / 1e9)));
                }
                if limits.max_output.is_some_and(|m| output >= m) {
                    return Ok(End::Stopped(format!("since the results have reached {:.1} GB", output as f64 / 1e9)));
                }
                observer.tell(News::Computing(&s.id));
                let begin = Instant::now();
                let mut counts = Counts::default();
                let result = match &curves {
                    Ok(c) => save(store, s, c, cfg, &recipe, gpu, &mut counts).context("saving results")?,
                    Err(e) => Err(anyhow::anyhow!("{e:#}")),
                };
                let ok = result.is_ok();
                let error = result.as_ref().err().map(|e| format!("{e:#}"));
                let entry = Entry {
                    section: s.id.clone(),
                    state: if ok { State::Done } else { State::Failed },
                    input: s.url.clone(),
                    input_bytes: s.bytes,
                    recipe: recipe.clone(),
                    code: env!("SURVEY_COMMIT").into(),
                    finished: SystemTime::now().duration_since(UNIX_EPOCH)?.as_secs(),
                    download_s,
                    compute_s: begin.elapsed().as_secs_f64(),
                    outputs: result.unwrap_or_default(),
                    counts: if ok { counts } else { Counts::default() },
                    error,
                };
                entry.write(store)?;
                observer.tell(News::Ended(&entry));
                output += entry.output_bytes();
                output -= entries.get(&s.id).map_or(0, Entry::output_bytes);
                if let Some(e) = &entry.error {
                    failures += 1;
                    in_a_row += 1;
                    if in_a_row == FAILURES_IN_A_ROW {
                        return Ok(End::Stopped(format!("since {in_a_row} files in a row failed, the last with: {e}")));
                    }
                } else {
                    in_a_row = 0;
                    finished += 1;
                    recent.push_back(entry.counts);
                    if recent.len() > cfg.checks.window {
                        recent.pop_front();
                    }
                    if let Some(why) = unusual(&recent, &cfg.checks) {
                        return Ok(End::Unusual(why));
                    }
                }
                idle = Instant::now();
            }
            Ok(if finished + failures < jobs.len() {
                End::Stopped(if asked.load(Relaxed) { "as asked".into() } else { "since the time is up".into() })
            } else if jobs.len() < total {
                End::Stopped("since the number of files asked for is reached".into())
            } else if failures > 0 {
                End::WithFailures(failures)
            } else {
                End::Finished
            })
        };
        let end = catch_unwind(AssertUnwindSafe(&mut work)).unwrap_or_else(|p| Err(panic_error(&*p)));
        // Let the download threads go, whether they wait, sleep or have something to hand over.
        halt.store(true, Relaxed);
        drop(work);
        drop(receive);
        observer.tell(News::Stop { waited: waiting.load(Relaxed) as f64 / 1e3, total: start.elapsed().as_secs_f64() });
        end
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn checks_need_a_full_window() {
        let c = Config::parse(crate::config::DEFAULT).unwrap().checks;
        let good = Counts { points: 1_000_000, events: 3000, fake_dips: 100, fake_dips_found: 99, fake_periods: 100, fake_periods_found: 97, ..Default::default() };
        let blind = Counts { fake_dips_found: 10, ..good };
        let noisy = Counts { events: 30_000, ..good };
        let loose = Counts { events_passed: 2000, ..good };
        assert!(unusual(&VecDeque::from(vec![loose; c.window]), &c).unwrap().contains("passed the filter"));
        let window = |x: Counts, n| VecDeque::from(vec![x; n]);
        assert!(unusual(&window(good, c.window), &c).is_none());
        assert!(unusual(&window(blind, c.window - 1), &c).is_none());
        assert!(unusual(&window(blind, c.window), &c).unwrap().contains("fake dips"));
        assert!(unusual(&window(noisy, c.window), &c).unwrap().contains("events per million"));
    }
}
