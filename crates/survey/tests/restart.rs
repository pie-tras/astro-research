//! Runs over made-up light curves: stopping, continuing, failures and lost connections.

use anyhow::{Result, bail};
use arrow::array::{ArrayRef, Float64Array, Int64Array, RecordBatch};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
use std::time::Duration;
use survey::combine::Combined;
use survey::config::{Config, DEFAULT};
use survey::manifest::{self, Section, State};
use survey::progress::Plain;
use survey::run::{self, End, Input, Limits, Share};
use survey::steps::Curves;
use survey::store::{Local, Store};

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Dir {
        let d = std::env::temp_dir().join(format!("survey-test-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        Dir(d)
    }
    fn store(&self) -> Local {
        Local { root: self.0.clone() }
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        std::fs::remove_dir_all(&self.0).ok();
    }
}

fn plan(n: usize) -> Vec<Section> {
    (0..n).map(|i| Section { id: format!("{i:03}"), url: format!("test/{i}"), bytes: 1000 }).collect()
}

fn config() -> Config {
    let mut c = Config::parse(DEFAULT).unwrap();
    c.period.fmax = 0.5;
    c.checks.fake_one_in = 2;
    c.checks.max_events_per_million_points = 1e6;
    c
}

fn limits() -> Limits {
    Limits { downloads: 3, sections: None, time: None, min_free: 0, max_output: None, first: None, share: Share::ALL, redo: false, retry_wait: Duration::from_millis(1) }
}

/// Stars with noise and one real dip each, fixed by the section.
#[derive(Default)]
struct Made {
    /// Sections that fail this many times before they work.
    broken: Mutex<HashMap<String, usize>>,
    panics: Option<&'static str>,
    /// The connection is down for this many more downloads.
    offline: AtomicUsize,
    calls: AtomicUsize,
    /// Ask to stop at this call.
    stop_at: Option<(usize, &'static AtomicBool)>,
}

impl Input for Made {
    fn read(&self, s: &Section) -> Result<Curves> {
        let call = self.calls.fetch_add(1, Relaxed) + 1;
        if let Some((n, stop)) = self.stop_at && call == n {
            stop.store(true, Relaxed);
        }
        if self.offline.try_update(Relaxed, Relaxed, |n| n.checked_sub(1)).is_ok() {
            bail!("connection lost");
        }
        if self.panics == Some(s.id.as_str()) {
            panic!("bad page");
        }
        if let Some(n) = self.broken.lock().unwrap().get_mut(&s.id) && *n > 0 {
            *n -= 1;
            bail!("damaged file");
        }
        let (mut ids, mut time, mut flux): (Vec<i64>, Vec<f64>, Vec<f64>) = Default::default();
        let first: i64 = s.id.parse::<i64>()? * 1000 + 1;
        for id in first..first + 20 {
            let mut x = id as u64;
            let mut random = || {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (x >> 40) as f64 / (1u64 << 24) as f64
            };
            let t: Vec<f64> = (0..60).map(|k| 1700.0 + 25.0 * k as f64 + 10.0 * random()).collect();
            let mut f: Vec<f64> = t.iter().map(|_| 1000.0 + 3.0 * (random() + random() - 1.0)).collect();
            f[30] -= 15.0;
            ids.extend([id; 60]);
            time.extend(t);
            flux.extend(f);
        }
        let error = vec![1.0; ids.len()];
        Curves::new(vec![RecordBatch::try_from_iter([
            ("source_id", Arc::new(Int64Array::from(ids)) as ArrayRef),
            ("g_obs_time", Arc::new(Float64Array::from(time))),
            ("g_flux", Arc::new(Float64Array::from(flux))),
            ("g_flux_error", Arc::new(Float64Array::from(error))),
        ])?])
    }
    fn online(&self) -> bool {
        self.offline.load(Relaxed) == 0
    }
}

static GO: AtomicBool = AtomicBool::new(false);

fn go(d: &Dir, plan: &[Section], limits: &Limits, input: &Made) -> End {
    run::run(&d.store(), &config(), plan, limits, input, &GO, &Plain::default()).unwrap()
}

/// Every result file and its content.
fn results(d: &Dir) -> BTreeMap<PathBuf, Vec<u8>> {
    fn walk(dir: &Path, root: &Path, out: &mut BTreeMap<PathBuf, Vec<u8>>) {
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                walk(&p, root, out);
            } else {
                out.insert(p.strip_prefix(root).unwrap().into(), std::fs::read(&p).unwrap());
            }
        }
    }
    let mut out = BTreeMap::new();
    walk(&d.0.join("store"), &d.0, &mut out);
    out
}

#[test]
fn stopped_and_continued_equals_uninterrupted() {
    static STOP: AtomicBool = AtomicBool::new(false);
    let (a, b, plan) = (Dir::new("whole"), Dir::new("pieces"), plan(12));
    assert_eq!(go(&a, &plan, &limits(), &Made::default()), End::Finished);

    let input = Made { stop_at: Some((7, &STOP)), ..Default::default() };
    let end = run::run(&b.store(), &config(), &plan, &limits(), &input, &STOP, &Plain::default()).unwrap();
    assert_eq!(end, End::Stopped("as asked".into()));
    let before = manifest::read(&b.store()).unwrap().len();
    assert!(before < 12, "{before}");
    let input = Made::default();
    assert!(matches!(go(&b, &plan, &Limits { sections: Some(2), ..limits() }, &input), End::Stopped(_)));
    assert_eq!(go(&b, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 12 - before, "finished sections must not be read again");
    let r = results(&a);
    assert_eq!(r.len(), 60);
    assert!(r == results(&b));
    // Nothing is left to do.
    let input = Made::default();
    assert_eq!(go(&b, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 0);
    let c = manifest::read(&b.store()).unwrap()["003"].counts;
    assert_eq!((c.stars, c.points, c.events), (20, 1200, 20));
    assert!(c.fake_dips > 0 && c.fake_dips_found == c.fake_dips, "{c:?}");
}

#[test]
fn failures_are_recorded_and_retried() {
    let (d, plan) = (Dir::new("failures"), plan(6));
    let input = Made { broken: Mutex::new([("001".to_string(), 1), ("002".to_string(), 3)].into()), panics: Some("004"), ..Default::default() };
    assert_eq!(go(&d, &plan, &limits(), &input), End::WithFailures(2));
    let m = manifest::read(&d.store()).unwrap();
    assert_eq!(m["001"].state, State::Done, "a second attempt works");
    assert_eq!((m["002"].state, m["002"].error.as_deref()), (State::Failed, Some("damaged file")));
    assert!(m["004"].error.as_ref().unwrap().contains("bad page"));
    let report = survey::status::report(&d.store(), &config(), Share::ALL);
    assert!(report.is_err(), "there is no plan yet");
    manifest::write_plan(&d.store(), &plan).unwrap();
    assert!(survey::status::report(&d.store(), &config(), Share::ALL).unwrap().contains("4 of 6 files done"));
    assert_eq!(go(&d, &plan, &limits(), &Made::default()), End::Finished);
}

#[test]
fn a_lost_connection_fails_nothing() {
    let (d, plan) = (Dir::new("offline"), plan(4));
    let input = Made { offline: AtomicUsize::new(9), ..Default::default() };
    assert_eq!(go(&d, &plan, &limits(), &input), End::Finished);
}

#[test]
fn many_failures_stop_the_run() {
    let (d, plan) = (Dir::new("hopeless"), plan(30));
    let input = Made { broken: Mutex::new(plan.iter().map(|s| (s.id.clone(), 99)).collect()), ..Default::default() };
    assert!(matches!(go(&d, &plan, &limits(), &input), End::Stopped(w) if w.contains("10 files in a row")));
}

#[test]
fn damaged_results_and_changed_settings() {
    let (d, mut plan) = (Dir::new("changes"), plan(5));
    assert_eq!(go(&d, &plan, &limits(), &Made::default()), End::Finished);
    let whole = results(&d);
    std::fs::write(d.0.join("store/events/gaia_dr4/001.parquet"), b"cut").unwrap();
    std::fs::remove_file(d.0.join("store/stars/gaia_dr4/002.parquet")).unwrap();
    let input = Made::default();
    assert_eq!(go(&d, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 2);
    assert!(whole == results(&d));

    // A new input file makes one section outdated, and nothing is replaced without being told to.
    plan[3].bytes += 1;
    let e = run::run(&d.store(), &config(), &plan, &limits(), &Made::default(), &GO, &Plain::default()).unwrap_err();
    assert!(e.to_string().starts_with("1 finished sections"), "{e}");
    let input = Made::default();
    assert_eq!(go(&d, &plan, &Limits { redo: true, ..limits() }, &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 1);

    // Tables that the new settings leave out do not stay behind.
    let mut c = config();
    c.save.stars = false;
    run::run(&d.store(), &c, &plan, &Limits { redo: true, ..limits() }, &Made::default(), &GO, &Plain::default()).unwrap();
    assert_eq!(results(&d).len(), 20);
}

#[test]
fn parts_cover_the_plan_once() {
    let (d, plan) = (Dir::new("parts"), plan(11));
    let input = Made::default();
    for i in 0..3 {
        assert_eq!(go(&d, &plan, &Limits { share: Share { from: i, to: i, of: 3 }, ..limits() }, &input), End::Finished);
    }
    assert_eq!(input.calls.load(Relaxed), 11);
    assert_eq!(manifest::read(&d.store()).unwrap().len(), 11);
}

#[test]
fn limits_stop_the_run() {
    let (d, plan) = (Dir::new("limits"), plan(8));
    assert!(matches!(go(&d, &plan, &Limits { max_output: Some(1), ..limits() }, &Made::default()), End::Stopped(w) if w.contains("results")));
    assert_eq!(manifest::read(&d.store()).unwrap().len(), 1);
    assert!(matches!(go(&d, &plan, &Limits { min_free: u64::MAX, ..limits() }, &Made::default()), End::Stopped(w) if w.contains("disk")));
    assert!(matches!(go(&d, &plan, &Limits { time: Some(Duration::ZERO), ..limits() }, &Made::default()), End::Stopped(w) if w.contains("time")));
}

#[test]
fn unfinished_files_are_invisible() {
    let d = Dir::new("store");
    let s = d.store();
    s.put("a/x", b"one").unwrap();
    std::fs::write(d.0.join("a/.y.part"), b"half").unwrap();
    assert_eq!(s.list("a").unwrap(), ["x"]);
    assert_eq!(s.get("a/y").unwrap(), None);
    s.remove("a/none").unwrap();
    assert!(s.list("none").unwrap().is_empty());
}

#[test]
fn shares_are_combined() {
    let (a, b, whole, plan) = (Dir::new("mine"), Dir::new("yours"), Dir::new("both"), plan(20));
    let share = |s: &str| Limits { share: s.parse().unwrap(), ..limits() };
    assert_eq!(go(&a, &plan, &share("1-7/10"), &Made::default()), End::Finished);
    assert_eq!(go(&b, &plan, &share("8-10/10"), &Made::default()), End::Finished);
    assert_eq!(go(&whole, &plan, &limits(), &Made::default()), End::Finished);
    assert_eq!((manifest::read(&a.store()).unwrap().len(), manifest::read(&b.store()).unwrap().len()), (14, 6));
    // A damaged file, and one that names a file outside of the folder.
    std::fs::write(b.0.join("store/events/gaia_dr4/007.parquet"), b"cut").unwrap();
    let mut e = manifest::read(&b.store()).unwrap()["008"].clone();
    e.outputs = vec![("../../stolen".into(), 5)];
    e.write(&b.store()).unwrap();
    let join = || survey::combine::combine(&a.store(), &plan, &config().recipe(), &b.store()).unwrap();
    assert_eq!(join(), Combined { added: 4, had: 0, unfit: 2 });
    assert_eq!(join(), Combined { added: 0, had: 4, unfit: 2 });
    let input = Made::default();
    assert_eq!(go(&a, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 2);
    assert!(results(&a) == results(&whole));
    // Results from other settings do not mix in.
    let c = survey::combine::combine(&Dir::new("empty").store(), &plan, "other", &whole.store()).unwrap();
    assert_eq!(c, Combined { unfit: 20, ..Default::default() });
}

#[test]
fn the_test_is_the_start_of_the_full_run() {
    let (d, plan) = (Dir::new("first"), plan(9));
    let input = Made::default();
    assert_eq!(go(&d, &plan, &Limits { first: Some(4), ..limits() }, &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 4);
    assert_eq!(go(&d, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 9);
}

#[test]
fn shares_as_text() {
    for s in ["2/3", "1-7/10", "1/1"] {
        assert_eq!(s.parse::<Share>().unwrap().to_string(), s);
    }
    for s in ["", "0/3", "4/3", "3-2/4", "1-9/4", "1", "a/b"] {
        assert!(s.parse::<Share>().is_err(), "{s}");
    }
}

#[test]
fn an_export_holds_what_passed_and_what_was_asked_for() {
    use photdata::schema::Table;
    let (d, x, plan) = (Dir::new("exported"), Dir::new("part"), plan(12));
    go(&d, &plan, &Limits { sections: Some(9), ..limits() }, &Made::default());
    let (before, entries) = (results(&d), manifest::read(&d.store()).unwrap());
    let done: Vec<_> = plan.iter().filter_map(|s| Some((s, entries.get(&s.id)?))).collect();
    assert_eq!(done.len(), 9);

    let ids = |root: &Path, table, status: Option<&str>| -> Vec<i64> {
        let mut out = Vec::new();
        for b in photdata::store::Store::new(root.join("store")).read(table, None, &["source_id"], None).unwrap() {
            out.extend(photdata::column::ids(&b, "source_id").unwrap());
        }
        if let Some(status) = status {
            out.clear();
            for b in photdata::store::Store::new(root.join("store")).read(table, None, &["source_id", "vet_status"], None).unwrap() {
                let s = photdata::column::texts(&b, "vet_status").unwrap();
                out.extend(photdata::column::ids(&b, "source_id").unwrap().into_iter().zip(s).filter(|x| x.1.as_deref() == Some(status)).map(|x| x.0));
            }
        }
        out.sort_unstable();
        out
    };
    let passed = ids(&d.0, Table::Events, Some("pass"));
    let all = ids(&d.0, Table::Events, None);
    let mut curves = ids(&d.0, Table::Measurements, None);
    curves.dedup();
    // One star whose events did not pass, if there is one, and one that does not exist.
    let extra = all.iter().find(|i| !passed.contains(i)).or(all.first()).copied().unwrap();
    let opt = survey::export::Options { stars: vec![extra, 5_000_000], curves: 3, notes: vec![("a.csv".into(), b"source_id\n".to_vec())] };
    let file = x.0.join("part.tar");
    let got = survey::export::export(&d.store(), &done, &opt, "about", "part", &file, &|_| ()).unwrap();

    tar::Archive::new(std::fs::File::open(&file).unwrap()).unpack(&x.0).unwrap();
    let part = x.0.join("part");
    let mut want: Vec<i64> = all.iter().copied().filter(|i| passed.contains(i) || *i == extra).collect();
    want.sort_unstable();
    assert_eq!(ids(&part, Table::Events, None), want);
    let mut sent = ids(&part, Table::Measurements, None);
    sent.dedup();
    let others = passed.iter().filter(|i| **i != extra).collect::<std::collections::BTreeSet<_>>().len();
    assert_eq!(sent.len(), others.min(3) + usize::from(curves.contains(&extra)));
    assert_eq!((got.events, got.curves, got.missing), (want.len(), sent.len(), 1 + usize::from(!curves.contains(&extra))));
    assert_eq!(std::fs::read(part.join("lists/a.csv")).unwrap(), b"source_id\n");
    assert_eq!(std::fs::read_to_string(part.join("files.tsv")).unwrap().lines().count(), 10);
    // The run itself stays as it was, and goes on from there.
    assert!(before == results(&d) && std::fs::read_dir(&x.0).unwrap().count() == 2);
    let input = Made::default();
    assert_eq!(go(&d, &plan, &limits(), &input), End::Finished);
    assert_eq!(input.calls.load(Relaxed), 3);
}
