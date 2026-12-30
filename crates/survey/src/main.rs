use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Parser, Subcommand};
use gaiaphot::ls_gpu::{GpuLs, GpuMode};
use gaiaphot::{catalog, remote};
use std::io::{IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::time::Duration;
use survey::config::{self, Config};
use survey::export;
use survey::machine::{self, Machine};
use survey::manifest::{self, Section};
use survey::progress::{Live, Plain};
use survey::run::{self, End, Input, Limits, Share};
use survey::status;
use survey::steps::{self, Curves};
use survey::store::{Local, Store};
use survey::words::{amount, count, duration, plural};

#[derive(Parser)]
#[command(version, about = "Search all Gaia DR4 light curves for periods and one-time events.\n\nStart with `survey test`. Every command can be stopped at any time and given again to continue.")]
struct Cli {
    #[command(subcommand)]
    command: Option<Command>,
}

#[derive(Subcommand)]
enum Command {
    /// Search an even 1% of the sky, to try out this computer and the settings
    Test(Go),
    /// Search everything. Continues from the test
    Full {
        #[command(flatten)]
        go: Go,
        /// Compute only a share, such as 2/3 for the second of three people, or 1-7/10. Remembered in the folder
        #[arg(long)]
        share: Option<Share>,
    },
    /// Show progress, findings and problems, ready to paste to others
    Status {
        /// Run folder; found by itself if there is only one
        dir: Option<PathBuf>,
    },
    /// Add the results that others computed, from copies of their run folders
    Combine {
        #[arg(required = true)]
        from: Vec<PathBuf>,
        /// Run folder to add them to
        #[arg(long)]
        dir: Option<PathBuf>,
    },
    /// Pack the parts worth sharing into one file, also from an unfinished run
    Export {
        /// Lists of stars to include with their light curves and all their events: csv files with a column source_id
        stars: Vec<PathBuf>,
        /// Run folder; found by itself if there is only one
        #[arg(long)]
        dir: Option<PathBuf>,
        /// Also include the light curves of this many stars with a passing event, picked evenly. About 5 kB each
        #[arg(long, default_value_t = 2000)]
        curves: usize,
        /// File to write. By default beside the run folder, such as data/gaia-20pct.tar
        #[arg(long, short)]
        out: Option<PathBuf>,
    },
    /// For scripts: create a run folder without starting
    Init {
        dir: PathBuf,
        /// Only the sky regions whose names start with this, such as 0 or 713021
        #[arg(long, default_value = "")]
        region: String,
    },
    /// For scripts: start or continue without questions, with every setting given by hand
    Run(Run),
    /// Fetch ESA's file list again. Files that were replaced are searched again
    Refresh { dir: PathBuf },
}

#[derive(Args)]
struct Go {
    /// Run folder. By default the one that exists, or else data/gaia
    #[arg(long)]
    dir: Option<PathBuf>,
    /// Processor threads to use. By default a few are left free
    #[arg(long)]
    threads: Option<usize>,
    /// Files downloaded at the same time. Chosen from the memory by default
    #[arg(long)]
    downloads: Option<usize>,
    /// Highest average download speed, megabytes per second
    #[arg(long)]
    max_mb_per_s: Option<f64>,
    /// Stop after this many hours
    #[arg(long)]
    hours: Option<f64>,
    /// Use GPU for period search: auto (default), on, or off
    #[arg(long)]
    gpu: Option<GpuMode>,
    /// Do not ask before starting
    #[arg(long, short)]
    yes: bool,
    /// Print one line per file instead of the live screen
    #[arg(long)]
    plain: bool,
}

#[derive(Args)]
struct Run {
    dir: PathBuf,
    /// Threads to compute with; all by default
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// Sections downloaded at the same time
    #[arg(long, default_value_t = 2)]
    downloads: usize,
    /// Highest average download speed, megabytes per second
    #[arg(long)]
    max_mb_per_s: Option<f64>,
    /// Stop after this many sections
    #[arg(long)]
    sections: Option<usize>,
    /// Start no new section after this many hours
    #[arg(long)]
    hours: Option<f64>,
    /// Stop when less disk space than this is free, in GB
    #[arg(long, default_value_t = MIN_FREE_GB)]
    min_free_gb: f64,
    /// Stop when the results take this much, in GB
    #[arg(long)]
    max_output_gb: Option<f64>,
    /// Work on one share of the sections, such as 1/4 to 4/4 on four machines
    #[arg(long, visible_alias = "part", default_value = "1/1")]
    share: Share,
    /// Use GPU for period search: auto (default), on, or off
    #[arg(long)]
    gpu: Option<GpuMode>,
    /// Replace the results made with other settings or another version of the program
    #[arg(long)]
    redo: bool,
}

const MIN_FREE_GB: f64 = 20.0;
const CONFIG: &str = "run.toml";
const SHARE: &str = "share.txt";
static STOP: AtomicBool = AtomicBool::new(false);
/// The live screen says itself that the run is stopping.
static QUIET: AtomicBool = AtomicBool::new(false);

struct Gaia;

impl Input for Gaia {
    fn read(&self, s: &Section) -> Result<Curves> {
        steps::read(s)
    }

    fn online(&self) -> bool {
        remote::get_range(&list_url(), "0-0").is_ok()
    }
}

fn list_url() -> String {
    format!("{}/_data_file_sizes.txt", catalog::DR4_EPOCHS)
}

fn fetch_plan(region: &str) -> Result<Vec<Section>> {
    let list = remote::get(&list_url()).context("cannot reach ESA's Gaia server. Check the internet connection, or try again later")?;
    let mut plan = manifest::sections(&String::from_utf8(list)?, catalog::DR4_EPOCHS)?;
    plan.retain(|s| s.id.starts_with(region));
    ensure!(!plan.is_empty(), "no file belongs to a region starting with {region}");
    Ok(plan)
}

fn open(dir: &Path) -> Result<(Local, Config)> {
    let store = Local { root: dir.to_path_buf() };
    let text = store.get(CONFIG)?.with_context(|| format!("{} is not a run folder: it has no {CONFIG}", dir.display()))?;
    let cfg = Config::parse(&String::from_utf8(text)?).with_context(|| dir.join(CONFIG).display().to_string())?;
    Ok((store, cfg))
}

fn init(dir: &Path, region: &str) -> Result<Vec<Section>> {
    let store = Local { root: dir.to_path_buf() };
    ensure!(store.get(CONFIG)?.is_none() && store.get(manifest::PLAN)?.is_none(), "{} already holds a run", dir.display());
    let plan = fetch_plan(region)?;
    manifest::write_plan(&store, &plan)?;
    store.put("region.txt", region.as_bytes())?;
    // Last, since this is what makes it a run folder.
    store.put(CONFIG, config::DEFAULT.as_bytes())?;
    Ok(plan)
}

/// How the user calls this program: through the script in the repository, or directly.
fn me() -> &'static str {
    if std::env::var_os("SURVEY_HOME").is_some() { "./survey" } else { "survey" }
}

/// The folder given, or the only one in `data`, or `data/gaia`, which may not exist yet.
fn folder(given: Option<&Path>) -> Result<PathBuf> {
    if let Some(d) = given {
        return Ok(d.into());
    }
    // Set by the script that starts this program, so that it works from any directory.
    let data = std::env::var_os("SURVEY_HOME").map(PathBuf::from).unwrap_or_default().join("data");
    let usual = data.join("gaia");
    if usual.join(CONFIG).exists() {
        return Ok(usual);
    }
    let mut runs: Vec<PathBuf> = std::fs::read_dir(&data).into_iter().flatten().flatten().map(|e| e.path()).collect();
    runs.retain(|d| d.join(CONFIG).exists() && d.join(manifest::PLAN).exists());
    runs.sort();
    match runs.len() {
        0 => Ok(usual),
        1 => Ok(runs.remove(0)),
        _ => bail!("there are several run folders; choose one with --dir: {}", runs.iter().map(|d| d.display().to_string()).collect::<Vec<_>>().join(", ")),
    }
}

fn share_of(store: &dyn Store) -> Result<Share> {
    let Some(text) = store.get(SHARE)? else { return Ok(Share::ALL) };
    String::from_utf8(text)?.parse().map_err(|e| anyhow::anyhow!("{SHARE}: {e}"))
}

/// True if the user agrees, or if there is nobody to ask.
fn ask(question: &str, yes: bool, usual: bool) -> Result<bool> {
    if yes || !std::io::stdin().is_terminal() || !std::io::stderr().is_terminal() {
        return Ok(true);
    }
    eprint!("{question} [{}] ", if usual { "Y/n" } else { "y/N" });
    std::io::stderr().flush()?;
    let mut answer = String::new();
    if std::io::stdin().read_line(&mut answer)? == 0 {
        return Ok(false);
    }
    Ok(match answer.trim().to_lowercase().as_str() {
        "" => usual,
        a => a == "y" || a == "yes",
    })
}

/// Two programs on the same share would do everything twice. Holds as long as the file lives.
fn lock(dir: &Path, share: Share) -> Result<std::fs::File> {
    let name = format!(".lock-{}-of-{}", share.to_string().split('/').next().unwrap_or_default(), share.of);
    let lock = std::fs::File::create(dir.join(name))?;
    ensure!(lock.try_lock().is_ok(), "{} is already running, perhaps in another terminal. `{} status` shows how far it is", dir.display(), me());
    Ok(lock)
}

fn catch_ctrl_c() -> Result<()> {
    ctrlc::set_handler(|| {
        if STOP.swap(true, Relaxed) {
            std::process::exit(130);
        }
        if !QUIET.load(Relaxed) {
            eprintln!("stopping after the file being computed; press Ctrl-C again to stop now, which is safe too");
        }
    })?;
    Ok(())
}

fn positive(x: Option<f64>) -> bool {
    x.is_none_or(|x| x > 0.0 && x.is_finite())
}

/// Lets readers of the tables convert the fluxes back.
fn put_bands(store: &dyn Store) -> Result<()> {
    let (name, bands) = survey::tables::bands()?;
    store.put(&name, &bands)
}

fn code(end: &End) -> ExitCode {
    match end {
        End::Finished => ExitCode::SUCCESS,
        End::Stopped(_) => ExitCode::from(3),
        End::Unusual(_) => ExitCode::from(5),
        End::WithFailures(_) => ExitCode::from(4),
    }
}

fn init_gpu(mode: Option<GpuMode>) -> Result<Option<GpuLs>> {
    match mode {
        Some(m) => GpuLs::new(m),
        None => GpuLs::from_env(),
    }
}

/// `test` and `full`: look at the computer, show the plan, ask, run and report.
fn go(a: &Go, share: Option<Share>, test: bool) -> Result<ExitCode> {
    ensure!(positive(a.max_mb_per_s) && positive(a.hours), "limits must be positive numbers");
    ensure!(a.threads != Some(0) && a.downloads != Some(0), "--threads and --downloads must be at least 1");
    let m = Machine::look();
    let threads = a.threads.unwrap_or_else(|| m.use_threads());
    let downloads = a.downloads.unwrap_or_else(|| m.use_downloads());
    // Before anything else uses the pool.
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
    let gpu = init_gpu(a.gpu)?;
    let dir = folder(a.dir.as_deref())?;
    if !dir.join(CONFIG).exists() {
        eprintln!("Creating the run folder {} ...", dir.display());
        init(&dir, "")?;
    }
    let (store, cfg) = open(&dir)?;
    let plan = manifest::read_plan(&store)?;
    if let Some(s) = share {
        store.put(SHARE, s.to_string().as_bytes())?;
    }
    let share = if test { Share::ALL } else { share_of(&store)? };
    let _lock = lock(&dir, share)?;
    let entries = manifest::read(&store)?;
    let recipe = cfg.recipe();
    let first = test.then(|| status::test_size(&plan));
    let work = run::work(&store, &recipe, &plan, &entries, first, share)?;
    let name = if test { "Gaia 1% test" } else { "Gaia full run" };
    let left: Vec<&Section> = [&work.outdated[..], &work.new, &work.failed].concat();
    let next = format!("Next: `{} full` searches the rest of the sky and keeps what this test has done.", me());
    if left.is_empty() {
        eprintln!("The {name} is complete.\n");
        print!("{}", status::report(&store, &cfg, share_of(&store)?)?);
        if test {
            eprintln!("\n{next}");
        }
        return Ok(ExitCode::SUCCESS);
    }

    eprintln!("Checking this computer and its connection, for about 6 seconds ...\n");
    let speed = machine::download_speed(left[0])?;
    let allowed = a.max_mb_per_s.map_or(speed, |r| speed.min(r * 1e6));
    let done = status::entries_of(&work.done, &entries);
    let n = left.len() as f64;
    let bytes = left.iter().map(|s| s.bytes as f64).sum::<f64>() * machine::SHARE_READ;
    let (compute, download) = (machine::compute_time(&cfg, gpu.as_ref()), bytes / n / allowed);
    let per = compute.max(download);
    let (disk, free) = (n * status::output_per_section(&done), store.free()?);
    let line = |name: &str, value: String| eprintln!("  {name:<12}{value}");
    eprintln!("{name}");
    line("Folder", dir.display().to_string());
    line("Computer", format!("{}, {} threads, {} of memory", m.cpu, m.threads, m.memory_text()));
    if let Some(g) = &gpu {
        line("GPU", g.info().to_string());
    }
    line("Files", format!("{} to do, {} done", count(left.len() as u64), count(done.len() as u64)));
    if share != Share::ALL {
        line("Share", format!("{share} of all files"));
    }
    let pacer = if compute < download {
        "download"
    } else if gpu.is_some() {
        "GPU"
    } else {
        "processor"
    };
    line("Time", format!("about {}; the {pacer} sets the pace", duration(n * per)));
    line("Download", format!("{} at {:.0} MB/s", amount(bytes), allowed / 1e6));
    line("Disk", format!("{} of results{}", amount(disk), free.map_or(String::new(), |f| format!("; {} free", amount(f as f64)))));
    let gpu_note = if gpu.is_some() { ", GPU" } else { "" };
    line("Uses", format!("{threads} of {} threads{gpu_note}, {} at once", m.threads, plural(downloads as u64, "download")));
    eprintln!();
    let short = free.is_some_and(|f| (f as f64) < disk + MIN_FREE_GB * 1e9);
    if short {
        eprintln!("There is not enough free disk space for all of it. The run will stop by itself when {MIN_FREE_GB:.0} GB are left.");
    }
    if !work.outdated.is_empty() {
        eprintln!("{} made with other settings or another version of the program and will be replaced.", plural(work.outdated.len() as u64, "finished file"));
        // Without anybody to ask, finished work is not thrown away.
        let asked = std::io::stdin().is_terminal() && std::io::stderr().is_terminal();
        ensure!(a.yes || asked, "add --yes to agree to that, or use another folder with --dir");
    }
    let mut usual = !short;
    if !test {
        let t = run::work(&store, &recipe, &plan, &entries, Some(status::test_size(&plan)), Share::ALL)?;
        if share == Share::ALL && t.done.len() < status::test_size(&plan) * 9 / 10 {
            eprintln!("The 1% test is not finished. It is better to run `{} test` first, and look at its results.", me());
            usual = false;
        }
    }
    if !ask("Start?", a.yes, usual)? {
        eprintln!("Nothing was started.");
        return Ok(ExitCode::SUCCESS);
    }

    catch_ctrl_c()?;
    if let Some(r) = a.max_mb_per_s {
        remote::limit_rate(r * 1e6);
    }
    put_bands(&store)?;
    let limits = Limits {
        downloads,
        sections: None,
        time: a.hours.map(|h| Duration::from_secs_f64(h * 3600.0)),
        min_free: (MIN_FREE_GB * 1e9) as u64,
        max_output: None,
        first,
        share,
        redo: true,
        retry_wait: Duration::from_secs(5),
    };
    let end = if a.plain || !std::io::stderr().is_terminal() {
        run::run_with_gpu(&store, &cfg, &plan, &limits, &Gaia, &STOP, &Plain::default(), gpu.as_ref())?
    } else {
        QUIET.store(true, Relaxed);
        // Crashes on a single file are caught and shown as a problem; their raw text would break the screen.
        let hook = std::panic::take_hook();
        std::panic::set_hook(Box::new(|_| {}));
        let live = Live::new(name.into(), done.len() + left.len(), &done, per, &STOP);
        let finished = AtomicBool::new(false);
        let end = std::thread::scope(|s| {
            s.spawn(|| live.keep_drawing(&finished));
            let end = run::run_with_gpu(&store, &cfg, &plan, &limits, &Gaia, &STOP, &live, gpu.as_ref());
            finished.store(true, Relaxed);
            end
        });
        std::panic::set_hook(hook);
        end?
    };
    eprintln!();
    match &end {
        End::Finished => eprintln!("The {name} is complete.\n"),
        End::Unusual(why) => eprintln!("Stopped, because something looks wrong: {why}.\nThe results so far are kept. Have a look before continuing; the limits are under [checks] in {}.\n", dir.join(CONFIG).display()),
        End::Stopped(why) => eprintln!("Stopped, {why}. Give the same command to continue.\n"),
        End::WithFailures(n) => eprintln!("{} failed. Give the same command to try again.\n", plural(*n as u64, "file")),
    }
    print!("{}", status::report(&store, &cfg, share_of(&store)?)?);
    if test && end == End::Finished {
        eprintln!("\n{next}");
    }
    Ok(code(&end))
}

fn start(a: &Run) -> Result<ExitCode> {
    let (store, cfg) = open(&a.dir)?;
    ensure!(positive(a.max_mb_per_s) && positive(a.hours) && positive(a.max_output_gb) && a.min_free_gb >= 0.0, "limits must be positive numbers");
    let _lock = lock(&a.dir, a.share)?;
    catch_ctrl_c()?;
    if let Some(r) = a.max_mb_per_s {
        remote::limit_rate(r * 1e6);
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let gpu = init_gpu(a.gpu)?;
    if let Some(g) = &gpu {
        eprintln!("using GPU: {}", g.info());
    }
    let limits = Limits {
        downloads: a.downloads,
        sections: a.sections,
        time: a.hours.map(|h| Duration::from_secs_f64(h * 3600.0)),
        min_free: (a.min_free_gb * 1e9) as u64,
        max_output: a.max_output_gb.map(|g| (g * 1e9) as u64),
        first: None,
        share: a.share,
        redo: a.redo,
        retry_wait: Duration::from_secs(5),
    };
    put_bands(&store)?;
    let end = run::run_with_gpu(&store, &cfg, &manifest::read_plan(&store)?, &limits, &Gaia, &STOP, &Plain::default(), gpu.as_ref())?;
    match &end {
        End::Finished => eprintln!("all files are done"),
        End::Unusual(why) => eprintln!("stopped, because something looks wrong: {why}. The limits are under [checks] in run.toml"),
        End::Stopped(why) => eprintln!("stopped, {why}. Run the same command to continue"),
        End::WithFailures(n) => eprintln!("{n} files failed; `survey status` lists them, and running again retries them"),
    }
    Ok(code(&end))
}

fn pack(lists: &[PathBuf], dir: &Path, curves: usize, out: Option<PathBuf>) -> Result<()> {
    let (store, cfg) = open(dir)?;
    let mut opt = export::Options { curves, ..Default::default() };
    for l in lists {
        opt.stars.extend(export::read_stars(l)?);
        opt.notes.push((l.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default(), std::fs::read(l)?));
    }
    let (plan, entries, recipe) = (manifest::read_plan(&store)?, manifest::read(&store)?, cfg.recipe());
    let mut done = Vec::new();
    for s in &plan {
        if let Some(e) = entries.get(&s.id) && manifest::todo(&store, s, Some(e), &recipe)? == manifest::Todo::Done {
            done.push((s, e));
        }
    }
    let percent = 100.0 * done.len() as f64 / plan.len() as f64;
    let percent = if percent < 10.0 { format!("{percent:.1}") } else { format!("{:.0}", percent.floor()) };
    let base = std::path::absolute(dir)?;
    let name = format!("{}-{percent}pct", base.file_name().map_or("gaia".into(), |n| n.to_string_lossy()));
    let out = out.unwrap_or_else(|| base.with_file_name(format!("{name}.tar")));
    let steps = 2 * done.len();
    let screen = std::io::stderr().is_terminal();
    let tell = |n: usize| {
        if screen && (n.is_multiple_of(50) || n == steps) {
            eprint!("\rReading {} ... {}%{}", plural(done.len() as u64, "finished file"), 100 * n / steps, if n == steps { "\n" } else { "" });
        }
    };
    // The file may end up in public, where the computer is nobody's business.
    let about: String = status::report(&store, &cfg, share_of(&store)?)?.lines().filter(|l| !l.starts_with("  Computer")).map(|l| format!("{l}\n")).collect();
    let x = export::export(&store, &done, &opt, &about, &name, &out, &tell)?;
    println!("{}, {}", out.display(), amount(x.bytes as f64));
    println!("  from {} ({percent}% of everything)", plural(x.files as u64, "finished file"));
    println!("  {}: all that passed the filter, and all of the listed stars", plural(x.events as u64, "event"));
    println!("  {}", plural(x.curves as u64, "light curve"));
    if x.missing > 0 {
        println!("  {} without a saved light curve", plural(x.missing as u64, "listed star"));
    }
    Ok(())
}

fn main() -> Result<ExitCode> {
    match Cli::parse().command {
        None => {
            let dir = folder(None)?;
            if dir.join(CONFIG).exists() {
                let (store, cfg) = open(&dir)?;
                print!("{}", status::report(&store, &cfg, share_of(&store)?)?);
                println!("\nTo continue: `{0} test` or `{0} full`. All commands: `{0} --help`", me());
            } else {
                println!("Searches all Gaia light curves for periods and one-time events.\n\nStart with:  {0} test\n\nIt checks this computer, says how long an even 1% of the sky will take, and asks before starting.\nAll commands: `{0} --help`", me());
            }
        }
        Some(Command::Test(a)) => return go(&a, None, true),
        Some(Command::Full { go: a, share }) => return go(&a, share, false),
        Some(Command::Run(a)) => return start(&a),
        Some(Command::Init { dir, region }) => {
            let plan = init(&dir, &region)?;
            println!("{}, {}. The settings are in {}", plural(plan.len() as u64, "file"), amount(plan.iter().map(|s| s.bytes as f64).sum()), dir.join(CONFIG).display());
        }
        Some(Command::Status { dir }) => {
            let (store, cfg) = open(&folder(dir.as_deref())?)?;
            print!("{}", status::report(&store, &cfg, share_of(&store)?)?);
        }
        Some(Command::Combine { from, dir }) => {
            let (store, cfg) = open(&folder(dir.as_deref())?)?;
            let plan = manifest::read_plan(&store)?;
            for f in from {
                ensure!(f.join("manifest").is_dir(), "{} is not a run folder with results", f.display());
                let c = survey::combine::combine(&store, &plan, &cfg.recipe(), &Local { root: f.clone() })?;
                println!("{}: {} added, {} here already, {} left out (other settings or version, failed or damaged)", f.display(), plural(c.added as u64, "file"), c.had, c.unfit);
            }
        }
        Some(Command::Export { stars, dir, curves, out }) => pack(&stars, &folder(dir.as_deref())?, curves, out)?,
        Some(Command::Refresh { dir }) => {
            let (store, _) = open(&dir)?;
            let region = String::from_utf8(store.get("region.txt")?.unwrap_or_default())?;
            let (old, new) = (manifest::read_plan(&store)?, fetch_plan(&region)?);
            manifest::write_plan(&store, &new)?;
            let known: std::collections::HashMap<_, _> = old.iter().map(|s| (&s.id, s.bytes)).collect();
            let changed = new.iter().filter(|s| known.get(&s.id) != Some(&s.bytes)).count();
            println!("{} files, {changed} of them new or changed", new.len());
        }
    }
    Ok(ExitCode::SUCCESS)
}
