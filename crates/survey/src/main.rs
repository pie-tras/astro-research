use anyhow::{Context, Result, ensure};
use clap::{Args, Parser, Subcommand};
use gaiaphot::{catalog, remote};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::time::Duration;
use survey::config::{self, Config};
use survey::manifest::{self, Section};
use survey::run::{self, End, Input, Limits};
use survey::steps::{self, Curves};
use survey::store::{Local, Store};

#[derive(Parser)]
#[command(version, about = "Take all Gaia DR4 light curves through every step, one file at a time. Can be stopped at any moment; run it again to continue")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Create a run directory: the settings in run.toml, and the list of sections
    Init {
        dir: PathBuf,
        /// Only the sky regions whose names start with this, such as 0 or 713021
        #[arg(long, default_value = "")]
        region: String,
    },
    /// Start or continue
    Run(Run),
    /// Show progress, findings and time left
    Status {
        dir: PathBuf,
        /// Sections downloaded at the same time, for the estimate of the time left
        #[arg(long, default_value_t = 2)]
        downloads: usize,
    },
    /// Fetch the file list again. Sections whose input was replaced become outdated
    Refresh { dir: PathBuf },
}

#[derive(Args)]
struct Run {
    dir: PathBuf,
    /// Cores to compute with; all by default
    #[arg(long, default_value_t = 0)]
    threads: usize,
    /// Sections downloaded at the same time
    #[arg(long, default_value_t = 2)]
    downloads: usize,
    /// Highest average download speed, megabytes per second
    #[arg(long)]
    max_mb_per_s: Option<f64>,
    /// Stop after this many sections. The first 335 are an even 1% of the sky
    #[arg(long)]
    sections: Option<usize>,
    /// Start no new section after this many hours
    #[arg(long)]
    hours: Option<f64>,
    /// Stop when less disk space than this is free, in GB
    #[arg(long, default_value_t = 20.0)]
    min_free_gb: f64,
    /// Stop when the results take this much, in GB
    #[arg(long)]
    max_output_gb: Option<f64>,
    /// Work on one share of the sections, such as 1/4 to 4/4 on four machines
    #[arg(long, default_value = "1/1", value_parser = part)]
    part: (usize, usize),
    /// Replace the results made with other settings or another version of the program
    #[arg(long)]
    redo: bool,
}

fn part(s: &str) -> Result<(usize, usize), String> {
    let numbers = s.split_once('/').and_then(|(a, b)| Some((a.parse().ok()?, b.parse().ok()?)));
    numbers.filter(|&(a, b): &(usize, usize)| a >= 1 && a <= b).map(|(a, b)| (a - 1, b)).ok_or("write it as 1/4".into())
}

const CONFIG: &str = "run.toml";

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
    let mut plan = manifest::sections(&String::from_utf8(remote::get(&list_url())?)?, catalog::DR4_EPOCHS)?;
    plan.retain(|s| s.id.starts_with(region));
    ensure!(!plan.is_empty(), "no file belongs to a region starting with {region}");
    Ok(plan)
}

fn open(dir: &Path) -> Result<(Local, Config)> {
    let store = Local { root: dir.to_path_buf() };
    let text = store.get(CONFIG)?.with_context(|| format!("no {CONFIG} in {}; start with `survey init`", dir.display()))?;
    let cfg = Config::parse(&String::from_utf8(text)?).with_context(|| dir.join(CONFIG).display().to_string())?;
    Ok((store, cfg))
}

fn init(dir: &Path, region: &str) -> Result<()> {
    let store = Local { root: dir.to_path_buf() };
    ensure!(store.get(CONFIG)?.is_none() && store.get(manifest::PLAN)?.is_none(), "{} already holds a run", dir.display());
    let plan = fetch_plan(region)?;
    manifest::write_plan(&store, &plan)?;
    store.put("region.txt", region.as_bytes())?;
    store.put(CONFIG, config::DEFAULT.as_bytes())?;
    let bytes: u64 = plan.iter().map(|s| s.bytes).sum();
    println!("{} sections, {:.1} GB of files. Look at {}, then `survey run {}`", plan.len(), bytes as f64 / 1e9, dir.join(CONFIG).display(), dir.display());
    Ok(())
}

fn start(a: &Run) -> Result<ExitCode> {
    static STOP: AtomicBool = AtomicBool::new(false);
    let (store, cfg) = open(&a.dir)?;
    let positive = |x: Option<f64>| x.is_none_or(|x| x > 0.0 && x.is_finite());
    ensure!(positive(a.max_mb_per_s) && positive(a.hours) && positive(a.max_output_gb) && a.min_free_gb >= 0.0, "limits must be positive numbers");
    // Two programs on the same share would do everything twice.
    let lock = std::fs::File::create(a.dir.join(format!(".lock-{}-of-{}", a.part.0 + 1, a.part.1)))?;
    ensure!(lock.try_lock().is_ok(), "this share of the run is already being worked on");
    ctrlc::set_handler(|| {
        if STOP.swap(true, Relaxed) {
            std::process::exit(130);
        }
        eprintln!("stopping after the section being computed; press Ctrl-C again to stop now, which is safe too");
    })?;
    if let Some(r) = a.max_mb_per_s {
        remote::limit_rate(r * 1e6);
    }
    rayon::ThreadPoolBuilder::new().num_threads(a.threads).build_global()?;
    let limits = Limits {
        downloads: a.downloads,
        sections: a.sections,
        time: a.hours.map(|h| Duration::from_secs_f64(h * 3600.0)),
        min_free: (a.min_free_gb * 1e9) as u64,
        max_output: a.max_output_gb.map(|g| (g * 1e9) as u64),
        part: a.part,
        redo: a.redo,
        retry_wait: Duration::from_secs(5),
    };
    // Lets readers of the tables convert the fluxes back.
    let (name, bands) = survey::tables::bands()?;
    store.put(&name, &bands)?;
    let end = run::run(&store, &cfg, &manifest::read_plan(&store)?, &limits, &Gaia, &STOP)?;
    Ok(match end {
        End::Finished => {
            eprintln!("all sections are done");
            ExitCode::SUCCESS
        }
        End::Stopped(why) => {
            eprintln!("stopped: {why}. Run the same command to continue");
            ExitCode::from(3)
        }
        End::WithFailures(n) => {
            eprintln!("{n} sections failed; `survey status` lists them, and running again retries them");
            ExitCode::from(4)
        }
    })
}

fn main() -> Result<ExitCode> {
    match Cli::parse().command {
        Command::Init { dir, region } => init(&dir, &region)?,
        Command::Run(a) => return start(&a),
        Command::Status { dir, downloads } => {
            let (store, cfg) = open(&dir)?;
            print!("{}", survey::status::report(&store, &cfg, downloads)?);
        }
        Command::Refresh { dir } => {
            let (store, _) = open(&dir)?;
            let region = String::from_utf8(store.get("region.txt")?.unwrap_or_default())?;
            let (old, new) = (manifest::read_plan(&store)?, fetch_plan(&region)?);
            manifest::write_plan(&store, &new)?;
            let known: std::collections::HashMap<_, _> = old.iter().map(|s| (&s.id, s.bytes)).collect();
            let changed = new.iter().filter(|s| known.get(&s.id) != Some(&s.bytes)).count();
            println!("{} sections, {changed} of them new or changed", new.len());
        }
    }
    Ok(ExitCode::SUCCESS)
}
