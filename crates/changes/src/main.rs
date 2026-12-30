use anyhow::{Result, ensure};
use changes::check::Catalogue;
use changes::eclipses::Grade;
use changes::run::{self, Counts, Found, Limits};
use clap::{Parser, Subcommand};
use std::fmt::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
use std::time::Duration;
use survey::store::{Local, Store};

/// Search Gaia DR4 for eclipses that change, stars that vanish, and stars that fade or brighten once and stay so.
///
/// Separate from `survey`: it has its own folder and download, and does not touch the results of a full run.
#[derive(Parser)]
#[command(version)]
struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Start, or continue where the last run stopped. Ctrl-C stops it safely
    Run {
        /// Folder for the results
        #[arg(default_value = "data/changes")]
        dir: PathBuf,
        /// Stop after this many files. The first ones are an even sample of the sky
        #[arg(long)]
        sections: Option<usize>,
        /// Start no new file after this many hours
        #[arg(long)]
        hours: Option<f64>,
        /// Files downloaded at the same time. Each takes up to 1 GB of memory
        #[arg(long, default_value_t = 3)]
        downloads: usize,
        /// Threads to compute with; all by default
        #[arg(long, default_value_t = 0)]
        threads: usize,
        /// Highest average download speed, megabytes per second
        #[arg(long)]
        max_mb_per_s: Option<f64>,
    },
    /// Show what was found so far, and write it to tables
    List {
        #[arg(default_value = "data/changes")]
        dir: PathBuf,
        /// Look around each candidate in Gaia's catalogue for an ordinary reason. Needs a connection
        #[arg(long)]
        check: bool,
    },
    /// The same three searches in the common tables of another survey, such as ztf_dr24. Eclipses need its stars matched to
    /// Gaia's with `photdata match`
    Tables {
        #[arg(long, short, default_value = "data/store")]
        store: PathBuf,
        #[arg(long, default_value = "ztf_dr24")]
        dataset: String,
        /// Folder for the results, and for Gaia's table of eclipsing pairs, which a run of `changes` has too. 0.4 GB
        /// are downloaded if it is not there
        #[arg(long, short, default_value = "data/changes-tables")]
        out: PathBuf,
    },
}

static STOP: AtomicBool = AtomicBool::new(false);

fn main() -> Result<()> {
    match Args::parse().command {
        Command::Run { dir, sections, hours, downloads, threads, max_mb_per_s } => {
            ensure!(hours.is_none_or(|h| h > 0.0 && h.is_finite()), "--hours must be positive");
            ensure!(max_mb_per_s.is_none_or(|m| m > 0.0 && m.is_finite()), "--max-mb-per-s must be positive");
            if let Some(m) = max_mb_per_s {
                gaiaphot::remote::limit_rate(m * 1e6);
            }
            rayon::ThreadPoolBuilder::new().num_threads(threads).build_global()?;
            ctrlc::set_handler(|| {
                if STOP.swap(true, Relaxed) {
                    std::process::exit(130);
                }
                eprintln!("stopping after the file being computed; press Ctrl-C again to stop now, which is safe too");
            })?;
            let store = Local { root: dir };
            let limits = Limits { sections, time: hours.map(|h| Duration::from_secs_f64(h * 3600.0)), downloads };
            let failures = run::run(&store, &limits, &STOP)?;
            if failures > 0 {
                println!("{failures} files could not be read. Give the same command again to try them once more");
            }
            list(&store, false)
        }
        Command::Tables { store, dataset, out } => tables(&photdata::store::Store::new(store), &dataset, &Local { root: out }),
        Command::List { dir, check } => list(&Local { root: dir }, check),
    }
}

fn percent(a: u64, b: u64) -> f64 {
    100.0 * a as f64 / b.max(1) as f64
}

fn tables(tables: &photdata::store::Store, dataset: &str, out: &Local) -> Result<()> {
    let gaia = changes::tables::gaia_numbers(tables, dataset)?;
    let shapes = if gaia.is_empty() { Vec::new() } else { run::shapes(out)? };
    let start = std::time::Instant::now();
    let all = changes::tables::search(tables, dataset, &shapes, &gaia)?;
    ensure!(!all.is_empty(), "no measurements of {dataset} in {}", tables.root.display());
    let took = start.elapsed();

    // A real change shows in every filter. How many of a star's filters show each kind:
    let star = |id: i64| gaia.get(&id).copied().unwrap_or(id);
    let mut filters = [(); 3].map(|()| std::collections::HashMap::<i64, usize>::new());
    for f in &all {
        let ids = [f.eclipses.iter().map(|c| c.source_id).collect::<Vec<_>>(), f.lost.iter().map(|l| l.source_id).collect(), f.steps.iter().map(|s| s.source_id).collect()];
        filters.iter_mut().zip(ids).for_each(|(n, ids)| ids.into_iter().for_each(|i| *n.entry(star(i)).or_default() += 1));
    }

    let mut t = String::from("source_id,grade,mag,period_days,depth_before_mag,error,depth_after_mag,error,sigma,points_before,points_after,time,filters,gaia_dr4,section\n");
    for (f, c) in all.iter().flat_map(|f| f.eclipses.iter().map(move |c| (f, c))) {
        writeln!(
            t, "{},{:?},{:.3},{:.6},{:.4},{:.4},{:.4},{:.4},{:.1},{},{},{:.1},{},{},{}",
            c.source_id, c.grade, c.g_mag, c.period, c.depth[0], c.depth_err[0], c.depth[1], c.depth_err[1], c.sigma, c.points[0], c.points[1], c.time, filters[0][&star(c.source_id)], star(c.source_id), f.section
        )?;
    }
    out.put("changed_eclipses.csv", t.as_bytes())?;
    let mut t = String::from("source_id,change,mag,images_seen,images_while_there,images_missed,time,days,filters,section\n");
    for (f, l) in all.iter().flat_map(|f| f.lost.iter().map(move |c| (f, c))) {
        let what = if l.vanished { "vanished" } else { "appeared" };
        writeln!(t, "{},{what},{:.3},{},{},{},{:.1},{:.0},{},{}", l.source_id, l.mag, l.seen, l.of, l.missed, l.time, l.days, filters[1][&star(l.source_id)], f.section)?;
    }
    out.put("vanished.csv", t.as_bytes())?;
    let mut t = String::from("source_id,before_mag,after_mag,scatter_before,scatter_after,months_before,months_after,from,to,others_at_same_time,filters,section\n");
    for (f, s) in all.iter().flat_map(|f| f.steps.iter().map(move |c| (f, c))) {
        writeln!(
            t, "{},{:.3},{:.3},{:.4},{:.4},{},{},{:.1},{:.1},{},{},{}",
            s.source_id, s.before, s.after, s.scatter[0], s.scatter[1], s.points[0], s.points[1], s.from, s.to, s.shared, filters[2][&star(s.source_id)], f.section
        )?;
    }
    out.put("steps.csv", t.as_bytes())?;

    let sum = |g: fn(&changes::tables::Counts) -> usize| all.iter().map(|f| g(&f.counts)).sum::<usize>();
    let found = |n: usize, of: usize| format!("{n} of {of}");
    println!("{} light curves in {took:.1?}, one for each filter", sum(|c| c.stars));
    println!("  Lasting changes   {} in {} curves long enough; {} fake fades of 0.5 mag found", all.iter().map(|f| f.steps.len()).sum::<usize>(), sum(|c| c.steady), found(sum(|c| c.fake_steps_found), sum(|c| c.fake_steps)));
    println!("  Vanished          {} in {} curves bright enough; {} fakes found", all.iter().map(|f| f.lost.len()).sum::<usize>(), sum(|c| c.watched), found(sum(|c| c.fake_lost_found), sum(|c| c.fake_lost)));
    println!(
        "  Changed eclipses  {} in {} of {} curves of Gaia's eclipsing pairs; {} found when erased, {} when halved",
        all.iter().map(|f| f.eclipses.len()).sum::<usize>(), sum(|c| c.pairs_tested), sum(|c| c.pairs), sum(|c| c.pairs_erased_found), sum(|c| c.pairs_halved_found)
    );
    println!("  Tables in {}", out.root.display());
    Ok(())
}

fn list(store: &Local, check: bool) -> Result<()> {
    ensure!(store.size(survey::manifest::PLAN)?.is_some(), "no run in {}", store.root.display());
    let plan = run::plan(store)?;
    let mut all: Vec<Found> = run::finished(store, &plan)?;
    all.sort_by(|a, b| a.section.cmp(&b.section));
    let mut n = Counts::default();
    all.iter().for_each(|f| n += f.counts);

    let mut eclipses: Vec<_> = all.iter().flat_map(|f| f.eclipses.iter().map(move |c| (f, c))).collect();
    eclipses.sort_by(|a, b| b.1.sigma.abs().total_cmp(&a.1.sigma.abs()));
    let mut t = String::from("source_id,grade,g_mag,period_days,depth_before_mag,error,depth_after_mag,error,sigma,points_before,points_after,time,section\n");
    for (f, c) in &eclipses {
        writeln!(
            t, "{},{:?},{:.3},{:.6},{:.4},{:.4},{:.4},{:.4},{:.1},{},{},{:.1},{}",
            c.source_id, c.grade, c.g_mag, c.period, c.depth[0], c.depth_err[0], c.depth[1], c.depth_err[1], c.sigma, c.points[0], c.points[1], c.time, f.section
        )?;
    }
    store.put("changed_eclipses.csv", t.as_bytes())?;

    let mut lost: Vec<_> = all.iter().flat_map(|f| f.lost.iter().map(move |c| (f, c))).collect();
    lost.sort_by(|a, b| (a.1.other_entry.is_some(), a.1.outburst, b.1.missed).cmp(&(b.1.other_entry.is_some(), b.1.outburst, a.1.missed)));
    let ids: Vec<i64> = all.iter().flat_map(|f| f.lost.iter().map(|l| l.source_id).chain(f.steps.iter().map(|s| s.source_id))).collect();
    let catalogue = if check { Some(Catalogue::around(&ids)?) } else { None };
    let explain = |source, enough| catalogue.as_ref().and_then(|c| c.explain(source, enough)).unwrap_or_default();
    let mut unexplained = [0; 2];
    let mut t = String::from("source_id,change,outburst,g_mag,passes_seen,passes_missed,time,days,flux_at_edge,explanation,section\n");
    for (f, l) in &lost {
        let why = match l.other_entry {
            Some(o) => format!("same star as {o}"),
            // Half of the missed passes gave a position after all.
            None => explain(l.source_id, l.seen as f64 + 0.5 * l.missed as f64),
        };
        unexplained[0] += (why.is_empty() && !l.outburst) as usize;
        let what = if l.vanished { "vanished" } else { "appeared" };
        writeln!(t, "{},{what},{},{:.3},{},{},{:.1},{:.0},{:.3},{why},{}", l.source_id, l.outburst, l.g_mag, l.seen, l.missed, l.time, l.days, l.edge, f.section)?;
    }
    store.put("vanished.csv", t.as_bytes())?;

    let mut steps: Vec<_> = all.iter().flat_map(|f| f.steps.iter().map(move |c| (f, c))).collect();
    steps.sort_by(|a, b| a.1.shared.cmp(&b.1.shared).then((b.1.after - b.1.before).abs().total_cmp(&(a.1.after - a.1.before).abs())));
    let mut t = String::from("source_id,before_mag,after_mag,scatter_before,scatter_after,points_before,points_after,from,to,others_at_same_time,explanation,section\n");
    for (f, s) in &steps {
        let why = explain(s.source_id, f64::INFINITY);
        unexplained[1] += (why.is_empty() && s.shared == 0) as usize;
        writeln!(
            t, "{},{:.3},{:.3},{:.4},{:.4},{},{},{:.1},{:.1},{},{why},{}",
            s.source_id, s.before, s.after, s.scatter[0], s.scatter[1], s.points[0], s.points[1], s.from, s.to, s.shared, f.section
        )?;
    }
    store.put("steps.csv", t.as_bytes())?;

    let c = survey::words::count;
    println!("\n{} of {} files, {} stars", c(all.len() as u64), c(plan.len() as u64), c(n.stars));
    let strong = eclipses.iter().filter(|x| x.1.grade == Grade::Strong).count();
    println!(
        "changed eclipses: {strong} strong, {} weak, of {} pairs with enough points ({} pairs in all). Erased eclipses found: {:.0}%, halved: {:.0}%",
        eclipses.len() - strong, c(n.pairs_tested), c(n.pairs), percent(n.pairs_erased_found, n.pairs_tested), percent(n.pairs_halved_found, n.pairs_tested)
    );
    let burst = lost.iter().filter(|x| x.1.other_entry.is_none() && x.1.outburst).count();
    let split = lost.iter().filter(|x| x.1.other_entry.is_some()).count();
    println!(
        "vanished or appeared: {}, {burst} outbursts, and {split} that are probably one star with two numbers, of {} stars. Removed stars found: {:.0}%",
        lost.len() - split - burst, c(n.watched), percent(n.fakes_found, n.fakes)
    );
    println!("steps: {}, and {} shared with other stars", steps.iter().filter(|x| x.1.shared == 0).count(), steps.iter().filter(|x| x.1.shared > 0).count());
    if check {
        println!("without an ordinary explanation: {} vanished or appeared, {} steps", unexplained[0], unexplained[1]);
    }
    println!("tables: changed_eclipses.csv, vanished.csv and steps.csv in {}", store.root.display());
    Ok(())
}
