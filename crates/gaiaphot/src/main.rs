use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, Float64Array, Int64Array, RecordBatch, StringArray, UInt32Array};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use clap::{Args, Parser, Subcommand};
use gaiaphot::catalog::{self, Cone, Release};
use gaiaphot::lightcurve::{self, Options};
use gaiaphot::{ccd, events, lens, lens_events, mag, remote, vet};
use photdata::ztf::Tile;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[derive(Parser)]
#[command(version, about = "Fast access to Gaia data and fast photometry")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Download the Gaia sources inside a cone, reading only the columns and rows needed
    Cone {
        #[arg(long, value_enum, default_value = "dr4")]
        release: ReleaseArg,
        /// Right ascension of the centre, degrees (ICRS)
        #[arg(long)]
        ra: f64,
        /// Declination of the centre, degrees (ICRS)
        #[arg(long, allow_negative_numbers = true)]
        dec: f64,
        /// Radius, degrees
        #[arg(long)]
        radius: f64,
        /// Faint limit in G
        #[arg(long)]
        gmax: Option<f64>,
        /// Comma-separated column names; defaults to positions, astrometry and photometry
        #[arg(long, value_delimiter = ',')]
        columns: Vec<String>,
        /// Output file, .parquet or .csv
        #[arg(long, short)]
        out: PathBuf,
    },
    /// Download the Gaia DR4 light curves (epoch photometry) of chosen sources
    Epochs {
        /// Comma-separated DR4 source_ids
        #[arg(long, value_delimiter = ',')]
        source_id: Vec<i64>,
        /// Take the source_ids from this parquet file, such as the output of `cone`
        #[arg(long)]
        ids_from: Option<PathBuf>,
        /// Comma-separated column names; defaults to every column but the CCD flag lists
        #[arg(long, value_delimiter = ',')]
        columns: Vec<String>,
        /// Output file, .parquet or .csv
        #[arg(long, short)]
        out: PathBuf,
    },
    /// Summarise the light curves in an epoch photometry parquet file: clipped magnitudes,
    /// variability and best period for each source
    Lightcurves(Lightcurves),
    /// Find one-time dips and brightenings in light curves, with no period assumed, and judge which are false
    Events(Events),
    /// Fit microlensing and a stellar flare to each star, and say which describes it better
    Microlens(Microlens),
    /// Fit every star of a dataset in the common store, and save those that look like lensing to its events table
    LensEvents(LensEvents),
    /// Search the Gaia DR4 per-CCD fluxes (4.4 s each, stars brighter than G = 16) for events
    /// lasting seconds, such as a distant asteroid passing in front of a star
    CcdEvents(CcdEvents),
    /// Download ZTF DR24 light curve files from IRSA, 20 to 300 MB each. `photdata import-ztf` converts them
    Ztf {
        /// Comma-separated field/ccd/quadrant, such as 600/1/1
        #[arg(long, value_delimiter = ',', required = true)]
        tiles: Vec<String>,
        /// Comma-separated filters: g, r or i
        #[arg(long, value_delimiter = ',', default_value = "g,r")]
        bands: Vec<String>,
        /// Folder for the files. Those already there are not downloaded again
        #[arg(long, short)]
        out: PathBuf,
    },
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum ReleaseArg {
    Dr3,
    Dr4,
}

const EPOCH_COLUMNS: &[&str] = &[
    "source_id", "transit_id", "g_n_obs", "g_obs_time", "g_flux", "g_flux_error", "g_mag", "bp_obs_time", "bp_flux",
    "bp_flux_error", "bp_mag", "rp_obs_time", "rp_flux", "rp_flux_error", "rp_mag", "transit_acq_flags",
    "transit_proc_flags",
];

#[derive(Args)]
struct Lightcurves {
    /// Parquet with source_id and <band>_obs_time, <band>_flux, <band>_flux_error (the DR4 layout), or a file of the
    /// common `measurements` table
    input: PathBuf,
    /// g, bp or rp; in a `measurements` file, the band as it is written there
    #[arg(long, default_value = "g")]
    band: String,
    /// Zero point; defaults to the Gaia DR4 Vega value for the band, or AB for a `measurements` file
    #[arg(long)]
    zero_point: Option<f64>,
    /// Highest trial frequency, cycles per day (0 skips the period search)
    #[arg(long, default_value_t = 10.0)]
    fmax: f64,
    #[arg(long, default_value_t = 5.0)]
    samples_per_peak: f64,
    /// Use GPU for period search: auto (default), on, or off
    #[cfg(feature = "gpu")]
    #[arg(long)]
    gpu: Option<gaiaphot::ls_gpu::GpuMode>,
    /// Output file, .parquet or .csv
    #[arg(long, short)]
    out: PathBuf,
}

#[derive(Args, Clone, Copy)]
struct SearchArgs {
    /// Longest event, in consecutive points
    #[arg(long, default_value_t = 3)]
    max_width: usize,
    /// Fewest points outside the event
    #[arg(long, default_value_t = 4)]
    min_outside: usize,
    /// Smallest signal-to-noise reported
    #[arg(long, default_value_t = 7.0)]
    threshold: f64,
}

#[derive(Args)]
struct Events {
    /// Parquet with source_id and <band>_obs_time, <band>_flux, <band>_flux_error (the DR4 layout), or a file of the
    /// common `measurements` table
    input: PathBuf,
    /// g, bp or rp; in a `measurements` file, the band as it is written there
    #[arg(long, default_value = "g")]
    band: String,
    /// A gap longer than this many days starts a new group; an event never spans two groups
    #[arg(long, default_value_t = 20.0)]
    gap: f64,
    /// Points on each side that set the level around the event (0 uses the whole group)
    #[arg(long, default_value_t = 0)]
    side: usize,
    #[command(flatten)]
    search: SearchArgs,
    /// Output file, .parquet or .csv
    #[arg(long, short)]
    out: PathBuf,
}

#[derive(Args)]
struct Microlens {
    /// Parquet with source_id and <band>_obs_time, <band>_flux, <band>_flux_error (the DR4 layout), or
    /// the common `measurements` table
    input: PathBuf,
    /// Comma-separated bands, fitted together with one shape and their own fluxes
    #[arg(long, value_delimiter = ',', default_value = "g")]
    bands: Vec<String>,
    /// Linear limb darkening of the star, Gamma: 0 is a uniform disc, about 0.3 to 0.5 is usual
    #[arg(long, default_value_t = 0.0)]
    limb_darkening: f64,
    /// Smallest drop in chi-squared, from a constant star, worth a verdict
    #[arg(long, default_value_t = 100.0)]
    min_improvement: f64,
    /// The fluxes are from difference images, where zero is not darkness. Otherwise the lensed star may
    /// not be brighter than all the light outside the event
    #[arg(long)]
    difference_flux: bool,
    /// Leave out the stars with no such drop. Most are not even fitted, which is much faster
    #[arg(long)]
    only_events: bool,
    /// Output file, .parquet or .csv
    #[arg(long, short)]
    out: PathBuf,
}

#[derive(Args)]
struct LensEvents {
    #[arg(long, default_value = "data/store")]
    store: PathBuf,
    #[arg(long)]
    dataset: String,
    /// Only this section. Each section is fitted on its own
    #[arg(long)]
    section: Option<String>,
    /// Comma-separated bands as named in the store, fitted together. For Gaia use G alone
    #[arg(long, value_delimiter = ',', required = true)]
    bands: Vec<String>,
    /// Linear limb darkening of the star, Gamma: 0 is a uniform disc, about 0.3 to 0.5 is usual
    #[arg(long, default_value_t = 0.0)]
    limb_darkening: f64,
    /// Smallest drop in chi-squared, from a constant star, worth a verdict
    #[arg(long, default_value_t = 100.0)]
    min_improvement: f64,
    /// The fluxes are from difference images, where zero is not darkness. Otherwise the lensed star may
    /// not be brighter than all the light outside the event
    #[arg(long)]
    difference_flux: bool,
}

#[derive(Args)]
struct CcdEvents {
    /// Comma-separated HEALPix pixels (nested scheme)
    #[arg(long, value_delimiter = ',', required = true)]
    pixels: Vec<i64>,
    /// HEALPix order of the pixels
    #[arg(long, default_value_t = 5)]
    order: u8,
    #[command(flatten)]
    search: SearchArgs,
    /// Output file for the events, .parquet or .csv
    #[arg(long, short)]
    out: PathBuf,
    /// Also write one row per star searched: flux, number of points, events of each sign
    #[arg(long)]
    stars: Option<PathBuf>,
}

fn write(path: &Path, batches: &[RecordBatch]) -> Result<()> {
    let first = batches.first().context("nothing to write")?;
    let file = File::create(path).with_context(|| path.display().to_string())?;
    match path.extension().and_then(|e| e.to_str()) {
        Some("csv") => {
            let mut w = arrow::csv::WriterBuilder::new().with_header(true).build(file);
            for b in batches {
                w.write(b)?;
            }
        }
        Some("parquet") => {
            use parquet::basic::{Compression, ZstdLevel};
            let props = parquet::file::properties::WriterProperties::builder()
                .set_compression(Compression::ZSTD(ZstdLevel::try_new(3)?))
                .build();
            let mut w = parquet::arrow::ArrowWriter::try_new(file, first.schema(), Some(props))?;
            for b in batches {
                w.write(b)?;
            }
            w.close()?;
        }
        _ => anyhow::bail!("{}: output must end in .parquet or .csv", path.display()),
    }
    Ok(())
}

/// A column as f64, with nulls as NaN.
fn f64_column(b: &RecordBatch, name: &str) -> Result<Vec<f64>> {
    let c = cast(b.column_by_name(name).with_context(|| format!("no column {name}"))?, &DataType::Float64)?;
    Ok(c.as_primitive::<Float64Type>().iter().map(|x| x.unwrap_or(f64::NAN)).collect())
}

fn lightcurves(a: &Lightcurves) -> Result<()> {
    let start = Instant::now();
    let Curves { sources, offsets, t, f, e, common } = read_curves(&a.input, &a.band, &[])?.0;
    let zero_point = a.zero_point.unwrap_or(match a.band.as_str() {
        // The common tables are in microjansky.
        _ if common => 23.9,
        "bp" => mag::DR4.bp,
        "rp" => mag::DR4.rp,
        _ => mag::DR4.g,
    });
    let read = start.elapsed();
    let opt = Options { zero_point, sigma: 3.0, maxiters: 5, fmax: a.fmax, samples_per_peak: a.samples_per_peak };
    let start = Instant::now();
    #[cfg(feature = "gpu")]
    let out = {
        let gpu = match a.gpu {
            Some(m) => gaiaphot::ls_gpu::GpuLs::new(m)?,
            None => gaiaphot::ls_gpu::GpuLs::from_env()?,
        };
        if let Some(g) = &gpu {
            eprintln!("using GPU: {}", g.info());
        }
        lightcurve::try_summarize_with_gpu(&t, &f, &e, &offsets, opt, gpu.as_ref())?
    };
    #[cfg(not(feature = "gpu"))]
    let out = lightcurve::summarize(&t, &f, &e, &offsets, opt);
    let compute = start.elapsed();

    let col = |g: &dyn Fn(&lightcurve::Summary) -> f64| Arc::new(Float64Array::from_iter_values(out.iter().map(g))) as ArrayRef;
    let count = |g: &dyn Fn(&lightcurve::Summary) -> usize| Arc::new(UInt32Array::from_iter_values(out.iter().map(|s| g(s) as u32))) as ArrayRef;
    let table = RecordBatch::try_from_iter([
        ("source_id", Arc::new(Int64Array::from(sources)) as ArrayRef),
        ("n", count(&|s| s.n)),
        ("mean_mag", col(&|s| s.mean_mag)),
        ("mean_mag_error", col(&|s| s.mean_mag_err)),
        ("n_clipped", count(&|s| s.clipped.n)),
        ("clipped_mean", col(&|s| s.clipped.mean)),
        ("clipped_median", col(&|s| s.clipped.median)),
        ("clipped_std", col(&|s| s.clipped.std)),
        ("chi2_red", col(&|s| s.chi2_red)),
        ("best_frequency", col(&|s| s.peak.freq)),
        ("best_period", col(&|s| 1.0 / s.peak.freq)),
        ("ls_power", col(&|s| s.peak.power)),
        ("ls_fap", col(&|s| s.peak.fap)),
    ])?;
    write(&a.out, &[table])?;
    eprintln!("{} sources, {} epochs: read {read:.2?}, compute {compute:.2?}", out.len(), t.len());
    Ok(())
}

/// Light curves from a parquet file: point arrays, and the bounds of each source in them.
struct Curves {
    sources: Vec<i64>,
    offsets: Vec<usize>,
    t: Vec<f64>,
    f: Vec<f64>,
    e: Vec<f64>,
    /// The file holds the common `measurements` table (docs/photometry-format.md).
    common: bool,
}

fn one_band(b: &RecordBatch, band: &str) -> Result<RecordBatch> {
    let c = cast(b.column_by_name("band").context("no column band")?, &DataType::Utf8)?;
    let keep = c.as_string::<i32>().iter().map(|v| Some(v == Some(band))).collect();
    Ok(arrow::compute::filter_record_batch(b, &keep)?)
}

/// What the event filter uses besides the light curve, where the file has it.
const VET_COLUMNS: &[&str] = &["bp_flux", "bp_flux_error", "rp_flux", "rp_flux_error", "g_n_obs", "transit_acq_flags", "transit_id"];

/// Reads light curves from a file a part at a time, whole stars only.
struct CurveReader {
    batches: parquet::arrow::arrow_reader::ParquetRecordBatchReader,
    band: String,
    names: Vec<String>,
    extra: Vec<String>,
    common: bool,
    id: Vec<i64>,
    columns: [Vec<f64>; 3],
    more: Vec<Vec<f64>>,
    seen: std::collections::HashSet<i64>,
}

impl CurveReader {
    fn open(input: &Path, band: &str, extra: &[&str]) -> Result<CurveReader> {
        let reader = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(
            File::open(input).with_context(|| input.display().to_string())?,
        )?;
        let common = ["time", "flux", "flux_err", "band", "flag"].iter().all(|c| reader.schema().index_of(c).is_ok());
        ensure!(common || ["g", "bp", "rp"].contains(&band), "band must be g, bp or rp");
        let mut names = if common {
            ["source_id", "time", "flux", "flux_err", "band", "flag"].map(String::from).to_vec()
        } else {
            vec!["source_id".to_string(), format!("{band}_obs_time"), format!("{band}_flux"), format!("{band}_flux_error")]
        };
        let wanted = names.iter().map(String::as_str).chain(extra.iter().copied());
        let mask = parquet::arrow::ProjectionMask::columns(reader.parquet_schema(), wanted);
        names.truncate(4);
        Ok(CurveReader {
            batches: reader.with_projection(mask).with_batch_size(1 << 16).build()?,
            band: band.into(),
            names,
            extra: extra.iter().map(|x| x.to_string()).collect(),
            common,
            id: Vec::new(),
            columns: Default::default(),
            more: vec![Vec::new(); extra.len()],
            seen: Default::default(),
        })
    }

    /// The next stars, about `rows` rows of them, and their `extra` columns, empty for those that the file lacks. No
    /// stars at the end of the file.
    fn next(&mut self, rows: usize) -> Result<(Curves, Vec<Vec<f64>>)> {
        let mut done = false;
        // At least one whole star besides the last, which may go on in the next batch.
        while self.id.len() < rows || self.id.first() == self.id.last() {
            let Some(b) = self.batches.next() else {
                done = true;
                break;
            };
            let b = if self.common { one_band(&b?, &self.band)? } else { b? };
            let ids = b.column_by_name(&self.names[0]).context("no column source_id")?;
            ensure!(ids.null_count() == 0, "source_id has nulls");
            self.id.extend_from_slice(cast(ids, &DataType::Int64)?.as_primitive::<Int64Type>().values());
            let from = self.columns[1].len();
            for (v, name) in self.columns.iter_mut().zip(&self.names[1..]) {
                v.extend(f64_column(&b, name)?);
            }
            if self.common {
                let flag = f64_column(&b, "flag")?;
                self.columns[1][from..].iter_mut().zip(flag).filter(|(_, flag)| *flag != 0.0).for_each(|(f, _)| *f = f64::NAN);
            }
            for (v, name) in self.more.iter_mut().zip(&self.extra).filter(|x| b.column_by_name(x.1).is_some()) {
                v.extend(f64_column(&b, name)?);
            }
        }
        let mut offsets = vec![0];
        offsets.extend((1..self.id.len()).filter(|&i| self.id[i] != self.id[i - 1]));
        if done && !self.id.is_empty() {
            offsets.push(self.id.len());
        }
        let n = offsets[offsets.len() - 1];
        let sources: Vec<i64> = offsets[..offsets.len() - 1].iter().map(|&o| self.id[o]).collect();
        ensure!(sources.iter().all(|&id| self.seen.insert(id)), "rows of one source must be next to each other");
        self.id.drain(..n);
        // Keeps the rows of the star that goes on.
        let take = |v: &mut Vec<f64>| {
            let rest = v.split_off(n.min(v.len()));
            std::mem::replace(v, rest)
        };
        let [t, f, e] = self.columns.each_mut().map(take);
        Ok((Curves { sources, offsets, t, f, e, common: self.common }, self.more.iter_mut().map(take).collect()))
    }
}

/// The whole file. Also returns the `extra` columns, empty for those that the file lacks.
fn read_curves(input: &Path, band: &str, extra: &[&str]) -> Result<(Curves, Vec<Vec<f64>>)> {
    let found = CurveReader::open(input, band, extra)?.next(usize::MAX)?;
    ensure!(!found.0.common || !found.0.sources.is_empty(), "{} has no measurements in band {band}", input.display());
    Ok(found)
}

fn events(a: &Events) -> Result<()> {
    let start = Instant::now();
    ensure!(a.search.max_width > 0 && a.search.min_outside > 0, "max-width and min-outside must be at least 1");
    let (c, mut x) = read_curves(&a.input, &a.band, VET_COLUMNS)?;
    // A band cannot confirm its own events.
    match a.band.as_str() {
        "bp" => x[..2].iter_mut().for_each(Vec::clear),
        "rp" => x[2..4].iter_mut().for_each(Vec::clear),
        _ => {}
    }
    // The filter knows how bright a star is from its G flux in Gaia's unit.
    if a.band != "g" || c.common {
        x[6].clear();
    }
    let (mut t, mut f, mut e) = (Vec::with_capacity(c.t.len()), Vec::with_capacity(c.t.len()), Vec::with_capacity(c.t.len()));
    let (mut groups, mut sources, mut offsets, mut orders) = (vec![0], vec![0], vec![0], Vec::with_capacity(c.t.len()));
    for w in c.offsets.windows(2) {
        let mut order: Vec<usize> = (w[0]..w[1]).filter(|&i| c.t[i].is_finite()).collect();
        order.sort_by(|&i, &j| c.t[i].total_cmp(&c.t[j]));
        let first = t.len();
        t.extend(order.iter().map(|&i| c.t[i]));
        f.extend(order.iter().map(|&i| c.f[i]));
        e.extend(order.iter().map(|&i| c.e[i]));
        groups.extend(events::split_at_gaps(&t[first..], a.gap).iter().skip(1).map(|g| first + g));
        sources.push(groups.len() - 1);
        offsets.push(t.len());
        orders.append(&mut order);
    }
    let found = events::find(&f, &e, &groups, &sources, a.search.options(a.side));
    let sorted = |v: &[f64]| -> Vec<f64> { if v.is_empty() { Vec::new() } else { orders.iter().map(|&i| v[i]).collect() } };
    let int = |v: &[f64]| -> Vec<i32> { sorted(v).iter().map(|x| *x as i32).collect() };
    let [bp, bp_err, rp, rp_err] = [0, 1, 2, 3].map(|k| sorted(&x[k]));
    let (n_ccd, window) = (int(&x[4]), int(&x[5]));
    // As a float the last bits of the pixel position are lost, which the filter does not use.
    let transit: Vec<i64> = sorted(&x[6]).iter().map(|x| *x as i64).collect();
    let curves = vet::Curves {
        offsets: &offsets, time: &t, flux: &f, err: &e, bp: [&bp, &bp_err], rp: [&rp, &rp_err], n_ccd: &n_ccd, window: &window,
        transit: &transit,
    };
    let limits = vet::Limits::default();
    let measures = vet::measure(&curves, &found, &limits);
    let rows: Vec<(i64, usize, &events::Event, vet::Verdict)> = found
        .iter()
        .zip(&measures)
        .zip(&c.sources)
        .flat_map(|(((_, ev), m), &id)| ev.iter().zip(m).map(move |(x, m)| (id, ev.len(), x, vet::judge(m, &limits))))
        .collect();
    let table = RecordBatch::try_from_iter([
        ("source_id", Arc::new(Int64Array::from_iter_values(rows.iter().map(|r| r.0))) as ArrayRef),
        ("events_of_source", Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.1 as u32))) as ArrayRef),
        ("start_time", Arc::new(Float64Array::from_iter_values(rows.iter().map(|r| t[r.2.start]))) as ArrayRef),
        ("end_time", Arc::new(Float64Array::from_iter_values(rows.iter().map(|r| t[r.2.start + r.2.width - 1]))) as ArrayRef),
    ].into_iter().chain(event_columns(rows.iter().map(|r| r.2))).chain([
        ("vet_status", Arc::new(StringArray::from_iter_values(rows.iter().map(|r| r.3.status.name()))) as ArrayRef),
        ("vet_reasons", Arc::new(StringArray::from_iter_values(rows.iter().map(|r| vet::reason_names(r.3.reasons)))) as ArrayRef),
    ]))?;
    write(&a.out, &[table])?;
    let count = |s| rows.iter().filter(|r| r.3.status == s).count();
    eprintln!(
        "{} events in {} sources, {} points: {} pass, {} unconfirmed, {} rejected, {:.2?}",
        rows.len(), c.sources.len(), t.len(), count(vet::Status::Pass), count(vet::Status::Unconfirmed), count(vet::Status::Reject),
        start.elapsed()
    );
    Ok(())
}

fn max_source(difference_flux: bool) -> f64 {
    if difference_flux { f64::INFINITY } else { lens::Options::default().max_source }
}

/// Rows of light curves to hold at a time, 32 bytes each.
const ROWS_IN_MEMORY: usize = 1 << 25;

/// Fit every star, given the curves of each band. With `only_events`, returns only those with an event.
fn fit_lenses(curves: &[Curves], opt: lens::Options) -> Vec<(i64, lens::Report)> {
    // In the common tables each band has its own rows, and may lack some of the stars.
    let rows_of: Vec<std::collections::HashMap<i64, std::ops::Range<usize>>> =
        curves.iter().map(|c| c.sources.iter().zip(c.offsets.windows(2)).map(|(&id, w)| (id, w[0]..w[1])).collect()).collect();
    let mut seen = std::collections::HashSet::new();
    let ids: Vec<i64> = curves.iter().flat_map(|c| &c.sources).copied().filter(|&id| seen.insert(id)).collect();
    let stars: Vec<Vec<lens::Band>> = ids
        .iter()
        .map(|id| {
            curves
                .iter()
                .zip(&rows_of)
                .map(|(c, rows)| {
                    let r = rows.get(id).cloned().unwrap_or(0..0);
                    lens::Band { time: &c.t[r.clone()], flux: &c.f[r.clone()], err: &c.e[r] }
                })
                .collect()
        })
        .collect();
    ids.into_iter()
        .zip(lens::classify_all(&stars, opt))
        .filter_map(|(id, r)| Some((id, r?)))
        .filter(|r| !opt.only_events || r.1.verdict != lens::Verdict::Nothing)
        .collect()
}

fn microlens(a: &Microlens) -> Result<()> {
    let start = Instant::now();
    ensure!((0.0..=1.0).contains(&a.limb_darkening), "limb-darkening must be between 0 and 1");
    ensure!(!a.bands.is_empty() && a.bands.iter().enumerate().all(|(i, b)| !a.bands[..i].contains(b)), "bands must be given once each");
    let opt = lens::Options {
        gamma: a.limb_darkening,
        min_improvement: a.min_improvement,
        max_source: max_source(a.difference_flux),
        only_events: a.only_events,
        ..Default::default()
    };
    let (mut rows, mut stars) = (Vec::new(), 0);
    if let [band] = &a.bands[..] {
        // A season of Roman images does not fit in memory.
        let mut reader = CurveReader::open(&a.input, band, &[])?;
        loop {
            let (c, _) = reader.next(ROWS_IN_MEMORY)?;
            if c.sources.is_empty() {
                break;
            }
            stars += c.sources.len();
            rows.extend(fit_lenses(&[c], opt));
        }
        ensure!(stars > 0 || !reader.common, "{} has no measurements in band {band}", a.input.display());
    } else {
        let curves = a.bands.iter().map(|b| Ok(read_curves(&a.input, b, &[])?.0)).collect::<Result<Vec<_>>>()?;
        stars = curves.iter().flat_map(|c| &c.sources).collect::<std::collections::HashSet<_>>().len();
        rows = fit_lenses(&curves, opt);
    }
    let col = |g: &dyn Fn(&lens::Report) -> f64| Arc::new(Float64Array::from_iter_values(rows.iter().map(|r| g(&r.1)))) as ArrayRef;
    let count = |g: &dyn Fn(&lens::Report) -> usize| Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| g(&r.1) as u32))) as ArrayRef;
    let mut table: Vec<(String, ArrayRef)> = vec![
        ("source_id".into(), Arc::new(Int64Array::from_iter_values(rows.iter().map(|r| r.0)))),
        ("verdict".into(), Arc::new(StringArray::from_iter_values(rows.iter().map(|r| r.1.verdict.name())))),
        ("preference".into(), col(&|r| r.preference)),
        ("t0".into(), col(&|r| r.best().t0)),
        ("te".into(), col(&|r| r.best().te)),
        ("u0".into(), col(&|r| r.best().u0)),
        ("rho".into(), Arc::new(Float64Array::from_iter(rows.iter().map(|r| r.1.best().rho)))),
    ];
    let names = ["t0", "te", "u0", "rho"];
    for i in 0..4 {
        for j in i..4 {
            let name = if i == j { format!("{}_error", names[i]) } else { format!("cov_{}_{}", names[i], names[j]) };
            let value = |r: &lens::Report| {
                let c = r.best().covariance[i][j];
                Some(if i == j { c.sqrt() } else { c }).filter(|c| c.is_finite())
            };
            table.push((name, Arc::new(Float64Array::from_iter(rows.iter().map(|r| value(&r.1))))));
        }
    }
    for (k, b) in a.bands.iter().enumerate() {
        table.push((format!("{b}_source_flux"), col(&|r| r.best().source_flux[k])));
        table.push((format!("{b}_blend_flux"), col(&|r| r.best().blend_flux[k])));
        table.push((format!("{b}_flare_height"), col(&|r| r.flare.height[k])));
    }
    table.extend([
        ("n".into(), count(&|r| r.best().n)),
        ("event_points".into(), count(&|r| r.points)),
        ("lens_chi2".into(), col(&|r| r.best().chi2)),
        ("flare_chi2".into(), col(&|r| r.flare.chi2)),
        ("constant_chi2".into(), col(&|r| r.chi2_constant)),
        ("noise".into(), col(&|r| r.noise)),
        ("misfit".into(), col(&|r| r.misfit)),
        ("elsewhere".into(), col(&|r| r.elsewhere)),
        ("flare_peak".into(), col(&|r| r.flare.peak)),
        ("flare_width".into(), col(&|r| r.flare.width)),
    ]);
    write(&a.out, &[RecordBatch::try_from_iter_with_nullable(table.into_iter().map(|(n, c)| (n, c, true)))?])?;
    let lenses = rows.iter().filter(|r| r.1.verdict == lens::Verdict::Lens).count();
    let flares = rows.iter().filter(|r| r.1.verdict == lens::Verdict::Flare).count();
    eprintln!("{lenses} like lensing and {flares} like flares in {stars} stars, {:.2?}", start.elapsed());
    Ok(())
}

fn lens_events_of(a: &LensEvents) -> Result<()> {
    let start = Instant::now();
    ensure!((0.0..=1.0).contains(&a.limb_darkening), "limb-darkening must be between 0 and 1");
    let opt = lens::Options { gamma: a.limb_darkening, min_improvement: a.min_improvement, max_source: max_source(a.difference_flux), ..Default::default() };
    let store = photdata::store::Store::new(&a.store);
    for d in lens_events::save(&store, &a.dataset, a.section.as_deref(), &a.bands, opt)? {
        eprintln!("{}: {} like lensing in {} stars", d.section, d.lenses, d.stars);
    }
    eprintln!("finished in {:.2?}", start.elapsed());
    Ok(())
}

impl SearchArgs {
    fn options(self, side: usize) -> events::Options {
        let SearchArgs { max_width, min_outside, threshold } = self;
        events::Options { max_width, side, min_outside, threshold, scale_errors: true }
    }
}

fn event_columns<'a>(e: impl Iterator<Item = &'a events::Event> + Clone) -> [(&'static str, ArrayRef); 5] {
    let col = |g: fn(&events::Event) -> f64| Arc::new(Float64Array::from_iter_values(e.clone().map(g))) as ArrayRef;
    [
        ("points", Arc::new(UInt32Array::from_iter_values(e.clone().map(|x| x.width as u32))) as ArrayRef),
        ("level", col(|x| x.level)),
        ("height", col(|x| x.height)),
        ("snr", col(|x| x.snr)),
        ("outside_chi2", col(|x| x.outside_chi2)),
    ]
}

fn ccd_events(a: &CcdEvents) -> Result<()> {
    let start = Instant::now();
    ensure!(a.search.max_width > 0 && a.search.min_outside > 0, "max-width and min-outside must be at least 1");
    let mut ranges = a.pixels.iter().map(|&p| catalog::pixel_ids(a.order, p)).collect::<Result<Vec<_>>>()?;
    ranges.sort_unstable();
    let stars = catalog::dr4_ccd_events(&ranges, a.search.options(0))?;
    let rows: Vec<_> = stars.iter().flat_map(|s| s.events.iter().map(move |(t, e)| (s, *t, e))).collect();
    let table = RecordBatch::try_from_iter([
        ("source_id", Arc::new(Int64Array::from_iter_values(rows.iter().map(|r| r.0.source_id))) as ArrayRef),
        ("transit_id", Arc::new(Int64Array::from_iter_values(rows.iter().map(|r| r.1))) as ArrayRef),
        ("events_of_source", Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.0.events.len() as u32))) as ArrayRef),
        ("af", Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.2.start as u32 + 1))) as ArrayRef),
    ].into_iter().chain(event_columns(rows.iter().map(|r| r.2))))?;
    write(&a.out, &[table])?;
    let points: usize = stars.iter().map(|s| s.points).sum();
    if let Some(p) = &a.stars {
        let count = |g: &dyn Fn(&ccd::Star) -> usize| Arc::new(UInt32Array::from_iter_values(stars.iter().map(|s| g(s) as u32))) as ArrayRef;
        let col = |g: &dyn Fn(&ccd::Star) -> f64| Arc::new(Float64Array::from_iter_values(stars.iter().map(g))) as ArrayRef;
        write(p, &[RecordBatch::try_from_iter([
            ("source_id", Arc::new(Int64Array::from_iter_values(stars.iter().map(|s| s.source_id))) as ArrayRef),
            ("flux", col(&|s| s.flux)),
            ("transits", count(&|s| s.transits)),
            ("points", count(&|s| s.points)),
            ("error_scale", col(&|s| s.error_scale)),
            ("dips", count(&|s| s.events.iter().filter(|e| e.1.snr < 0.0).count())),
            ("brightenings", count(&|s| s.events.iter().filter(|e| e.1.snr > 0.0).count())),
        ])?])?;
    }
    let mb = remote::BYTES.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e6;
    eprintln!("{} events in {} stars, {points} fluxes, {mb:.0} MB, {:.2?}", rows.len(), stars.len(), start.elapsed());
    Ok(())
}

fn read_ids(path: &Path) -> Result<Vec<i64>> {
    let file = File::open(path).with_context(|| path.display().to_string())?;
    let reader = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(file)?;
    let mask = parquet::arrow::ProjectionMask::columns(reader.parquet_schema(), ["source_id"]);
    let mut ids = Vec::new();
    for b in reader.with_projection(mask).build()? {
        let b = b?;
        let c = b.column_by_name("source_id").with_context(|| format!("no column source_id in {}", path.display()))?;
        ids.extend(cast(c, &DataType::Int64)?.as_primitive::<Int64Type>().iter().flatten());
    }
    Ok(ids)
}

fn names<'a>(given: &'a [String], default: &[&'a str]) -> Vec<&'a str> {
    if given.is_empty() { default.to_vec() } else { given.iter().map(String::as_str).collect() }
}

fn save(out: &Path, batches: &[RecordBatch], what: &str, start: Instant) -> Result<()> {
    let rows: usize = batches.iter().map(|b| b.num_rows()).sum();
    write(out, batches)?;
    let mb = remote::BYTES.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e6;
    eprintln!("{rows} {what} to {} in {:.2?} ({mb:.1} MB downloaded)", out.display(), start.elapsed());
    Ok(())
}

fn ztf_files(tiles: &[String], bands: &[String], out: &Path) -> Result<()> {
    let start = Instant::now();
    let mut all = Vec::new();
    for t in tiles {
        let mut n = t.split('/').map(|v| v.parse::<u16>().ok());
        let (Some(Some(field)), Some(Some(ccd)), Some(Some(q)), None) = (n.next(), n.next(), n.next(), n.next()) else {
            anyhow::bail!("'{t}' is not field/ccd/quadrant, such as 600/1/1");
        };
        for b in bands {
            all.push(Tile::new(field, u8::try_from(ccd)?, u8::try_from(q)?, b)?);
        }
    }
    std::fs::create_dir_all(out).with_context(|| out.display().to_string())?;
    let (mut had, mut failed) = (0, 0);
    for t in &all {
        let path = out.join(t.file_name());
        if path.exists() {
            had += 1;
            continue;
        }
        let get = || -> Result<usize> {
            let data = remote::get_whole(&t.url())?;
            ensure!(data.ends_with(b"PAR1"), "{} is not a parquet file", t.url());
            let draft = out.join(format!("_{}.tmp", t.file_name()));
            std::fs::write(&draft, &data)?;
            std::fs::rename(&draft, &path)?;
            Ok(data.len())
        };
        match get() {
            Ok(n) => eprintln!("{t}: {:.0} MB", n as f64 / 1e6),
            // Not every tile was observed in every filter.
            Err(e) => {
                failed += 1;
                eprintln!("{t}: {e:#}");
            }
        }
    }
    eprintln!("{} files downloaded, {had} here already, {failed} failed, {:.0?}", all.len() - had - failed, start.elapsed());
    ensure!(failed < all.len(), "nothing was downloaded");
    Ok(())
}

fn main() -> Result<()> {
    let start = Instant::now();
    match Cli::parse().command {
        Command::Cone { release, ra, dec, radius, gmax, columns, out } => {
            let release = match release {
                ReleaseArg::Dr3 => Release::Dr3,
                ReleaseArg::Dr4 => Release::Dr4,
            };
            let columns = names(&columns, catalog::DEFAULT_COLUMNS);
            let batches = catalog::cone(release, Cone { ra, dec, radius }, gmax, &columns)?;
            save(&out, &batches, "sources", start)
        }
        Command::Epochs { mut source_id, ids_from, columns, out } => {
            if let Some(p) = ids_from {
                source_id.extend(read_ids(&p)?);
            }
            source_id.sort_unstable();
            source_id.dedup();
            let batches = catalog::dr4_epochs(&source_id, &names(&columns, EPOCH_COLUMNS))?;
            save(&out, &batches, &format!("transits of {} requested sources", source_id.len()), start)
        }
        Command::Lightcurves(a) => lightcurves(&a),
        Command::Events(a) => events(&a),
        Command::Microlens(a) => microlens(&a),
        Command::LensEvents(a) => lens_events_of(&a),
        Command::CcdEvents(a) => ccd_events(&a),
        Command::Ztf { tiles, bands, out } => ztf_files(&tiles, &bands, &out),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Source, band, time and flag.
    type Row = (i64, &'static str, f64, i32);

    /// A file in the common format, deleted when dropped. The flux is twice the time.
    struct Table(std::path::PathBuf);

    impl Table {
        fn new(name: &str, rows: &[Row]) -> Table {
            let path = std::env::temp_dir().join(format!("gaiaphot-{name}-{}.parquet", std::process::id()));
            let column = |g: &dyn Fn(&Row) -> f64| Arc::new(Float64Array::from_iter_values(rows.iter().map(g))) as ArrayRef;
            let table = RecordBatch::try_from_iter([
                ("source_id", Arc::new(Int64Array::from_iter_values(rows.iter().map(|r| r.0))) as ArrayRef),
                ("band", Arc::new(StringArray::from_iter_values(rows.iter().map(|r| r.1))) as ArrayRef),
                ("time", column(&|r| r.2)),
                ("flux", column(&|r| 2.0 * r.2)),
                ("flux_err", column(&|_| 1.0)),
                ("flag", Arc::new(UInt32Array::from_iter_values(rows.iter().map(|r| r.3 as u32))) as ArrayRef),
            ]);
            write(&path, &[table.unwrap()]).unwrap();
            Table(path)
        }

        /// Read in parts of about `rows` rows.
        fn parts(&self, rows: usize) -> Result<Vec<Curves>> {
            let mut reader = CurveReader::open(&self.0, "g", &[])?;
            let mut parts = Vec::new();
            loop {
                let c = reader.next(rows)?.0;
                if c.sources.is_empty() {
                    return Ok(parts);
                }
                parts.push(c);
            }
        }
    }

    impl Drop for Table {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    #[test]
    fn parts_hold_whole_stars() {
        // The file is read 65,536 rows at a time, so stars cross its batches, and the second is longer than two of them.
        let lengths = [(5, 40_000), (3, 150_000), (9, 1), (4, 30_000), (8, 20_000)];
        let mut rows = Vec::new();
        for (id, n) in lengths {
            for i in 0..n {
                rows.push((id, "g", i as f64, i32::from(i % 7 == 0)));
                if i % 5 == 0 {
                    rows.push((id, "rp", -1.0, 0));
                }
            }
        }
        let file = Table::new("parts", &rows);
        for (size, several) in [(1, true), (70_000, true), (usize::MAX, false)] {
            let parts = file.parts(size).unwrap();
            assert_eq!(parts.len() > 1, several, "{size}");
            let mut stars = Vec::new();
            for c in &parts {
                assert!(c.offsets[0] == 0 && c.offsets.len() == c.sources.len() + 1);
                assert!([&c.t, &c.f, &c.e].iter().all(|v| v.len() == c.offsets[c.sources.len()]));
                for (&id, w) in c.sources.iter().zip(c.offsets.windows(2)) {
                    stars.push((id, w[1] - w[0]));
                    for (i, k) in (w[0]..w[1]).enumerate() {
                        assert_eq!(c.t[k], i as f64);
                        assert!(if i % 7 == 0 { c.f[k].is_nan() } else { c.f[k] == 2.0 * i as f64 }, "{id} {i}");
                    }
                }
            }
            assert_eq!(stars, lengths, "{size}");
        }
    }

    #[test]
    fn a_star_in_two_places_is_refused() {
        let star = |id: i64| (0..70_000).map(move |i| (id, "g", i as f64, 0));
        let rows: Vec<_> = star(1).chain(star(2)).chain(star(1)).collect();
        let file = Table::new("twice", &rows);
        for size in [1, usize::MAX] {
            let error = file.parts(size).err().expect("accepted").to_string();
            assert!(error.contains("next to each other"), "{error}");
        }
    }
}
