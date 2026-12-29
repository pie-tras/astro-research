use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, Float64Array, Int64Array, RecordBatch, UInt32Array};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Float64Type, Int64Type};
use clap::{Args, Parser, Subcommand};
use gaiaphot::catalog::{self, Cone, Release};
use gaiaphot::lightcurve::{self, Options};
use gaiaphot::{mag, remote};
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
    /// Parquet with source_id and <band>_obs_time, <band>_flux, <band>_flux_error (the DR4 layout)
    input: PathBuf,
    /// g, bp or rp
    #[arg(long, default_value = "g")]
    band: String,
    /// Vega zero point; defaults to the Gaia DR4 value for the band
    #[arg(long)]
    zero_point: Option<f64>,
    /// Highest trial frequency, cycles per day (0 skips the period search)
    #[arg(long, default_value_t = 10.0)]
    fmax: f64,
    #[arg(long, default_value_t = 5.0)]
    samples_per_peak: f64,
    /// Output file, .parquet or .csv
    #[arg(long, short)]
    out: PathBuf,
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
    let zero_point = match (a.zero_point, a.band.as_str()) {
        (Some(z), "g" | "bp" | "rp") => z,
        (None, "g") => mag::DR4.g,
        (None, "bp") => mag::DR4.bp,
        (None, "rp") => mag::DR4.rp,
        _ => anyhow::bail!("band must be g, bp or rp"),
    };
    let names = ["source_id".to_string(), format!("{}_obs_time", a.band), format!("{}_flux", a.band), format!("{}_flux_error", a.band)];
    let start = Instant::now();
    let reader = parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(
        File::open(&a.input).with_context(|| a.input.display().to_string())?,
    )?;
    let mask = parquet::arrow::ProjectionMask::columns(reader.parquet_schema(), names.iter().map(String::as_str));
    let (mut id, mut t, mut f, mut e) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for b in reader.with_projection(mask).with_batch_size(1 << 16).build()? {
        let b = b?;
        let ids = b.column_by_name(&names[0]).context("no column source_id")?;
        ensure!(ids.null_count() == 0, "source_id has nulls");
        id.extend_from_slice(cast(ids, &DataType::Int64)?.as_primitive::<Int64Type>().values());
        t.extend(f64_column(&b, &names[1])?);
        f.extend(f64_column(&b, &names[2])?);
        e.extend(f64_column(&b, &names[3])?);
    }
    let mut offsets = vec![0];
    offsets.extend((1..id.len()).filter(|&i| id[i] != id[i - 1]));
    if !id.is_empty() {
        offsets.push(id.len());
    }
    let sources: Vec<i64> = offsets[..offsets.len() - 1].iter().map(|&o| id[o]).collect();
    let distinct: std::collections::HashSet<_> = sources.iter().collect();
    ensure!(distinct.len() == sources.len(), "rows of one source must be next to each other");
    let read = start.elapsed();
    let opt = Options { zero_point, sigma: 3.0, maxiters: 5, fmax: a.fmax, samples_per_peak: a.samples_per_peak };
    let start = Instant::now();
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
    }
}
