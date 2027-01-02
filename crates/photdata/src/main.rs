use anyhow::{Context, Result, ensure};
use arrow::array::RecordBatch;
use clap::{Parser, Subcommand};
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use photdata::matching::{self, Catalog, Options};
use photdata::schema::Table;
use photdata::store::{Origin, Store};
use photdata::{column, coverage, diffphot, gaia, store, ztf};
use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// Common photometry tables: convert each telescope's data, match stars and look up coverage.
#[derive(Parser)]
#[command(version)]
struct Cli {
    /// Directory that holds the tables
    #[arg(long, short, global = true, default_value = "data/store")]
    store: PathBuf,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Convert Gaia DR4 sources and light curves saved by `gaiaphot cone` and `gaiaphot epochs`, or ESA's own files
    ImportGaia {
        /// Rows of GaiaSource. Needs source_id, ra, dec and ref_epoch, and uses the errors, motions and G flux
        #[arg(long)]
        sources: Option<PathBuf>,
        /// Rows of EpochPhotometry
        #[arg(long)]
        epochs: Option<PathBuf>,
        #[arg(long)]
        section: String,
    },
    /// Convert a run directory of `diffphot`
    ImportDiffphot {
        run: PathBuf,
        /// Such as roman_1018
        #[arg(long)]
        dataset: String,
        #[arg(long)]
        section: String,
    },
    /// Convert ZTF's bulk light curve files, as `gaiaphot ztf` or IRSA gives them. One section per file, such as f000600-c01-q1-r
    ImportZtf {
        /// With the names that IRSA gave them
        #[arg(required = true)]
        files: Vec<PathBuf>,
        /// Save the light curves of only these stars: a parquet file with a column source_id that holds ZTF's objectids.
        /// All stars go to `sources` anyway
        #[arg(long)]
        stars: Option<PathBuf>,
        /// Leave out stars with fewer points
        #[arg(long, default_value_t = 20)]
        min_points: usize,
        /// Julian year of ZTF's reference images, which gave the positions
        #[arg(long, default_value_t = 2018.6)]
        epoch: f64,
        /// Write no light curves, only the stars and images
        #[arg(long, conflicts_with = "stars")]
        no_curves: bool,
        /// Write no images. For files that hold only a few stars, from `python/ztf_stars.py`: the images cannot be recovered from those
        #[arg(long)]
        no_images: bool,
    },
    /// Find the same star in two datasets, and write `objects`
    Match {
        #[arg(long, default_value = gaia::DR4)]
        anchor: String,
        #[arg(long)]
        dataset: String,
        /// Section of that dataset; a dataset with several filters is matched one filter at a time
        #[arg(long)]
        section: Option<String>,
        /// Largest separation considered, arcsec
        #[arg(long, default_value_t = 1.5)]
        radius: f64,
        /// Smallest probability of a match
        #[arg(long, default_value_t = 0.5)]
        accept: f64,
    },
    /// List the exposures that covered a place
    Coverage {
        #[arg(long)]
        ra: f64,
        #[arg(long, allow_negative_numbers = true)]
        dec: f64,
        #[arg(long)]
        dataset: Option<String>,
    },
    /// Rebuild per-table `_index.parquet` sidecar files
    Index {
        /// Restrict indexing to one table name (e.g. `sources`); omit to index all tables
        #[arg(long)]
        table: Option<String>,
    },
    /// Check every file in the store against the layout and sort order, and count the rows
    Check {
        /// Verify that `_index.parquet` exists and matches every table's files
        #[arg(long)]
        check_index: bool,
        /// Rebuild `_index.parquet` for all tables after checking
        #[arg(long)]
        rebuild_index: bool,
    },
}

/// The columns of a file that Gaia's converters can use.
fn load(path: &Path, wanted: &[&str]) -> Result<Vec<RecordBatch>> {
    let r = ParquetRecordBatchReaderBuilder::try_new(File::open(path).with_context(|| path.display().to_string())?)?;
    let mask = ProjectionMask::columns(r.parquet_schema(), wanted.iter().copied());
    Ok(r.with_projection(mask).with_batch_size(1 << 17).build()?.collect::<Result<_, _>>()?)
}

fn joined(b: &[RecordBatch]) -> Result<RecordBatch> {
    Ok(arrow::compute::concat_batches(&b.first().context("the file is empty")?.schema(), b)?)
}

fn main() -> Result<()> {
    let start = Instant::now();
    let cli = Cli::parse();
    let s = Store::new(&cli.store);
    let origin = |dataset: &str, section: &str| Origin {
        dataset: dataset.into(),
        section: section.into(),
        software: format!("photdata {}", env!("CARGO_PKG_VERSION")),
        more: Vec::new(),
    };
    match cli.command {
        Command::ImportGaia { sources, epochs, section } => {
            ensure!(sources.is_some() || epochs.is_some(), "give --sources, --epochs or both");
            let o = origin(gaia::DR4, &section);
            let put = |t: Table, b: &RecordBatch| -> Result<()> {
                s.write(t, &o, b)?;
                eprintln!("{:>10} {}", b.num_rows(), t.name());
                Ok(())
            };
            put(Table::Bands, &gaia::bands()?)?;
            if let Some(p) = sources {
                let columns = [
                    "source_id", "ra", "dec", "ref_epoch", "ra_error", "dec_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "parallax",
                    "parallax_error", "phot_g_mean_flux", "phot_g_mean_flux_error",
                ];
                put(Table::Sources, &gaia::sources(&joined(&load(&p, &columns)?)?).with_context(|| p.display().to_string())?)?;
            }
            if let Some(p) = epochs {
                let mut columns = vec!["source_id".to_string(), "transit_proc_flags".into()];
                columns.extend(gaia::BANDS.iter().flat_map(|b| ["obs_time", "flux", "flux_error"].map(|c| format!("{}_{c}", b.prefix))));
                let rows = load(&p, &columns.iter().map(String::as_str).collect::<Vec<_>>())?;
                let parts = rows.iter().map(gaia::measurements).collect::<Result<Vec<_>>>()?;
                put(Table::Measurements, &joined(&parts)?)?;
                put(Table::Exposures, &gaia::passes(&rows)?)?;
            }
        }
        Command::ImportDiffphot { run, dataset, section } => {
            let place = std::fs::canonicalize(&run).with_context(|| run.display().to_string())?;
            for (t, n) in diffphot::import(&run, &s, &dataset, &section, &place.to_string_lossy())? {
                eprintln!("{n:>10} {}", t.name());
            }
        }
        Command::ImportZtf { files, stars, min_points, epoch, no_curves, no_images } => {
            let only = match &stars {
                None => None,
                Some(p) => {
                    let mut ids = Vec::new();
                    for b in load(p, &["source_id"])? {
                        ids.extend(column::ids(&b, "source_id")?);
                    }
                    ids.sort_unstable();
                    Some(ids)
                }
            };
            let all = files.iter().map(|p| Ok((p, p.to_string_lossy().parse::<ztf::Tile>()?))).collect::<Result<Vec<_>>>()?;
            for (path, tile) in all {
                // Every star counts for the images, however few points it has.
                let mut f = ztf::File::read(tile, std::fs::read(path).with_context(|| path.display().to_string())?.into(), 1)?;
                let o = Origin { more: vec![("inputs".into(), tile.file_name())], ..origin(ztf::DR24, &tile.to_string()) };
                s.write(Table::Bands, &Origin { section: "all".into(), more: Vec::new(), ..o.clone() }, &ztf::bands()?)?;
                let images = if no_images { 0 } else {
                    let exposures = f.exposures()?;
                    s.write(Table::Exposures, &o, &exposures)?;
                    exposures.num_rows()
                };
                f.keep(min_points);
                if f.is_empty() {
                    eprintln!("{tile}: no star has {min_points} points");
                    continue;
                }
                s.write(Table::Sources, &o, &f.sources(epoch)?)?;
                let rows = if no_curves { 0 } else {
                    let m = f.measurements(only.as_deref())?;
                    s.write(Table::Measurements, &o, &m)?;
                    m.num_rows()
                };
                eprintln!("{tile}: {} stars, {images} images, {rows} measurements saved", f.len());
            }
        }
        Command::Match { anchor, dataset, section, radius, accept } => {
            let files = s.files(Table::Sources, Some(&dataset))?;
            let files: Vec<PathBuf> = files.into_iter().filter(|p| section.as_ref().is_none_or(|s| p.file_stem().is_some_and(|f| f == s.as_str()))).collect();
            ensure!(!files.is_empty(), "no sources of {dataset} in {}", s.root.display());
            let mut parts = Vec::new();
            for p in &files {
                parts.extend(store::read(p, Table::Sources, &matching::COLUMNS, None)?);
            }
            let mut other = Catalog::from_batches(&parts).context("give --section to pick one filter")?;
            let mut first = Catalog::from_batches(&s.read(Table::Sources, Some(&anchor), &matching::COLUMNS, None)?)?;
            ensure!(!first.is_empty(), "no sources of {anchor} in {}", s.root.display());
            matching::clean(&mut other);
            matching::clean(&mut first);
            let read = start.elapsed();
            let t = Instant::now();
            let m = matching::matched(&first, &other, Options { radius, accept, ..Default::default() })?;
            eprintln!("read {read:.1?}, matched {} x {} in {:.1?}", first.len(), other.len(), t.elapsed());
            eprintln!("{} of {} {anchor} sources in the field matched, half within {:.0} mas", m.matched, m.anchors, m.median * 1e3);
            eprintln!("frame offset taken out: {:.1} mas east, {:.1} mas north", m.offset.0 * 1e3, m.offset.1 * 1e3);
            eprintln!("expected false: {:.2}% from the probabilities, {:.2}% from matching a shifted sky", m.expected_false * 100.0, m.shifted_false * 100.0);
            eprintln!("{} more sources share the light of a matched one", m.links.len() - m.matched);
            let name = format!("{anchor}-{dataset}{}", section.map(|s| format!("-{s}")).unwrap_or_default());
            let p = s.write(Table::Objects, &origin("all", &name), &matching::objects(&first, &other, &m)?)?;
            eprintln!("saved {}", p.display());
        }
        Command::Coverage { ra, dec, dataset } => {
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            writeln!(out, "dataset,band,time,mjd_utc,exposure_s,depth_ujy,exposure_id")?;
            let show = |v: f64| if v.is_finite() { v.to_string() } else { String::new() };
            for e in coverage::exposures(&s, dataset.as_deref())?.iter().filter(|e| e.covers(ra, dec)) {
                writeln!(out, "{},{},{},{},{},{},{}", e.dataset, e.band, e.time, show(e.mjd_utc), show(e.exposure_s), show(e.depth), e.exposure_id)?;
            }
        }
        Command::Index { table } => match table {
            Some(name) => {
                let t = Table::ALL.into_iter().find(|t| t.name() == name).with_context(|| format!("unknown table '{name}'"))?;
                let n = s.rebuild_index(t)?;
                println!("{n:>10} {} ({})", t.name(), photdata::index::INDEX_FILE);
            }
            None => {
                for (t, n) in s.index_all()? {
                    println!("{n:>10} {} ({})", t.name(), photdata::index::INDEX_FILE);
                }
            }
        },
        Command::Check { check_index, rebuild_index } => {
            for t in Table::ALL {
                let names: Vec<String> = t.fields().iter().map(|f| f.name().clone()).collect();
                let names: Vec<&str> = names.iter().map(String::as_str).collect();
                for p in s.files(t, None)? {
                    let mut rows = 0;
                    let (mut prev, mut full): (Option<RecordBatch>, bool) = (None, true);
                    let key = t.first_sort_key();
                    for b in store::read(&p, t, &names, None)? {
                        t.check(&b).with_context(|| p.display().to_string())?;
                        ensure!(t.is_sorted(&b, key)?, "{}: batch is not sorted by {key:?}", p.display());
                        full &= t.is_sorted(&b, t.sort_key())?;
                        if let Some(last) = &prev {
                            ensure!(t.is_sorted_after(last, &b, key)?, "{}: batches are not sorted by {key:?}", p.display());
                            full &= t.is_sorted_after(last, &b, t.sort_key())?;
                        }
                        rows += b.num_rows();
                        prev = Some(b);
                    }
                    if !full {
                        eprintln!("{}: an older file, sorted only by {key:?}", p.display());
                    }
                    println!("{rows:>10} {}", p.strip_prefix(&s.root).unwrap_or(&p).display());
                }
            }
            if rebuild_index {
                for (t, n) in s.index_all()? {
                    eprintln!("indexed {n} files for {}", t.name());
                }
            }
            if check_index {
                for t in Table::ALL {
                    s.check_index(t)?;
                }
                eprintln!("index check passed");
            }
        }
    }
    eprintln!("finished in {:.1?}", start.elapsed());
    Ok(())
}
