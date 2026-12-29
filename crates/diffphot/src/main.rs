use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Parser, Subcommand};
use diffphot::aperture::Radii;
use diffphot::{fetch, pipeline};
use std::path::PathBuf;
use std::time::Instant;

/// Images are large, short-lived buffers; this allocator reuses their pages instead of returning them to the kernel.
#[global_allocator]
static ALLOC: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// Difference image photometry for Roman and ground-based survey images.
#[derive(Parser)]
#[command(version)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Download calibrated Roman images of one program, detector and filter
    FetchRoman {
        #[arg(long)]
        program: String,
        /// Start of the file names, to pick one pass or visit
        #[arg(long, default_value = "")]
        prefix: String,
        #[arg(long, default_value = "wfi01")]
        detector: String,
        #[arg(long, default_value = "f146")]
        filter: String,
        /// Take every n-th image
        #[arg(long, default_value_t = 1)]
        every: usize,
        #[arg(long, default_value_t = usize::MAX)]
        limit: usize,
        #[arg(long)]
        out: PathBuf,
    },
    /// Download ZTF images that cover a position, and their reference image
    FetchZtf {
        #[arg(long)]
        ra: f64,
        #[arg(long, allow_negative_numbers = true)]
        dec: f64,
        /// zg, zr or zi
        #[arg(long, default_value = "zr")]
        filter: String,
        /// Widest seeing to accept, in pixels
        #[arg(long, default_value_t = 3.0)]
        max_seeing: f64,
        #[arg(long, default_value_t = 1)]
        every: usize,
        /// Take all images between these two MJDs: 58720,59000
        #[arg(long, value_delimiter = ',')]
        dense: Vec<f64>,
        #[arg(long)]
        out: PathBuf,
    },
    /// Subtract, find events, measure light curves and save them
    Run(Run),
}

#[derive(Args)]
struct Run {
    /// Roman level 2 (.asdf) or ZTF science (.fits) images of one field, detector and filter
    #[arg(required = true)]
    images: Vec<PathBuf>,
    /// Name of the data set, saved with the results
    #[arg(long)]
    dataset: String,
    /// Reference image. Needed for ZTF; Roman images make their own
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Use part of a ZTF reference: RA, Dec and width in pixels
    #[arg(long, value_delimiter = ',', allow_negative_numbers = true)]
    region: Vec<f64>,
    #[arg(long)]
    out: PathBuf,
    /// Scratch directory, 6 bytes per pixel and image. Emptied afterwards
    #[arg(long)]
    work: Option<PathBuf>,
    /// Degree of the polynomial in the dither phase (Roman). Chosen from the number of images by default
    #[arg(long)]
    degree: Option<usize>,
    /// Aperture, inner and outer annulus radius in pixels
    #[arg(long, value_delimiter = ',')]
    radii: Vec<f64>,
    /// Significance a single-image detection needs
    #[arg(long, default_value_t = 5.5)]
    threshold: f64,
    /// Significance a reference star needs
    #[arg(long, default_value_t = 30.0)]
    star_threshold: f64,
    #[arg(long, default_value_t = 50_000)]
    max_stars: usize,
    /// Most stationary events to save. Each saves its cutouts from every image
    #[arg(long, default_value_t = 500)]
    max_events: usize,
    /// Images an event must be detected in
    #[arg(long, default_value_t = 3)]
    min_detections: usize,
    /// Look for moving objects with speeds in this range, pixels per hour: 3,60
    #[arg(long, value_delimiter = ',')]
    moving: Vec<f64>,
    /// Add artificial stars to the images first, to test recovery. CSV without a header: RA, Dec, microjansky, first
    /// and last UTC MJD
    #[arg(long)]
    inject: Option<PathBuf>,
    /// Also save every full science and difference image
    #[arg(long)]
    save_frames: bool,
}

fn pair(v: &[f64], what: &str) -> Result<Option<(f64, f64)>> {
    match v {
        [] => Ok(None),
        [a, b] if a < b => Ok(Some((*a, *b))),
        _ => bail!("{what} needs two increasing numbers"),
    }
}

fn main() -> Result<()> {
    let start = Instant::now();
    match Cli::parse().command {
        Command::FetchRoman { program, prefix, detector, filter, every, limit, out } => {
            let f = fetch::roman(&program, &prefix, &detector, &filter, every, limit, &out)?;
            eprintln!("{} images in {} after {:.1?}", f.len(), out.display(), start.elapsed());
        }
        Command::FetchZtf { ra, dec, filter, max_seeing, every, dense, out } => {
            let (r, f) = fetch::ztf(ra, dec, &filter, max_seeing, every, pair(&dense, "--dense")?, &out)?;
            eprintln!("{} images and reference {} after {:.1?}", f.len(), r.display(), start.elapsed());
        }
        Command::Run(a) => {
            let radii = match a.radii[..] {
                [] => None,
                [ap, inner, outer] => {
                    ensure!(0.0 < ap && ap <= inner && inner < outer, "--radii must increase");
                    Some(Radii { ap, inner, outer })
                }
                _ => bail!("--radii needs three numbers"),
            };
            let region = match a.region[..] {
                [] => None,
                [ra, dec, w] => Some((ra, dec, w as usize)),
                _ => bail!("--region needs RA, Dec and a width"),
            };
            let fakes = match &a.inject {
                None => Vec::new(),
                Some(p) => std::fs::read_to_string(p)
                    .with_context(|| p.display().to_string())?
                    .lines()
                    .map(|l| {
                        let v = l.split(',').map(|v| v.trim().parse::<f64>()).collect::<Result<Vec<_>, _>>()?;
                        ensure!(v.len() == 5, "--inject needs five numbers on each line");
                        Ok(pipeline::Fake { ra: v[0], dec: v[1], flux: v[2], start: v[3], end: v[4] })
                    })
                    .collect::<Result<_>>()?,
            };
            let base = a.work.unwrap_or_else(std::env::temp_dir);
            // A directory of its own, so that emptying it cannot touch anything else.
            let work = base.join(format!("diffphot-{}", std::process::id()));
            std::fs::create_dir_all(&work).with_context(|| work.display().to_string())?;
            let r = pipeline::run(&pipeline::Config {
                dataset: a.dataset,
                inputs: a.images,
                reference: a.reference,
                region,
                out: a.out,
                work: work.clone(),
                degree: a.degree,
                radii,
                threshold: a.threshold,
                star_threshold: a.star_threshold,
                max_stars: a.max_stars,
                max_events: a.max_events,
                min_detections: a.min_detections,
                rate: pair(&a.moving, "--moving")?,
                save_frames: a.save_frames,
                inject: fakes,
            });
            std::fs::remove_dir_all(&work).ok();
            r?;
            eprintln!("finished in {:.1?}", start.elapsed());
        }
    }
    Ok(())
}
