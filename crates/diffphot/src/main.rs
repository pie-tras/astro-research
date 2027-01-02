use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Parser, Subcommand};
use diffphot::aperture::Radii;
use diffphot::{fetch, follow, pipeline, streaming};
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
    /// Build and persist a reusable Roman dither-phase reference model from a stratified subset of images
    BuildRef(BuildRef),
    /// Stream Roman exposures against a persisted reference model with bounded memory and zero full-frame scratch
    Subtract(Subtract),
    /// Fetch the new images of one Roman field and detector, measure them and delete them. Run it again for the next ones
    Follow(Follow),
    /// Join everything `follow` has measured into one set of light curves
    Join {
        /// The directory given to `follow`
        dir: PathBuf,
    },
}

#[derive(Args)]
struct Follow {
    #[arg(long)]
    program: String,
    /// Start of the file names. In a large program this keeps the listing short
    #[arg(long, default_value = "")]
    prefix: String,
    #[arg(long)]
    detector: String,
    #[arg(long, default_value = "f146")]
    filter: String,
    /// Chooses the field: RA and Dec near the middle of the detector
    #[arg(long, value_delimiter = ',', allow_negative_numbers = true, required = true)]
    near: Vec<f64>,
    #[arg(long)]
    out: PathBuf,
    /// Wait for this many images, then build the reference from them
    #[arg(long, default_value_t = 120)]
    ref_images: usize,
    /// Images on disk at a time, about 105 MB each. At first it is the images of the reference
    #[arg(long, default_value_t = 50)]
    batch: usize,
    /// Measure at most this many images now
    #[arg(long, default_value_t = usize::MAX)]
    limit: usize,
    /// Most stationary events to save from each batch. Each saves its cutouts
    #[arg(long, default_value_t = 500)]
    max_events: usize,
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
    /// Reject fixed events whose median opposite-sign residual share exceeds this limit
    #[arg(long)]
    max_opposite_share: Option<f64>,
    /// Also save every full science and difference image
    #[arg(long)]
    save_frames: bool,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum PhotArg {
    Aperture,
    Psf,
}

impl From<PhotArg> for streaming::PhotMode {
    fn from(v: PhotArg) -> Self {
        match v {
            PhotArg::Aperture => streaming::PhotMode::Aperture,
            PhotArg::Psf => streaming::PhotMode::Psf,
        }
    }
}

#[derive(Args)]
struct BuildRef {
    /// Roman level 2 (.asdf) images of one field, detector and filter
    #[arg(required = true)]
    images: Vec<PathBuf>,
    /// Output directory for the reusable reference model
    #[arg(long)]
    out: PathBuf,
    /// Optional scratch directory when the selected reference frames exceed 256 MiB in memory (defaults to a temporary folder inside --out)
    #[arg(long)]
    work: Option<PathBuf>,
    /// Maximum stratified images used to fit the dither-phase model (0 uses all usable images)
    #[arg(long, default_value_t = 200)]
    max_ref_images: usize,
    /// Degree of the polynomial in the dither phase. Chosen from the number of images by default
    #[arg(long)]
    degree: Option<usize>,
    /// Aperture, inner and outer annulus radius in pixels
    #[arg(long, value_delimiter = ',')]
    radii: Vec<f64>,
    /// Significance a reference star needs
    #[arg(long, default_value_t = 30.0)]
    star_threshold: f64,
    /// Optional cap on reference stars (unbounded by default)
    #[arg(long)]
    max_stars: Option<usize>,
    /// Photometry mode for catalog stars (`aperture` or crowded-field simultaneous `psf`)
    #[arg(long, value_enum, default_value_t = PhotArg::Aperture)]
    phot: PhotArg,
    /// Add artificial stars to the images first, to test recovery
    #[arg(long)]
    inject: Option<PathBuf>,
}

#[derive(Args)]
struct Subtract {
    /// Roman level 2 (.asdf) images to subtract against --ref-model
    #[arg(required = true)]
    images: Vec<PathBuf>,
    /// Reference model directory created by `diffphot build-ref` (must differ from --out)
    #[arg(long)]
    ref_model: PathBuf,
    /// Name of the data set, saved with the results
    #[arg(long)]
    dataset: String,
    #[arg(long)]
    out: PathBuf,
    /// Optional temporary directory for sharded star-photometry transposition (defaults to a temporary folder inside --out; emptied afterwards)
    #[arg(long)]
    work: Option<PathBuf>,
    /// Exposures processed concurrently per streaming batch (defaults to thread count clamped to 4..=16)
    #[arg(long)]
    batch_size: Option<usize>,
    /// Significance a single-image detection needs
    #[arg(long, default_value_t = 5.5)]
    threshold: f64,
    /// Images an event must be detected in
    #[arg(long, default_value_t = 3)]
    min_detections: usize,
    /// Look for moving objects with speeds in this range, pixels per hour: 3,60
    #[arg(long, value_delimiter = ',')]
    moving: Vec<f64>,
    /// Most stationary events to save (0 for unlimited). Moving objects are always kept; each saves its cutouts from every image
    #[arg(long, default_value_t = 500)]
    max_events: usize,
    /// Half-width in pixels of event cutouts (20 gives 41 x 41 stamps)
    #[arg(long, default_value_t = 20)]
    cutout_half: usize,
    /// Photometry mode for catalog stars (`aperture` or crowded-field simultaneous `psf`)
    #[arg(long, value_enum, default_value_t = PhotArg::Aperture)]
    phot: PhotArg,
    /// Add artificial stars to the images first, to test recovery
    #[arg(long)]
    inject: Option<PathBuf>,
    /// Reject fixed events whose median opposite-sign residual share exceeds this limit
    #[arg(long)]
    max_opposite_share: Option<f64>,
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

fn parse_radii(v: &[f64]) -> Result<Option<Radii>> {
    match v {
        [] => Ok(None),
        [ap, inner, outer] => {
            ensure!(0.0 < *ap && ap <= inner && inner < outer, "--radii must increase");
            Ok(Some(Radii { ap: *ap, inner: *inner, outer: *outer }))
        }
        _ => bail!("--radii needs three numbers"),
    }
}

fn parse_inject(path: &Option<PathBuf>) -> Result<Vec<pipeline::Fake>> {
    match path {
        None => Ok(Vec::new()),
        Some(p) => std::fs::read_to_string(p)
            .with_context(|| p.display().to_string())?
            .lines()
            .map(|l| {
                let v = l.split(',').map(|v| v.trim().parse::<f64>()).collect::<Result<Vec<_>, _>>()?;
                ensure!(v.len() == 5, "--inject needs five numbers on each line");
                Ok(pipeline::Fake { ra: v[0], dec: v[1], flux: v[2], start: v[3], end: v[4] })
            })
            .collect(),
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
        Command::Follow(a) => {
            let &[ra, dec] = &a.near[..] else { bail!("--near needs RA and Dec") };
            let n = follow::follow(&follow::FollowConfig {
                program: a.program,
                prefix: a.prefix,
                detector: a.detector,
                filter: a.filter,
                near: (ra, dec),
                out: a.out,
                ref_images: a.ref_images,
                batch: a.batch,
                limit: a.limit,
                max_events: a.max_events,
            })?;
            eprintln!("{n} images measured in {:.1?}", start.elapsed());
        }
        Command::Join { dir } => {
            let (stars, images) = follow::join(&dir)?;
            eprintln!("{stars} stars x {images} images in {} after {:.1?}", dir.join("flux.parquet").display(), start.elapsed());
        }
        Command::Run(a) => {
            let radii = parse_radii(&a.radii)?;
            let region = match a.region[..] {
                [] => None,
                [ra, dec, w] => Some((ra, dec, w as usize)),
                _ => bail!("--region needs RA, Dec and a width"),
            };
            let fakes = parse_inject(&a.inject)?;
            let base = a.work.unwrap_or_else(std::env::temp_dir);
            // RAII directory guard ensures temporary scratch is removed on error or panic.
            let work = pipeline::TempDir::create(&base, "diffphot")?;
            if let Some(limit) = a.max_opposite_share {
                ensure!(limit.is_finite() && limit >= 0.0, "--max-opposite-share must be finite and non-negative");
            }
            pipeline::run(&pipeline::Config {
                dataset: a.dataset,
                inputs: a.images,
                reference: a.reference,
                region,
                out: a.out,
                work: work.path().to_path_buf(),
                degree: a.degree,
                radii,
                threshold: a.threshold,
                star_threshold: a.star_threshold,
                max_stars: a.max_stars,
                max_events: a.max_events,
                min_detections: a.min_detections,
                rate: pair(&a.moving, "--moving")?,
                save_frames: a.save_frames,
                max_opposite_share: a.max_opposite_share,
                inject: fakes,
            })?;
            eprintln!("finished in {:.1?}", start.elapsed());
        }
        Command::BuildRef(a) => {
            streaming::build_ref(&streaming::BuildRefConfig {
                inputs: a.images,
                out: a.out,
                work: a.work,
                max_ref_images: a.max_ref_images,
                degree: a.degree,
                radii: parse_radii(&a.radii)?,
                star_threshold: a.star_threshold,
                max_stars: a.max_stars,
                phot_mode: a.phot.into(),
                inject: parse_inject(&a.inject)?,
            })?;
            eprintln!("finished in {:.1?}", start.elapsed());
        }
        Command::Subtract(a) => {
            if let Some(limit) = a.max_opposite_share {
                ensure!(limit.is_finite() && limit >= 0.0, "--max-opposite-share must be finite and non-negative");
            }
            streaming::subtract(&streaming::SubtractConfig {
                dataset: a.dataset,
                inputs: a.images,
                ref_model: a.ref_model,
                out: a.out,
                work: a.work,
                batch_size: a.batch_size,
                threshold: a.threshold,
                min_detections: a.min_detections,
                rate: pair(&a.moving, "--moving")?,
                max_events: (a.max_events > 0).then_some(a.max_events),
                save_frames: a.save_frames,
                max_opposite_share: a.max_opposite_share,
                cutout_half: a.cutout_half,
                phot_mode: a.phot.into(),
                inject: parse_inject(&a.inject)?,
            })?;
            eprintln!("finished in {:.1?}", start.elapsed());
        }
    }
    Ok(())
}
