use anyhow::{Context, Result, ensure};
use clap::{Args, Parser, Subcommand, ValueEnum};
use correlate::lens::Source;
use correlate::orbit::{Orbit, norm};
use correlate::tables::{self, Circle, Input, Row};
use correlate::{link, track};
use photdata::store::Store;
use std::path::PathBuf;
use std::time::Instant;

/// Links events that one object caused, and writes them to the tables `links` and `link_members`.
#[derive(Parser)]
#[command(version)]
struct Cli {
    /// Directory that holds the common photometry tables
    #[arg(long, short, global = true, default_value = "data/store")]
    store: PathBuf,
    /// Name of the file to write; an earlier one of the same name is replaced
    #[arg(long, global = true)]
    section: Option<String>,
    #[command(subcommand)]
    command: Command,
}

#[derive(Clone, Copy, ValueEnum)]
enum From {
    Dips,
    Detections,
    Moving,
}

#[derive(Args)]
struct Search {
    /// What to link: `dips` of stars, single `detections` that nothing explains yet, or those and the parts of `moving` events
    #[arg(long, value_enum)]
    from: From,
    /// Only within this circle: ra, dec and radius in degrees
    #[arg(long, num_args = 3, allow_negative_numbers = true)]
    circle: Option<Vec<f64>>,
    /// Error of the position of a bright detection where the table has none, mas
    #[arg(long, default_value_t = 5.0)]
    sigma: f64,
    /// Added to it in squares after dividing by the significance, mas. About the blur of the telescope
    #[arg(long, default_value_t = 60.0)]
    blur: f64,
    /// Nearest and farthest distance, au
    #[arg(long, default_value_t = 28.0)]
    near: f64,
    #[arg(long, default_value_t = 1000.0)]
    far: f64,
    #[arg(long, default_value_t = 6)]
    min_members: usize,
    /// Shortest and longest time between the events that start a group, days
    #[arg(long, default_value_t = 0.02)]
    least_gap: f64,
    #[arg(long, default_value_t = 6.0)]
    first_gap: f64,
    /// Searches of shuffled data, to count chance groups
    #[arg(long, default_value_t = 20)]
    shuffles: usize,
}

#[derive(Subcommand)]
enum Command {
    /// Find unknown orbits through dips or moving detections
    Orbits {
        #[arg(long)]
        dataset: String,
        #[command(flatten)]
        search: Search,
    },
    /// Add up the dips along the track of a known object
    Track {
        #[arg(long)]
        dataset: String,
        /// Name of the object
        #[arg(long)]
        name: String,
        /// Barycentric state, ICRS axes: time (TDB days since JD 2455197.5), x y z (au), vx vy vz (au/day)
        #[arg(long, num_args = 7, allow_negative_numbers = true, conflicts_with = "link", required_unless_present = "link")]
        state: Option<Vec<f64>>,
        /// Take the orbit of this link
        #[arg(long)]
        link: Option<i64>,
        /// Error of a star's position where the table has none, mas
        #[arg(long, default_value_t = 2.0)]
        sigma: f64,
        #[arg(long, default_value_t = 200)]
        side_tracks: usize,
    },
    /// Link events of one star seen by several telescopes
    Same {
        /// Largest separation of a match, arcsec
        #[arg(long, default_value_t = 0.3)]
        separation: f64,
    },
    /// Distance and mass from one lens seen by two telescopes
    Lenses {
        #[arg(long, default_value_t = 0.3)]
        separation: f64,
        /// Radius of the star on the sky and its error, micro-arcseconds
        #[arg(long, num_args = 2)]
        star_radius: Option<Vec<f64>>,
        #[arg(long, default_value_t = 8.0)]
        star_distance: f64,
        /// Slowest shadow accepted, km/s. This limits the time between the two peaks
        #[arg(long, default_value_t = 50.0)]
        slowest: f64,
    },
    /// List the links in the store
    List,
}

fn show(l: &Row) {
    let odds = if l.expected_false.is_finite() { format!("{:.3}", l.expected_false) } else { "-".into() };
    let at = l.orbit.map_or(String::new(), |o| format!("  {:.1} au", norm(o.r)));
    println!("{:>19}  {:<18} {:>3} events  score {:>8.1}  by chance {odds}{at}  {}", l.link_id, l.hypothesis, l.members.len(), l.score, l.params);
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    let store = Store::new(&cli.store);
    let start = Instant::now();
    let (name, rows) = match cli.command {
        Command::Orbits { dataset, search: s } => {
            let input = match s.from {
                From::Dips => Input::Dips,
                From::Detections => Input::Detections,
                From::Moving => Input::Moving,
            };
            ensure!(s.near >= 10.0 && s.far > s.near, "distances must run from at least 10 au upwards");
            let circle = s.circle.map(|c| Circle { ra: c[0], dec: c[1], radius: c[2] });
            let v = tables::sightings(&store, &dataset, input, circle, s.sigma, s.blur)?;
            println!("{} sightings", v.list.len());
            if v.no_observer > 0 {
                println!("left out {} whose telescope position is not in the tables", v.no_observer);
            }
            let wide = v.list.iter().any(|x| photdata::sky::separation(x.ra, x.dec, v.list[0].ra, v.list[0].dec) > 5.0);
            ensure!(!wide, "the sightings spread over more than 5 degrees; choose a part with --circle");
            let opt = link::Options { near: s.near, far: s.far, min_members: s.min_members, least_gap: s.least_gap, first_gap: s.first_gap, second_gap: 2.0 * s.first_gap, ..Default::default() };
            (format!("orbits-{dataset}"), tables::orbits(&v, input, &opt, s.shuffles))
        }
        Command::Track { dataset, name, state, link, sigma, side_tracks } => {
            let orbit = match (state, link) {
                (Some(s), _) => Orbit { time: s[0], r: [s[1], s[2], s[3]], v: [s[4], s[5], s[6]] },
                (None, Some(id)) => tables::read(&store)?.into_iter().find(|l| l.link_id == id).and_then(|l| l.orbit).context("no link with this number has an orbit")?,
                _ => unreachable!("clap asks for one of them"),
            };
            let opt = track::Options { controls: side_tracks, ..Default::default() };
            let (sum, row) = tables::known(&store, &dataset, &orbit, &name, sigma, &opt)?;
            println!("score {:.1}; best of {} side tracks {:.1}", sum.score, sum.controls.len(), sum.controls.first().unwrap_or(&f64::NAN));
            let safe: String = name.chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '-' }).collect();
            (format!("track-{dataset}-{safe}"), vec![row])
        }
        Command::Same { separation } => ("same".into(), tables::same_object(&store, separation)?),
        Command::Lenses { separation, star_radius, star_distance, slowest } => {
            let source = Source { ra: 0.0, dec: 0.0, radius_uas: star_radius.map(|r| (r[0], r[1])), distance_kpc: star_distance };
            let (rows, lost) = tables::lenses(&store, separation, &source, slowest)?;
            if lost > 0 {
                println!("left out {lost} pairs: the position of one telescope is not in the tables");
            }
            ("lenses".into(), rows)
        }
        Command::List => {
            tables::read(&store)?.iter().for_each(show);
            return Ok(());
        }
    };
    rows.iter().for_each(show);
    let section = cli.section.unwrap_or(name);
    let settings = std::env::args().skip(1).collect::<Vec<_>>().join(" ");
    tables::write(&store, &section, &settings, &rows)?;
    println!("{} links in {:.1} s, written to section {section}", rows.len(), start.elapsed().as_secs_f64());
    Ok(())
}
