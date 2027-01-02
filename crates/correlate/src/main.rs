use anyhow::{Context, Result, ensure};
use clap::{Args, Parser, Subcommand, ValueEnum};
use correlate::ades::{self, AdesContext, AdesObservation};
use correlate::heliolinc::{self, HelioLincOptions, TrackletOptions};
use correlate::lens::Source;
use correlate::link::Sighting;
use correlate::orbit::{Orbit, direction, norm};
use correlate::tables::{self, Circle, Input, MemberRow, Row};
use correlate::{AU_KM, link, track};
use photdata::column::{flags, ids, integers, numbers, truths};
use photdata::coverage;
use photdata::id;
use photdata::schema::Table;
use photdata::store::Store;
use serde_json::json;
use std::collections::HashMap;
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
    /// Link moving detections across weeks via HelioLinC curved-orbit clustering
    Heliolinc {
        #[arg(long)]
        dataset: String,
        /// Only within this circle: ra, dec and radius in degrees
        #[arg(long, num_args = 3, allow_negative_numbers = true)]
        circle: Option<Vec<f64>>,
        /// Error of the position of a bright detection where the table has none, mas
        #[arg(long, default_value_t = 5.0)]
        sigma: f64,
        /// Added to it in squares after dividing by the significance, mas
        #[arg(long, default_value_t = 60.0)]
        blur: f64,
        /// Nearest and farthest heliocentric distance hypothesis, au
        #[arg(long, default_value_t = 25.0)]
        near: f64,
        #[arg(long, default_value_t = 150.0)]
        far: f64,
        /// Minimum distinct-epoch tracklets in a cluster
        #[arg(long, default_value_t = 3)]
        min_tracklets: usize,
        /// Minimum unique detections in a cluster
        #[arg(long, default_value_t = 6)]
        min_detections: usize,
        /// Minimum and maximum tracklet endpoint separation, days
        #[arg(long, default_value_t = 0.005)]
        min_dt: f64,
        #[arg(long, default_value_t = 0.5)]
        max_dt: f64,
        /// Minimum and maximum tracklet angular rate, arcsec/hr
        #[arg(long, default_value_t = 0.2)]
        min_rate: f64,
        #[arg(long, default_value_t = 15.0)]
        max_rate: f64,
        /// Spatial clustering radius at reference epoch, au
        #[arg(long, default_value_t = 0.025)]
        cluster_radius: f64,
        /// Velocity consistency radius at reference epoch, au/day
        #[arg(long, default_value_t = 0.0015)]
        cluster_vel: f64,
        /// Maximum reduced chi-squared of the fitted Keplerian orbit
        #[arg(long, default_value_t = 5.0)]
        max_chi2_red: f64,
    },
    /// Write a stored link's detections as a draft report for the Minor Planet Center (ADES 2022). Sends nothing
    Ades {
        /// Identifier of the link in `links`
        #[arg(long)]
        link: i64,
        /// Output format: `psv` or `xml`
        #[arg(long, default_value = "psv")]
        format: String,
        /// MPC observatory code. Left out, it is 289 for datasets of the Roman Space Telescope
        #[arg(long)]
        stn: Option<String>,
        /// Initials and surname of whoever sends the report
        #[arg(long, default_value = "FILL IN")]
        submitter: String,
        /// Who took the images
        #[arg(long, default_value = "FILL IN")]
        observers: String,
        /// Who measured them
        #[arg(long, default_value = "FILL IN")]
        measurers: String,
        /// Design, aperture in metres and detector. Left out, it is filled in for Roman
        #[arg(long, num_args = 3, value_names = ["DESIGN", "APERTURE", "DETECTOR"])]
        telescope: Option<Vec<String>>,
        /// Catalog of the stars that the positions are tied to, in the center's spelling, such as Gaia3
        #[arg(long, default_value = "UNK")]
        catalog: String,
        /// Name of the object in the report: up to 8 letters, digits, `.` or `_`
        #[arg(long, default_value = "TRK0001")]
        trk_sub: String,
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

fn read_detection_sightings(
    store: &Store,
    dataset: &str,
    circle: Option<Circle>,
    sigma_mas: f64,
    blur_mas: f64,
) -> Result<(Vec<Sighting>, Vec<MemberRow>, usize)> {
    let exposures = coverage::exposures(store, Some(dataset))?;
    let by_id: HashMap<i64, &coverage::Exposure> = exposures.iter().map(|e| (e.exposure_id, e)).collect();
    let mut sightings = Vec::new();
    let mut rows = Vec::new();
    let mut no_observer = 0usize;

    for b in store.read(Table::Detections, Some(dataset), &["exposure_id", "event_id", "snr", "forced", "flag", "time", "ra", "dec", "ra_err", "dec_err"], None)? {
        let (exposure, event, forced, flag) = (ids(&b, "exposure_id")?, integers(&b, "event_id")?, truths(&b, "forced")?, flags(&b, "flag")?);
        let (snr, t, ra, dec, era, edec) = (numbers(&b, "snr")?, numbers(&b, "time")?, numbers(&b, "ra")?, numbers(&b, "dec")?, numbers(&b, "ra_err")?, numbers(&b, "dec_err")?);
        for i in 0..exposure.len() {
            if forced[i] || flag[i] != 0 || snr[i] <= 0.0 || event[i].is_some() {
                continue;
            }
            if circle.is_some_and(|c| photdata::sky::separation(c.ra, c.dec, ra[i], dec[i]) > c.radius) {
                continue;
            }
            let Some(e) = by_id.get(&exposure[i]).copied().filter(|e| e.observer[0].is_finite()) else {
                no_observer += 1;
                continue;
            };
            let given = ((era[i].powi(2) + edec[i].powi(2)) / 2.0).sqrt();
            let sigma = if given > 0.0 { given } else { sigma_mas.hypot(blur_mas / snr[i]) };
            let sigma_arcsec = sigma * 1e-3;
            sightings.push(Sighting { time: tables::at_telescope(e, direction(ra[i], dec[i])), ra: ra[i], dec: dec[i], sigma_mas: sigma, observer: e.observer, source: None });
            rows.push(MemberRow {
                event_id: event[i],
                dataset: Some(dataset.into()),
                source_id: None,
                exposure_id: Some(exposure[i]),
                time: t[i],
                ra: ra[i],
                dec: dec[i],
                residual: f64::NAN,
                weight: 1.0 / (sigma_arcsec * sigma_arcsec),
            });
        }
    }
    Ok((sightings, rows, no_observer))
}

/// What the `ades` command was told about the report, apart from the link.
struct Report {
    stn: Option<String>,
    submitter: String,
    observers: String,
    measurers: String,
    telescope: Option<Vec<String>>,
    catalog: String,
    trk_sub: String,
}

/// Position of a telescope from the centre of the Earth, km, or None for one on the ground.
fn from_earth(observer: [f64; 3], time: f64) -> Result<Option<[f64; 3]>> {
    let earth = correlate::observer::earth(time).with_context(|| format!("no position of the Earth on day {time:.1}; extend python/observers.py"))?;
    let km: [f64; 3] = std::array::from_fn(|k| (observer[k] - earth[k]) * AU_KM);
    // The Earth's radius plus the error of the table. The report gives a place only for telescopes in space.
    Ok((norm(km) > 6_378.0 + 60.0).then_some(km))
}

fn export_ades(store: &Store, link_id: i64, format: &str, report: &Report) -> Result<String> {
    let row = tables::read(store)?.into_iter().find(|l| l.link_id == link_id).with_context(|| format!("link {link_id} not found in store"))?;
    let is_heliolinc = row.params.get("method").and_then(|v| v.as_str()) == Some("heliolinc");
    let roman = row.members.iter().all(|m| m.dataset.as_deref().is_some_and(|d| d.split('_').next() == Some("roman")));
    let stn = match &report.stn {
        Some(s) => s.clone(),
        None if roman => "289".into(),
        None => anyhow::bail!("give the telescope's MPC observatory code with --stn"),
    };
    let (telescope_design, aperture, detector) = match report.telescope.as_deref() {
        Some([design, aperture, detector]) => (design.clone(), aperture.parse().context("the aperture must be a number of metres")?, detector.clone()),
        None if stn == "289" => ("Three-mirror anastigmat".into(), 2.4, "HgCdTe".into()),
        _ => anyhow::bail!("describe the telescope with --telescope DESIGN APERTURE DETECTOR"),
    };
    let context = AdesContext {
        stn: stn.clone(),
        submitter: report.submitter.clone(),
        observers: report.observers.clone(),
        measurers: report.measurers.clone(),
        telescope_design,
        aperture,
        detector,
    };
    let mut exp_cache: HashMap<String, HashMap<i64, coverage::Exposure>> = HashMap::new();
    let mut obs = Vec::with_capacity(row.members.len());

    for m in &row.members {
        let exp = match (m.dataset.as_deref(), m.exposure_id) {
            (Some(ds), Some(eid)) => {
                if !exp_cache.contains_key(ds) {
                    let map = coverage::exposures(store, Some(ds))?.into_iter().map(|e| (e.exposure_id, e)).collect();
                    exp_cache.insert(ds.to_string(), map);
                }
                exp_cache.get(ds).and_then(|map| map.get(&eid))
            }
            _ => None,
        };
        let (obs_time_utc, observer_km, filter) = match exp {
            Some(e) if e.observer.iter().all(|v| v.is_finite()) => (
                ades::tdb_to_iso_utc(tables::at_telescope(e, direction(m.ra, m.dec))),
                from_earth(e.observer, tables::at_telescope(e, direction(m.ra, m.dec)))?,
                (!e.band.is_empty()).then(|| e.band.clone()),
            ),
            Some(e) => (ades::tdb_to_iso_utc(m.time), None, (!e.band.is_empty()).then(|| e.band.clone())),
            None => (ades::tdb_to_iso_utc(m.time), None, None),
        };
        ensure!(observer_km.is_some() || stn != "289", "the tables do not say where Roman was at {obs_time_utc}");
        let rms = (is_heliolinc && m.weight > 0.0 && m.weight.is_finite()).then(|| 1.0 / m.weight.sqrt());
        obs.push(AdesObservation {
            perm_id: None,
            prov_id: None,
            trk_sub: report.trk_sub.clone(),
            // Roman's infrared detectors are read out like CMOS chips.
            mode: if stn == "289" { "CMO" } else { "CCD" }.into(),
            stn: stn.clone(),
            obs_time_utc,
            ra: m.ra,
            dec: m.dec,
            rms_ra: rms,
            rms_dec: rms,
            ast_cat: report.catalog.clone(),
            mag: None,
            rms_mag: None,
            band: None,
            observer_km,
            remarks: filter,
        });
    }

    match format {
        "psv" => ades::format_psv(&context, &obs),
        "xml" => ades::format_xml(&context, &obs),
        other => anyhow::bail!("unsupported ADES format `{other}`; expected `psv` or `xml`"),
    }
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
        Command::Heliolinc {
            dataset,
            circle,
            sigma,
            blur,
            near,
            far,
            min_tracklets,
            min_detections,
            min_dt,
            max_dt,
            min_rate,
            max_rate,
            cluster_radius,
            cluster_vel,
            max_chi2_red,
        } => {
            ensure!(near >= 1.0 && far >= near, "distances must satisfy 1.0 <= near <= far");
            let circle = circle.map(|c| Circle { ra: c[0], dec: c[1], radius: c[2] });
            let (sightings, member_rows, no_observer) = read_detection_sightings(&store, &dataset, circle, sigma, blur)?;
            println!("{} sightings", sightings.len());
            if no_observer > 0 {
                println!("left out {no_observer} whose telescope position is not in the tables");
            }
            let opt = HelioLincOptions {
                tracklet: TrackletOptions {
                    min_dt,
                    max_dt,
                    min_rate_arcsec_hr: min_rate,
                    max_rate_arcsec_hr: max_rate,
                    ..Default::default()
                },
                r_grid_au: heliolinc::log_r_grid(near, far, 1.06),
                cluster_radius_au: cluster_radius,
                cluster_vel_au_day: cluster_vel,
                min_tracklets,
                min_detections,
                max_chi2_red,
                ..Default::default()
            };
            let (first, last) = sightings.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), s| (a.min(s.time), b.max(s.time)));
            let needed = heliolinc::needed_span_days(&opt);
            if last - first < needed {
                println!("the sightings cover {:.2} days; {min_tracklets} separate epochs need at least {needed:.2}, so nothing can be linked", last - first);
            }
            let clusters = heliolinc::link_heliolinc(&sightings, &opt);
            let out: Vec<Row> = clusters
                .into_iter()
                .map(|c| {
                    let members: Vec<MemberRow> = c
                        .members
                        .iter()
                        .map(|&i| {
                            let s = &sightings[i];
                            let plane = correlate::orbit::Plane::new(s.ra, s.dec);
                            let d = c.orbit.seen_from(s.observer, s.time);
                            let p = plane.project(d);
                            let res_mas = p[0].hypot(p[1]) / correlate::MAS;
                            MemberRow { residual: res_mas, ..member_rows[i].clone() }
                        })
                        .collect();
                    let keys: Vec<i64> = members.iter().map(|m| id::hash(&format!("{}|{:.6}|{:.6}", m.exposure_id.unwrap_or(0), m.ra, m.dec))).collect();
                    let (a, e, tilt) = c.orbit.shape();
                    Row {
                        link_id: id::link("moving_object", &keys),
                        hypothesis: "moving_object".into(),
                        score: members.len() as f64 - 0.5 * c.chi2_red,
                        expected_false: f64::NAN,
                        orbit: Some(c.orbit),
                        params: json!({
                            "method": "heliolinc",
                            "cov_upper": c.cov_upper,
                            "arc_days": c.arc_days,
                            "rms_mas": c.rms_mas,
                            "chi2": c.chi2,
                            "chi2_red": c.chi2_red,
                            "free": (2 * members.len()).saturating_sub(6),
                            "n_tracklets": c.n_tracklets,
                            "a_au": a,
                            "e": e,
                            "tilt_deg": tilt,
                            "distance_au": norm(c.orbit.r),
                            "seed_r_au": c.seed_hypothesis.r_au,
                            "seed_r_dot_au_day": c.seed_hypothesis.r_dot_au_day,
                            "searched": sightings.len(),
                        }),
                        members,
                    }
                })
                .collect();
            (format!("heliolinc-{dataset}"), out)
        }
        Command::Ades { link, format, stn, submitter, observers, measurers, telescope, catalog, trk_sub } => {
            let report = Report { stn, submitter, observers, measurers, telescope, catalog, trk_sub };
            let text = export_ades(&store, link, &format, &report)?;
            print!("{text}");
            return Ok(());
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
