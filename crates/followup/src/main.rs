use anyhow::{Result, ensure};
use clap::{Parser, Subcommand};
use followup::{hubble, jwst};
use photdata::schema::Table;
use photdata::store::{Origin, Store};
use photdata::{column, coverage, sky};
use std::collections::BTreeMap;
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

/// Hubble and JWST measurements of places and events found elsewhere, written to the common photometry tables
#[derive(Parser)]
#[command(version)]
struct Cli {
    /// Directory that holds the common photometry tables
    #[arg(long, short, global = true, default_value = "data/store")]
    store: PathBuf,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Save where and when each public Hubble visit looked. Takes a few minutes, once
    IndexHubble {
        /// Only programs whose code starts with this, such as `j8q6`
        #[arg(long, default_value = "")]
        code: String,
    },
    /// Light curves of the stars around a place, from the catalogues of Hubble visits
    Hubble {
        #[arg(long)]
        ra: f64,
        #[arg(long, allow_negative_numbers = true)]
        dec: f64,
        /// arcsec
        #[arg(long, default_value_t = 30.0)]
        radius: f64,
        /// Only these, such as ACS_WFC_F814W
        #[arg(long)]
        band: Vec<String>,
        /// Fewest visits in which a star has to be seen
        #[arg(long, default_value_t = 3)]
        least: usize,
        #[arg(long)]
        section: String,
    },
    /// JWST's light curves of planets and other time series
    Jwst {
        /// Program number; all without it
        #[arg(long)]
        program: Option<u32>,
        #[arg(long)]
        section: Option<String>,
    },
    /// List the Hubble visits and JWST series that looked at the events of a dataset
    Events {
        #[arg(long)]
        dataset: String,
    },
}

fn main() -> Result<()> {
    let start = Instant::now();
    let cli = Cli::parse();
    let store = Store::new(&cli.store);
    let put = |t: Table, dataset: &str, section: &str, more: Vec<(String, String)>, b: &arrow::array::RecordBatch| -> Result<()> {
        let o = Origin { dataset: dataset.into(), section: section.into(), software: format!("followup {}", env!("CARGO_PKG_VERSION")), more };
        store.write(t, &o, b)?;
        eprintln!("{:>10} {}", b.num_rows(), t.name());
        Ok(())
    };
    match cli.command {
        Command::IndexHubble { code } => {
            let (v, bad) = hubble::index(&code)?;
            ensure!(!v.is_empty(), "no Hubble catalogues found");
            eprintln!("{bad} catalogues without a usable place or time left out");
            put(Table::Exposures, hubble::DATASET, hubble::INDEX, Vec::new(), &hubble::exposures(&v)?)?;
        }
        Command::Hubble { ra, dec, radius, band, least, section } => {
            let mut found = hubble::near(&hubble::load(&store)?, ra, dec, radius / 3600.0);
            found.retain(|b, _| band.is_empty() || band.contains(b));
            let mut out = Vec::new();
            let mut inputs = Vec::new();
            for (b, v) in found.into_iter().filter(|f| f.1.len() >= least.max(1)) {
                let stars = hubble::fetch(&v, ra, dec, radius / 3600.0)?;
                // Visits that turn out not to cover the place are no evidence of anything.
                let (v, stars): (Vec<_>, Vec<_>) = v.into_iter().zip(stars).filter(|s| !s.1.ra.is_empty()).unzip();
                let j = hubble::join(&v.iter().map(|v| v.exposure_s).collect::<Vec<_>>(), &stars, least);
                let lost = j.shift.iter().filter(|s| s.is_none()).count();
                eprintln!("{b}: {} visits, {lost} could not be lined up, {} stars, {:.1}% added to the errors", v.len(), j.ra.len(), j.extra * 100.0);
                if !j.ra.is_empty() {
                    inputs.extend(v.iter().map(|v| v.key.clone()));
                    out.push((b, v, j));
                }
            }
            ensure!(!out.is_empty(), "no star was seen in {least} visits there");
            for (t, b) in hubble::tables(&out)? {
                put(t, hubble::DATASET, &section, vec![("inputs".into(), inputs.join(","))], &b)?;
            }
        }
        Command::Jwst { program, section } => {
            let f = jwst::fetch(program)?;
            let mut why: BTreeMap<&str, usize> = BTreeMap::new();
            f.left_out.iter().for_each(|l| *why.entry(&l.1).or_default() += 1);
            why.iter().for_each(|(w, n)| eprintln!("{n} files left out: {w}"));
            ensure!(!f.series.is_empty(), "no light curves found");
            let section = section.unwrap_or_else(|| program.map_or("all".into(), |p| p.to_string()));
            for (t, b) in jwst::tables(&f.series)? {
                put(t, jwst::DATASET, &section, Vec::new(), &b)?;
            }
        }
        Command::Events { dataset } => {
            let mut looks = coverage::exposures(&store, Some(hubble::DATASET))?;
            looks.extend(coverage::exposures(&store, Some(jwst::DATASET))?);
            ensure!(!looks.is_empty(), "no Hubble index or JWST series in the store");
            // By cell, so that a long list of events does not meet a long list of visits one by one.
            const ORDER: u8 = 9;
            let mut by_cell: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
            for (i, e) in looks.iter().enumerate() {
                let mut c: Vec<i64> = e
                    .cells
                    .iter()
                    .flat_map(|&c| {
                        let (o, p) = sky::from_nuniq(c);
                        if o >= ORDER { (p >> (2 * (o - ORDER)))..(p >> (2 * (o - ORDER))) + 1 } else { p << (2 * (ORDER - o))..(p + 1) << (2 * (ORDER - o)) }
                    })
                    .collect();
                c.sort_unstable();
                c.dedup();
                c.into_iter().for_each(|c| by_cell.entry(c).or_default().push(i));
            }
            let mut out = std::io::BufWriter::new(std::io::stdout().lock());
            writeln!(out, "event_id,kind,ra,dec,telescope,band,looks,days_to_nearest")?;
            let (mut seen, mut all) = (0, 0);
            for b in store.read(Table::Events, Some(&dataset), &["event_id", "kind", "ra", "dec", "time_peak", "vet_status"], None)? {
                let (id, kind, vet) = (column::ids(&b, "event_id")?, column::texts(&b, "kind")?, column::texts(&b, "vet_status")?);
                let (ra, dec, t) = (column::numbers(&b, "ra")?, column::numbers(&b, "dec")?, column::numbers(&b, "time_peak")?);
                for i in (0..id.len()).filter(|&i| vet[i].as_deref() != Some("reject")) {
                    all += 1;
                    let place = sky::healpix29(ra[i], dec[i]);
                    let mut per: BTreeMap<(&str, &str), (usize, f64)> = BTreeMap::new();
                    for e in by_cell.get(&(place >> (2 * (29 - ORDER)))).into_iter().flatten().map(|&e| &looks[e]).filter(|e| e.covers(ra[i], dec[i])) {
                        let p = per.entry((&e.dataset, &e.band)).or_insert((0, f64::INFINITY));
                        p.0 += 1;
                        if (e.time - t[i]).abs() < p.1.abs() {
                            p.1 = e.time - t[i];
                        }
                    }
                    seen += usize::from(!per.is_empty());
                    for ((d, band), (n, near)) in per {
                        writeln!(out, "{},{},{:.6},{:.6},{d},{band},{n},{near:.3}", id[i], kind[i].as_deref().unwrap_or(""), ra[i], dec[i])?;
                    }
                }
            }
            eprintln!("{seen} of {all} events lie where Hubble or JWST looked");
        }
    }
    eprintln!("finished in {:.1?}", start.elapsed());
    Ok(())
}
