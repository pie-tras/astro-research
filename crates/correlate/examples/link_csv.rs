//! Links sightings from a CSV, without the common tables. `python/roman_movers.py` uses it.
//!
//! link_csv SIGHTINGS NEAR FAR MEMBERS SHUFFLES [EXPOSURES]
//!
//! SIGHTINGS has no header: time (days), RA, Dec (degrees), error (mas), observer x, y, z (au, barycentric). Prints one
//! group per line: score, chi-squared, distance, its error, semi-major axis, eccentricity, tilt, and the line numbers of
//! its members. EXPOSURES holds time and observer x, y, z. With it, the place of every group in every exposure goes to
//! EXPOSURES.places as group, exposure, RA, Dec.

use anyhow::{Context, Result, ensure};
use correlate::link::{Options, Sighting, chance_scores, link};
use correlate::orbit::{norm, ra_dec};
use std::fmt::Write;

fn rows<const N: usize>(path: &str) -> Result<Vec<[f64; N]>> {
    let text = std::fs::read_to_string(path).with_context(|| path.to_string())?;
    let row = |l: &str| -> Result<[f64; N]> {
        let v = l.split(',').map(str::parse).collect::<Result<Vec<f64>, _>>().with_context(|| l.to_string())?;
        v.try_into().ok().with_context(|| format!("need {N} columns: {l}"))
    };
    text.lines().map(row).collect()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    ensure!(a.len() >= 6, "usage: link_csv SIGHTINGS NEAR FAR MEMBERS SHUFFLES [EXPOSURES]");
    let list: Vec<Sighting> = rows::<7>(&a[1])?
        .into_iter()
        .map(|[time, ra, dec, sigma_mas, x, y, z]| Sighting { time, ra, dec, sigma_mas, observer: [x, y, z], source: None })
        .collect();
    // Tuned for a field that is scanned about twice a day for five days.
    let near: f64 = a[2].parse()?;
    let (first_gap, second_gap) = if near < 28.0 { (0.6, 1.2) } else { (1.2, 3.0) };
    let opt = Options { near, far: a[3].parse()?, min_members: a[4].parse()?, first_gap, second_gap, least_gap: 0.05, ..Default::default() };
    let groups = link(&list, &opt);
    for g in &groups {
        let (axis, e, tilt) = g.orbit.shape();
        let members: Vec<String> = g.members.iter().map(usize::to_string).collect();
        println!("{:.2},{:.3},{:.2},{:.2},{axis:.2},{e:.3},{tilt:.2},{}", g.score, g.chi2, norm(g.orbit.r), g.distance_err, members.join(" "));
    }
    let rounds: usize = a[5].parse()?;
    if rounds > 0 {
        eprintln!("{} groups in {rounds} searches of shuffled data", chance_scores(&list, &opt, rounds, 1).len());
    }
    if let Some(path) = a.get(6) {
        let mut out = String::new();
        for (k, [time, x, y, z]) in rows::<4>(path)?.into_iter().enumerate() {
            for (i, g) in groups.iter().enumerate() {
                let (ra, dec) = ra_dec(g.orbit.seen_from([x, y, z], time));
                writeln!(out, "{i},{k},{ra:.8},{dec:.8}")?;
            }
        }
        std::fs::write(format!("{path}.places"), out)?;
    }
    Ok(())
}
