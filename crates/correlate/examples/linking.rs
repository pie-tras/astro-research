//! Blind linking on simulated Roman seasons: what is found, and how many chance groups appear.
//! Arguments: false dips in the field, side of the field in degrees, bodies per size, shuffled copies.
use correlate::link::{Options, chance_scores, link};
use correlate::rng::Rng;
use correlate::sim;
use std::time::Instant;

fn main() {
    let arg = |i: usize, d: f64| std::env::args().nth(i).map_or(d, |a| a.parse().unwrap());
    let (count, side, bodies, rounds) = (arg(1, 5000.0) as usize, arg(2, 1.3), arg(3, 20.0) as usize, arg(4, 5.0) as usize);
    let mut rng = Rng::new(11);
    let t = sim::season_middle();
    println!("{count} false dips over {side} x {side} degrees and 72 days");
    let noise = sim::noise(&mut rng, t, 72.0, side, count, 1_000_000);
    let opt = Options { min_members: 4, ..Options::default() };
    let start = Instant::now();
    let chance = chance_scores(&noise, &opt, rounds, 100);
    println!("one search: {:.1} s", start.elapsed().as_secs_f64() / rounds as f64);
    for n in 4..=8 {
        println!("  chance groups with {n} or more: {:.2} per search", chance.iter().filter(|c| c.1 >= n).count() as f64 / rounds as f64);
    }
    println!("{:>9} {:>6} {:>6} | {:>10} {:>10} {:>9} {:>9}", "diameter", "au", "dips", "with 6+", "found 6+", "of theirs", "false in");
    for (diameter, au) in [(200.0, 42.0), (400.0, 42.0), (800.0, 42.0), (1000.0, 100.0), (2000.0, 100.0), (2000.0, 300.0), (2000.0, 600.0)] {
        let (mut all, mut enough, mut found, mut own, mut wrong) = (0, 0, 0, 0.0, 0);
        for _ in 0..bodies {
            let orbit = sim::orbit(&mut rng, t, au);
            let mut s = sim::dips(&mut rng, &orbit, 0.5 * diameter, 72.0, 5.0, 0);
            let n = s.len();
            all += n;
            s.extend(&noise);
            let groups = link(&s, &Options { min_members: 6, ..opt });
            let best = groups.iter().map(|g| (g.members.iter().filter(|&&i| i < n).count(), g.members.len())).max().unwrap_or((0, 0));
            if n >= 6 {
                enough += 1;
                if best.0 >= 6 {
                    found += 1;
                    own += best.0 as f64 / n as f64;
                    wrong += best.1 - best.0;
                }
            }
        }
        println!(
            "{diameter:>6} km {au:>6} {:>6.1} | {enough:>10} {found:>10} {:>8.0}% {:>9}",
            all as f64 / bodies as f64,
            100.0 * own / (found as f64).max(1.0),
            wrong
        );
    }
}
