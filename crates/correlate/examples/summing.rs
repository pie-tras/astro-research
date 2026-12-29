//! Targeted sums on simulated Roman seasons. Arguments: bodies per size, error of star positions (mas), 1 to add the body's own light.
use correlate::rng::Rng;
use correlate::sim;
use correlate::track::{Options, sum};
use std::time::Instant;

fn main() {
    let arg = |i: usize, d: f64| std::env::args().nth(i).map_or(d, |a| a.parse().unwrap());
    let (bodies, error, glow) = (arg(1, 5.0) as usize, arg(2, 0.3), arg(3, 1.0) > 0.0);
    let t = sim::season_middle();
    println!("star positions good to {error} mas, own light {glow}");
    println!("{:>8} {:>7} {:>7} {:>9} {:>10} {:>9} {:>8} {:>10}", "diameter", "crossed", "ideal", "score", "above all", "worst", "seconds", "found size");
    println!("{:>8} {:>7} {:>7} {:>9} {:>10} {:>9} {:>8}", "", "mean", "sigma", "median", "side trk", "side trk", "each");
    for diameter in [30.0, 50.0, 100.0, 200.0] {
        let (mut crossed, mut ideal, mut scores, mut above, mut worst) = (0, vec![], vec![], 0, 0.0f64);
        let (mut seconds, mut sizes) = (0.0, vec![]);
        for i in 0..bodies {
            let mut rng = Rng::new(1000 + i as u64);
            let orbit = sim::orbit(&mut rng, t, 42.0);
            let s = sim::season(&mut rng, orbit, 0.5 * diameter, 72.0, 3.0, error, glow);
            let start = Instant::now();
            let opt = Options { controls: 40, ..Options::default() };
            let r = sum(&orbit, &s.exposures, &s.stars, &s.points, &opt).unwrap();
            seconds += start.elapsed().as_secs_f64();
            crossed += s.truth.len();
            let sigma = |star: usize| s.points[star][0].error;
            ideal.push(s.truth.iter().map(|&(star, _, h)| (h / sigma(star)).powi(2)).sum::<f64>().sqrt());
            scores.push(r.score);
            if r.score > r.controls[0] {
                above += 1;
                sizes.push(2.0 * r.radius_km);
            }
            worst = worst.max(r.controls[0]);
        }
        let middle = |v: &mut Vec<f64>| {
            v.sort_by(f64::total_cmp);
            v.get(v.len() / 2).copied().unwrap_or(f64::NAN)
        };
        let n = bodies as f64;
        println!(
            "{diameter:>5} km {:>7.1} {:>7.1} {:>9.1} {:>9.0}% {:>9.1} {:>8.2} {:>7.0} km",
            crossed as f64 / n, middle(&mut ideal), middle(&mut scores), 100.0 * above as f64 / n, worst, seconds / n, middle(&mut sizes)
        );
    }
}
