//! Times the steps that decide how quickly an event appears, on a file the size of a Roman frame.
use eventview::image::{Image, auto_limits};
use std::{fs::File, io::Write, time::Instant};

fn main() -> anyhow::Result<()> {
    let n = 4088;
    let path = std::env::temp_dir().join(format!("eventview-timing-{}", std::process::id()));
    let bytes: Vec<u8> = (0..n * n).flat_map(|i| ((i % 977) as f32).to_be_bytes()).collect();
    File::create(&path)?.write_all(&bytes)?;
    let mut best = [f64::INFINITY; 3];
    for _ in 0..20 {
        let start = Instant::now();
        let image = Image::from_file(&File::open(&path)?, 0, n, n, true)?;
        let (_, _, near) = image.read_rect(1500, 1500, 512, 512);
        std::hint::black_box(auto_limits(&near, true));
        let event = start.elapsed();
        let start = Instant::now();
        std::hint::black_box(image.read_rect(0, 0, n, n));
        let whole = start.elapsed();
        let start = Instant::now();
        std::hint::black_box(image.pyramid(512));
        for (b, t) in best.iter_mut().zip([event, whole, start.elapsed()]) {
            *b = b.min(t.as_secs_f64() * 1e3);
        }
    }
    std::fs::remove_file(path)?;
    println!("open, read 512 x 512 around the event, choose limits: {:.2} ms", best[0]);
    println!("read the whole frame: {:.2} ms", best[1]);
    println!("compute the zoomed-out copies: {:.2} ms", best[2]);
    Ok(())
}
