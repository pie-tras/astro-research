use anyhow::{Result, anyhow};
use clap::Parser;
use eventview::{app::App, model::EventSource, run::Runs, synthetic::Synthetic};
use std::path::PathBuf;
use std::sync::Arc;

/// Shows detected events: images, photometry rings and light curves.
#[derive(Parser)]
#[command(version)]
struct Args {
    /// Run directories written by the difference imaging tool
    #[arg(required_unless_present = "demo")]
    runs: Vec<PathBuf>,
    /// Show simulated events on frames the size of a Roman detector
    #[arg(long, conflicts_with = "runs")]
    demo: bool,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let source: Arc<dyn EventSource> = if args.demo { Arc::new(Synthetic::new()) } else { Arc::new(Runs::open(&args.runs)?) };
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default().with_inner_size([1440.0, 900.0]),
        renderer: eframe::Renderer::Wgpu,
        ..Default::default()
    };
    eframe::run_native("eventview", options, Box::new(|cc| Ok(Box::new(App::new(cc, source))))).map_err(|e| anyhow!("{e}"))
}
