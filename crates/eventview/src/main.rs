use anyhow::{Result, anyhow};
use clap::Parser;
use eventview::{app::App, link_demo::Demo, links::LinkSource, model::EventSource, run::Runs, stored, synthetic::Synthetic};
use std::path::PathBuf;
use std::sync::Arc;

/// Shows detected events: images, photometry rings and light curves.
#[derive(Parser)]
#[command(version)]
struct Args {
    /// Run directories written by the difference imaging tool
    #[arg(required_unless_present_any = ["demo", "store"])]
    runs: Vec<PathBuf>,
    /// Show simulated events on frames the size of a Roman detector
    #[arg(long, conflicts_with = "runs")]
    demo: bool,
    /// Show the events and links of a directory of common photometry tables
    #[arg(long, conflicts_with_all = ["runs", "demo"])]
    store: Option<PathBuf>,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let mut links: Option<Arc<dyn LinkSource>> = None;
    let source: Arc<dyn EventSource> = if args.demo {
        links = Some(Arc::new(Demo::new()));
        Arc::new(Synthetic::new())
    } else if let Some(root) = args.store {
        let stored = stored::open(root)?;
        links = Some(stored.clone());
        stored
    } else {
        Arc::new(Runs::open(&args.runs)?)
    };
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default().with_inner_size([1440.0, 900.0]),
        renderer: eframe::Renderer::Wgpu,
        ..Default::default()
    };
    eframe::run_native("eventview", options, Box::new(move |cc| {
            let app = App::new(cc, source);
            Ok(Box::new(match links {
                Some(l) => app.with_links(l),
                None => app,
            }))
        })).map_err(|e| anyhow!("{e}"))
}
