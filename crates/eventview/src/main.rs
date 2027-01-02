use anyhow::{Result, anyhow};
use clap::Parser;
use eventview::{
    app::App,
    link_demo::Demo,
    links::LinkSource,
    model::EventSource,
    run::Runs,
    stored::{self, StoreOptions},
    synthetic::Synthetic,
};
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
    /// Cap image-less store events to the strongest N (0 or omitted loads all)
    #[arg(long)]
    limit: Option<usize>,
    /// Also load store events marked vet_status = "reject"
    #[arg(long)]
    include_rejected: bool,
    /// Path to the append-only JSONL file for human vetting labels (defaults to <dir>/labels.jsonl)
    #[arg(long)]
    labels: Option<PathBuf>,
}

fn main() -> Result<()> {
    let args = Args::parse();
    let mut links: Option<Arc<dyn LinkSource>> = None;
    let source: Arc<dyn EventSource> = if args.demo {
        links = Some(Arc::new(Demo::new()));
        Arc::new(Synthetic::new())
    } else if let Some(root) = args.store {
        let opts = StoreOptions { limit: args.limit.filter(|&n| n > 0), include_rejected: args.include_rejected };
        let stored = stored::open_with(root, opts)?;
        links = Some(stored.clone());
        stored
    } else {
        Arc::new(Runs::open(&args.runs)?)
    };
    let labels_override = args.labels;
    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default().with_inner_size([1440.0, 900.0]),
        renderer: eframe::Renderer::Wgpu,
        ..Default::default()
    };
    eframe::run_native(
        "eventview",
        options,
        Box::new(move |cc| {
            let mut app = App::new(cc, source);
            if let Some(l) = links {
                app = app.with_links(l);
            }
            if let Some(path) = labels_override {
                app = app.with_labels(Some(path));
            }
            Ok(Box::new(app))
        }),
    )
    .map_err(|e| anyhow!("{e}"))
}
