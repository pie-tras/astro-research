//! Runs the real window code on a software or hardware GPU without a display.
//! Set EVENTVIEW_SHOTS to a directory to keep the pictures.

use eframe::egui::{Key, vec2};
use egui_kittest::{Harness, kittest::Queryable};
use eventview::{app::App, link_demo::Demo, links::LinkSource, model::*, synthetic::Synthetic};
use std::sync::Arc;
use std::time::Duration;

fn open(source: Arc<dyn EventSource>) -> Harness<'static, App> {
    let mut h = Harness::builder().with_size(vec2(1440.0, 900.0)).wgpu().build_eframe(move |cc| App::new(cc, source));
    settle(&mut h);
    h
}

/// Repaints until worker threads have delivered their images.
fn settle(h: &mut Harness<'static, App>) {
    // Without optimization the whole frame takes many seconds to make, more on a busy computer.
    let start = std::time::Instant::now();
    while start.elapsed() < Duration::from_secs(120) {
        h.step();
        if h.state().idle() {
            break;
        }
        std::thread::sleep(Duration::from_millis(20));
    }
    assert!(h.state().idle(), "images never arrived");
    h.run_steps(3);
}

fn shot(h: &mut Harness<'static, App>, name: &str) {
    let image = h.render().unwrap();
    // Some of the picture must be bright: a blank image area would mean nothing was drawn.
    let area = image.enumerate_pixels().filter(|(x, y, _)| *x > 300 && *y > 120 && *y < 480);
    let distinct: std::collections::HashSet<[u8; 4]> = area.map(|(_, _, p)| p.0).collect();
    assert!(distinct.len() > if name.starts_with("link") { 20 } else { 200 }, "{name}: image panels look empty");
    if let Ok(dir) = std::env::var("EVENTVIEW_SHOTS") {
        image.save(format!("{dir}/{name}.png")).unwrap();
    }
}

#[test]
fn shows_each_kind_of_event() {
    let source = Arc::new(Synthetic::new());
    let events = source.events().to_vec();
    let mut h = open(source);
    for kind in ["Microlensing", "Transit", "Supernova", "Moving object"] {
        let i = events.iter().position(|e| e.kind == kind).unwrap();
        h.state_mut().select_event(i);
        settle(&mut h);
        shot(&mut h, &kind.replace(' ', "-").to_lowercase());
    }
}

#[test]
fn keys_table_and_whole_frame() {
    let mut h = open(Arc::new(Synthetic::new()));
    let before = h.state().selected();
    h.key_press(Key::ArrowDown);
    settle(&mut h);
    assert_ne!(before.0, h.state().selected().0);
    let epoch = h.state().selected().1;
    h.key_press(Key::ArrowRight);
    settle(&mut h);
    assert_ne!(epoch, h.state().selected().1);
    h.get_by_label("Table").click();
    h.key_press(Key::F);
    settle(&mut h);
    shot(&mut h, "whole-frame-and-table");
}

#[test]
fn shows_each_kind_of_link() {
    let source: Arc<dyn EventSource> = Arc::new(Synthetic::new());
    let demo = Arc::new(Demo::new());
    let kinds: Vec<String> = demo.links().iter().map(|l| l.kind.clone()).collect();
    let mut h = Harness::builder().with_size(vec2(1440.0, 900.0)).wgpu().build_eframe(move |cc| App::new(cc, source).with_links(demo));
    h.get_by_label("Linked events").click();
    h.run_steps(3);
    for kind in ["Unknown orbit", "Known track", "Lens from two places"] {
        let i = kinds.iter().position(|k| k == kind).unwrap_or_else(|| panic!("{kind} is missing"));
        h.state_mut().links.as_mut().unwrap().select(i);
        h.run_steps(3);
        h.key_press(Key::ArrowRight);
        h.run_steps(3);
        assert_eq!(h.state().links.as_ref().unwrap().selected(), (Some(i), 1));
        let name = format!("link-{}", kind.replace(' ', "-").to_lowercase());
        shot(&mut h, &name);
        h.get_by_label("Shared time axis").click();
        h.run_steps(3);
        shot(&mut h, &format!("{name}-shared"));
    }
}

/// A source whose images are missing or unreadable, and whose fluxes are partly missing.
struct Broken(Vec<Event>);

impl EventSource for Broken {
    fn title(&self) -> String {
        "Broken".into()
    }
    fn events(&self) -> &[Event] {
        &self.0
    }
    fn epochs(&self, event: usize) -> anyhow::Result<Vec<Epoch>> {
        anyhow::ensure!(event != 2, "no such table");
        let epoch = |i: usize| Epoch {
            mjd: 61000.0,
            band: format!("B{i}"),
            flux: f64::NAN,
            flux_err: f64::NAN,
            snr: f64::NAN,
            problem: None,
            detected: false,
            x: 1.0,
            y: 1.0,
            rings: Rings { aperture: 3.0, annulus_in: 5.0, annulus_out: 8.0 },
            images: [None, Some(ImageKey { file: "gone".into(), hdu: String::new(), plane: 0 }), None],
        };
        Ok(if event == 0 { vec![] } else { (0..5).map(epoch).collect() })
    }
    fn image(&self, _: &ImageKey) -> anyhow::Result<eventview::image::Image> {
        anyhow::bail!("file not found")
    }
}

#[test]
fn bad_data_is_reported_and_does_not_crash() {
    let event = |id: &str| Event {
        id: id.into(),
        kind: "Test".into(),
        dataset: "Test".into(),
        ra: f64::NAN,
        dec: 0.0,
        significance: f64::NAN,
        flux_label: "Flux".into(),
        baseline: 0.0,
        time_scale: "UTC".into(),
        sky: None,
    };
    let mut h = open(Arc::new(Broken(vec![event("a"), event("b"), event("c")])));
    for i in 0..3 {
        h.state_mut().select_event(i);
        settle(&mut h);
        h.render().unwrap();
    }
    open(Arc::new(Broken(vec![]))).render().unwrap();
}

/// Pictures of a real run: `EVENTVIEW_RUN=path cargo test --release -- --ignored opens_a_given_run`
#[test]
#[ignore = "needs EVENTVIEW_RUN"]
fn opens_a_given_run() {
    let source = Arc::new(eventview::run::Runs::open(&[std::env::var("EVENTVIEW_RUN").unwrap().into()]).unwrap());
    let count = source.events().len().min(16);
    println!("{:?}", source.events().first());
    let mut h = open(source);
    for i in 0..count {
        h.state_mut().select_event(i);
        settle(&mut h);
        shot(&mut h, &format!("run-{i}"));
    }
    h.key_press(Key::F);
    settle(&mut h);
    shot(&mut h, "run-frame");
}

/// Pictures of the links in a store: `EVENTVIEW_STORE=path cargo test --release -- --ignored opens_a_given_store`
#[test]
#[ignore = "needs EVENTVIEW_STORE"]
fn opens_a_given_store() {
    let source = eventview::stored::open(std::env::var("EVENTVIEW_STORE").unwrap().into()).unwrap();
    println!("{} events", source.events().len());
    let count = source.links().len().min(8);
    let links = source.clone();
    let mut h = Harness::builder().with_size(vec2(1440.0, 900.0)).wgpu().build_eframe(move |cc| App::new(cc, source).with_links(links));
    h.get_by_label("Linked events").click();
    h.run_steps(3);
    for i in 0..count {
        h.state_mut().links.as_mut().unwrap().select(i);
        h.run_steps(3);
        shot(&mut h, &format!("link-store-{i}"));
    }
}
