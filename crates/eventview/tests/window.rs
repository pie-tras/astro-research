//! Runs the real window code on a software or hardware GPU without a display.
//! Set EVENTVIEW_SHOTS to a directory to keep the pictures.

use eframe::egui::{Key, vec2};
use egui_kittest::{Harness, kittest::Queryable};
use eventview::{app::App, labels::Label, link_demo::Demo, links::LinkSource, model::*, synthetic::Synthetic};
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
    let source = Arc::new(Synthetic::with_size(1024, 1024));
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
    let mut h = open(Arc::new(Synthetic::with_size(1024, 1024)));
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
    h.get_by_label("Reset stretch").click();
    settle(&mut h);
    shot(&mut h, "whole-frame-and-table");
}

#[test]
fn shows_each_kind_of_link() {
    let source: Arc<dyn EventSource> = Arc::new(Synthetic::with_size(1024, 1024));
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
            x: f64::NAN,
            y: f64::NAN,
            rings: Rings { aperture: f64::NAN, annulus_in: 5.0, annulus_out: f64::NAN },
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
        band: None,
        store_event_id: None,
        store_dataset: None,
        vet_status: None,
        ra: f64::NAN,
        dec: 0.0,
        significance: f64::NAN,
        flux_label: "Flux".into(),
        baseline: 0.0,
        time_scale: "UTC".into(),
        sky: Some(SkyFrame { arcsec_per_pixel: f64::NAN, north: [f64::NAN, 1.0], east: [-1.0, 0.0] }),
    };
    let mut h = open(Arc::new(Broken(vec![event("a"), event("b"), event("c")])));
    for i in 0..3 {
        h.state_mut().select_event(i);
        settle(&mut h);
        h.render().unwrap();
    }
    open(Arc::new(Broken(vec![]))).render().unwrap();
}

/// Image-less multi-band source (Gaia-like G/BP/RP with unflagged BP/RP outliers) to test
/// full-height curve layout, initial epoch selection, and vetting/note persistence.
struct MultiBandCurves {
    events: Vec<Event>,
    labels: std::path::PathBuf,
}

impl EventSource for MultiBandCurves {
    fn title(&self) -> String {
        "Gaia multi-band".into()
    }
    fn events(&self) -> &[Event] {
        &self.events
    }
    fn epochs(&self, _: usize) -> anyhow::Result<Vec<Epoch>> {
        let mut out = Vec::new();
        for (band, base) in [("G", 1000.0), ("BP", 400.0), ("RP", 1600.0)] {
            for k in 0..8 {
                let (flux, snr, detected) = match (band, k) {
                    ("G", 5) => (base * 0.75, -25.0, true),
                    // Large unflagged BP/RP outliers outside the G event must not hijack initial selection or Y scale.
                    ("BP", 2) => (base * 22.0, 900.0, false),
                    ("RP", 0) => (base * 15.0, 1200.0, false),
                    _ => (base, 0.0, false),
                };
                out.push(Epoch {
                    mjd: 60000.0 + k as f64 * 60.0,
                    band: band.into(),
                    flux,
                    flux_err: base * 0.01,
                    snr,
                    problem: None,
                    detected,
                    x: 0.0,
                    y: 0.0,
                    rings: Rings { aperture: 0.0, annulus_in: 0.0, annulus_out: 0.0 },
                    images: [None, None, None],
                });
            }
        }
        out.sort_by(|a, b| a.mjd.total_cmp(&b.mjd));
        Ok(out)
    }
    fn image(&self, _: &ImageKey) -> anyhow::Result<eventview::image::Image> {
        anyhow::bail!("image-less source")
    }
    fn labels_path(&self, _event: usize) -> Option<std::path::PathBuf> {
        Some(self.labels.clone())
    }
    fn all_labels_paths(&self) -> Vec<std::path::PathBuf> {
        vec![self.labels.clone()]
    }
}

#[test]
fn vetting_shortcuts_persist_across_reopen_and_multiband_renders() {
    let labels = std::env::temp_dir().join(format!("eventview-window-labels-{}.jsonl", std::process::id()));
    let _ = std::fs::remove_file(&labels);
    let make_source = || {
        Arc::new(MultiBandCurves {
            events: vec![
                Event {
                    id: "G-1".into(),
                    kind: "dip".into(),
                    dataset: "gaia_dr4 G".into(),
                    band: Some("G".into()),
                    store_event_id: Some(1001),
                    store_dataset: Some("gaia_dr4".into()),
                    vet_status: Some("pass".into()),
                    ra: 267.0,
                    dec: -29.0,
                    significance: 20.0,
                    flux_label: "Flux (µJy)".into(),
                    baseline: f64::NAN,
                    time_scale: "TDB".into(),
                    sky: None,
                },
                Event {
                    id: "G-2".into(),
                    kind: "lens".into(),
                    dataset: "gaia_dr4 G".into(),
                    band: Some("G".into()),
                    store_event_id: Some(1002),
                    store_dataset: Some("gaia_dr4".into()),
                    vet_status: Some("review".into()),
                    ra: 268.0,
                    dec: -28.0,
                    significance: 12.0,
                    flux_label: "Flux (µJy)".into(),
                    baseline: f64::NAN,
                    time_scale: "TDB".into(),
                    sky: None,
                },
                Event {
                    id: "G-3".into(),
                    kind: "dip".into(),
                    dataset: "gaia_dr4 G".into(),
                    band: Some("G".into()),
                    store_event_id: Some(1003),
                    store_dataset: Some("gaia_dr4".into()),
                    vet_status: Some("pass".into()),
                    ra: 269.0,
                    dec: -27.0,
                    significance: 9.0,
                    flux_label: "Flux (µJy)".into(),
                    baseline: f64::NAN,
                    time_scale: "TDB".into(),
                    sky: None,
                },
            ],
            labels: labels.clone(),
        })
    };

    let source = make_source();
    let epochs0 = source.epochs(0).unwrap();
    let mut h = open(source);
    assert_eq!(h.state().selected().0, Some(0));
    // Must open on the detected G dip (MJD 60300), NOT the 22x BP or 15x RP outliers.
    let initial_ep = &epochs0[h.state().selected().1];
    assert_eq!(initial_ep.band, "G");
    assert!(initial_ep.detected);
    assert_eq!(h.state().labeled_count(), 0);

    // Type a note on unlabeled event 0 and switch away: note must persist without a label.
    h.state_mut().set_note_draft("follow up in ZTF");
    h.state_mut().select_event(1);
    h.run_steps(2);
    assert_eq!(h.state().labeled_count(), 0, "note-only entry must not increment labeled_count");
    assert_eq!(h.state().label_of(0).and_then(|v| v.label), None);
    assert_eq!(h.state().label_of(0).map(|v| v.note.as_str()), Some("follow up in ZTF"));

    // Label event 0 as Lens (5), verify O(1) labeled_count == 1, then press U -> jumps to unlabeled event 1.
    h.state_mut().select_event(0);
    h.key_press(Key::Num5);
    h.run_steps(2);
    assert_eq!(h.state().label_of(0).and_then(|v| v.label), Some(Label::Lens));
    assert_eq!(h.state().label_of(0).map(|v| v.note.as_str()), Some("follow up in ZTF"));
    assert_eq!(h.state().labeled_count(), 1);
    h.key_press(Key::U);
    h.run_steps(2);
    assert_eq!(h.state().selected().0, Some(1));

    // Label event 1 as Artifact (2), then clear (0), then undo restores Artifact.
    h.key_press(Key::Num2);
    h.run_steps(2);
    assert_eq!(h.state().label_of(1).and_then(|v| v.label), Some(Label::Artifact));
    assert_eq!(h.state().labeled_count(), 2);
    h.key_press(Key::Num0);
    h.run_steps(2);
    assert!(h.state().label_of(1).is_none());
    assert_eq!(h.state().labeled_count(), 1);
    h.state_mut().undo_label();
    h.run_steps(2);
    assert_eq!(h.state().label_of(1).and_then(|v| v.label), Some(Label::Artifact));
    assert_eq!(h.state().labeled_count(), 2);

    // Move to unlabeled event 2, type an in-progress note, and close window without switching away.
    h.state_mut().select_event(2);
    h.state_mut().set_note_draft("unsaved note flushed on exit");
    h.get_by_label("Relative by band").click();
    h.run_steps(2);
    h.render().unwrap();
    drop(h);

    // Reopen fresh App and verify labels AND the exit-flushed note-only entry all reloaded.
    let mut reopened = open(make_source());
    assert_eq!(reopened.state().labeled_count(), 2);
    assert_eq!(reopened.state().label_of(0).and_then(|v| v.label), Some(Label::Lens));
    assert_eq!(reopened.state().label_of(0).map(|v| v.note.as_str()), Some("follow up in ZTF"));
    assert_eq!(reopened.state().label_of(1).and_then(|v| v.label), Some(Label::Artifact));
    assert_eq!(reopened.state().label_of(2).and_then(|v| v.label), None);
    assert_eq!(reopened.state().label_of(2).map(|v| v.note.as_str()), Some("unsaved note flushed on exit"));
    reopened.render().unwrap();

    std::fs::remove_file(&labels).unwrap();
}

#[test]
fn paginates_large_multi_dataset_event_list() {
    let labels = std::env::temp_dir().join(format!("eventview-page-labels-{}.jsonl", std::process::id()));
    let _ = std::fs::remove_file(&labels);
    let events: Vec<Event> = (0..2_500usize)
        .map(|i| Event {
            id: format!("E-{i:05}"),
            kind: if i % 2 == 0 { "dip".into() } else { "lens".into() },
            dataset: if i % 3 == 0 { "gaia_dr4 G".into() } else { "roman F146".into() },
            band: Some(if i % 3 == 0 { "G".into() } else { "F146".into() }),
            store_event_id: Some(i as i64),
            store_dataset: Some(if i % 3 == 0 { "gaia_dr4".into() } else { "roman".into() }),
            vet_status: Some(if i % 5 == 0 { "review".into() } else { "pass".into() }),
            ra: 267.0,
            dec: -29.0,
            significance: 5.0 + i as f64 * 0.01,
            flux_label: "Flux (µJy)".into(),
            baseline: f64::NAN,
            time_scale: "TDB".into(),
            sky: None,
        })
        .collect();
    let mut h = open(Arc::new(MultiBandCurves { events, labels: labels.clone() }));
    assert_eq!(h.state().listed_len(), 2_500);
    h.get_by_label("1-1000 (p.1/3)");
    h.render().unwrap();
    let _ = std::fs::remove_file(&labels);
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
