use gaiaphot::ffp_filter::{AchromaticOptions, FfpFilterOptions, check_achromaticity, scan_ffp};
use gaiaphot::lens::{self, Band, Options, Verdict};
use gaiaphot::lens_events::{self, VetOptions};
use photdata::column::{f64s, i32s, i64s, ids, numbers, same, texts};
use photdata::schema::Table;
use photdata::sky;
use photdata::store::{Origin, Store};
use std::f64::consts::TAU;

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-15);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (TAU * u2).cos()
    }
}

struct TempDir(std::path::PathBuf);
impl TempDir {
    fn new(tag: &str) -> Self {
        static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!("ffp-multiband-{tag}-{}-{n}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        Self(path)
    }
}
impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct SynthStar {
    id: i64,
    ra: f64,
    dec: f64,
    time: Vec<f64>,
    flux: Vec<f64>,
    err: Vec<f64>,
}

fn write_synth_store(root: &std::path::Path, dataset: &str, section: &str, band: &str, stars: &[SynthStar]) -> Store {
    let store = Store::new(root);
    let origin = Origin { dataset: dataset.into(), section: section.into(), software: "test".into(), more: vec![] };
    let total: usize = stars.iter().map(|s| s.time.len()).sum();
    let mut sids = Vec::with_capacity(total);
    let mut ts = Vec::with_capacity(total);
    let mut fs = Vec::with_capacity(total);
    let mut es = Vec::with_capacity(total);
    for s in stars {
        sids.extend(std::iter::repeat_n(s.id, s.time.len()));
        ts.extend_from_slice(&s.time);
        fs.extend_from_slice(&s.flux);
        es.extend_from_slice(&s.err);
    }
    store
        .write(
            Table::Measurements,
            &origin,
            &Table::Measurements
                .batch(vec![
                    ("dataset", same(dataset, total)),
                    ("source_id", i64s(sids)),
                    ("band", same(band, total)),
                    ("time", f64s(ts)),
                    ("flux", f64s(fs)),
                    ("flux_err", f64s(es)),
                    ("flag", i32s(vec![0; total])),
                ])
                .unwrap(),
        )
        .unwrap();
    store
        .write(
            Table::Sources,
            &origin,
            &Table::Sources
                .batch(vec![
                    ("dataset", same(dataset, stars.len())),
                    ("band", same(band, stars.len())),
                    ("source_id", i64s(stars.iter().map(|s| s.id))),
                    ("healpix29", i64s(stars.iter().map(|s| sky::healpix29(s.ra, s.dec)))),
                    ("ra", f64s(stars.iter().map(|s| s.ra))),
                    ("dec", f64s(stars.iter().map(|s| s.dec))),
                    ("epoch", f64s(vec![2027.0; stars.len()])),
                ])
                .unwrap(),
        )
        .unwrap();
    store
}

#[derive(Debug, PartialEq)]
struct EventRow {
    event_id: i64,
    source_id: i64,
    time_start: f64,
    time_peak: f64,
    time_end: f64,
    duration: f64,
    n_points: i32,
    snr: f64,
    baseline: f64,
    amplitude: f64,
    vet_status: String,
    vet_reasons: Option<String>,
    params: String,
}

fn read_events(store: &Store) -> Vec<EventRow> {
    let mut rows = Vec::new();
    for b in store
        .read(
            Table::Events,
            None,
            &[
                "event_id",
                "source_id",
                "time_start",
                "time_peak",
                "time_end",
                "duration",
                "n_points",
                "snr",
                "baseline",
                "amplitude",
                "vet_status",
                "vet_reasons",
                "params",
            ],
            None,
        )
        .unwrap()
    {
        let eid = ids(&b, "event_id").unwrap();
        let sid = ids(&b, "source_id").unwrap();
        let ts = numbers(&b, "time_start").unwrap();
        let tp = numbers(&b, "time_peak").unwrap();
        let te = numbers(&b, "time_end").unwrap();
        let dur = numbers(&b, "duration").unwrap();
        let npts = photdata::column::integers(&b, "n_points").unwrap();
        let snr = numbers(&b, "snr").unwrap();
        let base = numbers(&b, "baseline").unwrap();
        let amp = numbers(&b, "amplitude").unwrap();
        let status = texts(&b, "vet_status").unwrap();
        let reasons = texts(&b, "vet_reasons").unwrap();
        let params = texts(&b, "params").unwrap();
        for i in 0..b.num_rows() {
            rows.push(EventRow {
                event_id: eid[i],
                source_id: sid[i],
                time_start: ts[i],
                time_peak: tp[i],
                time_end: te[i],
                duration: dur[i],
                n_points: npts[i].unwrap() as i32,
                snr: snr[i],
                baseline: base[i],
                amplitude: amp[i],
                vet_status: status[i].clone().unwrap(),
                vet_reasons: reasons[i].clone(),
                params: params[i].clone().unwrap(),
            });
        }
    }
    rows.sort_by_key(|r| r.source_id);
    rows
}

#[test]
fn weak_ffp_recovered_noise_suppressed_and_periodic_rejected() {
    let mut rng = Rng::new(2027);
    let dt = 12.1 / 1440.0; // 12.1-min Roman bulge cadence
    let n_epochs = 8400usize; // ~70.6 days
    let time: Vec<f64> = (0..n_epochs).map(|i| 1000.0 + i as f64 * dt).collect();
    let sigma = 1.0;
    let err = vec![sigma; n_epochs];
    let opt = FfpFilterOptions::default();

    // 1. Weak short FFP (t_E = 0.08 d, u0 = 0.30, ~21 points inside core with mean excess ~2.5 sigma/point).
    let (t0, te, u0) = (1035.25, 0.08, 0.30);
    let k0 = lens::point(u0) - 1.0;
    let k_cut = 0.1 * k0;
    let core_vals: Vec<f64> = time
        .iter()
        .map(|&t| lens::point(u0.hypot((t - t0) / te)) - 1.0)
        .filter(|&k| k >= k_cut)
        .collect();
    let mean_k = core_vals.iter().sum::<f64>() / core_vals.len() as f64;
    let fs = 2.5 * sigma / mean_k; // sets mean in-core signal to 2.5 sigma/point
    let f_ffp: Vec<f64> = time
        .iter()
        .map(|&t| 100.0 + fs * (lens::point(u0.hypot((t - t0) / te)) - 1.0) + sigma * rng.normal())
        .collect();
    let t_start = std::time::Instant::now();
    let hit = scan_ffp(&time, &f_ffp, &err, &opt);
    let elapsed_ms = t_start.elapsed().as_secs_f64() * 1000.0;
    eprintln!(
        "weak_ffp: snr={:.2}, t0={:.4} (true {t0}), te={:.4} (true {te}), n_in_event={}, n_peaks={}, elapsed={:.1}ms",
        hit.best_snr, hit.best_t0, hit.best_te, hit.n_in_event, hit.n_distinct_peaks, elapsed_ms
    );
    assert!(hit.passes_prefilter, "weak FFP should pass pre-filter: {hit:?}");
    assert!(hit.best_snr > 8.5, "weak FFP SNR must exceed 8.5: {hit:?}");
    assert!((hit.best_t0 - t0).abs() < 0.05, "t0 off: {hit:?}");
    assert!(hit.best_te > 0.04 && hit.best_te < 0.20, "te off: {hit:?}");
    assert_eq!(hit.n_distinct_peaks, 1, "single FFP should have 1 peak: {hit:?}");

    // 2. Pure white noise on the same 8,400-epoch Roman cadence stays < 4.5 sigma.
    let f_noise: Vec<f64> = (0..n_epochs).map(|_| 100.0 + sigma * rng.normal()).collect();
    let noise_scan = scan_ffp(&time, &f_noise, &err, &opt);
    eprintln!(
        "white_noise: snr={:.2}, te={:.4}, n_peaks={}, passes={}",
        noise_scan.best_snr, noise_scan.best_te, noise_scan.n_distinct_peaks, noise_scan.passes_prefilter
    );
    assert!(noise_scan.best_snr < 4.5, "white noise exceeded 4.5 sigma: {noise_scan:?}");
    assert!(!noise_scan.passes_prefilter, "white noise must not pass pre-filter: {noise_scan:?}");

    // 3. Repeating short brightening (period 2.5 d across 8,400 epochs) rejected by distinct peak count.
    let f_per: Vec<f64> = time
        .iter()
        .map(|&t| {
            let phase = (t - 1000.0).rem_euclid(2.5) - 1.25;
            100.0 + 3.0 * (lens::point(0.30f64.hypot(phase / 0.08)) - 1.0) + sigma * rng.normal()
        })
        .collect();
    let per_scan = scan_ffp(&time, &f_per, &err, &opt);
    eprintln!(
        "periodic_var: snr={:.2}, te={:.4}, n_peaks={}, passes={}",
        per_scan.best_snr, per_scan.best_te, per_scan.n_distinct_peaks, per_scan.passes_prefilter
    );
    assert!(per_scan.n_distinct_peaks > 2, "periodic variable must show > 2 distinct peaks: {per_scan:?}");
    assert!(!per_scan.passes_prefilter, "periodic variable must fail pre-filter: {per_scan:?}");
}

#[test]
fn multiband_achromaticity_passes_lens_and_rejects_chromatic_flare() {
    let mut rng = Rng::new(4040);
    let time: Vec<f64> = (0..600).map(|i| 2000.0 + i as f64 * 0.02).collect(); // 12 days
    let (t0, te, u0, rho) = (2006.0f64, 0.35f64, 0.04f64, 0.06f64);

    // G2V-like bulge source calibrated in uJy (F087 = 84 uJy, F146 = 73.1 uJy, true theta_* ~ 0.58 uas).
    let fs_f146 = 73.1;
    let fs_f087 = 84.0;
    let fb_f146 = 25.0;
    let fb_f087 = 30.0;
    let sig_f146 = 0.6;
    let sig_f087 = 0.7;

    let f_f146: Vec<f64> = time
        .iter()
        .map(|&t| fb_f146 + fs_f146 * lens::magnification(u0.hypot((t - t0) / te), rho, 0.0) + sig_f146 * rng.normal())
        .collect();
    let f_f087: Vec<f64> = time
        .iter()
        .map(|&t| fb_f087 + fs_f087 * lens::magnification(u0.hypot((t - t0) / te), rho, 0.0) + sig_f087 * rng.normal())
        .collect();
    let e_f146 = vec![sig_f146; time.len()];
    let e_f087 = vec![sig_f087; time.len()];

    let bands_ok = [
        Band { time: &time, flux: &f_f146, err: &e_f146 },
        Band { time: &time, flux: &f_f087, err: &e_f087 },
    ];
    let rep_ok = lens::classify(&bands_ok, Options::default()).expect("classify achromatic lens");
    assert_eq!(rep_ok.verdict, Verdict::Lens, "expected Lens verdict, got {:?}", rep_ok.verdict);
    let ach_ok = check_achromaticity(&bands_ok, &["F146", "F087"], &rep_ok, &AchromaticOptions::default());
    eprintln!("achromatic_lens: {ach_ok:?}");
    assert!(ach_ok.is_achromatic, "achromatic lens should pass: {ach_ok:?}");
    assert!(ach_ok.max_ratio_diff < 0.05, "max_ratio_diff too high: {ach_ok:?}");
    let color = ach_ok.source_color_ab.expect("expected source_color_ab");
    let theta_star = ach_ok.theta_star_uas.expect("expected theta_star_uas");
    let theta_e = ach_ok.theta_e_mas.expect("expected theta_e_mas from finite-source disc fit");
    assert!((color - (-2.5 * (fs_f087 / fs_f146).log10())).abs() < 0.05, "color={color}");
    assert!((theta_star - 0.581).abs() < 0.05, "theta_star={theta_star}");
    let expected_theta_e = (theta_star / rep_ok.disc.as_ref().unwrap().rho.unwrap()) * 1e-3;
    assert!((theta_e - expected_theta_e).abs() < 1e-9, "theta_e={theta_e} expected={expected_theta_e}");

    // Chromatic blue flare: 4x larger fractional brightening in F087 than F146.
    let f_blue_flare: Vec<f64> = time
        .iter()
        .map(|&t| {
            let ex = lens::magnification(u0.hypot((t - t0) / te), rho, 0.0) - 1.0;
            fb_f087 + fs_f087 * (1.0 + 4.0 * ex) + sig_f087 * rng.normal()
        })
        .collect();
    let bands_chrom = [
        Band { time: &time, flux: &f_f146, err: &e_f146 },
        Band { time: &time, flux: &f_blue_flare, err: &e_f087 },
    ];
    // 1) Joint refit absorbs part of the 4x excess into F087 source_flux (pinning blend_flux >= 0),
    // which destroys the achromatic event shape and triggers band_chi2_red + max_scale_sigma.
    let rep_chrom = lens::classify(&bands_chrom, Options::default()).expect("classify chromatic flare");
    let ach_chrom = check_achromaticity(&bands_chrom, &["F146", "F087"], &rep_chrom, &AchromaticOptions::default());
    eprintln!("chromatic_flare_joint: {ach_chrom:?}");
    assert!(!ach_chrom.is_achromatic, "chromatic blue flare (joint fit) must fail achromaticity: {ach_chrom:?}");
    assert!(ach_chrom.max_scale_sigma > 4.0, "expected large max_scale_sigma: {ach_chrom:?}");
    assert!(ach_chrom.band_chi2_red.iter().any(|&c| c > 3.0), "expected elevated band_chi2_red: {ach_chrom:?}");

    // 2) Evaluated against the known unlensed source fluxes (rep_ok), alpha_F087 ~ 4.0 vs alpha_F146 ~ 1.0.
    let ach_ref = check_achromaticity(&bands_chrom, &["F146", "F087"], &rep_ok, &AchromaticOptions::default());
    eprintln!("chromatic_flare_ref: {ach_ref:?}");
    assert!(!ach_ref.is_achromatic, "chromatic blue flare (reference fit) must fail achromaticity: {ach_ref:?}");
    assert!(ach_ref.max_ratio_diff > 2.5, "expected max_ratio_diff ~ 3.0: {ach_ref:?}");
    assert!((ach_ref.band_scales[1] - 4.0).abs() < 0.05, "expected alpha_F087 ~ 4.0: {ach_ref:?}");
}

#[test]
fn streaming_lens_events_matches_single_shot_exactly() {
    let dir_stream = TempDir::new("stream");
    let dir_full = TempDir::new("full");
    let mut rng = Rng::new(9001);
    let time: Vec<f64> = (0..300).map(|i| 5000.0 + i as f64 * 0.05).collect(); // 15 days

    let make_lens = |t0: f64, te: f64, u0: f64, fs: f64, fb: f64, sig: f64, r: &mut Rng| -> Vec<f64> {
        time.iter()
            .map(|&t| fb + fs * (lens::magnification(u0.hypot((t - t0) / te), 0.0, 0.0) - 1.0) + sig * r.normal())
            .collect()
    };

    let mut stars = Vec::new();
    // 1. Real isolated lens with 6 quiet neighbors 15"-90" away.
    let f1 = make_lens(5003.0, 0.5, 0.20, 50.0, 100.0, 0.6, &mut rng);
    stars.push(SynthStar { id: 1, ra: 268.0, dec: -29.0, time: time.clone(), flux: f1, err: vec![0.6; time.len()] });
    for k in 0..6 {
        let f_bg: Vec<f64> = time.iter().map(|_| 100.0 + 0.6 * rng.normal()).collect();
        stars.push(SynthStar {
            id: 100 + k,
            ra: 268.0 + (15.0 + k as f64 * 12.0) / 3600.0,
            dec: -29.0,
            time: time.clone(),
            flux: f_bg,
            err: vec![0.6; time.len()],
        });
    }
    // Short star (< 13 points) near candidate 1 to verify neighbor eligibility filtering parity.
    stars.push(SynthStar {
        id: 150,
        ra: 268.0 + 10.0 / 3600.0,
        dec: -29.0,
        time: time[..10].to_vec(),
        flux: vec![100.0; 10],
        err: vec![0.6; 10],
    });

    // 2. COINCIDENT_PEAK cluster (4 stars peaking within 0.006 d, far apart on sky).
    for k in 0..4 {
        let peak = 5008.0 + (k as f64 - 1.5) * 0.002;
        let f = make_lens(peak, 0.15, 0.20, 50.0, 100.0, 0.6, &mut rng);
        stars.push(SynthStar {
            id: 200 + k,
            ra: 269.0 + k as f64 * 0.2,
            dec: -29.0,
            time: time.clone(),
            flux: f,
            err: vec![0.6; time.len()],
        });
    }

    // 3. CORRELATED_NEIGHBOR synchronous pair (25" apart).
    let f_pair = make_lens(5012.0, 0.5, 0.20, 45.0, 100.0, 0.6, &mut rng);
    let f_nbr = make_lens(5012.0, 0.5, 0.20, 12.0, 80.0, 0.6, &mut rng);
    stars.push(SynthStar { id: 300, ra: 270.0, dec: -29.0, time: time.clone(), flux: f_pair, err: vec![0.6; time.len()] });
    stars.push(SynthStar {
        id: 301,
        ra: 270.0 + 25.0 / 3600.0,
        dec: -29.0,
        time: time.clone(),
        flux: f_nbr,
        err: vec![0.6; time.len()],
    });

    // 4. Isolated background stars.
    for k in 0..5 {
        let f_bg: Vec<f64> = time.iter().map(|_| 100.0 + 0.6 * rng.normal()).collect();
        stars.push(SynthStar {
            id: 400 + k,
            ra: 271.0 + k as f64 * 0.1,
            dec: -29.0,
            time: time.clone(),
            flux: f_bg,
            err: vec![0.6; time.len()],
        });
    }

    let store_stream = write_synth_store(&dir_stream.0, "roman_stream", "s0", "F146", &stars);
    let store_full = write_synth_store(&dir_full.0, "roman_stream", "s0", "F146", &stars);

    let vet_stream = VetOptions { chunk_points: 150, ..VetOptions::default() };
    let vet_full = VetOptions { chunk_points: usize::MAX, ..VetOptions::default() };

    let done_stream = lens_events::save_with(&store_stream, "roman_stream", None, &["F146".into()], Options::default(), vet_stream).unwrap();
    let done_full = lens_events::save_with(&store_full, "roman_stream", None, &["F146".into()], Options::default(), vet_full).unwrap();

    assert_eq!(done_stream.len(), 1);
    assert_eq!(done_full.len(), 1);
    assert_eq!(done_stream[0].stars, done_full[0].stars);
    assert_eq!(done_stream[0].lenses, done_full[0].lenses);
    assert_eq!(done_stream[0].rejected, done_full[0].rejected);

    let ev_stream = read_events(&store_stream);
    let ev_full = read_events(&store_full);
    assert_eq!(ev_stream, ev_full, "streaming output must be bit-for-bit identical to single-shot");

    // Verify expected classes were actually exercised.
    let by_id: std::collections::HashMap<i64, &EventRow> = ev_stream.iter().map(|r| (r.source_id, r)).collect();
    assert_eq!(by_id[&1].vet_status, "unconfirmed");
    for k in 0..4 {
        assert_eq!(by_id[&(200 + k)].vet_status, "reject");
        assert!(by_id[&(200 + k)].vet_reasons.as_deref().unwrap_or("").contains("coincident_peak"));
    }
    assert_eq!(by_id[&300].vet_status, "reject");
    assert!(by_id[&300].vet_reasons.as_deref().unwrap_or("").contains("correlated_neighbor"));

    // Verify optional FFP pre-filter mode runs end-to-end and keeps the real isolated lens.
    let dir_ffp = TempDir::new("stream-ffp");
    let store_ffp = write_synth_store(&dir_ffp.0, "roman_stream", "s0", "F146", &stars);
    let vet_ffp = VetOptions { chunk_points: 150, use_ffp_prefilter: true, ..VetOptions::default() };
    lens_events::save_with(&store_ffp, "roman_stream", None, &["F146".into()], Options::default(), vet_ffp).unwrap();
    let ev_ffp = read_events(&store_ffp);
    let ffp_by_id: std::collections::HashMap<i64, &EventRow> = ev_ffp.iter().map(|r| (r.source_id, r)).collect();
    assert_eq!(ffp_by_id[&1].vet_status, "unconfirmed");
}
