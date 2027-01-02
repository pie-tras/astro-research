//! Export shift-and-stack candidates to `photdata` Parquet stores (`Table::Events` and `Table::Detections`).

use crate::stack::{self, Candidate, PsiPhiFrame};
use anyhow::{Result, ensure};
use photdata::column::{bools, f64s, i32s, i64_opt, i64s, same, string_opt};
use photdata::schema::Table;
use photdata::store::{Origin, Store};
use photdata::{id, sky};

/// Writes moving-object candidates to `Table::Events` (`kind = "moving"`, `search = "shiftstack"`)
/// and per-epoch forced photometry rows to `Table::Detections` (`forced = true`).
///
/// `reflex_shifts` must be the shifts the search was run with: a candidate lies at `(x0, y0) + v * dt + shift` in each
/// frame. `rate_ra` and `rate_dec` are the mean motion on the sky from the first to the last epoch, as seen by the
/// telescope; `vx` and `vy` in `params` are without the telescope's own motion.
///
/// Returns `(n_events, n_detections)` written.
#[allow(clippy::too_many_arguments)]
pub fn export_to_store(
    store: &Store,
    dataset: &str,
    section: &str,
    band: &str,
    candidates: &[Candidate],
    frames: &[PsiPhiFrame],
    reflex_shifts: &[(f64, f64)],
    pixel_to_sky: impl Fn(f64, f64) -> (f64, f64),
) -> Result<(usize, usize)> {
    ensure!(!frames.is_empty(), "frames must not be empty");
    ensure!(reflex_shifts.len() == frames.len(), "reflex_shifts length mismatch");
    if candidates.is_empty() {
        return Ok((0, 0));
    }

    let t0 = frames[0].time_tdb;
    let mut time_start = t0;
    let mut time_end = t0;
    for f in frames {
        ensure!(f.time_tdb.is_finite(), "frame time_tdb must be finite");
        time_start = time_start.min(f.time_tdb);
        time_end = time_end.max(f.time_tdb);
    }
    let duration = time_end - time_start;
    let first = (0..frames.len()).min_by(|&a, &b| frames[a].time_tdb.total_cmp(&frames[b].time_tdb)).expect("frames checked above");
    let last = (0..frames.len()).max_by(|&a, &b| frames[a].time_tdb.total_cmp(&frames[b].time_tdb)).expect("frames checked above");

    let mut ev_id = Vec::with_capacity(candidates.len());
    let mut ev_hp = Vec::with_capacity(candidates.len());
    let mut ev_ra = Vec::with_capacity(candidates.len());
    let mut ev_dec = Vec::with_capacity(candidates.len());
    let mut ev_snr = Vec::with_capacity(candidates.len());
    let mut ev_amp = Vec::with_capacity(candidates.len());
    let mut ev_amp_err = Vec::with_capacity(candidates.len());
    let mut ev_rate_ra = Vec::with_capacity(candidates.len());
    let mut ev_rate_dec = Vec::with_capacity(candidates.len());
    let mut ev_n_pts = Vec::with_capacity(candidates.len());
    let mut ev_params = Vec::with_capacity(candidates.len());

    let mut det_exp = Vec::new();
    let mut det_hp = Vec::new();
    let mut det_ra = Vec::new();
    let mut det_dec = Vec::new();
    let mut det_time = Vec::new();
    let mut det_flux = Vec::new();
    let mut det_flux_err = Vec::new();
    let mut det_snr = Vec::new();
    let mut det_event = Vec::new();

    for c in candidates {
        let place = |k: usize| {
            let (dt, (sx, sy)) = (frames[k].time_tdb - t0, reflex_shifts[k]);
            (c.x0 + c.vx * dt + sx, c.y0 + c.vy * dt + sy)
        };
        let sky_at = |k: usize| {
            let (x, y) = place(k);
            pixel_to_sky(x, y)
        };
        let (ra0, dec0) = sky_at(0);
        let hp0 = sky::try_healpix29(ra0, dec0)?;
        // Two candidates may start in the same pixel and differ only in their motion.
        let event_id = id::event(dataset, &format!("shiftstack|{:.4}|{:.4}", c.vx, c.vy), band, hp0, t0);

        let (dra_deg, ddec_deg) = if duration > 0.0 {
            let ((ra_a, dec_a), (ra_b, dec_b)) = (sky_at(first), sky_at(last));
            let (a, d) = sky::offset(ra_a, dec_a, ra_b, dec_b);
            (a / duration, d / duration)
        } else {
            (f64::NAN, f64::NAN)
        };
        // Convert deg/day to arcsec/hour (3600 / 24 = 150).
        let rate_ra = dra_deg * 150.0;
        let rate_dec = ddec_deg * 150.0;

        let params_json = serde_json::json!({
            "x0": c.x0,
            "y0": c.y0,
            "vx": c.vx,
            "vy": c.vy,
            "snr_untrimmed": c.snr_untrimmed,
            "n_trimmed": c.n_trimmed,
        })
        .to_string();

        ev_id.push(event_id);
        ev_hp.push(hp0);
        ev_ra.push(ra0);
        ev_dec.push(dec0);
        ev_snr.push(c.snr);
        ev_amp.push(c.flux);
        ev_amp_err.push(c.flux_err);
        ev_rate_ra.push(rate_ra);
        ev_rate_dec.push(rate_dec);
        ev_n_pts.push(c.n_epochs as i32);
        ev_params.push(Some(params_json));

        for (fi, f) in frames.iter().enumerate() {
            let (xk, yk) = place(fi);
            let (psi, phi) = stack::sample_frame_f64(f, xk, yk, true);
            if !(phi > 0.0) || !psi.is_finite() || !phi.is_finite() {
                continue;
            }
            let (rak, deck) = pixel_to_sky(xk, yk);
            let hpk = sky::try_healpix29(rak, deck)?;
            let exp_id = id::exposure(dataset, &format!("{section}_f{fi:04}_{:.6}", f.time_tdb));
            let sqrt_phi = phi.sqrt();

            det_exp.push(exp_id);
            det_hp.push(hpk);
            det_ra.push(rak);
            det_dec.push(deck);
            det_time.push(f.time_tdb);
            det_flux.push(psi / phi);
            det_flux_err.push(1.0 / sqrt_phi);
            det_snr.push(psi / sqrt_phi);
            det_event.push(Some(event_id));
        }
    }

    let n_ev = ev_id.len();
    let events_batch = Table::Events.batch(vec![
        ("event_id", i64s(ev_id)),
        ("healpix29", i64s(ev_hp)),
        ("dataset", same(dataset, n_ev)),
        ("band", same(band, n_ev)),
        ("search", same("shiftstack", n_ev)),
        ("kind", same("moving", n_ev)),
        ("ra", f64s(ev_ra)),
        ("dec", f64s(ev_dec)),
        ("time_start", f64s(vec![time_start; n_ev])),
        ("time_peak", f64s(vec![t0; n_ev])),
        ("time_end", f64s(vec![time_end; n_ev])),
        ("duration", f64s(vec![duration; n_ev])),
        ("snr", f64s(ev_snr)),
        ("amplitude", f64s(ev_amp)),
        ("amplitude_err", f64s(ev_amp_err)),
        ("rate_ra", f64s(ev_rate_ra)),
        ("rate_dec", f64s(ev_rate_dec)),
        ("n_points", i32s(ev_n_pts)),
        ("params", string_opt(ev_params)),
    ])?;

    let n_det = det_exp.len();
    let origin = Origin {
        dataset: dataset.to_string(),
        section: section.to_string(),
        software: format!("shiftstack {}", env!("CARGO_PKG_VERSION")),
        more: Vec::new(),
    };
    store.write(Table::Events, &origin, &events_batch)?;

    if n_det > 0 {
        let det_batch = Table::Detections.batch(vec![
            ("dataset", same(dataset, n_det)),
            ("band", same(band, n_det)),
            ("exposure_id", i64s(det_exp)),
            ("healpix29", i64s(det_hp)),
            ("ra", f64s(det_ra)),
            ("dec", f64s(det_dec)),
            ("time", f64s(det_time)),
            ("flux", f64s(det_flux)),
            ("flux_err", f64s(det_flux_err)),
            ("snr", f64s(det_snr)),
            ("event_id", i64_opt(det_event)),
            ("forced", bools(vec![true; n_det])),
            ("flag", i32s(vec![0; n_det])),
        ])?;
        store.write(Table::Detections, &origin, &det_batch)?;
    }

    Ok((n_ev, n_det))
}
