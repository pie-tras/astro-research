//! Writes a small run in format version 1 and reads it back.

use arrow::array::*;
use eventview::{model::*, run::Runs};
use parquet::{arrow::ArrowWriter, file::metadata::KeyValue, file::properties::WriterProperties};
use std::{fs::File, io::Write, path::Path, path::PathBuf, sync::Arc};

fn table(path: &Path, version: &str, columns: Vec<(&str, ArrayRef)>) {
    let batch = RecordBatch::try_from_iter_with_nullable(columns.into_iter().map(|(n, c)| (n, c, true))).unwrap();
    let notes = [("format_version", version), ("dataset", "test"), ("instrument", "WFI"), ("filter", "F146"), ("flux_unit", "uJy")];
    let notes = notes.iter().map(|(k, v)| KeyValue::new(k.to_string(), v.to_string())).collect();
    // Small pages and groups, so that a light curve is spread over several.
    let properties = WriterProperties::builder().set_key_value_metadata(Some(notes)).set_max_row_group_row_count(Some(3)).build();
    let mut w = ArrowWriter::try_new(File::create(path).unwrap(), batch.schema(), Some(properties)).unwrap();
    w.write(&batch).unwrap();
    w.close().unwrap();
}

fn hdu(out: &mut Vec<u8>, first: &str, axes: &[usize], extra: &[&str], pixels: &[f32]) {
    let mut cards = vec![first.to_string(), "BITPIX  =                  -32 / float".into(), format!("NAXIS   = {:20}", axes.len())];
    cards.extend(axes.iter().enumerate().map(|(i, n)| format!("NAXIS{}  = {n:20}", i + 1)));
    cards.extend(extra.iter().map(|s| s.to_string()));
    cards.push("END".into());
    cards.iter().for_each(|c| out.extend(format!("{c:<80}").bytes()));
    out.resize(out.len().next_multiple_of(2880), b' ');
    pixels.iter().for_each(|p| out.extend(p.to_be_bytes()));
    out.resize(out.len().next_multiple_of(2880), 0);
}

fn write_run(name: &str, version: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("eventview-{name}-{}", std::process::id()));
    std::fs::create_dir_all(dir.join("cutouts")).unwrap();
    let f = |v: &[f64]| Arc::new(Float64Array::from(v.to_vec())) as ArrayRef;
    let i = |v: &[Option<i32>]| Arc::new(Int32Array::from(v.to_vec())) as ArrayRef;
    let s = |v: Vec<Option<&str>>| Arc::new(StringArray::from(v)) as ArrayRef;
    let id = |v: &[i64]| Arc::new(Int64Array::from(v.to_vec())) as ArrayRef;

    table(&dir.join("events.parquet"), version, vec![
        ("event_id", id(&[70, 5, 9])),
        ("kind", s(vec![Some("variable"), Some("transient"), Some("moving")])),
        ("ra", f(&[80.0; 3])),
        ("dec", f(&[-69.0; 3])),
        ("snr", f(&[40.0, 12.0, 8.0])),
        ("ref_flux", Arc::new(Float64Array::from(vec![Some(2.0), None, None]))),
        ("cutout_path", s(vec![Some("cutouts/70.fits"), None, None])),
    ]);
    // Event 5 comes first with 4 rows, then event 70 with 3. Event 9 has none.
    let rows = 7;
    table(&dir.join("event_epochs.parquet"), version, vec![
        ("event_id", id(&[5, 5, 5, 5, 70, 70, 70])),
        ("epoch", i(&[0, 1, 2, 3, 0, 1, 2].map(Some))),
        ("mjd_utc", f(&(0..rows).map(|k| 61000.0 + k as f64).collect::<Vec<_>>())),
        ("x", f(&[31.0; 7])),
        ("y", f(&[42.0; 7])),
        ("r_ap", f(&[2.0; 7])),
        ("r_in", f(&[4.0; 7])),
        ("r_out", f(&[6.0; 7])),
        ("flux", f(&(0..rows).map(|k| k as f64).collect::<Vec<_>>())),
        ("flux_err", f(&[0.5; 7])),
        ("rel_flux", Arc::new(Float64Array::from(vec![None, None, None, None, Some(3.0), Some(3.5), None]))),
        ("rel_flux_err", f(&[0.25; 7])),
        ("detected", Arc::new(BooleanArray::from(vec![false, false, false, true, true, true, false]))),
        ("flag", i(&[0, 0, 0, 0, 0, 0, 9].map(Some))),
        ("plane", i(&[None, None, None, None, Some(0), Some(1), None])),
    ]);
    table(&dir.join("images.parquet"), version, vec![
        ("epoch", i(&[0, 1, 2, 3].map(Some))),
        ("science_path", s(vec![None, None, None, Some("frames/3.fits")])),
        ("diff_path", s(vec![None; 4])),
    ]);

    // North is up and east is left after a quarter turn.
    let wcs = ["CD1_1   = 0.0", "CD1_2   = -3.0555555E-05", "CD2_1   = -3.0555555D-05 / turned", "CD2_2   = 0.0"];
    let mut fits = Vec::new();
    hdu(&mut fits, "SIMPLE  =                    T", &[60, 50], &wcs, &vec![1.0; 3000]);
    File::create(dir.join("reference.fits")).unwrap().write_all(&fits).unwrap();

    let mut fits = Vec::new();
    hdu(&mut fits, "SIMPLE  =                    T", &[], &[], &[]);
    let place = |name| ["X0      =                   21", "Y0      =                   32", name];
    let cube: Vec<f32> = (0..2 * 20 * 19).map(|p| p as f32).collect();
    hdu(&mut fits, "XTENSION= 'IMAGE   '", &[20, 19], &place("EXTNAME = 'REF     '"), &cube[..380]);
    hdu(&mut fits, "XTENSION= 'IMAGE   '", &[20, 19, 2], &place("EXTNAME = 'SCI     '"), &cube);
    let negative: Vec<f32> = cube.iter().map(|p| -p).collect();
    hdu(&mut fits, "XTENSION= 'IMAGE   '", &[20, 19, 2], &place("EXTNAME = 'DIFF'"), &negative);
    File::create(dir.join("cutouts/70.fits")).unwrap().write_all(&fits).unwrap();
    dir
}

#[test]
fn reads_light_curves_and_cutouts() {
    let dir = write_run("good", "1");
    let runs = Runs::open(&[dir.clone(), dir.clone()]).unwrap();
    assert_eq!(runs.events().len(), 6);
    let e = &runs.events()[0];
    assert_eq!((e.id.as_str(), e.baseline, e.dataset.as_str()), ("70", 1.0, "WFI F146 test"));
    let sky = e.sky.unwrap();
    assert!((sky.arcsec_per_pixel - 0.11).abs() < 1e-6);
    assert!((sky.north[0] + 1.0).abs() < 1e-9 && (sky.east[1] + 1.0).abs() < 1e-9, "{sky:?}");

    let c = runs.epochs(0).unwrap();
    assert_eq!(c.iter().map(|e| e.mjd).collect::<Vec<_>>(), [61004.0, 61005.0, 61006.0]);
    assert_eq!((c[1].flux, c[1].flux_err, c[1].snr), (3.5, 0.25, 10.0));
    assert!(c[2].flux.is_nan() && !c[2].usable());
    assert_eq!(c[2].problem.as_deref(), Some("masked pixels in the aperture, frame rejected"));
    assert!(c[2].images[1].is_none());

    // Plane 1 of the difference cube, at the event's own pixel.
    let image = runs.image(c[1].images[Plane::Difference as usize].as_ref().unwrap()).unwrap();
    assert_eq!((image.x0, image.y0), (21, 32));
    assert_eq!(image.pixel(31 - 21, 42 - 32), Some(-(380.0 + 10.0 * 20.0 + 10.0)));
    assert_eq!(runs.image(c[1].images[0].as_ref().unwrap()).unwrap().width, 60);

    // Difference fluxes where there is no reference flux, and full frames where they were saved.
    let t = runs.epochs(1).unwrap();
    assert_eq!(t.iter().map(|e| e.flux).collect::<Vec<_>>(), [0.0, 1.0, 2.0, 3.0]);
    assert_eq!(t[3].images[1].as_ref().unwrap().file, dir.join("frames/3.fits"));
    assert!(runs.image(t[3].images[1].as_ref().unwrap()).is_err());
    assert!(runs.epochs(2).unwrap().is_empty());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn other_versions_are_refused() {
    let dir = write_run("future", "2");
    let error = format!("{:#}", Runs::open(std::slice::from_ref(&dir)).err().unwrap());
    assert!(error.contains("format version '2'"), "{error}");
    std::fs::remove_dir_all(dir).unwrap();
}
