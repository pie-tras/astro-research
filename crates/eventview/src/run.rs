//! Reads the run directories that the difference imaging tool writes (format version 1).

use crate::fits;
use crate::image::Image;
use crate::model::{Epoch, Event, EventSource, ImageKey, Rings, SkyFrame};
use anyhow::{Context, Result, ensure};
use arrow::array::{Array, ArrayRef, AsArray, RecordBatch};
use arrow::datatypes::{DataType, Float64Type, Int32Type, Int64Type};
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReader, ParquetRecordBatchReaderBuilder, RowSelection, RowSelector};
use std::collections::HashMap;
use std::fs::File;
use std::ops::Range;
use std::path::{Path, PathBuf};

const EPOCH_COLUMNS: [&str; 14] = [
    "epoch", "mjd_utc", "x", "y", "r_ap", "r_in", "r_out", "flux", "flux_err", "rel_flux", "rel_flux_err", "detected", "flag", "plane",
];

/// One or more runs, listed together.
pub struct Runs {
    runs: Vec<Run>,
    events: Vec<Event>,
    /// Run and row in `Run::rows` of each event.
    place: Vec<(usize, i64, Option<String>)>,
}

struct Run {
    dir: PathBuf,
    band: String,
    has_reference: bool,
    epochs: File,
    epochs_meta: ArrowReaderMetadata,
    rows: HashMap<i64, Range<usize>>,
    /// Paths of the full science and difference frame of each epoch.
    frames: HashMap<i32, [Option<String>; 2]>,
}

struct Table {
    file: File,
    meta: ArrowReaderMetadata,
}

impl Table {
    fn open(path: &Path) -> Result<Table> {
        let read = || -> Result<Table> {
            let file = File::open(path)?;
            let meta = ArrowReaderMetadata::load(&file, Default::default())?;
            Ok(Table { file, meta })
        };
        let table = read().with_context(|| format!("cannot read {}", path.display()))?;
        let version = table.note("format_version");
        ensure!(version == "1", "{} has format version '{version}', but this viewer reads version 1", path.display());
        Ok(table)
    }

    fn note(&self, key: &str) -> String {
        let notes = self.meta.metadata().file_metadata().key_value_metadata();
        notes.into_iter().flatten().find(|kv| kv.key == key).and_then(|kv| kv.value.clone()).unwrap_or_default()
    }

    fn rows(&self, columns: &[&str]) -> Result<ParquetRecordBatchReader> {
        read_rows(&self.file, &self.meta, columns, None)
    }
}

fn read_rows(file: &File, meta: &ArrowReaderMetadata, columns: &[&str], rows: Option<&Range<usize>>) -> Result<ParquetRecordBatchReader> {
    let mask = ProjectionMask::columns(meta.parquet_schema(), columns.iter().copied());
    let mut builder = ParquetRecordBatchReaderBuilder::new_with_metadata(file.try_clone()?, meta.clone()).with_projection(mask).with_batch_size(65536);
    if let Some(r) = rows {
        builder = builder.with_row_selection(RowSelection::from(vec![RowSelector::skip(r.start), RowSelector::select(r.len())]));
    }
    Ok(builder.build()?)
}

/// A column by name, converted to the type the format gives it.
fn column(batch: &RecordBatch, name: &str, kind: &DataType) -> Result<ArrayRef> {
    let c = batch.column_by_name(name).with_context(|| format!("column {name} is missing"))?;
    arrow::compute::cast(c, kind).with_context(|| format!("column {name} has the wrong type"))
}

/// Numbers, with NaN for null.
fn numbers(batch: &RecordBatch, name: &str) -> Result<Vec<f64>> {
    let c = column(batch, name, &DataType::Float64)?;
    Ok(c.as_primitive::<Float64Type>().iter().map(|v| v.unwrap_or(f64::NAN)).collect())
}

fn strings(batch: &RecordBatch, name: &str) -> Result<Vec<Option<String>>> {
    let c = column(batch, name, &DataType::Utf8)?;
    Ok(c.as_string::<i32>().iter().map(|v| v.filter(|s| !s.is_empty()).map(String::from)).collect())
}

fn integers(batch: &RecordBatch, name: &str) -> Result<Vec<Option<i32>>> {
    let c = column(batch, name, &DataType::Int32)?;
    Ok(c.as_primitive::<Int32Type>().iter().collect())
}

fn flag_text(flag: i32) -> Option<String> {
    let names = [(1, "masked pixels in the aperture"), (2, "too few annulus pixels"), (4, "off the image"), (8, "frame rejected")];
    let mut why: Vec<String> = names.iter().filter(|(bit, _)| flag & bit != 0).map(|(_, n)| n.to_string()).collect();
    if flag & !15 != 0 {
        why.push(format!("flag {flag}"));
    }
    (!why.is_empty()).then(|| why.join(", "))
}

impl Runs {
    pub fn open(dirs: &[PathBuf]) -> Result<Runs> {
        let mut all = Runs { runs: Vec::new(), events: Vec::new(), place: Vec::new() };
        for dir in dirs {
            all.add(dir).with_context(|| format!("cannot open the run {}", dir.display()))?;
        }
        Ok(all)
    }

    /// The run that an event belongs to.
    pub fn directory(&self, event: usize) -> &Path {
        &self.runs[self.place[event].0].dir
    }

    fn add(&mut self, dir: &Path) -> Result<()> {
        let table = Table::open(&dir.join("events.parquet"))?;
        let band = table.note("filter");
        let unit = table.note("flux_unit");
        let dataset = [table.note("instrument"), band.clone(), table.note("dataset")].into_iter().filter(|s| !s.is_empty()).collect::<Vec<_>>().join(" ");
        let ref_path = dir.join("reference.fits");
        let has_reference = ref_path.exists();
        let reference = fits::find(&ref_path, "");
        let sky: Option<SkyFrame> = reference.ok().and_then(|(_, h)| h.sky_frame());

        for batch in table.rows(&["event_id", "kind", "ra", "dec", "snr", "ref_flux", "cutout_path"])? {
            let b = batch?;
            let ids = column(&b, "event_id", &DataType::Int64)?;
            let (kinds, paths) = (strings(&b, "kind")?, strings(&b, "cutout_path")?);
            let [ra, dec, snr, ref_flux] = ["ra", "dec", "snr", "ref_flux"].map(|n| numbers(&b, n));
            let (ra, dec, snr, ref_flux) = (ra?, dec?, snr?, ref_flux?);
            for (i, id) in ids.as_primitive::<Int64Type>().iter().enumerate() {
                let id = id.context("an event has no event_id")?;
                let relative = ref_flux[i].is_finite();
                self.place.push((self.runs.len(), id, paths[i].clone()));
                self.events.push(Event {
                    id: id.to_string(),
                    kind: kinds[i].clone().unwrap_or_else(|| "unknown".into()),
                    dataset: dataset.clone(),
                    band: (!band.is_empty()).then(|| band.clone()),
                    store_event_id: None,
                    store_dataset: None,
                    vet_status: None,
                    ra: ra[i],
                    dec: dec[i],
                    significance: snr[i],
                    flux_label: if relative { "Flux / reference flux".into() } else { format!("Difference flux ({unit})") },
                    baseline: if relative { 1.0 } else { 0.0 },
                    time_scale: "UTC".into(),
                    sky,
                });
            }
        }

        let table = Table::open(&dir.join("event_epochs.parquet"))?;
        let rows = index(&table)?;

        let images = Table::open(&dir.join("images.parquet"))?;
        let mut frames = HashMap::new();
        for batch in images.rows(&["epoch", "science_path", "diff_path"])? {
            let b = batch?;
            let paths = strings(&b, "science_path")?.into_iter().zip(strings(&b, "diff_path")?);
            for (epoch, (science, diff)) in integers(&b, "epoch")?.into_iter().zip(paths) {
                frames.insert(epoch.context("an image has no epoch")?, [science, diff]);
            }
        }
        self.runs.push(Run { dir: dir.into(), band, has_reference, epochs: table.file, epochs_meta: table.meta, rows, frames });
        Ok(())
    }
}

/// Finds the rows of each event, so that one light curve can be read on its own.
fn index(table: &Table) -> Result<HashMap<i64, Range<usize>>> {
    let mut rows: HashMap<i64, Range<usize>> = HashMap::new();
    let mut current: Option<(i64, usize)> = None;
    let mut row = 0;
    let mut close = |current: Option<(i64, usize)>, end: usize| match current {
        Some((id, start)) => {
            ensure!(rows.insert(id, start..end).is_none(), "event_epochs.parquet is not sorted by event_id");
            Ok(())
        }
        None => Ok(()),
    };
    for batch in table.rows(&["event_id"])? {
        let ids = column(&batch?, "event_id", &DataType::Int64)?;
        ensure!(ids.null_count() == 0, "event_epochs.parquet has rows without an event_id");
        for &id in ids.as_primitive::<Int64Type>().values() {
            if current.is_none_or(|(c, _)| c != id) {
                close(current, row)?;
                current = Some((id, row));
            }
            row += 1;
        }
    }
    close(current, row)?;
    Ok(rows)
}

impl EventSource for Runs {
    fn title(&self) -> String {
        let name = |r: &Run| r.dir.file_name().map_or_else(|| r.dir.display().to_string(), |n| n.to_string_lossy().into_owned());
        self.runs.iter().map(name).collect::<Vec<_>>().join(", ")
    }

    fn events(&self) -> &[Event] {
        &self.events
    }

    fn epochs(&self, event: usize) -> Result<Vec<Epoch>> {
        let (run, id, cutout) = &self.place[event];
        let run = &self.runs[*run];
        let relative = self.events[event].baseline == 1.0;
        let Some(rows) = run.rows.get(id) else { return Ok(Vec::new()) };
        let key = |path: &str, hdu: &str, plane: usize| Some(ImageKey { file: run.dir.join(path), hdu: hdu.into(), plane });
        let reference = if run.has_reference {
            key("reference.fits", "", 0)
        } else {
            cutout.as_deref().and_then(|path| key(path, "REF", 0))
        };

        let mut out = Vec::with_capacity(rows.len());
        for batch in read_rows(&run.epochs, &run.epochs_meta, &EPOCH_COLUMNS, Some(rows))? {
            let b = batch?;
            let n = |name| numbers(&b, name);
            let (mjd, x, y, ap, inner, outer) = (n("mjd_utc")?, n("x")?, n("y")?, n("r_ap")?, n("r_in")?, n("r_out")?);
            let (diff, diff_err) = (n("flux")?, n("flux_err")?);
            let (flux, flux_err) = if relative { (n("rel_flux")?, n("rel_flux_err")?) } else { (diff.clone(), diff_err.clone()) };
            let (epoch, flag, plane) = (integers(&b, "epoch")?, integers(&b, "flag")?, integers(&b, "plane")?);
            let detected = column(&b, "detected", &DataType::Boolean)?;
            for i in 0..b.num_rows() {
                let full = epoch[i].and_then(|e| run.frames.get(&e));
                // Full frames show more of the surroundings, so they come before the cutout;
                // if full frames were pruned, fall back to the cutout cube when present.
                let image = |which: usize, hdu: &str| {
                    let cutout_key = || -> Option<ImageKey> {
                        let path = cutout.as_deref()?;
                        let p = usize::try_from(plane[i]?).ok()?;
                        key(path, hdu, p)
                    };
                    match full.and_then(|f| f[which].as_ref()) {
                        Some(path) if run.dir.join(path).exists() => key(path, "", 0),
                        Some(path) => cutout_key().or_else(|| key(path, "", 0)),
                        None => cutout_key(),
                    }
                };
                out.push(Epoch {
                    mjd: mjd[i],
                    band: run.band.clone(),
                    flux: flux[i],
                    flux_err: flux_err[i],
                    snr: diff[i] / diff_err[i],
                    problem: flag_text(flag[i].unwrap_or(0)),
                    detected: detected.is_valid(i) && detected.as_boolean().value(i),
                    x: x[i],
                    y: y[i],
                    rings: Rings { aperture: ap[i], annulus_in: inner[i], annulus_out: outer[i] },
                    images: [reference.clone(), image(0, "SCI"), image(1, "DIFF")],
                });
            }
        }
        // Without a time, there is no place for a point on the graph.
        out.retain(|e| e.mjd.is_finite());
        out.sort_by(|a, b| a.mjd.total_cmp(&b.mjd));
        Ok(out)
    }

    fn image(&self, key: &ImageKey) -> Result<Image> {
        fits::open(&key.file, &key.hdu, key.plane)
    }

    fn labels_path(&self, event: usize) -> Option<PathBuf> {
        self.place.get(event).map(|(run, _, _)| self.runs[*run].dir.join("labels.jsonl"))
    }

    fn all_labels_paths(&self) -> Vec<PathBuf> {
        let mut paths = Vec::new();
        for run in &self.runs {
            let p = run.dir.join("labels.jsonl");
            if !paths.contains(&p) {
                paths.push(p);
            }
        }
        paths
    }
}
