//! A small part of a run, finished or not, in one file for other people. Reads the run folder and never writes to it.
//!
//! The file is a tar archive of a store with the same tables as the run, so the tools that read a run also read this.

use crate::manifest::{Counts, Entry, Section};
use crate::store::{Local, Store};
use crate::tables;
use anyhow::{Context, Result, ensure};
use arrow::array::{BooleanArray, RecordBatch};
use arrow::compute::{concat_batches, filter_record_batch};
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use photdata::column;
use photdata::schema::Table;
use photdata::store::{self as common, Origin};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::Write as _;
use std::path::Path;

/// Files of the run that go into one file of each table. The same ones for every table.
const JOIN: usize = 500;

#[derive(Clone, Debug, Default)]
pub struct Options {
    /// Stars that must be in it, with all their events.
    pub stars: Vec<i64>,
    /// Light curves of this many more stars with a passing event, picked evenly.
    pub curves: usize,
    /// More files to put in: name and content.
    pub notes: Vec<(String, Vec<u8>)>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Exported {
    pub files: usize,
    pub events: usize,
    pub curves: usize,
    /// Listed stars without a saved light curve in the finished files.
    pub missing: usize,
    pub bytes: u64,
}

/// The `source_id` column of a csv file.
pub fn read_stars(path: &Path) -> Result<Vec<i64>> {
    let go = || -> Result<Vec<i64>> {
        let text = std::fs::read_to_string(path)?;
        let mut lines = text.lines();
        let place = lines.next().unwrap_or_default().split(',').position(|c| c.trim() == "source_id").context("no column source_id")?;
        lines
            .filter(|l| !l.trim().is_empty())
            .map(|l| {
                let id = l.split(',').nth(place).unwrap_or_default().trim();
                id.parse().with_context(|| format!("'{id}' is not a source_id"))
            })
            .collect()
    };
    go().with_context(|| path.display().to_string())
}

/// Mixes the bits of a number, so that the smallest results are an even pick of all stars.
fn shuffle(id: i64) -> u64 {
    let x = (id as u64 ^ (id as u64 >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    let x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

fn keep(b: &RecordBatch, f: impl Fn(usize) -> bool) -> Result<RecordBatch> {
    Ok(filter_record_batch(b, &(0..b.num_rows()).map(|i| Some(f(i))).collect::<BooleanArray>())?)
}

fn one(parts: Vec<RecordBatch>) -> Result<Option<RecordBatch>> {
    let Some(first) = parts.first() else { return Ok(None) };
    Ok(Some(concat_batches(&first.schema(), &parts)?).filter(|b| b.num_rows() > 0))
}

/// Also those that the common tables do not define, such as Gaia's own flags.
fn every_column(path: &Path, table: Table, only: Option<(&str, &[i64])>) -> Result<Vec<RecordBatch>> {
    let open = || -> Result<_> { Ok(ParquetRecordBatchReaderBuilder::try_new(File::open(path)?)?.schema().clone()) };
    let schema = open().with_context(|| path.display().to_string())?;
    common::read(path, table, &schema.fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>(), only)
}

/// Verdicts of the filter, counted: (status, kind, reasons).
type Tally = BTreeMap<(String, String, String), u64>;

fn events(path: &Path, stars: &[i64]) -> Result<(Vec<RecordBatch>, Tally)> {
    let (mut out, mut tally) = (Vec::new(), Tally::new());
    for b in every_column(path, Table::Events, None)? {
        let text = |c: &str| -> Result<Vec<String>> { Ok(column::texts(&b, c)?.into_iter().map(Option::unwrap_or_default).collect()) };
        let (status, kind, reasons, id) = (text("vet_status")?, text("kind")?, text("vet_reasons")?, column::ids(&b, "source_id")?);
        out.push(keep(&b, |i| status[i] == "pass" || stars.binary_search(&id[i]).is_ok())?);
        for ((s, k), r) in status.into_iter().zip(kind).zip(reasons) {
            *tally.entry((s, k, r)).or_default() += 1;
        }
    }
    Ok((out, tally))
}

/// The rows of some stars in the table of all stars.
fn stars_of(path: &Path, ids: &[i64]) -> Result<Vec<RecordBatch>> {
    let go = || -> Result<Vec<RecordBatch>> {
        ParquetRecordBatchReaderBuilder::try_new(File::open(path)?)?
            .build()?
            .map(|b| {
                let b = b?;
                let id = column::ids(&b, "source_id")?;
                keep(&b, |i| ids.binary_search(&id[i]).is_ok())
            })
            .collect()
    };
    go().with_context(|| path.display().to_string())
}

fn files_table(all: &[(&Section, &Entry)]) -> String {
    let mut t = "section\tcode\tfinished\tstars\tpoints\tevents\tpassed\tunconfirmed\tfake_dips\tfake_dips_found\tfake_dips_passed\tfake_dips_rejected\tfake_periods\tfake_periods_found\n".to_string();
    for (s, e) in all {
        let c: Counts = e.counts;
        let n = [c.stars, c.points, c.events, c.events_passed, c.events_unconfirmed, c.fake_dips, c.fake_dips_found, c.fake_dips_passed, c.fake_dips_rejected, c.fake_periods, c.fake_periods_found];
        writeln!(t, "{}\t{}\t{}\t{}", s.id, e.code, e.finished, n.map(|n| n.to_string()).join("\t")).unwrap();
    }
    t
}

/// `done` are the finished files, `about` a text for people, `name` the folder inside the archive.
pub fn export(run: &Local, done: &[(&Section, &Entry)], opt: &Options, about: &str, name: &str, to: &Path, tell: &(dyn Fn(usize) + Sync)) -> Result<Exported> {
    ensure!(!done.is_empty(), "no finished files yet");
    let mut listed = opt.stars.clone();
    listed.sort_unstable();
    listed.dedup();
    let file = |table: &str, s: &Section| run.root.join(tables::path(table, &s.id));
    let has = |table: &str, e: &Entry| e.outputs.iter().any(|o| o.0 == tables::path(table, &e.section));
    let said = std::sync::atomic::AtomicUsize::new(0);
    let step = || tell(said.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1);

    let dir = to.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    std::fs::create_dir_all(dir)?;
    // Readers of a folder skip names that start with a dot.
    let part = dir.join(format!(".{}.{}.part", to.file_name().context("no file name")?.to_string_lossy(), std::process::id()));
    let go = || -> Result<Exported> {
        let mut tar = tar::Builder::new(File::create(&part)?);
        let mut put = |path: &str, data: &[u8]| -> Result<()> {
            let mut h = tar::Header::new_gnu();
            h.set_size(data.len() as u64);
            h.set_mode(0o644);
            h.set_mtime(std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH)?.as_secs());
            Ok(tar.append_data(&mut h, format!("{name}/{path}"), data)?)
        };
        let origin = |section: &str| Origin {
            dataset: photdata::gaia::DR4.into(),
            section: section.into(),
            software: format!("survey export {}", env!("SURVEY_COMMIT")),
            more: vec![("part_of_run".into(), "true".into())],
        };
        put("about.txt", about.as_bytes())?;
        put("run.toml", &run.get("run.toml")?.unwrap_or_default())?;
        put("files.tsv", files_table(done).as_bytes())?;
        for (file, text) in &opt.notes {
            put(&format!("lists/{file}"), text)?;
        }
        let (path, bands) = tables::bands()?;
        put(&path, &bands)?;

        let (mut out, mut tally) = (Exported { files: done.len(), ..Default::default() }, Tally::new());
        // The stars with an event in the archive, for each chunk of files.
        let mut with_event: Vec<Vec<i64>> = Vec::new();
        let mut passing = Vec::new();
        for (k, chunk) in done.chunks(JOIN).enumerate() {
            let found = chunk.par_iter().map(|(s, _)| events(&file("events", s), &listed).inspect(|_| step())).collect::<Result<Vec<_>>>()?;
            let mut parts = Vec::new();
            for (b, t) in found {
                parts.extend(b);
                t.into_iter().for_each(|(k, n)| *tally.entry(k).or_default() += n);
            }
            let mut ids = Vec::new();
            if let Some(b) = one(parts)? {
                ids = column::ids(&b, "source_id")?;
                passing.extend(ids.iter().zip(column::texts(&b, "vet_status")?).filter(|x| x.1.as_deref() == Some("pass")).map(|x| *x.0));
                out.events += b.num_rows();
                let section = format!("part-{:03}", k + 1);
                put(&tables::path("events", &section), &common::encode(Table::Events, &origin(&section), &b)?)?;
            }
            ids.sort_unstable();
            ids.dedup();
            with_event.push(ids);
        }
        let mut t = "status\tkind\treasons\tevents\n".to_string();
        tally.iter().for_each(|((s, k, r), n)| writeln!(t, "{s}\t{k}\t{r}\t{n}").unwrap());
        put("verdicts.tsv", t.as_bytes())?;

        passing.sort_unstable();
        passing.dedup();
        passing.retain(|i| listed.binary_search(i).is_err());
        passing.sort_unstable_by_key(|&i| (shuffle(i), i));
        passing.truncate(opt.curves);
        let mut want: Vec<i64> = listed.iter().copied().chain(passing).collect();
        want.sort_unstable();

        let mut seen = Vec::new();
        for (k, (chunk, ids)) in done.chunks(JOIN).zip(&with_event).enumerate() {
            let section = format!("part-{:03}", k + 1);
            let read = |(s, e): &(&Section, &Entry)| -> Result<_> {
                let c = if has("measurements", e) && !want.is_empty() {
                    every_column(&file("measurements", s), Table::Measurements, Some(("source_id", &want)))?
                } else {
                    Vec::new()
                };
                let r = if has("stars", e) { stars_of(&file("stars", s), ids)? } else { Vec::new() };
                step();
                Ok((c, r))
            };
            let (curves, rows): (Vec<_>, Vec<_>) = chunk.par_iter().map(read).collect::<Result<Vec<_>>>()?.into_iter().unzip();
            if let Some(b) = one(curves.into_iter().flatten().collect())? {
                seen.extend(column::ids(&b, "source_id")?);
                seen.sort_unstable();
                seen.dedup();
                put(&tables::path("measurements", &section), &common::encode(Table::Measurements, &origin(&section), &b)?)?;
            }
            if let Some(b) = one(rows.into_iter().flatten().collect())? {
                put(&tables::path("stars", &section), &tables::encode_stars(&b, &origin(&section))?)?;
            }
        }
        out.curves = seen.len();
        out.missing = listed.iter().filter(|i| seen.binary_search(i).is_err()).count();
        let mut f = tar.into_inner()?;
        f.flush()?;
        f.sync_all()?;
        out.bytes = f.metadata()?.len();
        std::fs::rename(&part, to)?;
        Ok(out)
    };
    let done = go();
    if done.is_err() {
        std::fs::remove_file(&part).ok();
    }
    done
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stars_come_from_a_csv_column() {
        let p = std::env::temp_dir().join(format!("survey-stars-{}.csv", std::process::id()));
        std::fs::write(&p, "grade,source_id,depth\nweak,5,0.1\nstrong,4611686018427387905,0.2\n\n").unwrap();
        assert_eq!(read_stars(&p).unwrap(), [5, 4611686018427387905]);
        std::fs::write(&p, "source_id\n1e5\n").unwrap();
        assert!(read_stars(&p).is_err());
        // What quiet_dips.py writes when it finds nothing.
        std::fs::write(&p, "source_id\n").unwrap();
        assert!(read_stars(&p).unwrap().is_empty());
        std::fs::remove_file(&p).unwrap();
    }
}
