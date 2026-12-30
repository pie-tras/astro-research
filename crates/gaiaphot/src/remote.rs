//! Read selected columns and row groups of a parquet file over HTTP range requests.

use anyhow::{Context, Result, bail, ensure};
use arrow::record_batch::RecordBatch;
use bytes::{Buf, Bytes};
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReaderBuilder, RowSelection};
use parquet::file::metadata::page_index::PageIndexProvider;
use parquet::file::metadata::{ColumnChunkMask, PageIndexPolicy, ParquetMetaData, ParquetMetaDataReader};
use parquet::file::page_index::column_index::ColumnIndexMetaData;
use parquet::file::reader::{ChunkReader, Length};
use rayon::prelude::*;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};
use std::time::{Duration, Instant};

/// Bytes received by this process, for reporting.
pub static BYTES: AtomicU64 = AtomicU64::new(0);

static LIMIT: OnceLock<(f64, Mutex<Instant>)> = OnceLock::new();

/// Keep the average download rate of this process below `rate` bytes per second. Set it once,
/// before the first download.
pub fn limit_rate(rate: f64) {
    LIMIT.set((rate, Mutex::new(Instant::now()))).ok();
}

/// Wait for the turn of a download of `bytes`.
fn wait_turn(bytes: u64) {
    let Some((rate, next)) = LIMIT.get() else { return };
    let start = {
        let mut next = next.lock().unwrap();
        let start = (*next).max(Instant::now());
        *next = start + Duration::from_secs_f64(bytes as f64 / rate);
        start
    };
    std::thread::sleep(start.saturating_duration_since(Instant::now()));
}

fn agent() -> &'static ureq::Agent {
    static A: OnceLock<ureq::Agent> = OnceLock::new();
    A.get_or_init(|| {
        use ureq::tls::{RootCerts, TlsConfig};
        ureq::Agent::config_builder()
            .timeout_connect(Some(Duration::from_secs(30)))
            .timeout_global(Some(Duration::from_secs(600)))
            .max_idle_connections_per_host(32)
            // Use the operating system's certificate store, so corporate proxies work.
            .tls_config(TlsConfig::builder().root_certs(RootCerts::PlatformVerifier).build())
            .build()
            .into()
    })
}

/// Network transfers wait far more than they compute, so they get a pool wider than the CPU count.
fn io_pool() -> &'static rayon::ThreadPool {
    static P: OnceLock<rayon::ThreadPool> = OnceLock::new();
    P.get_or_init(|| rayon::ThreadPoolBuilder::new().num_threads(24).build().expect("start I/O threads"))
}

pub fn in_io_pool<R: Send>(f: impl FnOnce() -> R + Send) -> R {
    io_pool().install(f)
}

fn retry<T>(what: &str, mut f: impl FnMut() -> Result<T, ureq::Error>) -> Result<T> {
    let mut wait = Duration::from_millis(500);
    for attempt in 1.. {
        match f() {
            Ok(v) => return Ok(v),
            // Client errors will not improve on a retry, apart from throttling.
            Err(ureq::Error::StatusCode(c)) if c < 500 && c != 429 => bail!("{what}: HTTP {c}"),
            Err(e) if attempt == 4 => return Err(e).with_context(|| what.to_string()),
            Err(_) => std::thread::sleep(wait),
        }
        wait *= 2;
    }
    unreachable!()
}

pub fn get(url: &str) -> Result<Vec<u8>> {
    let body = retry(url, || agent().get(url).call()?.body_mut().with_config().limit(1 << 32).read_to_vec())?;
    BYTES.fetch_add(body.len() as u64, Relaxed);
    Ok(body)
}

/// `range` is the value after `bytes=`. Returns the body and the size of the whole file.
pub fn get_range(url: &str, range: &str) -> Result<(Bytes, u64)> {
    let (status, total, body) = retry(url, || {
        let mut r = agent().get(url).header("Range", format!("bytes={range}")).call()?;
        let total = r
            .headers()
            .get("content-range")
            .and_then(|v| v.to_str().ok()?.rsplit('/').next()?.parse::<u64>().ok());
        let status = r.status().as_u16();
        if status != 206 {
            return Ok((status, None, Vec::new()));
        }
        Ok((status, total, r.body_mut().with_config().limit(1 << 32).read_to_vec()?))
    })?;
    ensure!(status == 206, "{url}: server ignored the range request (HTTP {status})");
    BYTES.fetch_add(body.len() as u64, Relaxed);
    Ok((body.into(), total.with_context(|| format!("{url}: no Content-Range"))?))
}

fn part(url: &str, a: u64, b: u64) -> Result<Bytes> {
    wait_turn(b - a);
    let body = get_range(url, &format!("{a}-{}", b - 1))?.0;
    ensure!(body.len() as u64 == b - a, "{url}: short read");
    Ok(body)
}

/// Bytes `r` of a file, in parts side by side when there are many.
fn parts(url: &str, r: Range<u64>) -> Result<Bytes> {
    const PART: u64 = 8 << 20;
    if r.end - r.start <= PART {
        return part(url, r.start, r.end);
    }
    let n = (r.end - r.start).div_ceil(PART);
    let parts = (0..n)
        .into_par_iter()
        .map(|i| part(url, r.start + i * PART, (r.start + (i + 1) * PART).min(r.end)))
        .collect::<Result<Vec<_>>>()?;
    Ok(parts.concat().into())
}

/// A whole file over eight connections. A public server such as IRSA is slow on each, and should not get more at once.
pub fn get_whole(url: &str) -> Result<Bytes> {
    static P: OnceLock<rayon::ThreadPool> = OnceLock::new();
    let size = get_range(url, "0-0")?.1;
    P.get_or_init(|| rayon::ThreadPoolBuilder::new().num_threads(8).build().expect("start I/O threads")).install(|| parts(url, 0..size))
}

/// The parts of a remote file that were downloaded, readable as if it were the whole file.
#[derive(Clone)]
struct Sparse {
    len: u64,
    parts: Vec<(u64, Bytes)>,
}

impl Length for Sparse {
    fn len(&self) -> u64 {
        self.len
    }
}

impl Sparse {
    fn from(&self, start: u64) -> parquet::errors::Result<Bytes> {
        let i = self.parts.partition_point(|(s, _)| *s <= start);
        if let Some((s, b)) = i.checked_sub(1).map(|i| &self.parts[i]) && start - s < b.len() as u64 {
            return Ok(b.slice((start - s) as usize..));
        }
        Err(parquet::errors::ParquetError::General(format!("byte {start} was not downloaded")))
    }
}

impl ChunkReader for Sparse {
    type T = bytes::buf::Reader<Bytes>;
    fn get_read(&self, start: u64) -> parquet::errors::Result<Self::T> {
        Ok(self.from(start)?.reader())
    }
    fn get_bytes(&self, start: u64, length: usize) -> parquet::errors::Result<Bytes> {
        let b = self.from(start)?;
        if b.len() < length {
            return Err(parquet::errors::ParquetError::General(format!("{length} bytes at {start} were not downloaded")));
        }
        Ok(b.slice(..length))
    }
}

/// Join ranges that are closer together than the bytes a new request is worth.
fn coalesce(mut ranges: Vec<Range<u64>>) -> Vec<Range<u64>> {
    const GAP: u64 = 256 * 1024;
    ranges.sort_by_key(|r| r.start);
    let mut merged: Vec<Range<u64>> = Vec::new();
    for r in ranges {
        match merged.last_mut() {
            Some(m) if r.start <= m.end + GAP => m.end = m.end.max(r.end),
            _ => merged.push(r),
        }
    }
    merged
}

/// Inclusive ranges of the key column to look for.
pub type KeyRanges<'a> = &'a [(i64, i64)];

fn overlaps(ranges: KeyRanges, lo: i64, hi: i64) -> bool {
    ranges.iter().any(|&(a, b)| a <= hi && b >= lo)
}

/// A remote parquet file opened for one set of columns, looked up by an integer key column.
pub struct RemoteParquet {
    url: String,
    len: u64,
    meta: ArrowReaderMetadata,
    mask: ProjectionMask,
    key: usize,
}

impl RemoteParquet {
    /// Fetch and parse the footer. Two requests when the footer is larger than the first guess.
    pub fn open(url: &str, key: &str, columns: &[&str]) -> Result<RemoteParquet> {
        const GUESS: usize = 32 * 1024;
        let (mut tail, len) = get_range(url, &format!("-{GUESS}"))?;
        ensure!(tail.len() >= 12 && tail.ends_with(b"PAR1"), "{url} is not a parquet file");
        let footer = u32::from_le_bytes(tail[tail.len() - 8..tail.len() - 4].try_into()?) as usize;
        if footer + 8 > tail.len() {
            tail = get_range(url, &format!("-{}", footer + 8))?.0;
            ensure!(tail.len() == footer + 8, "{url}: short read");
        }
        let meta = ParquetMetaDataReader::decode_metadata(&tail[tail.len() - 8 - footer..tail.len() - 8])
            .with_context(|| format!("footer of {url}"))?;
        let schema = meta.file_metadata().schema_descr();
        for c in columns {
            ensure!(schema.root_schema().get_fields().iter().any(|f| f.name() == *c), "no column {c} in {url}");
        }
        let mask = ProjectionMask::columns(schema, columns.iter().copied());
        let key = (0..schema.num_columns())
            .find(|&i| schema.column(i).path().string() == key)
            .with_context(|| format!("{url} has no column {key}"))?;
        let meta = ArrowReaderMetadata::try_new(meta.into(), Default::default())?;
        Ok(RemoteParquet { url: url.into(), len, meta, mask, key })
    }

    /// Row groups whose key statistics overlap `ranges`. Those without statistics are kept.
    pub fn prune(&self, ranges: KeyRanges) -> Vec<usize> {
        use parquet::file::statistics::Statistics;
        let md = self.meta.metadata();
        (0..md.num_row_groups())
            .filter(|&g| match md.row_group(g).column(self.key).statistics() {
                Some(Statistics::Int64(s)) => match (s.min_opt(), s.max_opt()) {
                    (Some(&lo), Some(&hi)) => overlaps(ranges, lo, hi),
                    _ => true,
                },
                _ => true,
            })
            .collect()
    }

    /// Fetch the page index, if the file has one, so that [`Self::read`] can take single pages.
    pub fn load_page_index(&mut self) -> Result<()> {
        let md: &ParquetMetaData = self.meta.metadata();
        let leaves: Vec<usize> = (0..md.file_metadata().schema_descr().num_columns())
            .filter(|&i| i == self.key || self.mask.leaf_included(i))
            .collect();
        let mut wanted = Vec::new();
        for g in md.row_groups() {
            let Some(r) = g.column(self.key).column_index_range() else { return Ok(()) };
            wanted.push(r);
            for &i in &leaves {
                let Some(r) = g.column(i).offset_index_range() else { return Ok(()) };
                wanted.push(r);
            }
        }
        let bytes = self.download(wanted)?;
        let mut reader = ParquetMetaDataReader::new_with_metadata(md.clone())
            .with_page_index_policy(PageIndexPolicy::Optional)
            .with_column_index_mask(ColumnChunkMask::columns([self.key]))
            .with_offset_index_mask(ColumnChunkMask::columns(leaves));
        reader.read_page_indexes(&bytes)?;
        self.meta = ArrowReaderMetadata::try_new(reader.finish()?.into(), Default::default())?;
        Ok(())
    }

    /// Rows of the group on pages whose key bounds overlap `ranges`, or None without a page index.
    fn select(&self, index: &dyn PageIndexProvider, group: usize, ranges: KeyRanges) -> Option<RowSelection> {
        let ColumnIndexMetaData::INT64(bounds) = index.column_index(group, self.key)? else { return None };
        let pages = index.offset_index(group, self.key)?.page_locations();
        let rows = self.meta.metadata().row_group(group).num_rows() as usize;
        let hits = (0..pages.len())
            .filter(|&p| match (bounds.min_value(p), bounds.max_value(p)) {
                (Some(&lo), Some(&hi)) => overlaps(ranges, lo, hi),
                _ => false, // a page of nulls
            })
            .map(|p| pages[p].first_row_index as usize..pages.get(p + 1).map_or(rows, |n| n.first_row_index as usize));
        Some(RowSelection::from_consecutive_ranges(hits, rows))
    }

    /// Download and decode the opened columns of one row group, in the order they have in the file.
    /// The result holds every row whose key is in `ranges`, and usually some neighbours.
    pub fn read(&self, group: usize, ranges: KeyRanges) -> Result<RecordBatch> {
        let md = self.meta.metadata();
        let index = md.page_index();
        let selection = index.and_then(|i| self.select(&**i, group, ranges));
        let leaves = (0..md.file_metadata().schema_descr().num_columns()).filter(|&i| self.mask.leaf_included(i));
        let mut wanted: Vec<Range<u64>> = Vec::new();
        for i in leaves {
            let (start, len) = md.row_group(group).column(i).byte_range();
            match (&selection, index.and_then(|x| x.offset_index(group, i))) {
                (Some(s), Some(o)) => {
                    let pages = o.page_locations();
                    // Anything before the first data page is the dictionary.
                    wanted.extend(pages.first().map(|p| start..p.offset as u64).filter(|r| !r.is_empty()));
                    wanted.extend(s.scan_ranges(pages));
                }
                _ => wanted.push(start..start + len),
            }
        }
        let rows = md.row_group(group).num_rows() as usize;
        let mut builder = ParquetRecordBatchReaderBuilder::new_with_metadata(self.download(wanted)?, self.meta.clone())
            .with_projection(self.mask.clone())
            .with_row_groups(vec![group])
            .with_batch_size(selection.as_ref().map_or(rows, |s| s.row_count()).max(1));
        if let Some(s) = selection {
            builder = builder.with_row_selection(s);
        }
        let reader = builder.build()?;
        let schema = arrow::record_batch::RecordBatchReader::schema(&reader);
        let batches = reader.collect::<Result<Vec<_>, _>>()?;
        Ok(arrow::compute::concat_batches(&schema, &batches)?)
    }

    fn download(&self, wanted: Vec<Range<u64>>) -> Result<Sparse> {
        let merged = coalesce(wanted);
        let parts = in_io_pool(|| {
            merged.par_iter().map(|r| Ok((r.start, self.fetch(r.clone())?))).collect::<Result<Vec<_>>>()
        })?;
        Ok(Sparse { len: self.len, parts })
    }

    fn fetch(&self, r: Range<u64>) -> Result<Bytes> {
        parts(&self.url, r)
    }
}
