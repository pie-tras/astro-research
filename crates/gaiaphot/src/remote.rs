//! Read selected columns and row groups of a parquet file over HTTP range requests.

use anyhow::{Context, Result, bail, ensure};
use arrow::record_batch::RecordBatch;
use bytes::{Buf, Bytes};
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ParquetRecordBatchReaderBuilder};
use parquet::file::metadata::ParquetMetaDataReader;
use parquet::file::reader::{ChunkReader, Length};
use rayon::prelude::*;
use std::ops::Range;
use std::sync::OnceLock;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Duration;

/// Bytes received by this process, for reporting.
pub static BYTES: AtomicU64 = AtomicU64::new(0);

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
fn get_range(url: &str, range: &str) -> Result<(Bytes, u64)> {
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
        if let Some((s, b)) = i.checked_sub(1).map(|i| &self.parts[i]) {
            if start - s < b.len() as u64 {
                return Ok(b.slice((start - s) as usize..));
            }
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

pub struct RemoteParquet {
    pub url: String,
    len: u64,
    pub meta: ArrowReaderMetadata,
}

impl RemoteParquet {
    /// Fetch and parse the footer. Two requests when the footer is larger than the first guess.
    pub fn open(url: &str) -> Result<RemoteParquet> {
        const GUESS: usize = 256 * 1024;
        let (mut tail, len) = get_range(url, &format!("-{GUESS}"))?;
        ensure!(tail.len() >= 12 && tail.ends_with(b"PAR1"), "{url} is not a parquet file");
        let footer = u32::from_le_bytes(tail[tail.len() - 8..tail.len() - 4].try_into()?) as usize;
        if footer + 8 > tail.len() {
            tail = get_range(url, &format!("-{}", footer + 8))?.0;
        }
        let meta = ParquetMetaDataReader::decode_metadata(&tail[tail.len() - 8 - footer..tail.len() - 8])
            .with_context(|| format!("footer of {url}"))?;
        let meta = ArrowReaderMetadata::try_new(meta.into(), Default::default())?;
        Ok(RemoteParquet { url: url.into(), len, meta })
    }

    /// Row groups whose `column` statistics overlap any of the inclusive `ranges`. Row groups
    /// without statistics are kept.
    pub fn prune(&self, column: &str, ranges: &[(i64, i64)]) -> Result<Vec<usize>> {
        use parquet::file::statistics::Statistics;
        let md = self.meta.metadata();
        let schema = md.file_metadata().schema_descr();
        let col = (0..schema.num_columns())
            .find(|&i| schema.column(i).path().string() == column)
            .with_context(|| format!("{} has no column {column}", self.url))?;
        Ok((0..md.num_row_groups())
            .filter(|&g| match md.row_group(g).column(col).statistics() {
                Some(Statistics::Int64(s)) => match (s.min_opt(), s.max_opt()) {
                    (Some(&lo), Some(&hi)) => ranges.iter().any(|&(a, b)| a <= hi && b >= lo),
                    _ => true,
                },
                _ => true,
            })
            .collect())
    }

    /// Download and decode `columns` of one row group, in the order they have in the file.
    pub fn read(&self, group: usize, columns: &[&str]) -> Result<RecordBatch> {
        let md = self.meta.metadata();
        let schema = md.file_metadata().schema_descr();
        for c in columns {
            ensure!(schema.root_schema().get_fields().iter().any(|f| f.name() == *c), "no column {c} in {}", self.url);
        }
        let mask = ProjectionMask::columns(schema, columns.iter().copied());
        let mut wanted: Vec<Range<u64>> = (0..schema.num_columns())
            .filter(|&i| mask.leaf_included(i))
            .map(|i| {
                let (start, len) = md.row_group(group).column(i).byte_range();
                start..start + len
            })
            .collect();
        wanted.sort_by_key(|r| r.start);
        // A new request costs about as much as this many extra bytes.
        const GAP: u64 = 256 * 1024;
        let mut merged: Vec<Range<u64>> = Vec::new();
        for r in wanted {
            match merged.last_mut() {
                Some(m) if r.start <= m.end + GAP => m.end = m.end.max(r.end),
                _ => merged.push(r),
            }
        }
        let parts = in_io_pool(|| {
            merged.par_iter().map(|r| Ok((r.start, self.fetch(r.clone())?))).collect::<Result<Vec<_>>>()
        })?;
        let sparse = Sparse { len: self.len, parts };
        let rows = md.row_group(group).num_rows() as usize;
        let reader = ParquetRecordBatchReaderBuilder::new_with_metadata(sparse, self.meta.clone())
            .with_projection(mask)
            .with_row_groups(vec![group])
            .with_batch_size(rows.max(1))
            .build()?;
        let schema = arrow::record_batch::RecordBatchReader::schema(&reader);
        let batches = reader.collect::<Result<Vec<_>, _>>()?;
        Ok(arrow::compute::concat_batches(&schema, &batches)?)
    }

    fn fetch(&self, r: Range<u64>) -> Result<Bytes> {
        const PART: u64 = 8 << 20;
        let one = |a: u64, b: u64| -> Result<Bytes> {
            let body = get_range(&self.url, &format!("{a}-{}", b - 1))?.0;
            ensure!(body.len() as u64 == b - a, "{}: short read", self.url);
            Ok(body)
        };
        if r.end - r.start <= PART {
            return one(r.start, r.end);
        }
        let n = (r.end - r.start).div_ceil(PART);
        let parts = (0..n)
            .into_par_iter()
            .map(|i| one(r.start + i * PART, (r.start + (i + 1) * PART).min(r.end)))
            .collect::<Result<Vec<_>>>()?;
        Ok(parts.concat().into())
    }
}
