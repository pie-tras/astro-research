//! Where a run keeps its files. Everything a run reads back or writes goes through [`Store`], so
//! that a bucket can take the place of the local directory. Its operations are those a bucket has:
//! whole files, no appending and no renaming.

use anyhow::{Context, Result};
use std::fs::{self, File};
use std::io::{ErrorKind, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

static TEMP_SEQ: AtomicU64 = AtomicU64::new(0);

/// Names are relative and use `/`.
pub trait Store: Sync {
    /// Write a whole file. Afterwards a reader sees either the old file or the new one, never a part.
    fn put(&self, name: &str, data: &[u8]) -> Result<()>;
    /// None if there is no such file.
    fn get(&self, name: &str) -> Result<Option<Vec<u8>>>;
    /// Size in bytes, or None if there is no such file.
    fn size(&self, name: &str) -> Result<Option<u64>>;
    /// Does nothing if there is no such file.
    fn remove(&self, name: &str) -> Result<()>;
    /// Names of the files directly in a directory, without the directory. Empty if it does not exist.
    fn list(&self, dir: &str) -> Result<Vec<String>>;
    /// Bytes that can still be written, if there is a limit.
    fn free(&self) -> Result<Option<u64>>;
}

pub struct Local {
    pub root: PathBuf,
}

fn found<T>(r: std::io::Result<T>) -> std::io::Result<Option<T>> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e),
    }
}

impl Store for Local {
    fn put(&self, name: &str, data: &[u8]) -> Result<()> {
        let path = self.root.join(name);
        let dir = path.parent().context("a file needs a directory")?;
        let write = || -> std::io::Result<()> {
            fs::create_dir_all(dir)?;
            // A name starting with a dot is ignored by readers. Including PID and a monotonic sequence
            // number keeps concurrent workers (for example `--share` runs writing `bands/.../all.parquet`)
            // from colliding on the same staging file.
            let seq = TEMP_SEQ.fetch_add(1, Ordering::Relaxed);
            let part = dir.join(format!(
                ".{}.{}.{seq}.part",
                path.file_name().unwrap_or_default().to_string_lossy(),
                std::process::id(),
            ));
            let res = (|| -> std::io::Result<()> {
                let mut f = File::create(&part)?;
                f.write_all(data)?;
                // Without this, a power cut could leave the new name on an empty file.
                f.sync_all()?;
                drop(f);
                fs::rename(&part, &path)?;
                Ok(())
            })();
            if res.is_err() {
                let _ = fs::remove_file(&part);
            }
            res?;
            #[cfg(unix)]
            File::open(dir)?.sync_all()?;
            Ok(())
        };
        write().with_context(|| format!("write {}", path.display()))
    }

    fn get(&self, name: &str) -> Result<Option<Vec<u8>>> {
        let path = self.root.join(name);
        found(fs::read(&path)).with_context(|| format!("read {}", path.display()))
    }

    fn size(&self, name: &str) -> Result<Option<u64>> {
        let path = self.root.join(name);
        Ok(found(fs::metadata(&path)).with_context(|| path.display().to_string())?.map(|m| m.len()))
    }

    fn remove(&self, name: &str) -> Result<()> {
        let path = self.root.join(name);
        found(fs::remove_file(&path)).with_context(|| format!("remove {}", path.display()))?;
        Ok(())
    }

    fn list(&self, dir: &str) -> Result<Vec<String>> {
        let path = self.root.join(dir);
        let Some(entries) = found(fs::read_dir(&path)).with_context(|| path.display().to_string())? else {
            return Ok(Vec::new());
        };
        let mut names = Vec::new();
        for e in entries {
            let name = e?.file_name().to_string_lossy().into_owned();
            if !name.starts_with('.') {
                names.push(name);
            }
        }
        Ok(names)
    }

    fn free(&self) -> Result<Option<u64>> {
        Ok(Some(fs4::available_space(&self.root)?))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn concurrent_puts_to_same_path_do_not_collide() {
        let root = std::env::temp_dir().join(format!("survey-store-race-{}", std::process::id()));
        let _ = fs::remove_dir_all(&root);
        let store = Local { root: root.clone() };
        std::thread::scope(|s| {
            for t in 0..8usize {
                let store = &store;
                s.spawn(move || {
                    let payload = vec![b'a' + t as u8; 4096];
                    for _ in 0..25 {
                        store.put("bands/gaia_dr4/all.parquet", &payload).unwrap();
                    }
                });
            }
        });
        let got = store.get("bands/gaia_dr4/all.parquet").unwrap().unwrap();
        assert_eq!(got.len(), 4096);
        assert!(got.iter().all(|&b| b == got[0]));
        let leftover: Vec<_> = fs::read_dir(root.join("bands/gaia_dr4"))
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with('.'))
            .collect();
        assert!(leftover.is_empty(), "leftover temp files: {leftover:?}");
        let _ = fs::remove_dir_all(&root);
    }
}
