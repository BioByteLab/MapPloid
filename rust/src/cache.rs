//! External run state; public result directories contain only user-facing files.
use crate::{json_file, read_json, verify};
use anyhow::{ensure, Context, Result};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::{
    fs,
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
};

pub const OUTPUT_SCHEMA: u32 = 5;

fn base(root: &Path) -> Result<PathBuf> {
    let base = if let Some(path) = std::env::var_os("MAPPLOID_CACHE_DIR") {
        PathBuf::from(path)
    } else {
        let user = if let Some(path) = std::env::var_os("XDG_CACHE_HOME") {
            PathBuf::from(path)
        } else {
            PathBuf::from(std::env::var_os("HOME").context("set MAPPLOID_CACHE_DIR or HOME")?)
                .join(".cache")
        };
        user.join("mapploid")
    };
    // Resolve symlinks before deciding whether the cache is outside the output.
    let absolute = std::path::absolute(base)?;
    let mut ancestor = absolute.as_path();
    let mut suffix = Vec::new();
    while !ancestor.exists() {
        suffix.push(ancestor.file_name().context("invalid cache path")?);
        ancestor = ancestor.parent().context("invalid cache parent")?;
    }
    let mut base = fs::canonicalize(ancestor)?;
    for part in suffix.into_iter().rev() {
        base.push(part);
    }
    ensure!(
        !base.starts_with(fs::canonicalize(root)?),
        "MAPPLOID_CACHE_DIR must be outside the output directory"
    );
    Ok(base)
}

pub fn directory(root: &Path) -> Result<PathBuf> {
    let root = fs::canonicalize(root)?;
    let info = fs::metadata(&root)?;
    let key = format!("{}\0{}\0{}", root.display(), info.dev(), info.ino());
    Ok(base(&root)?
        .join("rust/runs")
        .join(format!("{:x}", Sha256::digest(key.as_bytes()))))
}

pub fn open(root: &Path, request: &Value) -> Result<(fs::File, PathBuf)> {
    fs::create_dir_all(root)?;
    let root = fs::canonicalize(root)?;
    let lock_dir = base(&root)?.join("locks");
    fs::create_dir_all(&lock_dir)?;
    // Shared with the Python workflow. Never unlink locks: that breaks exclusivity.
    let key = format!("{:x}", Sha256::digest(root.to_string_lossy().as_bytes()));
    let lock = fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(lock_dir.join(format!("{key}.lock")))?;
    fs2::FileExt::try_lock_exclusive(&lock)
        .context("another process is using this output directory")?;
    let work = directory(&root)?;
    let path = work.join("request.json");
    if path.exists() {
        ensure!(
            read_json(&path)? == *request,
            "inputs or settings changed, use a new output directory"
        );
    } else {
        ensure!(
            fs::read_dir(&root)?.next().is_none(),
            "output directory has no matching run cache; use a new output directory"
        );
        json_file(&path, request)?;
    }
    Ok((lock, work))
}

pub fn verify_complete(root: &Path, work: &Path) -> Result<()> {
    let marker = work.join("complete.json");
    if marker.exists() {
        let record = read_json(&marker)?;
        verify(root, &record["sha256"])?;
        verify(work, &record["cache_sha256"])?;
    }
    Ok(())
}
