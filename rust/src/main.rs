mod cache;
mod counts;
mod figure;
mod model;
mod prepare;
mod report;
mod workflow;
use anyhow::{ensure, Context, Result};
use clap::{Args, Parser, Subcommand};
use serde_json::{json, Value};
use sha2::{Digest, Sha256};
use std::{
    fs, io,
    os::unix::fs::MetadataExt,
    path::{Component, Path, PathBuf},
};
const EXAMPLES: &str = "Examples:
  ./mapploid prepare --reference genome.fa --out reference_assets
  ./mapploid call --assets reference_assets --bam sample.bam --out sample_result";

const PREPARE_EXAMPLES: &str = "Examples:
  ./mapploid prepare --reference genome.fa --out reference_assets
  ./mapploid prepare --reference genome.fa --exclude-bed exclude.bed --out filtered_assets";

const CALL_EXAMPLES: &str = "Examples:
  ./mapploid call --assets reference_assets --bam sample.bam --out sample_result
  ./mapploid call --assets reference_assets --bam-list bams.txt --out batch_result";

#[derive(Parser)]
#[command(name="mapploid",version,about="Estimate sample ploidy from a reference genome and coordinate-sorted BAM files",after_help=EXAMPLES)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}
#[derive(Subcommand)]
enum Command {
    Prepare(Prepare),
    Call(Call),
}
#[derive(Args)]
#[command(after_help=PREPARE_EXAMPLES)]
struct Prepare {
    #[arg(long)]
    reference: PathBuf,
    #[arg(long)]
    out: PathBuf,
    #[arg(long, default_value_t = 100)]
    kmer: usize,
    #[arg(long, default_value_t = 10000)]
    min_region_length: usize,
    #[arg(long, default_value_t = 8)]
    threads: usize,
    #[arg(long)]
    exclude_bed: Vec<PathBuf>,
}
#[derive(Args)]
#[command(after_help=CALL_EXAMPLES)]
struct Call {
    #[arg(
        long,
        required_unless_present = "bam_list",
        conflicts_with = "bam_list"
    )]
    bam: Option<PathBuf>,
    #[arg(long, conflicts_with = "sample")]
    bam_list: Option<PathBuf>,
    /// Batch CPU budget: one BAM per worker, one compute thread per BAM (default: 4)
    #[arg(short = 't', long, conflicts_with = "bam", value_name = "N")]
    threads: Option<std::num::NonZeroUsize>,
    #[arg(long)]
    sample: Option<String>,
    #[arg(long)]
    assets: PathBuf,
    #[arg(long)]
    out: PathBuf,
    /// Retain intermediate tables in the external run cache after completion
    #[arg(long)]
    keep_details: bool,
    /// Compatibility option: model PDF and 600-dpi PNG are exported by default
    #[arg(long)]
    export_figures: bool,
    #[arg(long, default_value_t = 0.15)]
    allele_min: f64,
    #[arg(long, default_value_t = 0.85)]
    allele_max: f64,
    #[arg(long, default_value_t = 10)]
    min_depth: u32,
    #[arg(long)]
    max_depth: Option<u32>,
    #[arg(long, default_value_t = 20)]
    min_mapq: u8,
    #[arg(long, default_value_t = 20)]
    min_baseq: u8,
    #[arg(long, default_value_t = 2)]
    min_allele_reads: u32,
    #[arg(long, default_value_t = 0.95)]
    pair_purity: f64,
}
fn main() -> Result<()> {
    match Cli::parse().command {
        Command::Prepare(p) => {
            prepare::run(&p)?;
            println!("{}", p.out.display());
            Ok(())
        }
        Command::Call(c) => workflow::run(&c),
    }
}
fn atomic(path: &Path, bytes: &[u8]) -> Result<()> {
    fs::create_dir_all(path.parent().context("missing parent")?)?;
    let tmp = path.with_file_name(format!(
        ".{}.{}.tmp",
        path.file_name().unwrap().to_string_lossy(),
        std::process::id()
    ));
    fs::write(&tmp, bytes)?;
    fs::rename(tmp, path)?;
    Ok(())
}
fn json_file(path: &Path, value: &Value) -> Result<()> {
    atomic(path, &serde_json::to_vec_pretty(value)?)
}
fn read_json(path: &Path) -> Result<Value> {
    Ok(serde_json::from_reader(
        fs::File::open(path).with_context(|| path.display().to_string())?,
    )?)
}
fn checksum(path: &Path) -> Result<String> {
    let mut hash = Sha256::new();
    io::copy(&mut fs::File::open(path)?, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}
fn identity(p: &Path) -> Result<Value> {
    let path = fs::canonicalize(p)?;
    let s = fs::metadata(&path)?;
    Ok(json!({"path":path,"size":s.len(),"mtime_ns":s.mtime()*1_000_000_000+s.mtime_nsec()}))
}
fn lock_request(root: &Path, request: &Value) -> Result<fs::File> {
    fs::create_dir_all(root)?;
    let file = fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(root.join(".mapploid.lock"))?;
    fs2::FileExt::try_lock_exclusive(&file)
        .context("another process is using this output directory")?;
    let p = root.join("details/request.json");
    if p.exists() {
        ensure!(
            read_json(&p)? == *request,
            "inputs or settings changed, use a new output directory"
        )
    } else {
        for e in fs::read_dir(root)? {
            ensure!(
                e?.file_name() == ".mapploid.lock",
                "output directory already contains files"
            )
        }
        json_file(&p, request)?
    }
    Ok(file)
}
fn member(root: &Path, name: &str) -> Result<PathBuf> {
    let p = Path::new(name);
    ensure!(
        p.components().all(|c| matches!(c, Component::Normal(_))),
        "invalid relative path"
    );
    let dst = fs::canonicalize(root.join(p))?;
    ensure!(
        dst.starts_with(fs::canonicalize(root)?),
        "file outside output directory"
    );
    Ok(dst)
}
fn verify(root: &Path, hashes: &Value) -> Result<()> {
    for (name, h) in hashes.as_object().context("invalid checksums")? {
        ensure!(
            checksum(&member(root, name)?)? == h.as_str().context("invalid checksum")?,
            "modified output {name}"
        )
    }
    Ok(())
}
fn validate_assets(root: &Path) -> Result<Value> {
    let v = read_json(&root.join("assets.json"))?;
    ensure!(
        matches!(v["schema"].as_u64(), Some(1 | 2))
            && matches!(
                v["version"].as_str(),
                Some("0.10.1" | "0.10.2" | "0.10.3" | "0.10.4" | "0.10.5")
            ),
        "unsupported assets"
    );
    ensure!(
        identity(&root.join("reference.fa"))? == v["reference"],
        "reference FASTA changed"
    );
    verify(root, &v["sha256"])?;
    let stages = v["stages"].as_array().context("missing stages")?;
    ensure!(!stages.is_empty(), "empty stage list");
    let mut prev = None;
    for stage in stages {
        let n = stage["bases"].as_u64().context("invalid stage size")?;
        let f = stage["bed"].as_str().context("missing panel BED")?;
        ensure!(
            prev.is_none_or(|p| p < n) && v["sha256"].get(f).is_some(),
            "invalid panel manifest"
        );
        prev = Some(n)
    }
    Ok(v)
}
