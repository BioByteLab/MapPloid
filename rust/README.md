# MapPloid Rust (v0.10.5)

**English** | [简体中文](README.zh-CN.md)

[Main documentation](../README.md) · [Command-line reference](../docs/CLI.md) · [Report guide](../docs/REPORT_GUIDE.md)

Native Linux x86_64 standalone executable for MapPloid v0.10.5. The release archive includes the binary and a small indexed example BAM. No Python, Conda, SAMtools, or GenMap installation is required at runtime.

## Quick start

Run inside the extracted release directory:

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

The default 100 bp k-mer example returns `synthetic_3x / 3x / CALLED`. Open `demo_result/report.html` offline to view the report.

## Running on your data

```bash
./mapploid prepare --reference genome.fa --out reference_assets
./mapploid call --assets reference_assets --bam sample.bam --out sample_result
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_results --threads 4
```

BAM files must be coordinate-sorted and indexed (`.bai` or `.csi`), with sequence names and lengths matching the uncompressed reference FASTA. Keep the original reference FASTA accessible because reference assets link to it. A BAM list contains one path per line (relative paths resolve from the list directory), and sample BAM filenames must be distinct.

For batches, `--threads N` (`-t N`) budgets `N` CPUs: at most `N` BAMs run concurrently with one compute thread per sample (default: `4`). Summary rows follow input order, and the CPU budget can be changed when resuming.

## Outputs

With fitted data, each sample directory contains:

| File | Description |
|---|---|
| `report.html` | Self-contained offline report with embedded model-fit figure and chromosome table |
| `result.tsv` | Ploidy call (`2x`/`3x`/`4x`), status, fitting SNP count, ΔBIC, and analyzed region size |
| `chromosome_support.tsv` | Per-sequence SNP counts, best model, BIC values, and status in natural sequence order |
| `evidence.pdf` / `evidence.png` | 2x/3x/4x model-fit figures (vector PDF and 600-dpi PNG), exported automatically |
| `regions.bed` | High-mappability regions analyzed for the sample |
| `run.log` | Run parameters, diagnostics, cache location, and execution errors |

When no fitted data are available, empty evidence figures are omitted and `chromosome_support.tsv` contains only its header. Failed runs still retain `result.tsv`, `report.html`, and `run.log`. Batch output directories contain `result.tsv`, `report.html`, `run.log`, and `samples/`.

`--export-figures` is accepted for backward compatibility (figures are already exported automatically). `--keep-details` retains intermediate stage tables in the external cache.

## Resuming and cache

Resume checkpoints, completion records, and lock files are stored outside the result directory under `${XDG_CACHE_HOME:-~/.cache}/mapploid`. Set `MAPPLOID_CACHE_DIR=/path/to/cache` to select another location outside the output directory. The active cache path is recorded in `run.log`.

Repeat the same command to resume interrupted jobs or reuse verified results. Intermediate files are cleaned up after verified completion unless `--keep-details` is set; failed or interrupted runs keep their checkpoints. For cluster runs, use the same shared cache directory with working file locks across nodes, and do not delete the cache while jobs are running.

Copied result directories remain readable offline. Moving an output directory or clearing/changing the cache requires a new output directory for recomputation.

**Upgrading from an earlier release:** Existing reference assets remain compatible without rebuilding. Please write runs from this release to a new output directory.

## Building from source

Build requirements: Linux x86_64, Rust/Cargo 1.88+, C compiler, GNU Make, `tar`, `bzip2`, and `zlib` development headers. Bundled font licensing is included in `assets/fonts/LICENSE.txt`.

```bash
cargo build --locked --release
cargo test --locked --release
python3 scripts/package.py
```
