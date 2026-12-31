# MapPloid 0.10.5

<p align="center">
  <img src="assets/brand/mapploid-wordmark.svg" width="580" alt="MapPloid">
</p>

**English** | [简体中文](README.zh-CN.md)

Infer sample ploidy (2x, 3x, 4x) from allele frequencies in high-mappability reference regions.

## Installation

### Linux x86_64 standalone executable (Rust)

No Python, Conda, SAMtools, or GenMap required at runtime. Download the [Linux x86_64 archive](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz) and its [SHA-256 checksum](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz.sha256) into the same directory, then verify, extract, and run the bundled example:

```bash
sha256sum -c mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz.sha256
tar -xzf mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz
cd mapploid-0.10.5-rust.1-output5-linux-x86_64
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

The example uses the default 100 bp k-mer and should return `3x` and `CALLED` for `synthetic_3x`. Open `demo_result/report.html` offline to view the report.

### Python installation

Requires Linux and Python 3.10+. The environment below includes NumPy 1.26+, SciPy 1.11+, pysam 0.22+, matplotlib 3.8+, SAMtools, and GenMap.

```bash
conda env create -f environment.yml
conda activate mapploid
python -m pip install --no-deps .
mapploid --version
```

With an existing environment, install with `python -m pip install .` and ensure SAMtools and GenMap are on `PATH`.

## Try the example (Python)

From the repository root, with the `mapploid` environment active:

```bash
python examples/quickstart/run.py
```

This generates synthetic inputs, runs GenMap to prepare reference regions, and checks for `CALLED 3x` without external downloads. The example verifies the software workflow and has no biological meaning. Open `examples/quickstart/output/result/report.html`; the same directory contains `result.tsv`, `chromosome_support.tsv`, `evidence.pdf`, and `evidence.png`.

## Basic workflow

Use coordinate-sorted, indexed BAMs (`.bai` or `.csi`) with reference sequence names and lengths matching the uncompressed FASTA. (With the standalone executable, replace `mapploid` with `./mapploid`.)

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

For BAM lists, `--threads N` (short form `-t N`) budgets `N` CPUs: at most `N` BAMs run concurrently, with one compute thread per sample (default: `4`). Summary rows follow the input order, and you can adjust the CPU budget when resuming a batch.

`bams.txt` contains one BAM path per line. Reuse reference assets for the same reference and preparation settings. Repeat the same command to resume interrupted runs or reuse verified results.

## Results

| File | Description |
|---|---|
| `report.html` | Offline summary report; batch reports link to individual sample reports |
| `result.tsv` | Ploidy call, status, fitting SNP count, ΔBIC, and analyzed region size |
| `regions.bed` | High-mappability regions analyzed for the sample |
| `chromosome_support.tsv` | Per-sequence SNP counts, best model, BIC values, and status |
| `evidence.pdf` / `evidence.png` | 2x/3x/4x model-fit figures (vector PDF and 600-dpi PNG), exported automatically |
| `run.log` | Run parameters, diagnostics, cache location, execution messages, and errors |

`CALLED` reports `2x`, `3x`, or `4x`; `UNCERTAIN` means no definitive call; `FAILED` means a runtime error. Batch output directories contain `result.tsv`, `report.html`, `run.log`, and `samples/`.

Resume checkpoints and lock files are stored outside the result directory under `${XDG_CACHE_HOME:-~/.cache}/mapploid` (set `MAPPLOID_CACHE_DIR` to choose another location; the active path is logged in `run.log`). Intermediate stage files are cleaned up automatically after verified completion unless `--keep-details` is set.

**Upgrading from an earlier release:** Keep older result directories as-is and write new runs to a fresh output directory. Existing reference assets created with `mapploid prepare` remain compatible and do not need to be rebuilt.

## Documentation

- [Quickstart and standard workflow](examples/quickstart/README.md)
- [Command-line reference, input requirements, and filters](docs/CLI.md)
- [Report and diagnostic guide](docs/REPORT_GUIDE.md)
- [Rust standalone executable & build guide](rust/README.md)
