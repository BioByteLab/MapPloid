# MapPloid Rust — v0.10.5, output schema 5

Native Linux x86_64 MapPloid. The portable archive includes the executable, fonts and a small indexed example BAM. Python, Conda, SAMtools and GenMap are not required at runtime.

## Quick example

Run in the extracted directory:

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

The default 100 bp k-mer example returns `synthetic_3x / 3x / CALLED`. Open `demo_result/report.html` offline.

## Your data

```bash
./mapploid prepare --reference genome.fa --out reference_assets
./mapploid call --assets reference_assets --bam sample.bam --out sample_result
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_results --threads 4
```

BAMs must be coordinate-sorted and indexed with BAI or CSI, with sequence names and lengths matching the uncompressed reference FASTA. Keep the original reference accessible: assets link to it. A BAM list contains one path per line; relative paths are resolved from the list directory. Sample BAM filenames must be distinct.

For batches, `--threads N` (`-t N`) budgets N CPUs: at most N BAMs run concurrently with one compute thread per sample. Default: 4. Summary rows follow input order, and the CPU budget can change when resuming.

## Compact sample results

With fitted data, a sample directory contains exactly these seven files:

```text
run.log
evidence.pdf
evidence.png
regions.bed
report.html
result.tsv
chromosome_support.tsv
```

Evidence contains only three aligned 2x/3x/4x model-fit panels: gray observed bins and blue/orange/green fitted steps, common axes, panel labels, model ΔBIC and the best fit. No smoothing or refitting is performed for plotting. PDF is vector with embedded TrueType fonts; PNG is 600 dpi, 150 × 185 mm. The same scene is embedded in offline HTML.

`chromosome_support.tsv` has columns `sample`, `chrom`, `sites`, `best_model`, `best_hypothesis`, `delta_bic`, `bic_2x`, `bic_3x`, `bic_4x`, `status`. It preserves every reference sequence with fitting SNPs in the final stage, sorted naturally. Missing values are `NA`. HTML includes a chromosome table.

No fitted data means no empty evidence files; unavailable chromosome fits produce a header-only TSV. Failed runs retain their report, result table and log. Batch roots contain `result.tsv`, `report.html`, `run.log` and `samples/`.

`--export-figures` is accepted for compatibility; exports are automatic. `--keep-details` retains stage tables in the external cache. Neither option creates `details/` or `figures/` in sample results.

## Resume and cache

The software version remains v0.10.5 (Rust package `0.10.5-rust.1`). The archive suffix `output5` identifies this output revision. Use new result directories for earlier output schemas; existing reference assets remain usable, including their required `assets.json`.

Run records, stage checkpoints, completion checksums and locks are stored outside results. The default cache is `${XDG_CACHE_HOME:-~/.cache}/mapploid`, with Rust records under `rust/runs/`. Set `MAPPLOID_CACHE_DIR=/path/to/cache` to select another location outside the output directory. `run.log` records the exact path, settings, diagnostics and errors.

Repeat the same command to resume or verify completed outputs. Stage files are cleaned after verified completion unless `--keep-details` is set. Failed or interrupted jobs keep checkpoints. For cluster runs, use the same shared cache with working file locks on all nodes. Do not delete the cache while jobs are running. Copied results remain readable offline; moving outputs or deleting/changing caches requires a new output directory for recomputation.

## Build and validation

Build requirements: Linux x86_64, Rust/Cargo 1.88+, C compiler, GNU Make, tar, bzip2 and zlib development files. First builds download locked Cargo dependencies. Bundled font licensing is in `assets/fonts/LICENSE.txt`.

```bash
cargo build --locked --release
cargo test --locked --release
python3 tests/cli_examples.py ./target/release/mapploid
python3 tests/stages.py ./target/release/mapploid
python3 scripts/package.py
```

`tests/output_layout.py` checks exports and failure/resume behavior using a development Python environment with pysam and Pillow. `tests/parity.py` compares counts and calls against the Python v0.10.5 source with its dependencies; use `--python-source PATH` when that source is in another directory.
