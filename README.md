# MapPloid 0.10.5

<p align="center">
  <img src="assets/brand/mapploid-wordmark.svg" width="580" alt="MapPloid">
</p>

**English** | [简体中文](README.zh-CN.md)

Infer sample ploidy from allele frequencies in high-mappability reference regions.

## Installation

### Linux x86_64 portable executable (Rust)

The archive includes the executable and a small indexed example BAM. [Linux x86_64 archive](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz)

```bash
tar -xzf mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz
cd mapploid-0.10.5-rust.1-output5-linux-x86_64
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

The example uses the default 100 bp k-mer and should return `3x` and `CALLED` for `synthetic_3x`.

### Python installation

Linux, Python 3.10+, The environment below includes NumPy 1.26+,
SciPy 1.11+, pysam 0.22+, matplotlib 3.8+, SAMtools and GenMap.

```bash
conda env create -f environment.yml
conda activate mapploid
python -m pip install --no-deps .
mapploid --version
```

With an existing environment, install with `python -m pip install .` and ensure
SAMtools and GenMap are on PATH.

## Try the example

From the repository root, with the environment active:

```bash
python examples/quickstart/run.py
```

This generates synthetic inputs, runs GenMap to prepare reference regions and
checks for `CALLED 3x`, without downloads. The example checks the software
workflow and has no biological meaning. Open `examples/quickstart/output/result/report.html`;
the same directory contains `result.tsv`, `chromosome_support.tsv`, `evidence.pdf` and `evidence.png`.

## Basic MapPloid workflow

Use coordinate-sorted, indexed BAMs with matching reference sequence names and lengths.

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

For BAM lists, `--threads N` (short form `-t N`) budgets N CPUs: at most N BAMs run concurrently, with one compute thread per sample. The default is 4. Summary rows follow the input order. You can change the budget when resuming the same batch.

`bams.txt` contains one BAM path per line.
Reuse reference assets for the same reference and preparation settings.
Repeat the same command to resume or reuse verified results.

## Results (output schema 5)

| File | Use |
|---|---|
| `report.html` | Result report; batch reports link to individual samples |
| `result.tsv` | Ploidy, status, fitting SNP count, delta BIC and analyzed region size |
| `regions.bed` | Analysis regions for a sample |
| `chromosome_support.tsv` | Per-sequence SNP counts, supported model, BIC values and status |
| `evidence.pdf` / `evidence.png` | Three model-fit panels, vector PDF / 600-dpi PNG |
| `run.log` | Settings, diagnostics, execution messages and errors |

`CALLED` reports 2x, 3x or 4x; `UNCERTAIN` means no definitive call; `FAILED` means a runtime error.
Evidence figures are exported automatically when fits are available. They contain only the 2x, 3x and 4x model panels; chromosome support is in the TSV and HTML table.
No empty figure is generated without fitted data; the chromosome TSV contains only its header when unavailable.

Sample outputs contain no JSON, lock files, `details/` or `figures/`. Batch outputs contain `result.tsv`, `report.html`, `run.log` and `samples/`.
Resume state is stored under `${XDG_CACHE_HOME:-~/.cache}/mapploid`; set `MAPPLOID_CACHE_DIR` to choose a location outside the output directory. The cache path is recorded in `run.log`.
Stage intermediates are cleaned after verified completion; `--keep-details` retains them in the cache.
Output schema is 5: keep older results and use a new output directory. Existing reference assets, including the required `assets.json`, remain reusable.

## Documentation

- [Quickstart and standard workflow](examples/quickstart/README.md)
- [Commands, input requirements and filters](docs/CLI.md)
- [Results, decision rules and diagnostics](docs/REPORT_GUIDE.md)

The portable package and current Python source both use output schema 5.
