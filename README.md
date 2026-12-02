# MapPloid 0.10.5

<p align="center">
  <img src="assets/brand/mapploid-wordmark.svg" width="580" alt="MapPloid">
</p>

**English** | [简体中文](README.zh-CN.md)

Infer sample ploidy from allele frequencies in high-mappability reference regions.

## Installation

### Linux x86_64 portable executable (Rust pre-release)

The archive includes the executable and a small indexed example BAM. It runs without a separate Python, Conda, SAMtools or GenMap installation. Download both files to the same directory. [Linux x86_64 archive](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1/mapploid-0.10.5-rust.1-linux-x86_64.tar.gz) · [SHA-256 checksum](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1/mapploid-0.10.5-rust.1-linux-x86_64.tar.gz.sha256)

```bash
sha256sum -c mapploid-0.10.5-rust.1-linux-x86_64.tar.gz.sha256
tar -xzf mapploid-0.10.5-rust.1-linux-x86_64.tar.gz
cd mapploid-0.10.5-rust.1-linux-x86_64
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
the same directory contains `result.tsv` and PDF/PNG figures under `figures/`.

## Basic MapPloid workflow

Use coordinate-sorted, indexed BAMs with matching reference sequence names and lengths.
The example below uses a GenMap k-mer length of 125.

```bash
mapploid prepare --reference genome.fa --kmer 125 --out reference_assets
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results
```

`bams.txt` contains one BAM path per line. Relative paths resolve from the list's
directory; samples must share a reference and have distinct BAM filenames.
Reuse reference assets for the same reference and preparation settings.
Repeat the same command to resume or reuse verified results.

## Example results

| File | Use |
|---|---|
| `report.html` | Result report; batch reports link to individual samples |
| `result.tsv` | Ploidy, status, fitting SNP count, delta BIC and analyzed region size |
| `regions.bed` | Analysis regions for a sample |
| `details/run.json` | Settings, model fits, reasons and warnings |
| `details/run.log` | Execution messages and errors |

`CALLED` reports 2x, 3x or 4x; `UNCERTAIN` means no definitive call; `FAILED` means
a runtime error. Add `--export-figures` for PDF/PNG, or `--keep-details` to retain
intermediate data.

Reports combine observed/model-fitted distributions with a chromosome support matrix underneath; `--export-figures` exports the combined figure as `evidence.pdf/png`.

## Documentation

- [Quickstart and standard workflow](examples/quickstart/README.md)
- [Commands, input requirements and filters](docs/CLI.md)
- [Results, decision rules and diagnostics](docs/REPORT_GUIDE.md)
- [Changes and compatibility](CHANGELOG.md)
