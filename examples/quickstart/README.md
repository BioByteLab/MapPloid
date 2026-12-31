# Quickstart: quick test and standard workflow

**English** | [简体中文](README.zh-CN.md)

> Using the Linux x86_64 standalone executable (Rust)? You do not need Python or Conda—see the [main README](../../README.md#linux-x86_64-standalone-executable-rust) to run the bundled `./mapploid` example directly.

This guide covers the Python installation. Run the commands below from the repository root with the `mapploid` environment active:

```bash
conda activate mapploid
```

Requirements: Python 3.10+, NumPy, SciPy, pysam, matplotlib, SAMtools, and GenMap. For a first installation, run `python -m pip install .` from the repository root.

## 1. Test

```bash
python examples/quickstart/run.py
```

The script creates small synthetic inputs, prepares reference regions, calls ploidy, and prints the command for each step. Expect `Quickstart passed: CALLED 3x`.

After running the example, open these files under `examples/quickstart/`:

- Report (`output/result/report.html`): ploidy result and observed vs. model-fitted distributions.
- Main result table (`output/result/result.tsv`): six columns for downstream analysis.
- Model-fit figures (`output/result/evidence.pdf` / `output/result/evidence.png`): automatically exported vector PDF and 600-dpi PNG.
- Log (`output/result/run.log`): parameters, diagnostic reasons, and warnings.
- Chromosome table (`output/result/chromosome_support.tsv`): per-sequence support and BIC values.

Repeating the same command reuses completed results. Choose a new directory to run the full calculation again:

```bash
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

## 2. Standard workflow: prepare reference once → analyze samples → inspect results

### Step 1: prepare inputs

To sort and index an unprepared BAM:

```bash
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam
```

The examples below use `sample.sorted.bam`; substitute the path to your own sorted and indexed BAM.

### Step 2: prepare reference regions (once per reference and settings)

```bash
mapploid prepare --reference genome.fa --kmer 100 --threads 8 --out reference_assets
```

This step runs GenMap to calculate mappability and create analysis regions. Runtime depends on reference size. Pass `reference_assets/` to `--assets` in the next step; it can be reused across all samples sharing the same reference.

### Step 3: analyze one sample

```bash
mapploid call --bam sample.sorted.bam --assets reference_assets --out sample_result
```

Open `sample_result/report.html` or read `sample_result/result.tsv`. Fitted data automatically produces `evidence.pdf` and `evidence.png`.

| Key field | Interpretation |
|---|---|
| `predicted_ploidy` | `2x` / `3x` / `4x`; `UNCERTAIN` for an unresolved call; `NA` for a failed run |
| `status` | `CALLED` = definitive call; `UNCERTAIN` = insufficient evidence; `FAILED` = runtime failure |
| `selected_sites` | SNPs actually used in fitting |
| `delta_bic` | Second-best BIC minus best BIC; larger values mean stronger separation, not accuracy |

Reasons, warnings, and execution errors are recorded in `run.log` and `report.html`. Use a new output directory when inputs or settings change; rerun the same command to resume after an interruption. Add `--keep-details` to retain intermediate stage tables in the external cache (see the [command-line reference](../../docs/CLI.md)).

### Multiple samples: reuse the reference and provide a BAM list

Create `bams.txt` with one BAM path per line, for example:

```text
/data/sample_A.bam
/data/sample_B.bam
```

```bash
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results
```

Samples must share the reference and have distinct BAM filenames. Relative paths resolve from the list file's directory. The summary table and overview are written to `batch_results/`, and individual sample results are under `batch_results/samples/SAMPLE/`.

Further reading: [Command-line reference](../../docs/CLI.md) · [Report guide](../../docs/REPORT_GUIDE.md).
