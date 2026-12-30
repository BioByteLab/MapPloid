# Quickstart: quick test and standard workflow

**English** | [简体中文](README.zh-CN.md)

Run all commands below from the repository root. First activate an environment with the dependencies installed:

```bash
conda activate mapploid
```

Requirements: Python 3.10+, NumPy, SciPy, pysam, matplotlib, SAMtools and GenMap. For a first installation, run `python -m pip install .` from this version directory.

## 1. Test

```bash
python examples/quickstart/run.py
```

The script creates small inputs, prepares reference regions, calls ploidy and prints the command for each step.
Expect `Quickstart passed: CALLED 3x`.

After running the example, open these local files under `examples/quickstart/`:

- Example report (`output/result/report.html`): ploidy result and observed and model-fitted distributions.
- Main result table (`output/result/result.tsv`): six columns for downstream analysis.
- PDF (`output/result/evidence.pdf`) / PNG (`output/result/evidence.png`): exported figure; the PNG is 600 dpi.
- Log (`output/result/run.log`): settings, diagnostic reasons and warnings.
- Chromosome table (`output/result/chromosome_support.tsv`): per-sequence support and BIC values.

Repeating the same command reuses completed results. Choose a new directory to run the full calculation again:

```bash
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

## 2. Standard workflow: prepare the reference once → analyze samples → read results

### Step 1: prepare inputs

To sort and index an unprepared BAM:

```bash
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam
```

The examples below use `sample.sorted.bam`; substitute the path to an existing valid BAM if available.

### Step 2: prepare reference regions (once per reference and settings)


```bash
python mapploid prepare --reference genome.fa --kmer 100 --threads 8 --out reference_assets
```

This step runs GenMap to calculate mappability and create analysis regions. Runtime depends on reference size. `reference_assets/` becomes `--assets` in the next step and can be reused for samples sharing the reference.

### Step 3: analyze one sample

```bash
python mapploid call --bam sample.sorted.bam --assets reference_assets --out sample_result
```

Open `sample_result/report.html` or read `sample_result/result.tsv`.
Fitted data automatically produces `evidence.pdf` and `evidence.png`.

| Key field | Interpretation |
|---|---|
| predicted_ploidy | 2x / 3x / 4x; UNCERTAIN for an unresolved call; NA for a failed run |
| status | CALLED = a call was made; UNCERTAIN = insufficient evidence; FAILED = runtime failure |
| selected_sites | SNPs actually used in fitting |
| delta_bic | Second-best BIC minus best BIC; larger values mean stronger separation, not accuracy |

Reasons, warnings and execution errors are in `run.log` and the HTML report. Use a new output directory when inputs or settings change. Rerun the same command to resume after interruption. Default outputs are compact; add `--keep-details` to retain intermediate tables in the external cache (see the CLI reference).

### Multiple samples: reuse the reference and provide a BAM list

Create `bams.txt` with one BAM path per line, for example:

```text
/data/sample_A.bam
/data/sample_B.bam
```

```bash
python mapploid call --bam-list bams.txt --assets reference_assets --out batch_results
```

Samples must share the reference and have distinct BAM filenames. Relative paths resolve from the list file's directory.
The summary table and overview are in `batch_results/`; individual results are in `batch_results/samples/SAMPLE/`.

Further reading: [command-line reference](../../docs/CLI.md) · [report guide](../../docs/REPORT_GUIDE.md).
