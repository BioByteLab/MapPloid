# Command-line reference

**English** | [简体中文](CLI.zh-CN.md)

[Main documentation](../README.md) · [Quickstart](../examples/quickstart/README.md)

Run these commands from the version directory, or use the installed `mapploid` command without the `python` prefix. 

```bash
python mapploid --help
python mapploid prepare --help
python mapploid call --help
python mapploid --version
python examples/quickstart/run.py --help
```

## General options

| Option | Meaning |
|---|---|
| -h, --help | Show help for the current command and exit |
| --version | Show the software version and exit; use before the subcommand |

## Prepare reference regions

```bash
python mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
```

| Option | Required / default | Meaning |
|---|---|---|
| --reference FASTA | Required | Uncompressed reference FASTA, matching the BAM alignment reference |
| --out DIR | Required | Reference asset directory; pass it to `call --assets` |
| --kmer BP | 100 | GenMap k-mer length in bp |
| --min-region-length BP | 10000 | Minimum continuous high-mappability region length after exclusions |
| --threads N | 8 | Threads for reference preparation |
| --exclude-bed BED | None | Exclude regions in a BED file; may be repeated |

Preparation runs GenMap to calculate mappability scores; resuming the same task automatically reuses generated scores. Keep the original FASTA accessible. Reuse assets only for the same reference and preparation settings; use a new directory when these change.

## Call one sample or a batch

```bash
python mapploid call --bam sample.bam --assets reference_assets --out sample_result
python mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

For BAM lists, `--threads N` (short form `-t N`) budgets N CPUs: at most N BAMs run concurrently, with one compute thread per sample. The default is 4. Summary rows follow the input order. You can change the budget when resuming the same batch.

| Option | Required / default | Meaning |
|---|---|---|
| --bam FILE | Exactly one of `--bam` / `--bam-list` | One coordinate-sorted BAM with a BAI/CSI index |
| --bam-list FILE | Exactly one of `--bam` / `--bam-list` | One BAM path per line; each BAM must be sorted and indexed |
| --assets DIR | Required | Directory created by `prepare --out` |
| --out DIR | Required | Single-sample output directory or batch summary directory |
| --sample NAME | BAM filename without `.bam` | Single-sample name; not allowed with `--bam-list` |
| --keep-details | Off | Retain stage tables and intermediate site data in the external cache after completion |
| --export-figures | Compatibility option | PDF and 600-dpi PNG model-fit evidence is already exported by default |

Blank lines and lines starting with `#` in BAM lists are ignored. Relative paths resolve from the list's directory. BAM filenames must be distinct and samples must share a reference. Batch results are under `samples/SAMPLE/`; the batch TSV adds a `result_file` column.

### Optional site filters

| Option | Default | Meaning |
|---|---|---|
| --allele-min FLOAT | 0.15 | Minimum frequency of each of the two leading alleles |
| --allele-max FLOAT | 0.85 | Maximum frequency of each of the two leading alleles |
| --min-depth N | 10 | Exclusive lower site-depth bound after quality filtering; retain depth > N |
| --max-depth N | Automatic | Maximum site depth after quality filtering; boundary included |
| --min-mapq N | 20 | Minimum read mapping quality, in the range 0–255 |
| --min-baseq N | 20 | Minimum base quality, in the range 0–255 |
| --min-allele-reads N | 2 | Minimum supporting reads for each retained allele |
| --pair-purity FLOAT | 0.95 | Minimum fraction of valid base counts explained by the two leading alleles |

Frequencies use the sum of the two leading allele counts. Site depth uses all quality-filtered A/C/G/T counts; it is not whole-sample sequencing depth. The default lower depth bound is fixed at 10 and excluded: retain depth > 10 (integer depth at least 11). The automatic maximum depth is estimated per analysis stage and included. Depth thresholds are recorded in the run details. The public `call` command uses the built-in model decision settings; these are described in the [report guide](REPORT_GUIDE.md).

## Quickstart script

```bash
python examples/quickstart/run.py
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

`--out DIR` selects the example working directory (default: `examples/quickstart/output/`). The script creates inputs, runs GenMap to prepare assets and runs a synthetic 3x call. Repeat the same command to reuse its result; use a new directory for a fresh calculation. `-h` / `--help` displays script help.

## Exit codes and resuming

| Exit code | Meaning |
|---|---|
| 0 | Completed successfully, including a completed UNCERTAIN analysis |
| 1 | Runtime failure; for a batch, at least one sample failed |
| 2 | Invalid command-line arguments rejected by the argument parser |
| 130 | Interrupted during execution |


Settings, diagnostics and errors are in `run.log`; reasons and warnings are also displayed in `report.html`. See the [report guide](REPORT_GUIDE.md).

Output schema is 5. Use new output directories for older results; existing reference assets remain compatible.
Run records, completion checksums, checkpoints and locks live under `${XDG_CACHE_HOME:-~/.cache}/mapploid`.
Set `MAPPLOID_CACHE_DIR=/path/to/cache` to select a location outside the output directory. For resuming across cluster nodes, use the same shared cache with working file locks.
The exact cache path is in `run.log`. Failed or interrupted runs keep intermediates; successful runs clean them unless `--keep-details` is set.
Copied results remain readable offline. Moving the output, deleting its cache or changing the cache location prevents in-place resuming; rerun into a new output directory.
Do not delete the cache while jobs are running: its lock files coordinate concurrent access. Reference preparation still retains required files such as `assets.json`.
