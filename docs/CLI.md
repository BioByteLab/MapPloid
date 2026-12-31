# Command-line reference

**English** | [简体中文](CLI.zh-CN.md)

[Main documentation](../README.md) · [Quickstart](../examples/quickstart/README.md)

The examples below use the installed `mapploid` command. If you use the Linux standalone executable, replace `mapploid` with `./mapploid`; from a repository checkout, you can also run `python mapploid`.

```bash
mapploid --help
mapploid prepare --help
mapploid call --help
mapploid --version
python examples/quickstart/run.py --help
```

## General options

| Option | Meaning |
|---|---|
| `-h`, `--help` | Show help for the current command and exit |
| `--version` | Show the software version and exit; place before the subcommand |

## Prepare reference regions

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
```

| Option | Required / default | Meaning |
|---|---|---|
| `--reference FASTA` | Required | Uncompressed reference FASTA matching the BAM alignment reference |
| `--out DIR` | Required | Reference asset directory; pass it to `call --assets` |
| `--kmer BP` | `100` | GenMap k-mer length in bp |
| `--min-region-length BP` | `10000` | Minimum continuous high-mappability region length after exclusions |
| `--threads N` | `8` | Threads for reference preparation |
| `--exclude-bed BED` | None | Exclude regions in a BED file; may be repeated |

Preparation runs GenMap to calculate mappability scores; resuming the same task automatically reuses generated scores. Keep the original FASTA accessible. Reuse assets only for the same reference and preparation settings; use a new directory when these change.

## Call one sample or a batch

```bash
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

For BAM lists, `--threads N` (short form `-t N`) budgets `N` CPUs: at most `N` BAMs run concurrently, with one compute thread per sample (default: `4`). Summary rows follow the input order, and you can change the budget when resuming the same batch.

| Option | Required / default | Meaning |
|---|---|---|
| `--bam FILE` | Exactly one of `--bam` / `--bam-list` | One coordinate-sorted BAM with a BAI/CSI index |
| `--bam-list FILE` | Exactly one of `--bam` / `--bam-list` | One BAM path per line; each BAM must be sorted and indexed |
| `--assets DIR` | Required | Directory created by `prepare --out` |
| `--out DIR` | Required | Single-sample output directory or batch summary directory |
| `--sample NAME` | BAM filename without `.bam` | Single-sample name; not allowed with `--bam-list` |
| `--keep-details` | Off | Retain stage tables and intermediate site data in the external cache after completion |
| `--export-figures` | Compatibility option | PDF and 600-dpi PNG model-fit figures are already exported by default |

Blank lines and lines starting with `#` in BAM lists are ignored. Relative paths resolve from the list file's directory. BAM filenames must be distinct and samples must share a reference. Batch sample results are written under `samples/SAMPLE/`, and the batch TSV adds a `result_file` column.

### Optional site filters

| Option | Default | Meaning |
|---|---|---|
| `--allele-min FLOAT` | `0.15` | Minimum frequency of each of the two leading alleles |
| `--allele-max FLOAT` | `0.85` | Maximum frequency of each of the two leading alleles |
| `--min-depth N` | `10` | Exclusive lower site-depth bound after quality filtering; retain `depth > N` |
| `--max-depth N` | Automatic | Maximum site depth after quality filtering; boundary included |
| `--min-mapq N` | `20` | Minimum read mapping quality, in the range 0–255 |
| `--min-baseq N` | `20` | Minimum base quality, in the range 0–255 |
| `--min-allele-reads N` | `2` | Minimum supporting reads for each retained allele |
| `--pair-purity FLOAT` | `0.95` | Minimum fraction of valid base counts explained by the two leading alleles |

Frequencies use the sum of the two leading allele counts. Site depth uses all quality-filtered A/C/G/T counts and is not whole-sample sequencing depth. The default lower depth bound is fixed at 10 and excluded, retaining sites with `depth > 10` (integer depth at least 11). The automatic maximum depth is estimated per analysis stage and included. Actual depth thresholds are recorded in `run.log`. The public `call` command uses built-in model decision settings described in the [report guide](REPORT_GUIDE.md).

## Quickstart script

```bash
python examples/quickstart/run.py
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

`--out DIR` selects the example working directory (default: `examples/quickstart/output/`). The script creates synthetic inputs, runs GenMap to prepare assets, and runs a synthetic 3x call. Repeat the same command to reuse its result, or use a new directory for a fresh calculation. `-h` / `--help` displays script help.

## Exit codes and resuming

| Exit code | Meaning |
|---|---|
| `0` | Completed successfully, including a completed `UNCERTAIN` analysis |
| `1` | Runtime failure; for a batch, at least one sample failed |
| `2` | Invalid command-line arguments rejected by the argument parser |
| `130` | Interrupted during execution |

Repeat the same command to resume an interrupted run or reuse verified results. When inputs, parameters, output options, or the software version change, use a new output directory. Failed or interrupted samples keep their checkpoints; if a BAM in a batch was missing, add the file and re-run the same batch command. Settings, diagnostics, and errors are recorded in `run.log`, and key reasons and warnings also appear in `report.html` (see the [report guide](REPORT_GUIDE.md)).

### Cache and compatibility

Resume checkpoints, completion records, and lock files are stored outside the output directory under `${XDG_CACHE_HOME:-~/.cache}/mapploid`. Set `MAPPLOID_CACHE_DIR=/path/to/cache` to use a different location outside the output directory; the active cache path is logged in `run.log`.

- Successful runs clean up intermediate stage files automatically unless `--keep-details` is set; failed or interrupted runs keep them for resuming.
- For resuming across cluster nodes, point all nodes to the same shared cache directory with working file locks. Do not delete the cache while jobs are running.
- Copied result directories remain readable offline. Moving an output directory, deleting its cache, or changing the cache path prevents in-place resuming; rerun into a new output directory instead.
- When upgrading from an earlier release, keep older results as-is and write new runs to a new output directory. Existing reference assets remain compatible.
