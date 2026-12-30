# Report and diagnostic guide

**English** | [简体中文](REPORT_GUIDE.zh-CN.md)

[Main documentation](../README.md) · [Command-line reference](CLI.md)

The result report is `report.html`. Read `result.tsv` and `chromosome_support.tsv` for downstream analysis and `run.log` for settings and diagnostic values.

The report starts with a six-column table: `Sample`, `Ploidy`, `Status`, `Analyzed region (Mb)`, `Available qualifying SNPs` and `Fitting SNPs`. The sample name and result appear in this table.

## result.tsv result file

| Label | Meaning |
|---|---|
| CALLED | The three decision requirements passed; the reported ploidy is 2x, 3x or 4x |
| UNCERTAIN | No definitive call; any displayed best candidate remains a candidate |
| FAILED | Runtime failure; inspect `run.log` and the reason in the report |
| Best candidate | Model with the best available BIC; not necessarily a definitive call |
| Analyzed region (Mb) | Final region size, not genome size |
| Available qualifying SNPs | Available sites that passed site filtering |
| Fitting SNPs | Sites actually used by the main fit, after any maximum-site sampling |
| Not calculated / NOT_CALCULATED | The metric was not calculated; do not interpret it as zero |
| Not assessable | Insufficient evidence to evaluate the metric, such as no informative chromosomes |

The main TSV contains `sample`, `predicted_ploidy`, `status`, `selected_sites`, `delta_bic` and `analyzed_region_mb`. The batch TSV adds `result_file`. Reasons and warnings are in the sample's `run.log` and report diagnostics.

## Decision requirements and supporting diagnostics

The report columns are `Item → Observed → Criterion or context → Result → Role`. Role is abbreviated to `Requirement` or `Diagnostic`.

Only the three decision requirements determine the ploidy call. Bootstrap stability and Chromosome consistency are displayed for diagnostic interpretation.

| Role | Report label | Requirement or interpretation |
|---|---|---|
| Requirement | Fitting SNPs | At least 25,000 SNPs used in fitting |
| Requirement | BIC separation | Second-best BIC minus best BIC at least 10 |
| Requirement | Main-model convergence | All three main models (2x, 3x, 4x) converged |
| Diagnostic | Bootstrap stability | Agreement with the global candidate across planned block-bootstrap replicates; warning below 0.85 |
| Diagnostic | Chromosome consistency | Number of informative reference sequences and their agreement with the global candidate; warning for fewer than 3 sequences or agreement below 70% |

Decision requirements use `PASS / FAIL`; supporting diagnostics use `CONSISTENT / WARNING` to indicate whether diagnostic thresholds are met or need attention. Diagnostics do not veto the call.
The analysis expands from about 20 Mb to 50 Mb and then 100 Mb when decision requirements fail, subject to available regions. Runtime failures differ from inconclusive analyses.

Bootstrap support uses all planned replicates as its denominator. Replicates without valid model results do not vote but remain in the denominator; support is not the probability that a call is correct.
A reference sequence is informative with at least 200 fitting SNPs, all three models converged with finite BIC, and delta BIC at least 10.
No informative sequences means agreement cannot be assessed, not 0% agreement.
Convergence means optimization reached its stopping criterion, and minimum BIC identifies the relative best candidate. Neither guarantees a good absolute fit; inspect the distributions below for differences between observations and models.

## Observed and model-fitted distributions

The figure contains only the 2x, 3x and 4x model-fit panels, with the same fitting SNPs, bins and axis scales. The sample name is the title; panels are labeled a, b and c. White backgrounds, thin boxed axes and light dotted grids accompany gray observations and blue/orange/green fitted lines.

| Plot label | Meaning |
|---|---|
| Observed | Gray observed distribution |
| Fitted model | Colored fitted distribution |
| Minor allele fraction | Minor allele count divided by the sum of the two leading allele counts |
| Sites per bin (%) | Percentage of fitting sites in each bin |
| ΔBIC | This model's BIC minus the smallest model BIC; the best model has zero |
| Best fit | Fitted model with the smallest BIC |
| Not converged | The corresponding model did not converge |

Figure ΔBIC differs from TSV `delta_bic`, which compares the best two models. Curves use the fitted parameters, observed depth distribution and likelihood's discrete truncation without smoothing.
Vector `evidence.pdf` and 600-dpi `evidence.png` (150 × 185 mm) are exported in the sample directory automatically. Offline HTML embeds the same figure as vector markup; no standalone SVG is written.
No empty figure is generated without fitted data. `--export-figures` remains accepted for compatibility and is unnecessary.

## Chromosome support table

`chromosome_support.tsv` has one row per reference sequence in natural order (chr1, chr2, …, chr10). The HTML **Detailed diagnostics → Reference-sequence fits** table shows a summary; there is no chromosome matrix in the report figure.

| Column | Meaning |
|---|---|
| sample | Sample name |
| chrom | Chromosome or reference-sequence name |
| sites | Fitting SNP count |
| best_model / best_hypothesis | Minimum-BIC model and its 2x, 3x or 4x label |
| delta_bic | Second-best BIC minus best BIC |
| bic_2x / bic_3x / bic_4x | BIC for each of the three models |
| status | PASS, LOW_DELTA_BIC, TOO_FEW_SITES or UNRESOLVED |

Only sequences containing fitting SNPs in the final stage are included; no list is truncated. Unavailable chromosome data produces a header-only TSV. Missing numeric values are `NA`.

## Reasons and warnings

### Reasons for uncertainty

| Identifier | Explanation and next check |
|---|---|
| LOW_SITE_COUNT | Too few fitting SNPs; inspect coverage, retained-site counts and usable reference regions |
| LOW_DELTA_BIC | The best two models are insufficiently separated; inspect the frequency distribution and regional consistency |
| MODEL_NOT_CONVERGED | At least one main model did not converge; inspect model diagnostics before interpreting a candidate |
| NO_ELIGIBLE_REGIONS | No usable analysis regions; check reference preparation and exclusions |
| NO_COVERAGE | No valid A/C/G/T observations in the analysis regions; check the BAM, reference and coverage |
| NO_VALID_SITES | Coverage exists, but no sites passed the filters; inspect actual depth and allele filters |

### Priority diagnostic warnings

| Identifier | Explanation |
|---|---|
| LOW_BOOTSTRAP_SUPPORT | Agreement below 0.85 across 100 planned block-bootstrap replicates |
| INSUFFICIENT_CHROMOSOME_EVIDENCE | Fewer than 3 informative reference sequences |
| CHROMOSOME_HETEROGENEITY | Fewer than 70% of informative reference sequences support the global candidate |

### Additional diagnostic warnings

| Identifier | Explanation |
|---|---|
| TOO_FEW_BLOCKS | Fewer than five occupied 5 Mb blocks for resampling |
| RHO_AT_BOUNDARY | Fitted dispersion is near an allowed boundary |
| A_AT_BOUNDARY | Tetraploid outer-peak weight is near its lower bound |
| A_AT_UPPER_BOUNDARY | Tetraploid central-peak weight is near zero; retained in the log but omitted from HTML |
| MODEL_ASSUMPTION_SENSITIVE | Relaxing the tetraploid outer-peak constraint changes the best candidate |

The report omits the input and analysis settings section. Input paths, requested and actual filters, and input notices remain accessible in the log linked from the footer. If no other messages remain after display filtering, the report says `No additional displayed warnings.`

## Detailed sections and batch overview

| Report label | Contents |
|---|---|
| Detailed diagnostics | Reasons and warnings, plus per-reference-sequence fits when available |
| Reference-sequence fits | Sequence, SNP count, candidate, delta BIC and status |
| Result table / Run log / Chromosome support / Analysis regions | Links to result TSV, execution log, chromosome TSV and BED regions |
| Sample overview | Batch progress, status counts and called ploidy counts |
| Search sample / All statuses | Search sample names and filter by status |

Batch counts describe predictions, not accuracy. Click a sample name to open its report. An individual failure does not stop remaining samples. See [resuming and exit codes](CLI.md#exit-codes-and-resuming) for rerun behavior.

## Run records and compatibility

The main fit uses 25,000–100,000 SNPs. Above the maximum, deterministic sampling allocates quotas proportional to chromosome site counts. Analyzed region size is reported in Mb.
Version remains 0.10.5; output schema is 5. Keep older results and use new output directories. Existing reference assets, including `assets.json`, remain usable.

`run.log` records input identities, requested and actual settings, random seed, stage summaries, fits, diagnostics, execution messages and exception details.
Internal run records (including plotting data), completion checksums and checkpoints are kept in an external cache whose path is logged. BAM identity uses path, size and modification time; indexes and the asset manifest additionally use SHA256 checksums. This is not a full BAM checksum.
The default cache is `${XDG_CACHE_HOME:-~/.cache}/mapploid`; `MAPPLOID_CACHE_DIR` selects a location outside the output directory. Stage intermediates are cleaned after verified completion unless `--keep-details` is used.
Sample outputs contain no JSON, lock files, `details/` or `figures/` and remain readable when copied. Missing cache or moved output requires a new output directory for recomputation; see the command-line reference.
