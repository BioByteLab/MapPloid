# 报告与诊断阅读指南

[English](REPORT_GUIDE.md) | **简体中文**

[主文档](../README.zh-CN.md) · [命令行参考](CLI.zh-CN.md)

结果报告文件为 `report.html`，后续分析读取 `result.tsv` 和 `chromosome_support.tsv`，完整运行参数与诊断数值查看 `run.log`。

报告顶部为六列摘要表：`Sample`、`Ploidy`、`Status`、`Analyzed region (Mb)`、`Available qualifying SNPs`、`Fitting SNPs`。

## `result.tsv` 结果文件

| 标签 | 含义 |
|---|---|
| `CALLED` | 三项判定要求均通过，报告倍性为 `2x`、`3x` 或 `4x` |
| `UNCERTAIN` | 未得到明确判定；显示的最佳候选仍只是候选 |
| `FAILED` | 运行失败；查看 `run.log` 和报告中的原因 |
| Best candidate | 可用模型中 BIC 最优的候选，不一定得到明确倍性判定 |
| Analyzed region (Mb) | 最终分析区域大小，不是全基因组大小 |
| Available qualifying SNPs | 通过位点过滤的可用 SNP 数 |
| Fitting SNPs | 主拟合实际使用的位点数，已考虑最大位点数抽样 |
| `Not calculated` / `NOT_CALCULATED` | 指标未计算，不能当作零 |
| `Not assessable` | 证据不足，无法评估，例如没有有效染色体 |

主 TSV 包含 `sample`、`predicted_ploidy`、`status`、`selected_sites`、`delta_bic`、`analyzed_region_mb` 六列；批量 TSV 增加 `result_file` 列。原因和警告记录在各样本的 `run.log` 和报告诊断部分。

## 判定要求与辅助诊断

报告表格按 `Item → Observed → Criterion or context → Result → Role` 排列；`Role` 为 `Requirement`（判定要求）或 `Diagnostic`（辅助诊断）。

只有三项判定要求决定是否报告倍性；Bootstrap stability 和 Chromosome consistency 仅用于展示和诊断解读。

| 用途 | 报告标签 | 要求或解释 |
|---|---|---|
| 判定要求 | Fitting SNPs | 实际拟合至少使用 25,000 个 SNP |
| 判定要求 | BIC separation | 次优模型 BIC 减去最优模型 BIC，至少为 10 |
| 判定要求 | Main-model convergence | 三个主模型（2x、3x、4x）全部收敛 |
| 辅助诊断 | Bootstrap stability | 计划区块 bootstrap 重复与全局候选的一致率；低于 0.85 时提示警告 |
| 辅助诊断 | Chromosome consistency | 有效参考序列数量及其对全局候选的一致率；少于 3 条或一致率低于 70% 时提示警告 |

判定要求使用 `PASS / FAIL`；辅助诊断使用 `CONSISTENT / WARNING` 表示达到诊断阈值或需要关注，不会否决倍性判定。未满足判定要求时，分析从约 20 Mb 扩展至 50 Mb，再到 100 Mb（以可用区域为限）。运行失败与证据不足属于不同情况。

Bootstrap 支持度以全部计划重复为分母，未得到有效模型结果的重复不投票但仍计入分母；它不是判定正确的概率。有效参考序列要求至少 200 个拟合 SNP、三个模型均收敛且 BIC 有限、ΔBIC 至少为 10。没有有效参考序列时无法评估一致率，不代表一致率为 0%。

模型收敛表示优化达到停止标准，最小 BIC 表示候选间相对最优，两者均不保证绝对拟合良好；请结合下方分布图检查观测与模型的差异。

## 观测与理论拟合分布图

分布图包含对齐的 2x、3x、4x 三个模型拟合面板（`a`、`b`、`c`），使用相同的拟合 SNP、分箱和坐标尺度，顶部标题为样本名。灰色柱/阶梯线表示观测分布，彩色曲线表示各倍性模型的理论拟合分布。

| 图内标签 | 含义 |
|---|---|
| `Observed` | 观测到的次要等位基因频率分布 |
| `Fitted model` | 对应倍性模型的理论拟合分布 |
| `Minor allele fraction` | 次要等位基因计数除以两个主要等位基因的计数之和 |
| `Sites per bin (%)` | 每个分箱中的拟合位点百分比 |
| `ΔBIC` | 当前模型 BIC 减去最优模型 BIC；最优模型为 `0` |
| `Best fit` | 拟合模型中 BIC 最小的模型 |
| `Not converged` | 对应模型未收敛 |

图中各面板的 ΔBIC 与 TSV 中的 `delta_bic` 不同，后者比较最优与次优两个模型。理论曲线直接根据拟合参数、观测深度分布和似然中的离散截断计算，不做平滑处理。

有拟合数据时，样本目录会自动导出矢量 `evidence.pdf` 和 600 dpi `evidence.png`，并在离线 `report.html` 中内嵌同一矢量图。无可用拟合数据时不生成空图。

## 染色体支持表

`chromosome_support.tsv` 包含最终阶段中含拟合 SNP 的全部参考序列，按自然顺序排列（`chr1`、`chr2`、…、`chr10`），每条序列一行。`report.html` 中的 **Detailed diagnostics → Reference-sequence fits** 同时展示摘要表。

| 列 | 含义 |
|---|---|
| `sample` | 样本名 |
| `chrom` | 染色体或参考序列名 |
| `sites` | 拟合 SNP 数 |
| `best_model` / `best_hypothesis` | BIC 最优模型及其 `2x`、`3x` 或 `4x` 标签 |
| `delta_bic` | 次优模型 BIC 减去最优模型 BIC |
| `bic_2x` / `bic_3x` / `bic_4x` | 三个模型的 BIC |
| `status` | `PASS`、`LOW_DELTA_BIC`、`TOO_FEW_SITES` 或 `UNRESOLVED` |

序列列表不做截断。没有可用染色体拟合时 TSV 仅保留表头，缺失数值记为 `NA`。

## 原因及警告

### 不确定判定的原因

| 标识 | 解释及建议检查项 |
|---|---|
| `LOW_SITE_COUNT` | 拟合 SNP 太少，检查覆盖、保留位点数和可用参考区域 |
| `LOW_DELTA_BIC` | 最优与次优模型区分不足，检查频率分布和区域一致性 |
| `MODEL_NOT_CONVERGED` | 至少一个主模型未收敛，解释候选前先检查模型诊断 |
| `NO_ELIGIBLE_REGIONS` | 没有可用分析区域，检查参考准备及排除区域 |
| `NO_COVERAGE` | 分析区域没有有效 A/C/G/T 观测，检查 BAM、参考及覆盖 |
| `NO_VALID_SITES` | 存在覆盖但无位点通过过滤，检查实际深度及等位基因过滤参数 |

### 优先诊断警告

| 标识 | 解释 |
|---|---|
| `LOW_BOOTSTRAP_SUPPORT` | 100 次计划区块 bootstrap 的一致率低于 0.85 |
| `INSUFFICIENT_CHROMOSOME_EVIDENCE` | 有效参考序列少于 3 条 |
| `CHROMOSOME_HETEROGENEITY` | 有效参考序列对全局候选的支持比例低于 70% |

### 其他诊断警告

| 标识 | 解释 |
|---|---|
| `TOO_FEW_BLOCKS` | 可用于重采样的有位点 5 Mb 区块少于 5 个 |
| `RHO_AT_BOUNDARY` | 拟合离散参数接近允许的边界 |
| `A_AT_BOUNDARY` | 四倍体外侧峰权重接近下界 |
| `A_AT_UPPER_BOUNDARY` | 四倍体中央峰权重接近零；记录在 `run.log` 中，HTML 不展示 |
| `MODEL_ASSUMPTION_SENSITIVE` | 放宽四倍体外侧峰约束后，最佳候选发生变化 |

输入路径、请求与实际过滤阈值以及完整提示信息均记录在 `run.log` 中（可从报告页脚打开）。若无需要展示的额外警告，报告将显示 `No additional displayed warnings.`。

## 详细部分与批量总览

| 报告标签 | 内容 |
|---|---|
| `Detailed diagnostics` | 原因、警告，以及可用时各参考序列的拟合结果 |
| `Reference-sequence fits` | 序列名称、SNP 数、候选、ΔBIC 和状态 |
| `Result table` / `Run log` / `Chromosome support` / `Analysis regions` | 结果 TSV、日志、染色体 TSV 及 BED 区域的链接 |
| `Sample overview` | 批量进度、各状态数量及已判定倍性的数量 |
| `Search sample` / `All statuses` | 按样本名搜索、按状态筛选 |

批量统计反映预测结果分布，不代表准确率。点击样本名可打开单样本报告。个别样本失败不会中止其余样本。续跑行为见 [命令行参考中的退出码与续跑说明](CLI.zh-CN.md#退出码与续跑)。

## 运行记录与兼容性

主拟合使用 25,000–100,000 个 SNP；超过 100,000 个位点时，按染色体位点数比例进行确定性抽样。分析区域大小以 Mb 报告。

`run.log` 记录输入路径、请求与实际过滤设置、随机种子、阶段摘要、模型拟合、诊断信息、缓存路径及异常详情。续跑检查点与完成校验位于输出目录之外的缓存目录（默认 `${XDG_CACHE_HOME:-~/.cache}/mapploid`，可通过 `MAPPLOID_CACHE_DIR` 指定），正常完成后自动清理中间文件（指定 `--keep-details` 时保留）。

复制结果目录不影响离线查看报告和表格。若从旧版升级，请保留旧结果目录并为新分析指定新输出目录；已有参考资源仍可直接复用。
