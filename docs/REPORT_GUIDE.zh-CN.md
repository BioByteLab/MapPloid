# 报告与诊断阅读指南

[English](REPORT_GUIDE.md) | **简体中文**

[主文档](../README.zh-CN.md) · [命令行参考](CLI.zh-CN.md)

结果报告文件为 `report.html`，后续分析读取 `result.tsv` 和 `chromosome_support.tsv`，运行参数和完整诊断查看 `run.log`。

报告顶部使用六列表格：`Sample`、`Ploidy`、`Status`、`Analyzed region (Mb)`、`Available qualifying SNPs`、`Fitting SNPs`。样本名与结果在表内显示。

## result.tsv 结果文件

| 标签 | 含义 |
|---|---|
| CALLED | 三项判定要求均通过，报告倍性为 2x、3x 或 4x |
| UNCERTAIN | 未得到明确判定；显示的最佳候选仍只是候选 |
| FAILED | 运行失败；查看 `run.log` 和报告中的原因 |
| Best candidate | 可用模型中 BIC 最优的候选，不一定得到明确倍性判定 |
| Analyzed region (Mb) | 最终分析区域大小，不是基因组大小 |
| Available qualifying SNPs | 通过位点过滤的可用 SNP 数 |
| Fitting SNPs | 主拟合实际使用的位点数，已考虑最大位点数抽样 |
| Not calculated / NOT_CALCULATED | 指标未计算，不能当作零 |
| Not assessable | 证据不足，无法评估，例如没有有效染色体 |

主 TSV 包含 `sample`、`predicted_ploidy`、`status`、`selected_sites`、`delta_bic`、`analyzed_region_mb` 六列。
批量 TSV 增加 `result_file`。
原因和警告保留在各样本的 `run.log` 和报告诊断部分。

## 判定要求与辅助诊断

报告表格按 `Item → Observed → Criterion or context → Result → Role` 排列；`Role` 使用 `Requirement`（判定要求）或 `Diagnostic`（辅助诊断）。

三项判定要求决定是否报告倍性；Bootstrap stability 和 Chromosome consistency 只做展示和诊断说明。

| 用途 | 报告标签 | 要求或解释 |
|---|---|---|
| 判定要求 | Fitting SNPs | 实际拟合至少使用 25,000 个 SNP |
| 判定要求 | BIC separation | 次优模型 BIC 减去最优模型 BIC，至少为 10 |
| 判定要求 | Main-model convergence | 三个主模型（2x、3x、4x）全部收敛 |
| 辅助诊断 | Bootstrap stability | 计划区块 bootstrap 重复与全局候选的一致率；低于 0.85 时提示警告 |
| 辅助诊断 | Chromosome consistency | 有效参考序列数量及其对全局候选的一致率；少于 3 条或一致率低于 70% 时提示警告 |

判定要求使用 `PASS / FAIL` 表示通过或未通过；辅助诊断使用 `CONSISTENT / WARNING` 表示达到诊断阈值或需要关注，不会否决倍性判定。
未满足判定要求时，分析从约 20 Mb 扩展至 50 Mb，再到 100 Mb，以可用区域为限。运行失败与证据不足是不同情况。

Bootstrap 支持度以全部计划重复为分母，未得到有效模型结果的重复不投票但仍计入分母；它不是判定正确的概率。
有效参考序列要求至少 200 个拟合 SNP、三个模型均收敛且 BIC 有限、delta BIC 至少为 10。
没有有效参考序列时无法评估一致率，不代表一致率为 0%。
模型收敛表示优化达到停止标准，最小 BIC 表示候选间相对最优，两者均不保证绝对拟合良好；可结合下方分布图检查观测与模型的差异。

## 观测与理论拟合分布图

图中仅保留 2x、3x、4x 三个拟合面板，使用相同拟合 SNP、分箱和坐标尺度。顶部标题是样本名，面板编号为 a、b、c；白色背景、细边框、浅色点状网格，灰色观测分布配蓝／橙／绿拟合线。

| 图内标签 | 含义 |
|---|---|
| Observed | 灰色观测分布 |
| Fitted model | 彩色拟合分布 |
| Minor allele fraction | 次要等位基因计数除以两个主要等位基因的计数之和 |
| Sites per bin (%) | 每个分箱中的拟合位点百分比 |
| ΔBIC | 当前模型 BIC 减去最优模型 BIC；最优模型为零 |
| Best fit | 拟合模型中 BIC 最小的模型 |
| Not converged | 对应模型未收敛 |

图中各模型的 ΔBIC 与 TSV 中唯一的 `delta_bic` 不同，后者比较最优与次优模型。
曲线使用各模型自己的拟合参数、观测深度分布和似然中的离散截断，不做平滑。
有拟合数据时默认在样本目录导出矢量 `evidence.pdf` 和 600 dpi `evidence.png`（150 × 185 mm）。离线 HTML 内嵌相同图的矢量版本，不另存 SVG。
无可用拟合数据时不生成空图。`--export-figures` 继续兼容旧命令，无需指定。

## 染色体支持表

`chromosome_support.tsv` 按参考序列自然顺序排列（chr1、chr2、…、chr10），每条序列一行。HTML 的 **Detailed diagnostics → Reference-sequence fits** 同时显示摘要，不再绘制染色体矩阵。

| 列 | 含义 |
|---|---|
| sample | 样本名 |
| chrom | 染色体或参考序列名 |
| sites | 拟合 SNP 数 |
| best_model / best_hypothesis | BIC 最优模型及其 2x、3x 或 4x 标签 |
| delta_bic | 次优模型 BIC 减去最优模型 BIC |
| bic_2x / bic_3x / bic_4x | 三个模型的 BIC |
| status | PASS、LOW_DELTA_BIC、TOO_FEW_SITES 或 UNRESOLVED |

仅记录最终阶段中含拟合 SNP 的参考序列，不截断序列列表。没有可用染色体拟合时 TSV 仅有表头，缺失数值以 `NA` 表示。

## 原因及警告

### 不确定判定的原因

| 标识 | 解释及建议检查项 |
|---|---|
| LOW_SITE_COUNT | 拟合 SNP 太少，检查覆盖、保留位点数和可用参考区域 |
| LOW_DELTA_BIC | 最优与次优模型区分不足，检查频率分布和区域一致性 |
| MODEL_NOT_CONVERGED | 至少一个主模型未收敛，解释候选前先检查模型诊断 |
| NO_ELIGIBLE_REGIONS | 没有可用分析区域，检查参考准备及排除区域 |
| NO_COVERAGE | 分析区域没有有效 A/C/G/T 观测，检查 BAM、参考及覆盖 |
| NO_VALID_SITES | 存在覆盖但无位点通过过滤，检查实际深度及等位基因过滤参数 |

### 优先诊断警告

| 标识 | 解释 |
|---|---|
| LOW_BOOTSTRAP_SUPPORT | 100 次计划区块 bootstrap 的一致率低于 0.85 |
| INSUFFICIENT_CHROMOSOME_EVIDENCE | 有效参考序列少于 3 条 |
| CHROMOSOME_HETEROGENEITY | 有效参考序列对全局候选的支持比例低于 70% |

### 其他诊断警告

| 标识 | 解释 |
|---|---|
| TOO_FEW_BLOCKS | 可用于重采样的有位点 5 Mb 区块少于 5 个 |
| RHO_AT_BOUNDARY | 拟合离散参数接近允许的边界 |
| A_AT_BOUNDARY | 四倍体外侧峰权重接近下界 |
| A_AT_UPPER_BOUNDARY | 四倍体中央峰权重接近零；保留在日志中，HTML 不展示此条 |
| MODEL_ASSUMPTION_SENSITIVE | 放宽四倍体外侧峰约束后，最佳候选发生变化 |


## 详细部分与批量总览

| 报告标签 | 内容 |
|---|---|
| Detailed diagnostics | 原因、警告，以及可用时各参考序列的拟合结果 |
| Reference-sequence fits | 序列名称、SNP 数、候选、delta BIC 和状态 |
| Result table / Run log / Chromosome support / Analysis regions | 结果 TSV、日志、染色体 TSV 及 BED 区域的链接 |
| Sample overview | 批量进度、各状态数量及已判定倍性的数量 |
| Search sample / All statuses | 按样本名搜索、按状态筛选 |

批量统计表示预测结果，不表示准确率。点击样本名可打开单样本报告。
个别样本失败不会中止其余样本。续跑行为见 [命令行参考中的退出码及续跑说明](CLI.zh-CN.md)。

## 运行记录与兼容性

主拟合使用 25,000–100,000 个 SNP，超过上限时按染色体位点数比例进行确定性抽样。区域大小以 Mb 报告。
版本仍为 0.10.5，输出 schema 升为 5；旧结果保留，使用新输出目录。已有参考资源和 `assets.json` 仍可复用。

`run.log` 保留输入身份、请求与实际参数、随机种子、阶段摘要、模型拟合及诊断、运行消息和异常详情。
内部运行记录（含绘图数据）、完成校验和检查点位于独立缓存，路径记入日志。BAM 身份以路径、大小和修改时间核对，索引及资源清单另有 SHA256 校验，不是整个 BAM 的校验和。
缓存默认位于 `${XDG_CACHE_HOME:-~/.cache}/mapploid`，可通过 `MAPPLOID_CACHE_DIR` 指定输出目录之外的位置。正常完成后清理阶段中间文件，`--keep-details` 可在缓存中保留它们。
样本目录无 JSON、锁文件、`details/` 和 `figures/`；结果可独立复制并离线查看。缓存缺失或输出被移动后，请使用新输出目录重算，详见命令行参考。
