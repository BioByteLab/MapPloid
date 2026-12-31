# Quickstart：快速测试与标准流程

[English](README.md) | **简体中文**

> 如果使用 Linux x86_64 独立可执行版（Rust），无需安装 Python 或 Conda，请直接参考 [主文档](../../README.zh-CN.md#linux-x86_64-独立可执行版rust) 运行压缩包内的 `./mapploid` 示例。

本指南适用于 Python 安装版。以下命令在仓库根目录执行，请先激活 `mapploid` 环境：

```bash
conda activate mapploid
```

需要 Python 3.10+、NumPy、SciPy、pysam、matplotlib、SAMtools 和 GenMap。首次安装可在仓库根目录执行 `python -m pip install .`。

## 1. 测试

```bash
python examples/quickstart/run.py
```

脚本会依次生成小型合成数据、准备参考区域、判定倍性，并打印每一步对应的命令。预期看到 `Quickstart passed: CALLED 3x`。

运行样例后，可在 `examples/quickstart/` 下查看以下文件：

- 样例报告（`output/result/report.html`）：倍性判定结果及观测与理论拟合分布图。
- 主结果表（`output/result/result.tsv`）：六列结果，可直接用于后续分析。
- 模型拟合图（`output/result/evidence.pdf` / `output/result/evidence.png`）：自动导出的矢量 PDF 与 600 dpi PNG。
- 运行日志（`output/result/run.log`）：运行参数、诊断原因和警告。
- 染色体表（`output/result/chromosome_support.tsv`）：各序列的支持情况及 BIC 值。

重复运行同一命令会复用已完成结果。如需重新计算，请指定新目录：

```bash
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

## 2. 标准流程：准备一次参考 → 分析样本 → 查看结果

### 第一步：准备输入

若 BAM 尚未排序或建立索引：

```bash
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam
```

后续示例以 `sample.sorted.bam` 为例，已有排序并索引的 BAM 可直接替换路径。

### 第二步：准备参考区域（同一参考及参数仅需运行一次）

```bash
mapploid prepare --reference genome.fa --kmer 100 --threads 8 --out reference_assets
```

此步骤调用 GenMap 计算 mappability 并生成分析区域，耗时取决于参考基因组大小。`reference_assets/` 作为下一步的 `--assets`，可供同一参考的所有样本复用。

### 第三步：分析单个样本

```bash
mapploid call --bam sample.sorted.bam --assets reference_assets --out sample_result
```

打开 `sample_result/report.html` 或读取 `sample_result/result.tsv`。有拟合数据时会自动生成 `evidence.pdf` 和 `evidence.png`。

| 关键字段 | 解释 |
|---|---|
| `predicted_ploidy` | `2x` / `3x` / `4x`；不确定时为 `UNCERTAIN`，运行失败时为 `NA` |
| `status` | `CALLED` = 得到明确判定；`UNCERTAIN` = 证据不足；`FAILED` = 运行失败 |
| `selected_sites` | 实际拟合使用的 SNP 数 |
| `delta_bic` | 次优与最优模型的 BIC 差，越大表示区分越明显，但不等同于准确率 |

原因、警告及运行错误记录在 `run.log` 和 `report.html` 中。更换输入或参数请使用新输出目录；同一命令可用于中断后的续跑。如需在独立缓存中保留阶段中间表，可添加 `--keep-details`（缓存配置见 [命令行参考](../../docs/CLI.zh-CN.md)）。

### 多个样本：复用参考并传入 BAM 列表

创建 `bams.txt`，每行一个 BAM 路径，例如：

```text
/data/sample_A.bam
/data/sample_B.bam
```

```bash
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results
```

所有样本须使用同一参考，且 BAM 文件名不能重复；相对路径以列表文件所在目录为基准。批次总表和总览位于 `batch_results/`，各单样本结果位于 `batch_results/samples/SAMPLE/`。

进一步阅读：[命令行参考](../../docs/CLI.zh-CN.md) · [报告阅读指南](../../docs/REPORT_GUIDE.zh-CN.md)。
