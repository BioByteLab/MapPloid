# MapPloid 0.10.5

<p align="center">
  <img src="assets/brand/mapploid-wordmark.svg" width="580" alt="MapPloid">
</p>

[English](README.md) | **简体中文**

利用参考基因组高可比对区域的等位基因频率推断样本倍性。

## 安装

### Linux x86_64 解压即用版（Rust）

压缩包包含可执行文件和自带索引的示例 BAM。[Linux x86_64 压缩包](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz)

```bash
tar -xzf mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz
cd mapploid-0.10.5-rust.1-output5-linux-x86_64
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

示例使用默认 100 bp k-mer，预期 `synthetic_3x` 的结果为 `3x`、`CALLED`。

### Python 安装

安装环境： Linux系统、 Python 3.10+、 NumPy 1.26+、
SciPy 1.11+、pysam 0.22+、matplotlib 3.8+、SAMtools 和 GenMap。

```bash
conda env create -f environment.yml
conda activate mapploid
python -m pip install --no-deps .
mapploid --version
```

已有环境可执行 `python -m pip install .`，并确保 SAMtools 和 GenMap 位于 PATH。


## 运行样例

激活环境后，在仓库根目录执行：

```bash
python examples/quickstart/run.py
```

脚本生成合成输入，调用 GenMap 准备参考区域并检查 `CALLED 3x`，无需下载数据。
样例用于检查软件流程，无任何生物学意义。
打开 `examples/quickstart/output/result/report.html`；同目录包含 `result.tsv`，
同一目录下提供 `chromosome_support.tsv`、`evidence.pdf` 和 `evidence.png`。

## MapPloid基础流程

BAM 必须按坐标排序并建立索引，参考序列名称及长度须匹配。

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

批量模式下，`--threads N`（简写 `-t N`）分配 N 个 CPU 核的计算预算，最多同时运行 N 个 BAM，每个样本使用一个计算线程。默认值为 4，批次汇总按输入列表排序。更改核数后可以继续使用原输出目录。

`bams.txt` 每行一个 BAM 路径。参考及准备参数相同时可复用参考资源。
重复相同命令可续跑或复用校验通过的结果。
## 结果（输出 schema 5）

| 文件 | 用途 |
|---|---|
| `report.html` | 结果报告；批量报告可打开各样本结果 |
| `result.tsv` | 倍性、状态、拟合 SNP 数、delta BIC 和分析区域大小 |
| `regions.bed` | 单样本分析区域 |
| `chromosome_support.tsv` | 各参考序列的 SNP 数、支持模型、BIC 和状态 |
| `evidence.pdf` / `evidence.png` | 三个模型拟合面板，矢量 PDF / 600 dpi PNG |
| `run.log` | 运行参数、诊断、执行消息及错误 |

`CALLED` 表示得到 2x、3x 或 4x 判定；`UNCERTAIN` 表示没有明确判定；`FAILED` 表示运行失败。
有拟合数据时默认导出 evidence 图，无需添加参数。图中仅包含 2x、3x、4x 模型拟合，染色体支持情况见 TSV 和 HTML 表格。
无拟合数据时不生成空图；染色体数据不可用时 TSV 仅保留表头。

样本结果目录不生成 JSON、锁文件、`details/` 或 `figures/`。批量目录包含 `result.tsv`、`report.html`、`run.log` 和 `samples/`。
续跑缓存默认位于 `${XDG_CACHE_HOME:-~/.cache}/mapploid`，可用 `MAPPLOID_CACHE_DIR` 指定输出目录之外的位置。缓存路径记入 `run.log`。
正常完成后自动清理缓存中的阶段中间文件；`--keep-details` 可在缓存中保留这些文件。
输出结构为 schema 5，旧结果请保留并使用新输出目录；参考资源仍可复用，包括必要的 `assets.json`。

## 文档

- [快速入门与标准流程](examples/quickstart/README.zh-CN.md)
- [命令、输入要求及过滤参数](docs/CLI.zh-CN.md)
- [结果、判定规则及诊断解释](docs/REPORT_GUIDE.zh-CN.md)

新版解压即用包和当前 Python 源码均使用输出 schema 5。
