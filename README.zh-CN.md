# MapPloid 0.10.5

<p align="center">
  <img src="assets/brand/mapploid-wordmark.svg" width="580" alt="MapPloid">
</p>

[English](README.md) | **简体中文**

利用参考基因组高可比对区域的等位基因频率推断样本倍性（2x、3x、4x）。

## 安装

### Linux x86_64 独立可执行版（Rust）

运行时无需安装 Python、Conda、SAMtools 或 GenMap。将 [Linux x86_64 压缩包](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz) 和 [SHA-256 校验文件](https://github.com/BioByteLab/MapPloid/releases/download/v0.10.5-rust.1-output5/mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz.sha256) 下载到同一目录，校验并解压后即可运行内置示例：

```bash
sha256sum -c mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz.sha256
tar -xzf mapploid-0.10.5-rust.1-output5-linux-x86_64.tar.gz
cd mapploid-0.10.5-rust.1-output5-linux-x86_64
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

示例使用默认 100 bp k-mer，预期 `synthetic_3x` 的结果为 `3x`、`CALLED`。离线打开 `demo_result/report.html` 即可查看报告。

### Python 安装

需要 Linux 系统与 Python 3.10+。下方环境包含 NumPy 1.26+、SciPy 1.11+、pysam 0.22+、matplotlib 3.8+、SAMtools 和 GenMap。

```bash
conda env create -f environment.yml
conda activate mapploid
python -m pip install --no-deps .
mapploid --version
```

已有环境可执行 `python -m pip install .`，并确保 SAMtools 和 GenMap 位于 `PATH` 中。

## 运行样例（Python 版）

激活 `mapploid` 环境后，在仓库根目录执行：

```bash
python examples/quickstart/run.py
```

脚本会生成合成输入，调用 GenMap 准备参考区域并验证 `CALLED 3x`，无需额外下载数据。该样例仅用于验证软件流程，无生物学意义。运行后可打开 `examples/quickstart/output/result/report.html`，同目录还包含 `result.tsv`、`chromosome_support.tsv`、`evidence.pdf` 和 `evidence.png`。

## 基本流程

BAM 必须按坐标排序并建立索引（`.bai` 或 `.csi`），参考序列名称及长度须与未压缩的参考 FASTA 一致。（若使用独立可执行版，将命令中的 `mapploid` 替换为 `./mapploid`。）

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

批量模式下，`--threads N`（简写 `-t N`）分配 `N` 个 CPU 核预算，最多同时运行 `N` 个 BAM，每个样本使用一个计算线程（默认值为 `4`）。批次汇总按输入列表排序，续跑时可调整核数。

`bams.txt` 每行一个 BAM 路径。参考基因组及准备参数相同时可复用参考资源。重复执行相同命令可断点续跑或复用已校验通过的结果。

## 结果

| 文件 | 用途 |
|---|---|
| `report.html` | 离线结果报告；批量报告可直接跳转各样本报告 |
| `result.tsv` | 倍性判定、状态、拟合 SNP 数、ΔBIC 和分析区域大小 |
| `regions.bed` | 单样本使用的高可比对分析区域 |
| `chromosome_support.tsv` | 各参考序列的 SNP 数、支持模型、BIC 值和状态 |
| `evidence.pdf` / `evidence.png` | 2x/3x/4x 模型拟合图（矢量 PDF 与 600 dpi PNG），自动导出 |
| `run.log` | 运行参数、诊断信息、缓存路径、执行日志及错误信息 |

`CALLED` 表示得到 `2x`、`3x` 或 `4x` 判定；`UNCERTAIN` 表示无明确判定；`FAILED` 表示运行失败。批量结果目录包含 `result.tsv`、`report.html`、`run.log` 和 `samples/`。

续跑检查点与锁文件存放在结果目录之外的缓存目录（默认为 `${XDG_CACHE_HOME:-~/.cache}/mapploid`，可通过 `MAPPLOID_CACHE_DIR` 指定其他位置，实际路径记录在 `run.log` 中）。任务正常完成后会自动清理缓存中的阶段中间文件，如需保留可添加 `--keep-details`。

**从旧版升级提示：** 请保留旧版结果目录，为新分析指定新的输出目录；已有 `mapploid prepare` 生成的参考资源可直接复用，无需重建。

## 文档

- [快速入门与标准流程](examples/quickstart/README.zh-CN.md)
- [命令行参考、输入要求及过滤参数](docs/CLI.zh-CN.md)
- [报告与诊断阅读指南](docs/REPORT_GUIDE.zh-CN.md)
- [Rust 独立可执行版使用与构建说明](rust/README.zh-CN.md)
