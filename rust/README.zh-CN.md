# MapPloid Rust（v0.10.5）

[English](README.md) | **简体中文**

[主文档](../README.zh-CN.md) · [命令行参考](../docs/CLI.zh-CN.md) · [报告阅读指南](../docs/REPORT_GUIDE.zh-CN.md)

MapPloid v0.10.5 的 Linux x86_64 原生独立可执行版。发布压缩包内含可执行文件与带索引的示例 BAM，运行时无需安装 Python、Conda、SAMtools 或 GenMap。

## 快速开始

在解压后的目录中直接运行：

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

默认 100 bp k-mer 示例预期返回 `synthetic_3x / 3x / CALLED`。离线打开 `demo_result/report.html` 即可查看报告。

## 使用自有数据

```bash
./mapploid prepare --reference genome.fa --out reference_assets
./mapploid call --assets reference_assets --bam sample.bam --out sample_result
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_results --threads 4
```

BAM 文件必须按坐标排序并建立索引（`.bai` 或 `.csi`），参考序列名与长度须与未压缩的参考 FASTA 一致。请保持原始参考 FASTA 可访问（参考资源目录会链接到它）。BAM 列表每行一个路径（相对路径以列表文件所在目录为基准），各样本 BAM 文件名不能重复。

批量模式下，`--threads N`（简写 `-t N`）分配 `N` 个 CPU 核预算，最多同时运行 `N` 个 BAM，每个样本使用一个计算线程（默认值为 `4`）。汇总表按输入顺序排列，续跑时可调整核数。

## 输出结果

有拟合数据时，每个样本目录包含以下文件：

| 文件 | 用途 |
|---|---|
| `report.html` | 离线自包含报告，内嵌模型拟合图与染色体支持表 |
| `result.tsv` | 倍性判定（`2x`/`3x`/`4x`）、状态、拟合 SNP 数、ΔBIC 和分析区域大小 |
| `chromosome_support.tsv` | 按参考序列自然顺序排列的各序列 SNP 数、最佳模型、BIC 值及状态 |
| `evidence.pdf` / `evidence.png` | 2x/3x/4x 模型拟合图（矢量 PDF 与 600 dpi PNG），自动导出 |
| `regions.bed` | 该样本使用的高可比对分析区域 |
| `run.log` | 运行参数、诊断信息、缓存路径及错误日志 |

无可用拟合数据时不生成空图，`chromosome_support.tsv` 仅保留表头。失败样本仍会保留 `result.tsv`、`report.html` 和 `run.log`。批量结果目录包含 `result.tsv`、`report.html`、`run.log` 和 `samples/`。

`--export-figures` 保留用于兼容旧命令（图表已默认自动导出）。`--keep-details` 可在外部缓存中保留阶段中间表。

## 断点续跑与缓存

续跑检查点、完成校验和锁文件存放在结果目录之外的缓存目录（默认为 `${XDG_CACHE_HOME:-~/.cache}/mapploid`）。可通过 `MAPPLOID_CACHE_DIR=/path/to/cache` 指定输出目录之外的位置，实际缓存路径记入 `run.log`。

重复执行相同命令可续跑中断任务或复用已校验结果。任务正常完成后自动清理阶段文件（指定 `--keep-details` 时保留），失败或中断的任务保留检查点。集群多节点续跑时，请确保各节点使用同一个支持文件锁的共享缓存目录，且任务运行期间不要删除缓存。

复制结果目录不影响离线查看报告；移动输出目录、清空缓存或切换缓存路径后，请使用新输出目录重新计算。

**从旧版升级提示：** 已有参考资源可直接复用，无需重建；请为新版运行指定新的输出目录。

## 从源码构建

构建环境要求：Linux x86_64、Rust/Cargo 1.88+、C 编译器、GNU Make、`tar`、`bzip2` 及 `zlib` 开发头文件。字体许可位于 `assets/fonts/LICENSE.txt`。

```bash
cargo build --locked --release
cargo test --locked --release
python3 scripts/package.py
```
