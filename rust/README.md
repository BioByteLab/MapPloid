# MapPloid Rust

Linux x86_64 命令行版，移植自 MapPloid v0.10.5。解压后可以直接运行 `./mapploid`。用户无需安装 Python、Conda、samtools 或 GenMap。

## 快速示例

在解压目录运行以下命令，可使用包内的三倍体示例数据，k-mer 长度默认为 100 bp。

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result --export-figures
cat demo_result/result.tsv
```

预期结果为 `synthetic_3x / 3x / CALLED`，拟合使用 34,958 个位点。打开 `demo_result/report.html` 可离线查看报告。

## 分析自己的数据

```bash
./mapploid prepare --reference genome.fa --out reference_assets
./mapploid call --assets reference_assets --bam sample.bam --out sample_result
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_result
```

参考 FASTA 使用未压缩文本。BAM 按坐标排序，旁边放置对应的 BAI 或 CSI 索引。`bams.txt` 每行一个 BAM 路径，相对路径以列表所在目录为准。同一份参考资产可供多个样本复用。资产内的 FASTA 链接指向原始参考文件，应保留原始文件及路径。

三个帮助页均附可复制的命令。用 `--keep-details` 保留位点和模型表格，用 `--export-figures` 导出 PDF 和 300 dpi PNG。使用原命令重新运行可校验并复用已完成结果。

```bash
./mapploid --help
./mapploid prepare --help
./mapploid call --help
```

## 实现与构建

公开工作流为 `prepare` 和 `call`。参考准备在 Rust 中索引非重叠的短序列并验证候选匹配，按正反两条链及最多两个错配计算唯一性，生成严格掩膜与嵌套面板。读取 BAM、过滤和重叠读段处理通过 rust-htslib 调用 HTSlib 1.24。模型使用条件 beta-binomial 混合似然、按染色体配额取样及物理区块 bootstrap。Rust 版采用有界数值搜索，连续参数和 BIC 可能存在浮点差异。运行记录和图表由 Rust 生成。旧版资产可直接读取，Rust 运行结果使用单独的输出目录。

从源码构建需要 Linux x86_64、Rust/Cargo 1.88 或以上、C 编译器、GNU Make、tar、bzip2 和 zlib 开发文件。首次构建需要获取 Cargo.lock 内的依赖。HTSlib 上游源码压缩包已随源码提供。

```bash
cargo build --release --locked
cargo test --release --locked
./target/release/mapploid --help
```

在本目录中，`tests/cli_examples.py` 可逐条执行帮助页里的示例。`tests/parity.py` 可使用 v0.10.5 的 Python 环境、GenMap 和 samtools 运行新旧实现的差异测试。

运行 `python3 scripts/package.py` 可从本目录的源码和 example 数据生成 Linux x86_64 压缩包与 SHA-256 文件，输出位于 `dist/`。打包还需要 Python 3、binutils 和系统的静态链接库。
