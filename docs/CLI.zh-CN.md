# 命令行参考

[English](CLI.md) | **简体中文**

[主文档](../README.zh-CN.md) · [快速入门](../examples/quickstart/README.zh-CN.md)

以下命令在本版本目录执行；安装后也可直接使用 `mapploid` 命令，无需 `python` 前缀。

```bash
python mapploid --help
python mapploid prepare --help
python mapploid call --help
python mapploid --version
python examples/quickstart/run.py --help
```

## 通用选项

| 选项 | 含义 |
|---|---|
| -h, --help | 显示当前命令的帮助并退出 |
| --version | 显示软件版本并退出；放在子命令之前 |

## 准备参考区域

```bash
python mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
```

| 选项 | 必填 / 默认值 | 含义 |
|---|---|---|
| --reference FASTA | 必填 | 未压缩的参考 FASTA，需与 BAM 比对参考一致 |
| --out DIR | 必填 | 参考资源目录，供后续 `call --assets` 使用 |
| --kmer BP | 100 | GenMap k-mer 长度，单位 bp |
| --min-region-length BP | 10000 | 扣除排除区域后，连续高可比对区域的最小长度 |
| --threads N | 8 | 参考准备使用的线程数 |
| --exclude-bed BED | 无 | 排除 BED 文件中的区域；可重复指定 |

参考准备调用 GenMap 计算可比对分数；相同任务续跑时自动复用已生成的分数。原始 FASTA 需保持可访问。仅对相同参考及准备参数复用资源，改变这些设置时使用新目录。

## 分析单样本或批量样本

```bash
python mapploid call --bam sample.bam --assets reference_assets --out sample_result
python mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

批量模式下，`--threads N`（简写 `-t N`）分配 N 个 CPU 核的计算预算，最多同时运行 N 个 BAM，每个样本使用一个计算线程。默认值为 4，批次汇总按输入列表排序。更改核数后可以继续使用原输出目录。

| 选项 | 必填 / 默认值 | 含义 |
|---|---|---|
| --bam FILE | 与 `--bam-list` 二选一 | 一个按坐标排序、带 BAI/CSI 索引的 BAM |
| --bam-list FILE | 与 `--bam` 二选一 | 每行一个 BAM 路径，各 BAM 均需排序并索引 |
| --assets DIR | 必填 | `prepare --out` 创建的目录 |
| --out DIR | 必填 | 单样本输出目录或批量汇总目录 |
| --sample NAME | 去掉 `.bam` 后缀的 BAM 文件名 | 单样本名称，不能与 `--bam-list` 一起使用 |
| --keep-details | 默认关闭 | 正常完成后在独立缓存目录中保留阶段表及中间位点数据 |
| --export-figures | 兼容旧命令 | 有拟合数据时已默认导出 evidence.pdf 和 evidence.png（600 dpi）；无需指定 |

BAM 列表忽略空行和以 `#` 开头的行，相对路径以列表文件所在目录为基准。
BAM 文件名必须不同，且样本使用同一参考。批量单样本结果位于 `samples/SAMPLE/`，批量 TSV 增加 `result_file` 列。

### 位点过滤参数（可选）

| 选项 | 默认值 | 含义 |
|---|---|---|
| --allele-min FLOAT | 0.15 | 计数最高的两个等位基因各自的最低频率 |
| --allele-max FLOAT | 0.85 | 计数最高的两个等位基因各自的最高频率 |
| --min-depth N | 10 | 质量过滤后的位点深度下限，不包含边界值；仅保留 depth > N |
| --max-depth N | 自动 | 质量过滤后的最高位点深度，包含边界值 |
| --min-mapq N | 20 | 最低比对质量，范围 0–255 |
| --min-baseq N | 20 | 最低碱基质量，范围 0–255 |
| --min-allele-reads N | 2 | 每个保留等位基因的最少支持 reads 数 |
| --pair-purity FLOAT | 0.95 | 两个主要等位基因在有效碱基总计数中的最低占比 |

频率以两个主要等位基因的计数之和为分母。
位点深度使用质量过滤后的全部 A/C/G/T 计数，不等于整个样本的测序深度。
默认深度下限固定为 10，不包含边界值，即仅保留 depth > 10（整数深度至少为 11）的位点；最高深度按分析阶段自动估计，包含上限边界值。实际深度阈值记入运行详情。公开 `call` 命令使用内置模型判定设置，详见 [报告阅读指南](REPORT_GUIDE.zh-CN.md)。

## Quickstart 脚本

```bash
python examples/quickstart/run.py
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

`--out DIR` 指定样例工作目录，默认是 `examples/quickstart/output/`。
脚本创建输入、调用 GenMap 准备参考资源并运行合成三倍体判定。重复执行相同命令可复用结果，使用新目录可完整重算。
`-h` / `--help` 显示脚本帮助。

## 退出码及续跑

| 退出码 | 含义 |
|---|---|
| 0 | 正常完成，包括已完成但判为 UNCERTAIN 的分析 |
| 1 | 运行失败；批量分析中表示至少一个样本失败 |
| 2 | 参数解析器拒绝了无效的命令行参数 |
| 130 | 执行过程中被中断 |

相同命令可继续中断任务或复用校验通过的结果。
输入、参数、输出选项或软件版本改变时，需要新输出目录。
失败或中断的样本保留检查点；缺失 BAM 时，补齐文件后重复执行相同批量命令即可。
执行参数、诊断和错误见 `run.log`，原因和警告也显示于 `report.html`，解释见 [报告阅读指南](REPORT_GUIDE.zh-CN.md)。

输出 schema 为 5，旧版结果目录不自动改写，请使用新目录；已有参考资源仍兼容。
运行记录、完成校验、阶段检查点和锁存放于 `${XDG_CACHE_HOME:-~/.cache}/mapploid`。
可设置 `MAPPLOID_CACHE_DIR=/path/to/cache`（必须位于输出目录之外）；集群续跑请让各节点使用同一个可访问且支持文件锁的共享缓存目录。
`run.log` 记录具体缓存路径。失败或中断时保留阶段文件，正常完成后自动清理；`--keep-details` 在缓存中保留中间文件。
复制结果目录不影响查看报告和表格；移动输出、清理缓存或更换缓存路径后无法原地续跑，请使用新输出目录重算。
缓存中的锁文件用于协调并发，不要在任务运行中删除缓存。参考准备目录的 `assets.json` 等资源文件仍保留。
