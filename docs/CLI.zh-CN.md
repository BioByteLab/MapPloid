# 命令行参考

[English](CLI.md) | **简体中文**

[主文档](../README.zh-CN.md) · [快速入门](../examples/quickstart/README.zh-CN.md)

以下示例以已安装的 `mapploid` 命令为例。若使用 Linux 独立可执行版，将 `mapploid` 替换为 `./mapploid`；在源码仓库根目录也可运行 `python mapploid`。

```bash
mapploid --help
mapploid prepare --help
mapploid call --help
mapploid --version
python examples/quickstart/run.py --help
```

## 通用选项

| 选项 | 含义 |
|---|---|
| `-h`, `--help` | 显示当前命令的帮助并退出 |
| `--version` | 显示软件版本并退出；需放在子命令之前 |

## 准备参考区域

```bash
mapploid prepare --reference genome.fa --kmer 100 --out reference_assets
```

| 选项 | 必填 / 默认值 | 含义 |
|---|---|---|
| `--reference FASTA` | 必填 | 未压缩的参考 FASTA，需与 BAM 比对参考一致 |
| `--out DIR` | 必填 | 参考资源目录，供后续 `call --assets` 使用 |
| `--kmer BP` | `100` | GenMap k-mer 长度，单位 bp |
| `--min-region-length BP` | `10000` | 扣除排除区域后，连续高可比对区域的最小长度 |
| `--threads N` | `8` | 参考准备使用的线程数 |
| `--exclude-bed BED` | 无 | 排除 BED 文件中的区域；可重复指定 |

参考准备调用 GenMap 计算可比对分数；相同任务续跑时自动复用已生成的分数。请保持原始 FASTA 可访问。仅对相同参考及准备参数复用资源，改变这些设置时请使用新目录。

## 分析单样本或批量样本

```bash
mapploid call --bam sample.bam --assets reference_assets --out sample_result
mapploid call --bam-list bams.txt --assets reference_assets --out batch_results --threads 4
```

批量模式下，`--threads N`（简写 `-t N`）分配 `N` 个 CPU 核的计算预算，最多同时运行 `N` 个 BAM，每个样本使用一个计算线程（默认值为 `4`）。批次汇总按输入列表排序，续跑时可更改核数。

| 选项 | 必填 / 默认值 | 含义 |
|---|---|---|
| `--bam FILE` | 与 `--bam-list` 二选一 | 一个按坐标排序、带 BAI/CSI 索引的 BAM |
| `--bam-list FILE` | 与 `--bam` 二选一 | 每行一个 BAM 路径，各 BAM 均需排序并索引 |
| `--assets DIR` | 必填 | `prepare --out` 创建的目录 |
| `--out DIR` | 必填 | 单样本输出目录或批量汇总目录 |
| `--sample NAME` | 去掉 `.bam` 后缀的 BAM 文件名 | 单样本名称，不能与 `--bam-list` 一起使用 |
| `--keep-details` | 默认关闭 | 正常完成后在独立缓存目录中保留阶段表及中间位点数据 |
| `--export-figures` | 兼容旧命令 | 有拟合数据时已默认导出 PDF 和 600 dpi PNG 模型拟合图，无需指定 |

BAM 列表忽略空行和以 `#` 开头的行，相对路径以列表文件所在目录为基准。BAM 文件名必须不同，且样本使用同一参考。批量单样本结果位于 `samples/SAMPLE/`，批量 TSV 增加 `result_file` 列。

### 位点过滤参数（可选）

| 选项 | 默认值 | 含义 |
|---|---|---|
| `--allele-min FLOAT` | `0.15` | 计数最高的两个等位基因各自的最低频率 |
| `--allele-max FLOAT` | `0.85` | 计数最高的两个等位基因各自的最高频率 |
| `--min-depth N` | `10` | 质量过滤后的位点深度下限，不包含边界值；仅保留 `depth > N` |
| `--max-depth N` | 自动 | 质量过滤后的最高位点深度，包含边界值 |
| `--min-mapq N` | `20` | 最低比对质量，范围 0–255 |
| `--min-baseq N` | `20` | 最低碱基质量，范围 0–255 |
| `--min-allele-reads N` | `2` | 每个保留等位基因的最少支持 reads 数 |
| `--pair-purity FLOAT` | `0.95` | 两个主要等位基因在有效碱基总计数中的最低占比 |

频率以两个主要等位基因的计数之和为分母。位点深度使用质量过滤后的全部 A/C/G/T 计数，不等于整个样本的测序深度。默认深度下限固定为 10 且不包含边界值，即仅保留 `depth > 10`（整数深度至少为 11）的位点；最高深度按分析阶段自动估计并包含上限边界值。实际深度阈值记入 `run.log`。公开 `call` 命令使用内置模型判定设置，详见 [报告阅读指南](REPORT_GUIDE.zh-CN.md)。

## Quickstart 脚本

```bash
python examples/quickstart/run.py
python examples/quickstart/run.py --out /tmp/mapploid_demo_new
```

`--out DIR` 指定样例工作目录（默认 `examples/quickstart/output/`）。脚本创建合成输入、调用 GenMap 准备参考资源并运行合成三倍体判定。重复执行相同命令可复用结果，使用新目录可完整重算。`-h` / `--help` 显示脚本帮助。

## 退出码与续跑

| 退出码 | 含义 |
|---|---|
| `0` | 正常完成，包括已完成但判为 `UNCERTAIN` 的分析 |
| `1` | 运行失败；批量分析中表示至少一个样本失败 |
| `2` | 参数解析器拒绝了无效的命令行参数 |
| `130` | 执行过程中被中断 |

重复执行相同命令可继续中断任务或复用已校验通过的结果。当输入、参数、输出选项或软件版本改变时，请使用新输出目录。失败或中断的样本保留检查点；批量任务中若有缺失 BAM，补齐文件后重复执行相同批量命令即可。执行参数、诊断和错误见 `run.log`，主要原因和警告也显示于 `report.html`，详见 [报告阅读指南](REPORT_GUIDE.zh-CN.md)。

### 缓存与兼容性

续跑检查点、完成校验和锁文件存放于输出目录之外的缓存目录（默认为 `${XDG_CACHE_HOME:-~/.cache}/mapploid`）。可设置 `MAPPLOID_CACHE_DIR=/path/to/cache` 指定输出目录之外的位置，实际缓存路径记入 `run.log`。

- 正常完成后自动清理缓存中的阶段中间文件（指定 `--keep-details` 时保留）；失败或中断时保留以便续跑。
- 集群多节点续跑时，请让各节点使用同一个可访问且支持文件锁的共享缓存目录；任务运行中不要删除缓存。
- 复制结果目录不影响离线查看报告和表格；移动输出目录、清理缓存或更换缓存路径后无法原地续跑，请使用新输出目录重算。
- 从旧版升级时，请保留旧结果目录并为新分析指定新输出目录；已有参考资源仍可直接复用。
