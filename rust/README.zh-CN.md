# MapPloid Rust — v0.10.5，输出 schema 5

Linux x86_64 原生可执行版，解压后直接运行，无需 Python、Conda、SAMtools 或 GenMap。

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

示例预期为 `synthetic_3x / 3x / CALLED`。批量运行：

```bash
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_results --threads 4
```

BAM 需按坐标排序并有 BAI/CSI 索引，与参考 FASTA 的序列名和长度一致。保留原参考文件，资源目录中的链接指向它。列表每行一个 BAM 路径，路径相对于列表所在目录；样本文件名不可重复。

有拟合数据时，每个样本仅生成 `run.log`、`evidence.pdf`、`evidence.png`、`regions.bed`、`report.html`、`result.tsv` 和 `chromosome_support.tsv`。
图中仅有 2x、3x、4x 三个模型面板，统一坐标尺度；灰色观测分箱，蓝／橙／绿拟合阶梯线。PDF 为嵌入 TrueType 字体的矢量图，PNG 为 600 dpi，尺寸 150 × 185 mm。绘图不重新拟合或平滑。离线 HTML 内嵌相同图，并显示染色体支持表。

染色体 TSV 列为 `sample`、`chrom`、`sites`、`best_model`、`best_hypothesis`、`delta_bic`、`bic_2x`、`bic_3x`、`bic_4x`、`status`，按参考序列自然顺序排列，保留最终阶段有拟合 SNP 的全部序列。缺失值为 `NA`。
没有可用拟合时不生成空图，染色体 TSV 仅保留表头。失败样本保留结果表、报告和日志。批次目录包含汇总表、总览、日志和 `samples/`。

`--export-figures` 继续兼容，但已经默认导出图，无需指定。`--keep-details` 将阶段中间数据保留在独立缓存，样本结果目录没有 JSON、锁文件、`details/` 或 `figures/`。

默认缓存为 `${XDG_CACHE_HOME:-~/.cache}/mapploid`，Rust 记录位于其中 `rust/runs/`。可设置 `MAPPLOID_CACHE_DIR=/path/to/cache`，必须在输出目录之外；日志记载具体路径。缓存保存续跑检查点与完整性校验，正常完成后自动清理阶段文件，失败或中断时保留。集群续跑需在各节点使用相同的共享缓存，并支持文件锁。任务运行时不要删除缓存。

原命令可续跑或复用校验通过的结果。结果目录可复制并离线查看；移动输出、删除缓存或切换缓存路径后，请使用新输出目录重算。
软件版本保持 v0.10.5（Rust 包版本 `0.10.5-rust.1`），压缩包的 `output5` 标识区分本次输出更新。旧结果请使用新目录运行，已有参考资源和必要的 `assets.json` 可复用。

构建与验证步骤见 [English README](README.md)。字体许可随压缩包附带。
