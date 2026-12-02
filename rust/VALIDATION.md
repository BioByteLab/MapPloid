# Rust 版与 MapPloid v0.10.5 的对照

对照使用 Python v0.10.5、GenMap 1.3.0 和 samtools 1.24。Rust 版直接链接 HTSlib 1.24。下列位点表的比较均在解压 gzip 后进行，覆盖坐标、参考碱基、深度、四种碱基计数和等位基因频率。

| 数据 | 核对结果 |
|---|---|
| 三倍体对照（K=50） | 两版均为 3x，35,255 个位点，位点表逐字节一致。ΔBIC 分别为 6235.1670969064 和 6235.167096916761。 |
| 独立模拟二倍体、四倍体 | 分别判为 2x、4x，保留 35,706、34,650 个位点。两份位点表和 bootstrap 票数均与旧版一致。 |
| 成对读段边界 | 覆盖重叠 mates、插入、缺失、跳过参考区段、异常配对、低 MAPQ、低碱基质量及重复读段。最低碱基质量取 0 或 20 时，位点表均与旧版一致。 |
| 空 BAM 与缺失 BAM | 批次保留各样本结果，空 BAM 返回 UNCERTAIN，缺失 BAM 返回 FAILED，批次返回非零退出码。 |
| A. arenosa 全参考 | K=125、E=2、最短连续区段 10 kb。3,540 个掩膜区间共 76,713,392 bp。掩膜、FAI 和三档面板均与项目已有 GenMap 资产的 SHA-256 一致。 |
| A. arenosa 真实样本 BEL_08da | 首档实际面板为 20,007,585 bp，保留 213,447 个位点，位点表逐字节一致。两版按相同配额选出 100,000 个位点，均判为 2x，100 次 bootstrap 和 8 条有信息的染色体均支持 2x。两版 ΔBIC 分别为 18943.326515277207 和 18943.326515276975。 |

全参考 SHA-256 为 `263edea64106db6452ac9a60a3870d95e32aba01f0965d722975ccceb1eb8535`。BEL_08da 解压后位点表 SHA-256 为 `480cf055f05a222e551d9a1745f6bc80314b4713a5626f931f2d049aa3e914fd`。

在四个植物类群的 152 个样本上，两版的倍性判定、入模位点数和分析区域总长度均逐样本一致。

## 可重复执行的检查

以下命令从 Rust 工程目录运行。差异测试使用项目根目录的 Python 实现、其 Conda 环境中的 samtools 和 GenMap，以及 rust/example 中的合成数据。

```bash
cargo test --locked --release
python3 tests/cli_examples.py ./target/release/mapploid
python3 tests/stages.py ./target/release/mapploid
python3 tests/parity.py ./target/release/mapploid
python3 tests/compare_full_sample.py RUST_RESULT PYTHON_RESULT
```

帮助页测试从三个帮助页提取并执行每一条命令，同时清空外部程序搜索路径。分阶段测试校验第一阶段证据不足时继续分析下一档面板，并从仅保留首个检查点的目录恢复，逐字段比较恢复前后的阶段结果。压缩包内的示例输入可用于独立检查安装。
