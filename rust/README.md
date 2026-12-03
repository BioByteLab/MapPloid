# MapPloid Rust

This is the Rust implementation of MapPloid, used to infer sample ploidy from BAM files. After extracting the Linux x86_64 release package, run the following command in the extracted directory:

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```
