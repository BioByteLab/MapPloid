# MapPloid Rust

This is the Rust implementation of MapPloid, used to infer sample ploidy from BAM files. After extracting the Linux x86_64 release package, run the following command in the extracted directory:

```bash
./mapploid prepare --reference example/reference.fa --out demo_assets
./mapploid call --assets demo_assets --bam example/synthetic_3x.bam --out demo_result
cat demo_result/result.tsv
```

Batch calling from a source build:

```bash
./mapploid call --assets reference_assets --bam-list bams.txt --out batch_results --threads 4
```

For BAM lists, `--threads N` (short form `-t N`) budgets N CPUs: at most N BAMs run concurrently, with one compute thread per sample. The default is 4. Summary rows follow the input order. You can change the budget when resuming the same batch.
