# Output schema 5 validation — 2026-12-30

Rust package version: 0.10.5-rust.1. Model, counting and reference-preparation code remain unchanged by this output update.

- Six Rust unit tests passed, including model/prepare regression checks, evidence geometry, PNG dimensions, font embedding and chromosome ordering.
- Literal help examples passed with external executable lookup disabled (`PATH=/nonexistent`).
- Batch failure/retry, completed-result reuse, external-cache integrity, exclusive locking, and two-stage checkpoint restart passed.
- Output validation confirmed seven files for fitted samples, header-only chromosome tables without fits, no JSON/lock/details/figures in result directories, working local HTML links, 3543 × 4370 PNGs at 600 dpi and embedded TrueType PDF fonts with Unicode text.
- The extracted release archive completed its own prepare/call example with `PATH=/nonexistent`; no shared-library dependencies were listed by readelf.
- Differential checks against the updated Python v0.10.5 source passed for reference masks, diploid/triploid/tetraploid BAMs, read-filter edge cases and an empty BAM. Retained-site tables were compared byte-for-byte after decompression; calls, site counts and bootstrap votes matched.

| Case | Result | Selected sites | Absolute difference in global delta BIC |
|---|---|---:|---:|
| diploid | 2x | 35406 | 5.093170329928398e-08 |
| triploid | 3x | 34958 | 8.381903171539307e-09 |
| tetraploid | 4x | 34356 | 3.7834979593753815e-10 |
| edge0 | UNCERTAIN | 10 | 1.9684875951497816e-10 |
| edge20 | UNCERTAIN | 66 | 4.954245014232583e-09 |
| empty | UNCERTAIN | 0 | NA |

The release remains a Linux x86_64 binary. These checks validate the tested cases and host, not every possible platform or biological dataset.

Reproduce using the commands in README.md, plus:

```bash
python tests/output_layout.py ./target/release/mapploid
python tests/parity.py ./target/release/mapploid --python-source /path/to/MapPloid
```
