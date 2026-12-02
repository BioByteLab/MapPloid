"""Execute the literal examples printed by each help page in a fresh directory."""
import csv
import json
import os
import shlex
import subprocess
import sys
import tempfile
from pathlib import Path

binary = Path(sys.argv[1]).resolve()
inputs = Path(__file__).resolve().parents[1] / "example"
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    (root / "mapploid").symlink_to(binary)
    for new, old in [("genome.fa", "reference.fa"), ("sample.bam", "synthetic_3x.bam"),
                     ("sample.bam.bai", "synthetic_3x.bam.bai")]:
        (root / new).symlink_to(inputs / old)
    (root / "exclude.bed").write_text("chr1\t0\t100\n")
    (root / "bams.txt").write_text("sample.bam\n")
    env = dict(os.environ, PATH="/nonexistent", RAYON_NUM_THREADS="4")
    for command in ([], ["prepare"], ["call"]):
        help_text = subprocess.check_output([binary, *command, "--help"], text=True, env=env)
        examples = [line.strip() for line in help_text.splitlines() if line.strip().startswith("./mapploid ")]
        assert "Examples:" in help_text and examples
        for example in examples:
            subprocess.run(shlex.split(example), cwd=root, env=env, check=True)
    for name in ("sample_result", "batch_result"):
        with (root / name / "result.tsv").open() as f:
            row = next(csv.DictReader(f, delimiter="\t"))
        assert (row["predicted_ploidy"], row["status"]) == ("3x", "CALLED")
    for assets in ("reference_assets", "filtered_assets"):
        assert json.loads((root / assets / "assets.json").read_text())["kmer_length"] == 100
    # A changed result must not be reused or overwritten on retry.
    (root / "sample_result/result.tsv").write_text("changed\n")
    retry = subprocess.run(["./mapploid", "call", "--assets", "reference_assets",
                            "--bam", "sample.bam", "--out", "sample_result"],
                           cwd=root, env=env, capture_output=True, text=True)
    assert retry.returncode and "modified output" in retry.stderr
    assert (root / "sample_result/result.tsv").read_text() == "changed\n"
print("All help examples, output checks and resume checks passed.")
