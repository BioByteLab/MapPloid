"""Execute the literal examples printed by each help page in a fresh directory."""
import csv
import json
import os
import shutil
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
        shutil.copyfile(inputs / old, root / new)
    (root / "exclude.bed").write_text("chr1\t0\t100\n")
    (root / "bams.txt").write_text("sample.bam\n")
    env = dict(os.environ, PATH="/nonexistent", RAYON_NUM_THREADS="4", MAPPLOID_CACHE_DIR=str(root/"cache"))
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
    expected={"run.log","report.html","result.tsv","regions.bed","chromosome_support.tsv","evidence.pdf","evidence.png"}
    assert {p.name for p in (root/"sample_result").iterdir()} == expected
    assert {p.name for p in (root/"batch_result").iterdir()} == {"result.tsv","report.html","run.log","samples"}
    for assets in ("reference_assets", "filtered_assets"):
        assert json.loads((root / assets / "assets.json").read_text())["kmer_length"] == 100
    # Different BAMs can finish out of order. Summaries retain the input order
    # and successful samples can be reused with a different CPU budget.
    for suffix in (".bam", ".bam.bai"):
        os.link(root / ("sample" + suffix), root / ("second" + suffix))
    (root / "two.txt").write_text("second.bam\nmissing.bam\nsample.bam\n")
    args = [binary, "call", "--assets", "reference_assets", "--bam-list", "two.txt", "--out", "parallel"]
    assert subprocess.run([*args, "-t", "2"], cwd=root, env=env).returncode
    summary = root / "parallel/result.tsv"
    with summary.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(r["sample"], r["status"]) for r in rows] == [
        ("second", "CALLED"), ("missing", "FAILED"), ("sample", "CALLED")]
    with (root / "sample_result/result.tsv").open() as handle:
        serial = next(csv.DictReader(handle, delimiter="\t"))
    assert abs(float(serial["delta_bic"]) - float(rows[2]["delta_bic"])) < 1e-6
    result = root / "parallel/samples/sample/result.tsv"
    stamp = result.stat().st_mtime_ns
    for suffix in (".bam", ".bam.bai"):
        os.link(root / ("sample" + suffix), root / ("missing" + suffix))
    subprocess.run([*args, "--threads", "1"], cwd=root, env=env, check=True)
    assert result.stat().st_mtime_ns == stamp
    # A changed result must not be reused or overwritten on retry.
    (root / "sample_result/result.tsv").write_text("changed\n")
    retry = subprocess.run(["./mapploid", "call", "--assets", "reference_assets",
                            "--bam", "sample.bam", "--out", "sample_result"],
                           cwd=root, env=env, capture_output=True, text=True)
    assert retry.returncode and "modified output" in retry.stderr
    assert (root / "sample_result/result.tsv").read_text() == "changed\n"
print("All help examples, output checks and resume checks passed.")
