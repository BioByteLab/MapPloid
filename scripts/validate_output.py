"""Generate a small synthetic 3x/empty-BAM batch to exercise the public outputs."""
from pathlib import Path
import sys
import argparse
import csv
import json
import hashlib
import pysam

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from mapploid.pipeline import PrepareConfig, prepare, run_cache
from mapploid.cli import main

def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "validation" / "demo_schema5")
    root = parser.parse_args().out.resolve()
    root.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(ROOT / "examples/quickstart"))
    from run import make_inputs
    ref, covered = make_inputs(root)
    assets = root / "assets"
    prepare(PrepareConfig(ref, assets, 50, 1))
    with pysam.AlignmentFile(str(covered), "rb") as handle:
        header = handle.header.to_dict()
    empty = root / "empty.bam"
    if not empty.exists():
        with pysam.AlignmentFile(str(empty), "wb", header=header):
            pass
        pysam.index(str(empty))
    listing = root / "bams.txt"
    if not listing.exists():
        listing.write_text("synthetic_3x.bam\nempty.bam\nmissing.bam\n")
    output = root / "batch"
    args = ["call", "--bam-list", str(listing), "--assets", str(assets), "--out", str(output)]
    assert main(args) == 1  # One intentionally missing BAM; other samples continue.
    rows = list(csv.DictReader((output / "result.tsv").open(), delimiter="\t"))
    assert [r["status"] for r in rows] == ["CALLED", "UNCERTAIN", "FAILED"], rows
    assert rows[0]["predicted_ploidy"] == "3x"
    sample = output / "samples/synthetic_3x"
    assert sorted(p.name for p in sample.iterdir()) == sorted([
        "run.log", "evidence.pdf", "evidence.png", "regions.bed", "report.html", "result.tsv", "chromosome_support.tsv"])
    assert sorted(p.name for p in output.iterdir()) == ["report.html", "result.tsv", "run.log", "samples"]
    assert not any(p.suffix in (".json", ".lock") or p.name in ("details", "figures") for p in output.rglob("*"))
    assert not list(run_cache(sample).glob("stage_*"))
    record = json.loads((run_cache(sample) / "run.json").read_text())
    assert list(record["result"]) == ["sample", "predicted_ploidy", "status", "selected_sites",
                                      "delta_bic", "analyzed_region_mb", "reason", "warnings"]
    assert record["output_schema"] == 5
    profile = record["stages"][-1]["model"]["frequency_profile"]
    assert abs(sum(profile["observed"]) - 1) < 1e-10
    assert set(profile["fitted_models"]) == {"2", "3", "4"}
    for fitted in profile["fitted_models"].values():
        assert len(fitted) == len(profile["observed"]) == len(profile["edges"]) - 1
        assert abs(sum(fitted) - 1) < 1e-10
    fields = ["sample", "predicted_ploidy", "status", "selected_sites", "delta_bic", "analyzed_region_mb"]
    assert list(rows[0]) == fields + ["result_file"]
    for row in rows:
        with (output / row["result_file"]).open() as handle:
            assert next(csv.reader(handle, delimiter="\t")) == fields
    report = (sample / "report.html").read_text()
    assert "Output schema 5" in report
    assert "Decision requirements and supporting diagnostics" in report
    assert report.count("<td>Requirement</td>") == 3
    assert report.count("<td>Diagnostic</td>") == 2
    assert "Valid replicates" not in report and "JS divergence" not in report
    assert report.count("Best fit") == 1
    assert "<h2>Observed and model-fitted distributions</h2>" not in report
    assert "<th>Result</th><th>Role</th>" in report
    assert "<th>Sample</th><th>Ploidy</th><th>Status</th>" in report
    assert "<h1>synthetic_3x</h1>" not in report
    for removed in ("Only the three decision requirements", "Frequency = minor count",
                    "The lower matrix shows", "A_AT_UPPER_BOUNDARY",
                    "Inputs and analysis settings", "Actual site filters", "Input notices"):
        assert removed not in report
    assert "Chromosome model support" not in report
    assert report.count("<svg") == 1
    model_result = record["stages"][-1]["model"]["result"]
    assert "bootstrap_valid" in model_result and "bootstrap_planned" in model_result
    assert "fit_js_divergence" not in model_result and "bootstrap_support_valid" not in model_result
    svg = report[report.index("<svg"):report.index("</svg>") + len("</svg>")]
    assert all(f"{p}x model" in svg for p in (2, 3, 4))
    assert svg.count("Best fit") == 1
    assert "Relative BIC" not in svg
    for fmt in ("pdf", "png"):
        assert (sample / f"evidence.{fmt}").is_file()
    assert not (sample / "evidence.svg").exists()
    from PIL import Image
    with Image.open(sample / "evidence.png") as image:
        assert image.format == "PNG" and image.size == (3543, 4370)
        assert abs(image.info["dpi"][0] - 600) < 1
        image.verify()
    chromosome_rows = list(csv.DictReader((sample / "chromosome_support.tsv").open(), delimiter="\t"))
    assert len(chromosome_rows) == len(record["stages"][-1]["chromosomes"])
    assert {r["chrom"] for r in chromosome_rows} == {r["chrom"] for r in record["stages"][-1]["chromosomes"]}
    from html.parser import HTMLParser
    class Links(HTMLParser):
        def handle_starttag(self, tag, attrs):
            if tag == "a":
                href = dict(attrs).get("href", "")
                if href and not href.startswith(("#", "http")):
                    assert (self.directory / href).is_file(), (self.directory, href)
    for html in output.rglob("report.html"):
        parser = Links(); parser.directory = html.parent; parser.feed(html.read_text())
    tracked = [sample / "result.tsv", sample / "report.html", run_cache(sample) / "run.json",
               sample / "evidence.pdf", sample / "evidence.png"]
    stamps = {p: (p.stat().st_mtime_ns, hashlib.sha256(p.read_bytes()).hexdigest()) for p in tracked}
    assert main(args) == 1
    assert stamps == {p: (p.stat().st_mtime_ns, hashlib.sha256(p.read_bytes()).hexdigest()) for p in tracked}
    # Missing-data reports must not contain empty charts.
    assert "<svg" not in (output / "samples/empty/report.html").read_text()
    assert "FAILED" in (output / "samples/missing/report.html").read_text()
    (root / "output_smoke.json").write_text(json.dumps({
        "passed": True, "case": "Synthetic 3x, empty BAM and intentionally missing BAM",
        "batch_report": str(output / "report.html"), "tests": [
            "3x call", "UNCERTAIN no coverage", "FAILED missing input", "batch continuation",
            "six sample columns and seven batch columns", "compact cleanup", "normalized fitting profile",
            "Three model panels exported as PDF and 600-dpi PNG; chromosome support TSV", "completed reuse without rewriting", "no empty charts"
        ]}, indent=2) + "\n")
    print("Output smoke check passed:", output / "report.html")

if __name__ == "__main__":
    run()
