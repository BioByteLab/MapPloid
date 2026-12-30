"""Differential tests against the local v0.10.5 CLI (requires its test environment)."""
import argparse
import csv
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path
from cache_paths import directory

import numpy as np
import pysam

SRC = Path(__file__).resolve().parents[2]
EXAMPLE = Path(__file__).resolve().parents[1] / "example"
parser = argparse.ArgumentParser()
parser.add_argument("binary", type=Path)
parser.add_argument("--work", type=Path)
parser.add_argument("--python-source", type=Path, default=SRC)
args = parser.parse_args()
binary = args.binary.resolve()
tmp = tempfile.TemporaryDirectory() if args.work is None else None
root = Path(tmp.name if tmp else args.work).resolve()
root.mkdir(parents=True, exist_ok=True)
if any(root.iterdir()):
    raise SystemExit(f"Use an empty test directory: {root}")
env = dict(os.environ, PYTHONPATH=str(args.python_source.resolve() / "src"),
           PATH=str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"],
           MPLCONFIGDIR=str(root / "mpl"), XDG_CACHE_HOME=str(root / "cache"), MAPPLOID_CACHE_DIR=str(root/"cache/mapploid"),
           OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", RAYON_NUM_THREADS="4")

def run(command, *flags, status=0):
    p = subprocess.run([*command, *map(str, flags)], env=env, capture_output=True, text=True)
    assert p.returncode == status, (p.args, p.returncode, p.stderr[-2000:])

old = [sys.executable, "-m", "mapploid"]
new = [binary]

def paired(command, key, *flags):
    directories = [root / (key + suffix) for suffix in ("-old", "-rust")]
    for impl, path in zip([old, new], directories):
        run(impl, command, *flags, "--out", path)
    return directories

def compare_call(key, bam, *filters):
    a, b = paired("call", key, "--bam", bam, "--assets", root / "python-assets",
                  "--keep-details", *filters)
    records = [json.loads((directory(p) / "run.json").read_text()) for p in (a, b)]
    s, t = (r["stages"][-1] for r in records)
    assert s["counts"]["filtering"] == t["counts"]["filtering"], (key,s["counts"]["filtering"],t["counts"]["filtering"])
    for metric in ["pileup_sites","candidate_sites","acgt_observations"]:
        assert s["counts"]["extraction"][metric] == t["counts"]["extraction"][metric], (key,metric)
    counts = [next((directory(p) / "stage_1/counts").glob("*.biallelic_sites.tsv.gz")) for p in (a, b)]
    assert gzip.decompress(counts[0].read_bytes()) == gzip.decompress(counts[1].read_bytes()), key
    for name in ("predicted_ploidy","selected_sites","uncertainty_reasons","warnings"):
        assert s["evidence"][name] == t["evidence"][name], (key,name,s["evidence"],t["evidence"])
    if s["evidence"].get("delta_bic") is not None:
        err = abs(s["evidence"]["delta_bic"] - t["evidence"]["delta_bic"])
        assert err < 0.02, (key,err)
        assert s["model"]["bootstrap_votes"] == t["model"]["bootstrap_votes"], key
    print(key, t["evidence"]["predicted_ploidy"], t["evidence"]["selected_sites"], flush=True)
    return b

def mask_cases():
    rng = random.Random(324)
    dna = lambda n: "".join(rng.choices("ACGT",k=n))
    fragment = dna(220)
    def change(s, sites):
        letters=list(s)
        for p in sites: letters[p]="ACGT"[("ACGT".index(letters[p])+1)%4]
        return "".join(letters)
    rev = fragment.translate(str.maketrans("ACGT","TGCA"))[::-1]
    seqs = [dna(450)+fragment+dna(351)+"N"+dna(420),
            dna(170)+change(fragment,[55,70])+dna(160)+"NNNN"+rev+dna(300),
            dna(400)+change(fragment,[11,55,80])+dna(310)+"R"+dna(450),"AA"]
    with_u=dna(360)
    seqs.extend([with_u,with_u.lower().replace("t","u")])
    path=root/"mask.fa"
    path.write_text("".join(f">c{i} contig\n"+"\n".join(s[j:j+67] for j in range(0,len(s),67))+"\n" for i,s in enumerate(seqs)))
    bed=root/"exclude.bed";bed.write_text("c0\t240\t263\nc2\t116\t141\n")
    for k in (15,24,51,100):
        a,b=paired("prepare",f"mask{k}","--reference",path,"--kmer",k,
                   "--exclude-bed",bed,"--min-region-length",1,"--threads",2)
        for fname in ["mappable_regions.bed","reference.fa.fai","details/panels/analysis_panel_20mb.bed"]:
            assert (a/fname).read_bytes()==(b/fname).read_bytes(),(k,fname,a,b)
    print("GenMap mask comparisons passed",flush=True)

def bam_case(name,ploidy):
    path=root/f"{name}.bam"
    rng=np.random.default_rng(9234)
    with pysam.AlignmentFile(str(EXAMPLE/"synthetic_3x.bam"),"rb") as template:
        header=template.header
    with pysam.AlignmentFile(str(path),"wb",header=header) as out:
        for tid in range(3):
            for start in range(0,12000,600):
                p=np.full(600,0.5) if ploidy==2 else rng.choice([0.25,0.5,0.75],size=600,p=[0.36,0.28,0.36])
                for i in range(40):
                    r=pysam.AlignedSegment()
                    r.query_name=f"r{tid}_{start}_{i}";r.flag=0;r.reference_id=tid;r.reference_start=start
                    r.mapping_quality=60;r.cigar=[(0,600)];r.query_sequence="".join(np.where(rng.random(600)<p,"C","A"))
                    r.query_qualities=[40]*600;out.write(r)
    pysam.index(str(path))
    return path

def edge_bam():
    path=root/"edge.bam"
    with pysam.AlignmentFile(str(EXAMPLE/"synthetic_3x.bam"),"rb") as template:
        header=template.header
    with pysam.AlignmentFile(str(path),"wb",header=header) as out:
        def add(name,seq,start,flag=0,cigar=None,mq=60,q=40,mate=-1):
            r=pysam.AlignedSegment();r.query_name=name;r.query_sequence=seq;r.flag=flag
            r.reference_id=0;r.reference_start=start;r.mapping_quality=mq;r.cigar=cigar or [(0,len(seq))]
            r.query_qualities=[q]*len(seq)
            if mate>=0:r.next_reference_id=0;r.next_reference_start=mate;r.template_length=(90 if start<mate else -90)
            out.write(r)
        for i in range(12):add(f'base{i}',('A' if i<8 else 'C')*105,60)
        for i,flag in enumerate([256,512,1024,2048,65]):add(f'excluded{i}','G'*90,62,flag)
        add('lowmap','T'*90,64,mq=19);add('lowqual','G'*90,65,q=19)
        add('deletion','C'*60,67,cigar=[(0,20),(2,3),(0,40)])
        add('skip','C'*60,68,cigar=[(0,20),(3,3),(0,40)])
        add('insert','C'*63,69,cigar=[(0,20),(1,3),(0,40)])
        add('pair','C'*60,70,99,mate=100);add('pair','A'*60,100,147,mate=70)
        add('unknown','N'*25,111)
    pysam.index(str(path))
    return path

if __name__ == "__main__":
    mask_cases()
    run(old, "prepare", "--reference", EXAMPLE/"reference.fa", "--out", root/"python-assets")
    for name,p in [("diploid",2),("tetraploid",4)]:
        out=compare_call(name,bam_case(name,p))
        assert next(csv.DictReader((out/"result.tsv").open(),delimiter="\t"))["predicted_ploidy"]==f"{p}x"
    compare_call("triploid",EXAMPLE/"synthetic_3x.bam","--export-figures")
    edge=edge_bam()
    for q in (0,20): compare_call(f"edge{q}",edge,"--min-depth",1,"--max-depth",40,"--min-baseq",q)
    empty = root / "empty.bam"
    with pysam.AlignmentFile(str(EXAMPLE/"synthetic_3x.bam"), "rb") as template:
        with pysam.AlignmentFile(str(empty), "wb", template=template):
            pass
    pysam.index(str(empty))
    compare_call("empty", empty)
