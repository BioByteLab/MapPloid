"""Check a Rust single-sample --keep-details run against a v0.10.5 run."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
from cache_paths import directory

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("rust_result",type=Path)
parser.add_argument("python_result",type=Path)
args=parser.parse_args()

def digest(path):
    h=hashlib.sha256()
    with gzip.open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    return h.hexdigest()

roots=[args.rust_result,args.python_result]
records=[json.loads((directory(p)/"run.json").read_text()) for p in roots]
a,b=records
assert a["state"]==b["state"]=="COMPLETE"
assert len(a["stages"])==len(b["stages"])
for number,(x,y) in enumerate(zip(a["stages"],b["stages"]),1):
    counts=[next((directory(p)/f"stage_{number}/counts").glob("*.biallelic_sites.tsv.gz")) for p in roots]
    assert digest(counts[0])==digest(counts[1])
    assert x["counts"]["filtering"]==y["counts"]["filtering"]
    assert x["counts"]["thresholds"]==y["counts"]["thresholds"]
    for key in ("selected_sites","available_sites","predicted_ploidy","bootstrap_support",
                "chromosome_agreement","qc_status","uncertainty_reasons","warnings"):
        assert x["evidence"][key]==y["evidence"][key], key
    for key in ("bootstrap_votes","chromosome_votes"):
        assert x["model"][key]==y["model"][key], key
    for p in ("2","3","4"):
        assert abs(x["model"]["fits"][p]["bic"]-y["model"]["fits"][p]["bic"])<0.02
    assert abs(x["evidence"]["delta_bic"]-y["evidence"]["delta_bic"])<0.02
    print(x["evidence"]["sample"], "stage",number,"retained",x["counts"]["filtering"]["retained_sites"],
          "selected",x["evidence"]["selected_sites"],"call",x["evidence"]["predicted_ploidy"],
          "site table SHA-256",digest(counts[0]))
