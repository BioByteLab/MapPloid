"""Exercise a staged call and restart with only its first checkpoint present."""
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

example = Path(__file__).resolve().parents[1] / "example"
binary = Path(sys.argv[1]).resolve()
env = dict(os.environ, PATH="/nonexistent", RAYON_NUM_THREADS="4")
with tempfile.TemporaryDirectory() as temp:
    root = Path(temp)
    assets = root / "assets"
    subprocess.run([binary,"prepare","--reference",example/"reference.fa","--out",assets], env=env, check=True)
    manifest = json.loads((assets / "assets.json").read_text())
    early = "details/panels/short.bed"
    contents = b"chr1\t49\t5049\n"
    (assets / early).write_bytes(contents)
    manifest["stages"].insert(0, {"name":"small", "bed":early,"bases":5000})
    manifest["sha256"][early] = hashlib.sha256(contents).hexdigest()
    (assets / "assets.json").write_text(json.dumps(manifest))
    args=[binary,"call","--assets",assets,"--bam",example/"synthetic_3x.bam","--keep-details","--out"]
    complete=root/"complete"
    subprocess.run([*args,complete],env=env,check=True)
    runs=json.loads((complete/"details/run.json").read_text())["stages"]
    assert [s["evidence"]["predicted_ploidy"] for s in runs]==["UNCERTAIN","3x"]
    restarted=root/"restarted"
    details=restarted/"details"
    details.mkdir(parents=True)
    for f in ["request.json","input.json"]:
        shutil.copy2(complete/"details"/f, details/f)
    shutil.copytree(complete/"details/stage_1",details/"stage_1")
    checkpoint=details/"stage_1/complete.json"
    stamp=checkpoint.stat().st_mtime_ns
    subprocess.run([*args,restarted],env=env,check=True)
    assert checkpoint.stat().st_mtime_ns==stamp
    assert (complete/"result.tsv").read_bytes()==(restarted/"result.tsv").read_bytes()
    resumed=json.loads((restarted/"details/run.json").read_text())["stages"]
    def compare(a,b,key):
        if isinstance(a,dict):
            assert a.keys()==b.keys(), key
            for name in a: compare(a[name],b[name],f"{key}/{name}")
        elif isinstance(a,list):
            assert len(a)==len(b), key
            for i,(x,y) in enumerate(zip(a,b)):compare(x,y,f"{key}/{i}")
        else:
            assert a==b, (key,a,b)
    compare(runs,resumed,"stages")
print("Two-stage fallback and checkpoint restart passed.")
