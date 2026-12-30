"""Exercise native exports, failure/retry, external state and offline report links."""
import argparse
import csv
import fcntl
import hashlib
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import pysam
from PIL import Image
from cache_paths import directory

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('binary',type=Path)
parser.add_argument('--work',type=Path)
args=parser.parse_args()
binary=args.binary.resolve()
temp=tempfile.TemporaryDirectory() if args.work is None else None
root=Path(temp.name if temp else args.work).resolve()
root.mkdir(parents=True,exist_ok=True)
assert not any(root.iterdir()), 'Use an empty work directory'
example=Path(__file__).resolve().parents[1]/'example'
env=dict(os.environ,PATH='/nonexistent',MAPPLOID_CACHE_DIR=str(root/'cache'),RAYON_NUM_THREADS='1')
def run(*flags,expected=0,environment=None):
    p=subprocess.run([str(binary),*map(str,flags)],env=environment or env,capture_output=True,text=True)
    assert p.returncode==expected,(p.args,p.returncode,p.stderr)
    return p
for name in ('reference.fa','synthetic_3x.bam','synthetic_3x.bam.bai'):
    shutil.copyfile(example/name,root/name)
run('prepare','--reference',root/'reference.fa','--out',root/'assets')
with pysam.AlignmentFile(root/'synthetic_3x.bam','rb') as inp:
    with pysam.AlignmentFile(root/'empty.bam','wb',header=inp.header): pass
pysam.index(str(root/'empty.bam'))
(root/'bams.txt').write_text('synthetic_3x.bam\nempty.bam\nmissing.bam\n')
command=['call','--assets',root/'assets','--bam-list',root/'bams.txt','--out',root/'batch','--threads','2']
run(*command,expected=1)
output=root/'batch'
assert {p.name for p in output.iterdir()}=={'result.tsv','report.html','run.log','samples'}
with (output/'result.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
assert [r['status'] for r in rows]==['CALLED','UNCERTAIN','FAILED']
assert rows[0]['predicted_ploidy']=='3x'
sample=output/'samples/synthetic_3x'
expected={'result.tsv','report.html','run.log','regions.bed','chromosome_support.tsv','evidence.pdf','evidence.png'}
assert {p.name for p in sample.iterdir()}==expected
assert not list(directory(sample).glob('stage_*'))
assert not any(p.suffix in ('.json','.lock') or p.name in ('details','figures') for p in output.rglob('*'))
with Image.open(sample/'evidence.png') as im:
    assert im.size==(3543,4370) and im.mode=='RGB'
    assert abs(im.info['dpi'][0]-600)<1
    im.verify()
record=json.loads((directory(sample)/'run.json').read_text())
assert record['output_schema']==5
with (sample/'chromosome_support.tsv').open() as f:
    table=csv.DictReader(f,delimiter='\t')
    assert table.fieldnames==['sample','chrom','sites','best_model','best_hypothesis','delta_bic','bic_2x','bic_3x','bic_4x','status']
    chromosomes=list(table)
original={r['chrom']:r for r in record['stages'][-1]['model']['chromosomes']}
assert len(chromosomes)==len(original)
for r in chromosomes:
    old=original[r['chrom']]
    assert int(r['sites'])==old['sites'] and r['status']==old['status']
    for field in ('delta_bic','bic_2x','bic_3x','bic_4x'):
        assert (r[field]=='NA' if old[field] is None else float(r[field])==old[field])
report=(sample/'report.html').read_text()
assert report.count('<svg')==1 and report.count('Best fit')==1
assert all(f'{p}x model' in report for p in (2,3,4))
assert 'Chromosome model support' not in report and 'details/run.json' not in report
assert 'data:font/ttf;base64,' in report
for name in ('empty','missing'):
    p=output/'samples'/name
    assert len((p/'chromosome_support.tsv').read_text().splitlines())==1
    assert not list(p.glob('evidence.*'))
    assert '<svg' not in (p/'report.html').read_text()
class Links(HTMLParser):
    def handle_starttag(self,tag,attrs):
        href=dict(attrs).get('href')
        if tag=='a' and href and not href.startswith(('http','#')):
            assert (self.root/href).is_file(),(self.root,href)
for html in output.rglob('report.html'):
    links=Links();links.root=html.parent;links.feed(html.read_text())
def stamps():
    return {p.name:(p.stat().st_mtime_ns,hashlib.sha256(p.read_bytes()).hexdigest()) for p in sample.iterdir()}
saved=stamps()
for suffix in ('.bam','.bam.bai'):shutil.copyfile(root/('synthetic_3x'+suffix),root/('missing'+suffix))
run(*command)
assert saved==stamps()
single=['call','--assets',root/'assets','--bam',root/'synthetic_3x.bam','--out',sample]
run(*single,'--export-figures')
assert saved==stamps()
# Tamper protection applies to the new TSV and to internal diagnostic records.
for path in (sample/'chromosome_support.tsv',directory(sample)/'run.json'):
    data=path.read_bytes();path.write_bytes(data+b'\n')
    p=run(*single,expected=1);assert 'modified output' in p.stderr
    assert path.read_bytes()==data+b'\n'
    path.write_bytes(data)
p=run(*single,expected=1,environment={**env,'MAPPLOID_CACHE_DIR':str(root/'other-cache')})
assert 'no matching run cache' in p.stderr
lock=root/'cache/locks'/(hashlib.sha256(str(sample.resolve()).encode()).hexdigest()+'.lock')
with lock.open('a') as handle:
    fcntl.flock(handle,fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert 'another process' in run(*single,expected=1).stderr
run(*single)
# Font embedding and Unicode text survive actual PDF parsing when Poppler is available.
if shutil.which('pdffonts'):
    fonts=subprocess.check_output(['pdffonts',sample/'evidence.pdf'],text=True)
    assert fonts.count('CID TrueType')==2 and fonts.count('yes')>=4,fonts
if shutil.which('pdftotext'):
    text=subprocess.check_output(['pdftotext',sample/'evidence.pdf','-'],text=True)
    assert 'ΔBIC' in text and all(f'{p}x model' in text for p in (2,3,4))
(root/'validation.json').write_text(json.dumps({'passed':True,'output_schema':5,'checks':['seven sample files','automatic 600 dpi PNG','embedded TrueType PDF','chromosome TSV value parity','empty and missing BAM','offline HTML links','batch retry','verified reuse','tamper rejection','missing-cache refusal','exclusive lock','no external executables']},indent=2)+'\n')
print('Native output validation passed:',sample)
