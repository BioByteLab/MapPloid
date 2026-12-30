"""Build the Linux x86_64 release archive. Run from the MapPloid workspace."""
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path

project = Path(__file__).resolve().parents[1]
target = "x86_64-unknown-linux-gnu"
env = dict(os.environ, CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUSTFLAGS="-C target-feature=+crt-static")
subprocess.run(["cargo","build","--locked","--release","--target",target],cwd=project,env=env,check=True)
metadata = json.loads(subprocess.check_output(["cargo","metadata","--locked","--format-version","1","--filter-platform",target],cwd=project,env=env))
version = next(x["version"] for x in metadata["packages"] if x["name"]=="mapploid")
name = f"mapploid-{version}-output5-linux-x86_64"
out = project / "dist"
out.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir=out) as temp:
    root=Path(temp)/name
    root.mkdir()
    binary=root/"mapploid"
    shutil.copy2(Path(metadata["target_directory"])/target/"release/mapploid",binary)
    subprocess.run(["strip",str(binary)],check=True)
    deps=subprocess.check_output(["readelf","-d",binary],text=True)
    assert "(NEEDED)" not in deps, "release binary has shared library dependencies"
    for f in ("README.md","README.zh-CN.md","LICENSE"):
        shutil.copy2(project/f,root/f)
    example=root/"example"
    example.mkdir()
    data=project/"example"
    for f in ("reference.fa","synthetic_3x.bam","synthetic_3x.bam.bai"):
        shutil.copy2(data/f,example/f)
    (example/"bams.txt").write_text("synthetic_3x.bam\n")
    notices=root/"licenses"
    notices.mkdir()
    shutil.copyfile(project/"assets/fonts/LICENSE.txt",notices/"LiberationSans-LICENSE.txt")
    credits=[]
    for pkg in metadata["packages"]:
        credits.append(f"{pkg['name']} {pkg['version']}   {pkg['license'] or ''}")
        src=Path(pkg["manifest_path"]).parent
        for f in src.iterdir():
            if f.is_file() and f.name.upper().startswith(("LICENSE","COPYING","UNLICENSE","NOTICE")):
                shutil.copyfile(f,notices/f"{pkg['name']}-{f.name}")
    with tarfile.open(project/"vendor/hts-sys/htslib-1.24.tar.bz2") as archive:
        for f in ("htslib-1.24/LICENSE","htslib-1.24/htscodecs/LICENSE.md"):
            (notices/f.replace("/","-")).write_bytes(archive.extractfile(f).read())
    for lib in ("libc6","libgcc-s1","zlib1g"):
        f=Path("/usr/share/doc")/lib/"copyright"
        if f.exists(): shutil.copyfile(f,notices/f"{lib}-copyright")
    (notices/"dependencies.txt").write_text("\n".join(sorted(credits))+"\n")
    archive=out/(name+".tar.gz")
    tmp_archive=Path(temp)/archive.name
    with tarfile.open(tmp_archive,"w:gz",compresslevel=9) as bundle:
        bundle.add(root,arcname=name)
    tmp_archive.replace(archive)
digest=hashlib.sha256(archive.read_bytes()).hexdigest()
archive.with_name(archive.name+".sha256").write_text(f"{digest}  {archive.name}\n")
print(archive)
