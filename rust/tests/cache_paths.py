"""Locate current external state; accept older directories for comparison tools."""
import hashlib
import os
from pathlib import Path

def directory(root, base=None, rust=True):
    root=Path(root).resolve()
    if (root/'details/run.json').is_file():
        return root/'details'
    log=root/'run.log'
    if log.is_file():
        for line in log.read_text().splitlines():
            if line.startswith('Run cache: '):
                return Path(line.removeprefix('Run cache: '))
    if base is None:
        base=Path(os.environ.get('MAPPLOID_CACHE_DIR', Path(os.environ.get('XDG_CACHE_HOME',Path.home()/'.cache'))/'mapploid'))
    info=root.stat()
    key=hashlib.sha256(f'{root}\0{info.st_dev}\0{info.st_ino}'.encode()).hexdigest()
    return Path(base)/('rust/runs' if rust else 'runs')/key
