"""Create a deterministic, checksum-indexed research archive; never publish it."""
from pathlib import Path
import csv, hashlib, json, subprocess, sys, zipfile
from repository_files import ROOT, release_files

project = json.loads((ROOT / 'metadata/project.json').read_text())
manifest = ROOT / 'metadata/release_file_manifest.csv'
# This manifest cannot hash itself. Its own bytes are protected by the ZIP digest.
with manifest.open('w', encoding='utf-8', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['path', 'bytes', 'sha256']); w.writeheader()
    for path in release_files():
        if path == manifest: continue
        w.writerow({'path': path.relative_to(ROOT).as_posix(), 'bytes': path.stat().st_size,
                    'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
subprocess.run([sys.executable, str(ROOT / 'scripts/check_repository.py')], check=True)
out = ROOT / 'dist'; out.mkdir(exist_ok=True)
target = out / ('finite-quantum-resources-v' + project['version'] + '.zip')
with zipfile.ZipFile(target, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
    for path in release_files():
        name = 'finite-quantum-resources/' + path.relative_to(ROOT).as_posix()
        info = zipfile.ZipInfo(name, date_time=(2026, 12, 12, 0, 0, 0))
        info.compress_type = zipfile.ZIP_DEFLATED
        info.external_attr = 0o100644 << 16
        z.writestr(info, path.read_bytes())
digest = hashlib.sha256(target.read_bytes()).hexdigest()
target.with_suffix('.zip.sha256').write_text(digest + '  ' + target.name + '\n')
print('Archive:', target, '\nSHA-256:', digest)
