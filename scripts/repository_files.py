"""The release file selection, shared by integrity and packaging helpers."""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESTORED = 'research/M5/anc/cycle7/cycle4_base/gram.bin'
EXCLUDED_DIRS = {'.git', 'build', 'dist', '.venv', 'venv', '.pytest_cache', '.lake', '__pycache__'}
LATEX_AUX_SUFFIXES = {'.aux', '.log', '.out', '.fls', '.fdb_latexmk', '.synctex.gz'}


def included(path):
    rel = path.relative_to(ROOT)
    if not path.is_file() or path.is_symlink():
        return False
    if any(part in EXCLUDED_DIRS or part.endswith('.egg-info') for part in rel.parts):
        return False
    if path.suffix == '.pyc':
        return False
    if path.name in {'.DS_Store', 'Thumbs.db', 'missfont.log'}:
        return False
    if path.name.startswith('source_volume_build.'):
        return False
    if rel.as_posix() == RESTORED:
        return False
    if rel.as_posix().startswith('reproduction/reports/quick/'):
        return False
    if rel.parts[0] in {'papers', 'submissions'} and (
        path.suffix in LATEX_AUX_SUFFIXES or path.name.endswith('_build.txt')
    ):
        return False
    return True


def release_files():
    out = []
    for dirpath, dirnames, filenames in os.walk(ROOT):
        dirnames[:] = [
            d for d in dirnames
            if d not in EXCLUDED_DIRS and not d.endswith('.egg-info')
        ]
        base = Path(dirpath)
        for name in filenames:
            p = base / name
            if included(p):
                out.append(p)
    return sorted(out, key=lambda p: p.relative_to(ROOT).as_posix())
