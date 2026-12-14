"""The release file selection, shared by integrity and packaging helpers."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESTORED = 'research/M5/anc/cycle7/cycle4_base/gram.bin'

def included(path):
    rel = path.relative_to(ROOT)
    if not path.is_file() or path.is_symlink():
        return False
    if rel.parts[0] in {'.git', 'build', 'dist', '.venv', 'venv'}:
        return False
    if '__pycache__' in rel.parts or path.suffix == '.pyc':
        return False
    if path.name in {'.DS_Store', 'Thumbs.db', 'missfont.log'}:
        return False
    if path.name.startswith('source_volume_build.'):
        return False
    if rel.as_posix() == RESTORED:
        return False
    if rel.parts[0] == 'papers' and len(rel.parts) == 2:
        if path.suffix in {'.aux', '.log', '.out'} or path.name.endswith('_build.txt'):
            return False
    return True

def release_files():
    return sorted((p for p in ROOT.rglob('*') if included(p)), key=lambda p: p.relative_to(ROOT).as_posix())
