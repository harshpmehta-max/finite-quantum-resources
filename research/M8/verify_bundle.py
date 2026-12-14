#!/usr/bin/env python3
"""Verify packaged bytes and declared file bindings only; runs no research code."""
from pathlib import Path
import hashlib, json, re, sys
root=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576), b''): h.update(b)
    return h.hexdigest()
records={}
for line in (root/'SHA256SUMS.txt').read_text().splitlines():
    assert re.fullmatch(r'[0-9a-f]{64}  .+',line),line
    h,rel=line.split('  ',1)
    p=root/rel
    assert not Path(rel).is_absolute() and '..' not in Path(rel).parts
    assert rel not in records and p.is_file()
    assert sha(p)==h,rel
    records[rel]=h
actual={p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file() and p!=root/'SHA256SUMS.txt'}
assert actual==set(records),(actual-set(records),set(records)-actual)
bindings=json.loads((root/'INPUT_BINDINGS.json').read_text())['files']
for row in bindings:
    p=root/row['path']
    assert p.name==row['canonical_filename']
    assert p.stat().st_size==row['size_bytes'] and sha(p)==row['sha256'],row['path']
idx=json.loads((root/'ANCILLARY_INDEX.json').read_text())
for row in idx['all_existing_python_and_certificate_files']:
    p=root/row['path']
    assert p.is_file() and p.stat().st_size>0,row['path']
for row in idx['literal_manuscript_script_json_references']:
    assert row['resolved_paths'],row['literal']
    for rel in row['resolved_paths']:
        assert (root/rel).is_file() and (root/rel).stat().st_size>0,rel
meta=json.loads((root/'zenodo_metadata.json').read_text())
tex=(root/meta['source_binding']['tex_filename']).read_bytes()
b=meta['source_binding']['abstract_byte_start']; e=meta['source_binding']['abstract_byte_end']
assert tex[b:e]==meta['abstract'].encode('utf-8')
assert sha(root/meta['source_binding']['tex_filename'])==meta['source_binding']['tex_sha256']
assert len(meta['related_works'])==12
print(json.dumps({'status':'PASS','scope':'byte identity, manifest coverage, declared evidence presence and exact abstract only; no mathematical replay or compilation','manifest_files':len(records),'preserved_existing_files':len(bindings),'preserved_pdf_tex':sum(Path(x['path']).suffix.lower() in ('.pdf','.tex') for x in bindings),'existing_python_certificate_files':len(idx['all_existing_python_and_certificate_files']),'literal_manuscript_script_json_references':len(idx['literal_manuscript_script_json_references'])},indent=2))
