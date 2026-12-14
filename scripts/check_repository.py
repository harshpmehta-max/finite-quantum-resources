"""Check research inventory, file integrity and publication-package structure.

This validates packaging and traceability; it does not certify mathematical truth.
"""
from collections import Counter
from pathlib import Path
import csv, gzip, hashlib, json, re, sys, zipfile
from repository_files import ROOT, release_files

def csv_rows(path):
    with (ROOT / path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def checksum(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1048576), b''): h.update(chunk)
    return h.hexdigest()

def main():
    errors = []
    def require(ok, message):
        if not ok: errors.append(message)
    project = json.loads((ROOT / 'metadata/project.json').read_text())
    orcid = project['author']['orcid'].replace('-', '')
    total = 0
    for char in orcid[:-1]: total = (total + int(char)) * 2
    check = (12 - total % 11) % 11
    require(orcid[-1] == ('X' if check == 10 else str(check)), 'Invalid ORCID checksum')
    records, families = csv_rows('catalogue/results.csv'), csv_rows('catalogue/families.csv')
    require(len(records) == 457, 'Expected 457 inventory rows')
    require(len({r['entry_id'] for r in records}) == 457, 'Source IDs must be unique')
    require(len({r['unique_record_id'] for r in records}) == 456, 'Expected 456 distinct-record keys')
    require(len(families) == 55, 'Expected 55 capability families')
    record_ids = {r['entry_id'] for r in records}
    for row in records:
        require((ROOT / row['source_file']).is_file(), 'Missing source: ' + row['source_file'])
    for family in families:
        for entry in re.split(r';\s*', family['source_ids'].strip()):
            require(entry in record_ids, 'Unknown family member: ' + entry)
    manifest = csv_rows('metadata/source_file_manifest.csv')
    require(len(manifest) == 1162, 'Expected 1162 supplied-source file records')
    for row in manifest:
        path = ROOT / row['repository_path']
        require(path.is_file(), 'Missing retained source file: ' + row['repository_path'])
        if path.is_file():
            require(path.stat().st_size == int(row['repository_bytes']), 'Source size changed: ' + row['repository_path'])
            require(checksum(path) == row['repository_sha256'], 'Source hash changed: ' + row['repository_path'])
    for item in json.loads((ROOT / 'metadata/payloads.json').read_text()):
        data = gzip.decompress((ROOT / item['stored']).read_bytes())
        require(len(data) == item['bytes'] and hashlib.sha256(data).hexdigest() == item['sha256'], 'Compressed payload failed: ' + item['stored'])
    volumes = json.loads((ROOT / 'metadata/source_volumes.json').read_text())
    require(len(volumes) == 13, 'Expected 13 source volumes')
    names = ['Master_Scientific_Overview', 'Paper_I_Construct', 'Paper_II_Verify', 'Paper_III_Sustain']
    for name in names:
        pdf = ROOT / 'papers' / (name + '.pdf')
        require(pdf.is_file() and pdf.read_bytes().startswith(b'%PDF-'), 'Missing/invalid paper PDF: ' + name)
        package = ROOT / 'submissions/arxiv' / (name + '_arXiv.zip')
        require(package.is_file(), 'Missing arXiv package: ' + name)
        if package.is_file():
            with zipfile.ZipFile(package) as z:
                require(z.testzip() is None, 'Broken arXiv ZIP: ' + name)
                files = set(z.namelist())
                require({'main.tex', 'common.tex', 'release_metadata.tex'} <= files, 'Missing TeX input: ' + name)
                main = z.read('main.tex').decode()
                for image in re.findall(r'\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}', main):
                    require(image in files, 'Missing arXiv figure: ' + image)
    for name in ['compendium/index.html', 'compendium/Mathematical_Compendium.pdf', 'compendium/Complete_Source_Volumes.pdf', 'CITATION.cff', 'LICENSE', 'START_HERE.md', 'REPRODUCIBILITY.md']:
        require((ROOT / name).is_file(), 'Missing release file: ' + name)
    files = release_files()
    for f in files:
        require(f.stat().st_size < 100 * 1024 * 1024, 'File exceeds GitHub 100 MiB limit: ' + str(f.relative_to(ROOT)))
    release_manifest = ROOT / 'metadata/release_file_manifest.csv'
    if release_manifest.exists():
        for row in csv_rows('metadata/release_file_manifest.csv'):
            f = ROOT / row['path']
            require(f.is_file(), 'Missing release manifest entry: ' + row['path'])
            if f.is_file(): require(checksum(f) == row['sha256'], 'Release hash changed: ' + row['path'])
    result = {'passed': not errors, 'scope': 'package integrity and inventory consistency; not a proof audit',
              'inventory_ids': len(records), 'distinct_record_keys': len({r['unique_record_id'] for r in records}),
              'capability_families': len(families), 'source_volumes': len(volumes), 'supplied_source_files': len(manifest),
              'release_files': len(files), 'release_uncompressed_bytes': sum(f.stat().st_size for f in files),
              'largest_file_bytes': max(f.stat().st_size for f in files), 'errors': errors,
              'unassigned_identifiers': [k for k in ['github_url', 'zenodo_version_doi', 'zenodo_concept_doi'] if not project.get(k)]}
    (ROOT / 'build').mkdir(exist_ok=True)
    (ROOT / 'build/current_integrity.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    return 0 if not errors else 1

if __name__ == '__main__': sys.exit(main())
