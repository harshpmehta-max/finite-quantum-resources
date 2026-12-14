"""Compile each prepared arXiv ZIP in isolation. This does not contact arXiv."""
from pathlib import Path
import concurrent.futures, json, subprocess, zipfile
ROOT = Path(__file__).resolve().parents[1]

def build(package):
    work = ROOT / 'build' / 'arxiv-checks' / package.stem
    work.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(package) as z:
        for name in z.namelist():
            target = (work / name).resolve()
            if not target.is_relative_to(work.resolve()): raise ValueError('Unsafe ZIP path')
        z.extractall(work)
    maps = ''.join('\\pdfmapfile{+' + name + '}' for name in
                   ['lm.map', 'cm.map', 'symbols.map', 'rsfs.map', 'euler.map']
                   if subprocess.run(['kpsewhich', name], capture_output=True).stdout.strip())
    output = ''
    for _ in range(3):
        run = subprocess.run(['pdflatex', '-interaction=nonstopmode', '-halt-on-error',
                              '-jobname=compiled', maps + '\\input{main.tex}'],
                             cwd=work, capture_output=True, text=True, timeout=180)
        output = run.stdout + run.stderr
        if run.returncode: break
    (work / 'build_output.txt').write_text(output, encoding='utf-8')
    result = {'package': package.relative_to(ROOT).as_posix(), 'compiled': run.returncode == 0,
              'resolved_references': 'There were undefined references' not in output and 'multiply defined' not in output,
              'scope': 'local isolated TeX build; not an arXiv processing or moderation result'}
    print(package.name, 'compiled' if result['compiled'] else 'FAILED', flush=True)
    return result

if __name__ == '__main__':
    packages = sorted((ROOT / 'submissions/arxiv').glob('*.zip'))
    if len(packages) != 4: raise RuntimeError('Expected four paper-specific ZIPs')
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(build, packages))
    (ROOT / 'reproduction/reports/arxiv_package_builds.json').write_text(json.dumps(results, indent=2) + '\n')
    if not all(r['compiled'] and r['resolved_references'] for r in results):
        raise SystemExit('Inspect the local build logs for a failed source package.')
