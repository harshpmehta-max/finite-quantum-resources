"""Run the selected finite checks in a temporary copy, retaining their outputs.

This does not run the full historical research archive or re-prove its theorems.
"""
from pathlib import Path
import argparse, hashlib, importlib.metadata, json, os, platform
import shutil, subprocess, sys, tempfile, time

ROOT = Path(__file__).resolve().parents[1]
QUICK = ['verify_396.py', 'verify_revision_examples.py', 'verify_finite_constructions.py']
FULL = QUICK + ['equatorial/closure_endpoint_check.py', 'verify_cap13.py', 'verify_m36_masks.py']

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--profile', choices=['quick', 'full'], default='quick')
    args = ap.parse_args()
    report_dir = ROOT / 'reproduction' / 'reports' / args.profile
    report_dir.mkdir(parents=True, exist_ok=True)
    versions = {'python': platform.python_version(), 'platform': platform.platform()}
    for name in ['numpy', 'sympy', 'python-flint', 'matplotlib']:
        try: versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError: versions[name] = 'not installed'
    results = []
    (ROOT / 'build').mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='finite-checks-', dir=ROOT / 'build') as temp:
        work = Path(temp) / 'verification'
        shutil.copytree(ROOT / 'verification', work, ignore=shutil.ignore_patterns('__pycache__'))
        for name in FULL if args.profile == 'full' else QUICK:
            print('Running', name, flush=True)
            start = time.monotonic()
            env = dict(os.environ)
            env.pop('PYTHONOPTIMIZE', None)  # The original finite checks use assertions.
            env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
            try:
                run = subprocess.run([sys.executable, str(work / name)], cwd=work,
                                     env=env, capture_output=True, text=True, timeout=900)
                status, code = ('passed' if run.returncode == 0 else 'failed'), run.returncode
                output = run.stdout + ('\nSTDERR:\n' + run.stderr if run.stderr else '')
            except subprocess.TimeoutExpired as exc:
                status, code, output = 'timeout', None, 'Check exceeded 900 seconds.'
            log_name = name.replace('/', '__').replace('.py', '.txt')
            (report_dir / log_name).write_text(output, encoding='utf-8')
            item = {'script': 'verification/' + name, 'status': status, 'returncode': code,
                    'seconds': round(time.monotonic() - start, 3),
                    'script_sha256': hashlib.sha256((ROOT / 'verification' / name).read_bytes()).hexdigest(),
                    'output_file': (report_dir / log_name).relative_to(ROOT).as_posix()}
            results.append(item)
            print(status.upper(), name, item['seconds'], 'seconds', flush=True)
        for name in ['five_port_results.json', 'revision_examples_results.json', 'verify_m36_masks.json']:
            if (work / name).exists():
                shutil.copyfile(work / name, report_dir / name)
    report = {'scope': 'selected finite checks only; historical archive is not automatically revalidated',
              'profile': args.profile, 'environment': versions, 'checks': results,
              'all_selected_checks_passed': all(r['status'] == 'passed' for r in results)}
    (report_dir / 'summary.json').write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('Report:', (report_dir / 'summary.json').relative_to(ROOT), flush=True)
    return 0 if report['all_selected_checks_passed'] else 1

if __name__ == '__main__':
    sys.exit(main())
