"""Replay exact finite checks and require agreement with the archived records."""
import json
from pathlib import Path
import subprocess
import sys

CHECKS = ('quartic_cones', 'direct_quartic', 'quartic_fourier_rank', 'random_supports',
          'projective_loss', 'singer_modes')

def main():
    root = Path(__file__).resolve().parent
    for check in CHECKS:
        run = subprocess.run([sys.executable, str(root / (check + '.py'))],
                             cwd=root, check=True, capture_output=True)
        expected = json.loads((root / (check + '.json')).read_bytes())
        if json.loads(run.stdout) != expected:
            raise ValueError('Replayed results differ for ' + check)
        print('Verified',check)

if __name__ == '__main__':
    main()
