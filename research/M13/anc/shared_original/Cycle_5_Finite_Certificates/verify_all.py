"""Replay all deterministic experiments and compare the numerical checks."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ["c5_inc_checks", "c5_crosscheck", "affine_loss", "local_relaxation", "c5_loss_checks"]

def matches(actual, expected):
    if isinstance(expected, float):
        return math.isclose(actual, expected, rel_tol=1e-8, abs_tol=1e-10)
    if isinstance(expected, list):
        return isinstance(actual, list) and len(actual) == len(expected) and all(
            matches(a, b) for a, b in zip(actual, expected))
    if isinstance(expected, dict):
        return isinstance(actual, dict) and actual.keys() == expected.keys() and all(
            matches(actual[key], value) for key, value in expected.items())
    return actual == expected

for check in CHECKS:
    result = subprocess.run([sys.executable, str(ROOT / (check + ".py"))], check=True,
                            capture_output=True, text=True, cwd=ROOT,
                            env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    expected = json.loads((ROOT / (check + ".json")).read_text())
    if not matches(json.loads(result.stdout), expected):
        raise AssertionError(check + " differs from the archived result")
    print(check + " passed")
