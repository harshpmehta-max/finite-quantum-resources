"""Recreate every deterministic certificate and independently check the q=4 cover."""
from pathlib import Path
import json
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CASES = {
    "additive_groups": "json",
    "quartic_moments": "json",
    "product_signs": "json",
    "singleton_fibres": "json",
    "fibre_split": "txt",
    "clone_and_forest": "txt",
}

def field_product(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return result

def verify_cover():
    certificate = json.loads((ROOT / "line_cover_logs" / "q4c1.json").read_text())
    lines = certificate["sol"]
    counts = [0] * 64
    direction_counts = [0] * 4
    for line in lines:
        x, index = divmod(line, 16)
        b, t = divmod(index, 4)
        x2 = field_product(x, x)
        x3 = field_product(x, x2)
        x4 = field_product(x2, x2)
        direction_counts[x] += 1
        for u in range(4):
            v = b ^ field_product(u, x ^ x4)
            w = t ^ field_product(u, x3)
            counts[16*u + 4*v + w] += 1
    if counts != [1] * 64 or direction_counts != [4] * 4:
        raise ValueError("The saved Fourier line cover fails exact incidence verification.")

def main():
    for name, suffix in CASES.items():
        script = ROOT / (name + ".py")
        expected = (ROOT / (name + "_results." + suffix)).read_bytes()
        result = subprocess.run([sys.executable, str(script)], cwd=ROOT, capture_output=True, check=True)
        if result.stdout != expected:
            raise ValueError("Output differs from the saved certificate for " + name)
        print("Verified", name)
    verify_cover()
    print("Verified the balanced Fourier line cover over GF(4).")

if __name__ == "__main__":
    main()
