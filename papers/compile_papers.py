#!/usr/bin/env python3
"""Compile the four editable LaTeX documents, with no original research files.

Requires Python 3 and a normal TeX Live/MiKTeX installation with pdflatex,
lmodern, amsmath, amssymb, mathtools, microtype, enumitem, fancyhdr,
titlesec, caption, xcolor, booktabs, graphicx and hyperref.
"""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
NAMES = ["Master_Scientific_Overview", "Paper_I_Construct",
         "Paper_II_Verify", "Paper_III_Sustain"]

for name in NAMES:
    print("Compiling", name, flush=True)
    for pass_number in range(3):
        result = subprocess.run(
            ["pdflatex", "-interaction=nonstopmode", "-halt-on-error",
             "-output-directory=..", name + ".tex"],
            cwd=ROOT / "source", text=True, stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT)
        (ROOT / (name + "_build.txt")).write_text(result.stdout)
        if result.returncode:
            print(result.stdout[-5000:])
            sys.exit(result.returncode)
    log = (ROOT / (name + ".log")).read_text(errors="replace")
    if "There were undefined references" in log or "multiply defined" in log:
        raise RuntimeError("Unresolved references in " + name)
print("All four documents compiled with resolved references.")
