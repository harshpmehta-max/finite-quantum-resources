# Build

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M13_v2_repaired.tex
```

Main source and fresh PDF are in the package root. Checked with pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), latexmk 4.86. The host required local format/font-map generation from existing installed files; no installation was performed. Normal TeX Live uses the command above directly. No shell escape or network is needed.

No unresolved references/citations, duplicate labels or overfull boxes remained. The final compiler log is in `checks/latexmk.txt`. Changed table, evidence recipe and initialization proof pages were rendered and visually checked.
