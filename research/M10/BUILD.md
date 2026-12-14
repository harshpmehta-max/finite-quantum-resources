# Build

Main source: `M10_v2_repaired.tex`. The corresponding fresh PDF is included.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M10_v2_repaired.tex
```

Checked with pdfTeX 1.40.26 (TeX Live 2025/dev/Debian), latexmk 4.86. This container needed a local format/font-map regenerated solely from already installed TeX files; no installation or source change was needed. A normal complete TeX Live setup uses the command above directly.

The final build resolved references and citations with no duplicate labels or overfull boxes; inherited underfull bibliography/paragraph warnings remain. `checks/latexmk.txt` records the successful build. PDF pagination can differ from historical builds. The source does not rely on an optimizer, shell escape or a network during compilation.
