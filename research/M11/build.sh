#!/usr/bin/env bash
set -euo pipefail
paper_dir="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
cd "$paper_dir"
task_texmf="$paper_dir/../../runtime/texmf"
if [ -f "$task_texmf/web2c/pdflatex.fmt" ]; then
  export TEXMF="{$task_texmf,/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}"
fi
latexmk -g -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M11_v2_repaired.tex
cp build/M11_v2_repaired.pdf M11_v2_repaired.pdf
