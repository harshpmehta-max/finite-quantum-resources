# Building M8_v2_repaired

The source is standalone: it has an inline bibliography and no external TeX inputs or image dependencies. A normal TeX Live installation with pdfLaTeX, latexmk, Latin Modern, AMS, geometry, mathtools, booktabs, longtable, array, microtype, enumitem, hyperref, and bookmark can compile it.

From this directory:

    latexmk -g -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M8_v2_repaired.tex

Copy the resulting build/M8_v2_repaired.pdf to M8_v2_repaired.pdf if the deliverable should remain alongside the source.

## Build used for this repair

The available engine was pdfTeX 3.141592653-2.6-1.40.26 (TeX Live 2025/dev/Debian), with latexmk 4.86. The workspace's installed TeX files needed a local format and font map; the parent task prepared those from existing files. No package was installed.

The actual environment prefix was:

    env TEXMF='{/workspace/scratch/0e2e41e3cd8b/thread3_v2_repairs_20261212/runtime/texmf,/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}'

The prefix was applied to the latexmk command above. A normally configured TeX installation does not need that workspace-specific override.

The final PDF has 88 pages. Its last-pass log is supplied as build_logs/M8_v2_repaired.log. Reference/citation and unchanged-scope checks are recorded in checks/LIMITED_QA.json; the bounded visual check is described in CHANGES.md.

## Source difference

SOURCE_DIFF.patch compares the actual saved M8_Paper_E1_v2.tex against this complete successor. To reproduce the successor from a separate copy of that baseline:

    patch -o M8_v2_repaired.tex M8_Paper_E1_v2.tex < SOURCE_DIFF.patch

The complete successor source can instead be built directly. The evidence PDFs are selected primary-source pages for the repaired dependencies; they are not compile inputs.
