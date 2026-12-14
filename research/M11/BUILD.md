# Build and read M11 v2 repaired

## Scope

This is a finite repair of `../../baseline/M11/M11_Paper_G_v2.tex`. The baseline remains unchanged. The successor source and compiled PDF are `M11_v2_repaired.tex` and `M11_v2_repaired.pdf`. The 42 allocated result labels and their theorem numbers are retained.

## Compile

Run from this directory:

```bash
bash build.sh
```

The script uses the existing `latexmk`/pdfTeX toolchain. In this bundled environment it points TeX at `../../runtime/texmf`, which contains the format and font map prepared from the already installed TeX files. It installs nothing. On a normal TeX installation without that local format directory, the script uses the installation's ordinary defaults.

The equivalent ordinary build command is:

```bash
latexmk -g -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M11_v2_repaired.tex
```

The build uses the bibliography already embedded in the source; no network or separate bibliography retrieval is required. Output and diagnostics are in `build/`. `build.sh` also copies the final PDF beside the source. The delivered final-log snapshot is `checks/M11_v2_repaired.log`.

## Checks performed for this repair

The saved successor was compiled with the existing toolchain and the final log checked for reference/citation warnings and overfull boxes. Changed pages were rendered and inspected for the explicit hypothesis, dependent statuses, hereditary constants, and W26 provenance text. Exact details and page locators are in `checks/BUILD_CHECK.json`.

The evidence package received one bounded byte-integrity and dimension smoke check:

```bash
python3 evidence/check_package.py
```

Its result is `checks/package_integrity_smoke.json`. This does not certify the mathematics, regenerate intervals, or replay the inherited certificates. The original mathematical checkers and optional relative commands are described in `evidence/README.md`.

The previous v2 evidence records and supplement are under `evidence/inherited_v2/`. Their timestamps, historical paths and statements about earlier computations are preserved as provenance, not represented as new output. The source change is fully reviewable in `SOURCE_DIFF.patch`; `CHANGES.md` records the exact repair scope and limits.
