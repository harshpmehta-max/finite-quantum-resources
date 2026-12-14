# Build and bounded verification

Run commands from this M12 directory. All manuscript/evidence paths below are relative. No paid tool, installation, optimizer, field sweep or new external research is needed.

## Manuscript build

With an existing TeX installation containing the packages listed in the source preamble:

```bash
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M12_v2_repaired.tex
cp build/M12_v2_repaired.pdf M12_v2_repaired.pdf
```

The proof-page excerpt PDFs are supplied files; the manuscript links to them and does not regenerate them. The 78 allocated result labels and all existing result numbers are retained.

The repair workspace used its already available TeX Live installation with a local format/font map prepared once for the overall repair bundle. No package was installed. To reproduce that same workspace configuration while the sibling runtime is present:

```bash
M12_TEXMF=$(cd ../../runtime/texmf && pwd)
env TEXMF="{$M12_TEXMF,/usr/share/texlive/texmf-dist,/usr/share/texmf,/etc/texmf}" latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error -outdir=build M12_v2_repaired.tex
```

The local-runtime override is specific to that workspace; a normal configured TeX installation uses the first command. `build_logs/M12_v2_repaired.log` is the final successful LaTeX log. `checks/BUILD_QA.json` records zero duplicate labels, undefined references/citations, duplicate PDF destinations and overfull boxes in the final build.

## Packaging check performed

Python 3 and the already installed NumPy suffice:

```bash
python3 evidence/check-file-bindings.py
```

The script resolves paths from its own location and prints a JSON receipt. It reads files only. It checks the original archive digest, byte equality of exposed original members, dimensions and canonical digests of the six stored rounded arrays, and bindings of the stored V14 cubic/brackets/ranges. It does not run eigensolves, residual computations, logarithmic evaluation or optimization. The actual output is retained as `checks/EVIDENCE_BINDINGS.json`.

## Existing optional fixture acceptance commands

These are the supplied bounded scripts, preserved unchanged and **not rerun for this repair**:

```bash
OPENBLAS_NUM_THREADS=1 python3 evidence/recovered/replay-six-grams.py evidence/original/Cycle_6_Spectra_and_Certificates.zip
python3 evidence/recovered/check-V14-directed.py evidence/original/Cycle_6_Spectra_and_Certificates.zip
```

The first command covers exactly six fixed Gram fixtures and uses new approximate eigensolver candidates followed by exact residual acceptance. Omitting its optional output-directory argument keeps it read-only. The second covers exactly the stored V14 symbolic fixture using standard-library rational arithmetic. Both print their output. They are documented to make the existing acceptance paths portable; the saved outputs remain the prior recovery records.

See `evidence/README.md` for the conditions and provenance. In particular, recovery-generated eigenvectors are distinct from original historical eigenvectors, witness-area upper bounds do not bound the global optimum, and V14's original historical tolerance metadata remains unavailable.
