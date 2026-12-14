# M12 v2 repaired

The successor manuscript is `M12_v2_repaired.tex` and its compiled `M12_v2_repaired.pdf` (76 pages). It starts from the saved `M12_Paper_H_v2.tex`. This is the finite owner-requested repair, not a fresh independent review or a publication-readiness determination.

The mathematical correction is confined to the characteristic-two hypothesis on the `nu=2` Fourier floor-attainment clause of Proposition 17.2 / R19. Its counting identity and the `nu>=3` bound are unchanged. Theorem 9.1 / R20 and its proof are byte-for-byte unchanged; their comparison is less than two bits of **additional** entropy.

## Contents

- `CHANGES.md`: exact scope, source labels, result numbers, retained limitations and verification record.
- `SOURCE_DIFF.patch`: unified difference against the actual saved-v2 TeX source.
- `BUILD.md`: relative build and read-only evidence commands.
- `supporting_proofs/`: actual M1 and M10 primary-source proof-page excerpts, source hashes and precise page map. These support imports without reproducing whole companion manuscripts.
- `evidence/original/`: the authenticated Cycle 6 archive and six exposed raw integer Gram payloads, original spectra/certificates and original V14 cubic data.
- `evidence/recovered/`: the six pre-existing recovery-generated rounded eigenvector arrays, prior replay output, V14 symbolic acceptance, directed-log checker and the saved two area ranges.
- `evidence/README.md`: array conventions, provenance and the existing bounded acceptance paths.
- `checks/EVIDENCE_BINDINGS.json`: the file/digest/shape binding check performed for this repair; no fixture computation was rerun.
- `checks/BUILD_QA.json` and `build_logs/`: final compilation, label/reference checks and changed-page inspection record.

The PDF's Appendix C links to the supporting proof files and gives their page map. Preserve the directory structure when distributing the manuscript so those relative links and all evidence commands remain usable.
