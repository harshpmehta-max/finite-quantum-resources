# Change log

## 2.0.0 — 29 December 2026

Pre-submission and benchmark-hub release:
- Upgraded all three standalone journal manuscripts and the *Master Scientific Overview* to v2.0: promoted formal numbered Theorems and Propositions into the main text with proof-idea sketches, standardized standalone titles/headers and `Independent Researcher, Sydney, Australia` affiliation, updated AI Use Disclosures with full author-verification affirmation, resolved verbatim overlap between Paper II Appendix G and Paper III Appendix B.4, and audited/completed bibliography DOIs.
- Added target journal submission packages (`submissions/paper_1_pra/`, `submissions/paper_2_qst/`, `submissions/paper_3_cmp/`) with strict 1-page executive cover letters, suggested referee lists, and portal checklists, plus standalone v2.0 Zenodo/OSF PDFs (`submissions/zenodo_osf_v2/`).
- Packaged the deterministic verification suite and closed-form resource calculators as an installable Python package (`pyproject.toml`, `src/fqr/`, CLI `fqr`) with a 12-test `pytest` suite (`tests/`).
- Retained the Lean 4 verification package (`lean_verification/`, 43 theorems, 0 `sorry`) and all 1,162 archival source files intact.
- Upgraded root `README.md`, `CITATION.cff`, `.zenodo.json`, `PUBLICATION_STATUS.md`, `metadata/project.json`, `metadata/release_file_manifest.csv`, and GitHub Actions CI (`.github/workflows/verify.yml`).

## 1.0.0 — prepared 12 December 2026

Initial complete repository package: four research PDFs with ORCID; editable LaTeX; 55-family and 457-ID compendium; all thirteen supplied source releases and finite inputs; six selected reproduction commands; file manifests; citation and mixed-license metadata; first-time GitHub/Zenodo/arXiv instructions; and separate arXiv source packages.
