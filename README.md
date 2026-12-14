# Finite Quantum Resources

## Construction, verification and sustained processing

**Harsh Paresh Mehta** · [ORCID 0009-0002-6027-9982](https://orcid.org/0009-0002-6027-9982)

Finite auxiliary resources belong in the description of a quantum operation. Their size, initial state, allowed interactions, return obligations and energy constraints determine which constructions are possible and which observations establish them.

This repository connects explicit finite designs, resource-verification tests and repeated-use laws. It contains four readable research documents, a mathematical compendium, the thirteen supplied source volumes, and code/data for checking selected constructions. It preserves the wider programme's assumptions and unresolved branches alongside its established source statements.

## Read the papers

| Document | Scientific question | PDF |
| --- | --- | --- |
| Master Scientific Overview | What do finite-resource laws enable, and who can use them? | [Read](papers/Master_Scientific_Overview.pdf) |
| Construct | How does the required task change the source cost and available construction? | [Read](papers/Paper_I_Construct.pdf) |
| Verify | What can measurements establish about a specified implementation class? | [Read](papers/Paper_II_Verify.pdf) |
| Sustain | What does repeated operation require under memory, access, return and thermal constraints? | [Read](papers/Paper_III_Sustain.pdf) |

The three research papers include their mathematical appendices. The overview is the entry point to the programme; it is not an additional claim of novelty for every result it discusses.

## Explore the full mathematics

- [Mathematical Compendium](compendium/Mathematical_Compendium.pdf): registered statements, assumptions, qualifications and the complete result index.
- [Complete Supporting Source Volumes](compendium/Complete_Source_Volumes.pdf): thirteen typeset main volumes with bookmarks.
- [Searchable compendium](compendium/index.html): download and open locally for offline search.
- [Source mathematics and native inputs](research/README.md): editable proofs, supporting documents, scripts, certificates and finite data.
- [Complete registers](catalogue/README.md): 457 source IDs, 456 distinct records and 55 capability families.

The complete archive and the concise journal papers have different reading purposes. A source volume's inclusion preserves its mathematical content and historical scope; it does not certify previously incomplete proofs or missing certificate inputs.

## Reproduce selected calculations

Python 3.12 is the checked environment. In a fresh virtual environment:

```bash
python -m pip install -r requirements.txt
python scripts/check_repository.py
python scripts/run_checks.py --profile quick
```

The full selected suite adds the rigorous equatorial certificate, exact cap-thirteen calculation and structural Weyl-mask checks:

```bash
python scripts/run_checks.py --profile full
```

See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for the distinction between exact rational arithmetic, interval certificates, floating-point fixtures and historical scripts. A successful suite is evidence for the listed finite inputs; it does not prove the entire research programme.

## Build and edit

```bash
python papers/compile_papers.py
python scripts/prepare_arxiv.py
```

A standard TeX Live or MiKTeX installation is needed for the first command. Each arXiv ZIP contains one complete document, its local definitions and required figures. No original workspace is required.

To rebuild the compendium, install `requirements-docs.txt` and run `python scripts/build_compendium.py`. The original main volumes can be typeset with `python scripts/rebuild_source_volumes.py`; this is not a fresh mathematical verification. The native 53 MB Gram input is stored losslessly compressed and restored by `python scripts/restore_payloads.py`.

## Cite and reuse

Use the relevant research paper for a scientific claim and the exact package version for reused code or data. [CITATION.cff](CITATION.cff) supplies machine-readable author and version metadata. [PUBLICATION_STATUS.md](PUBLICATION_STATUS.md) records actual identifiers; unassigned DOI or arXiv fields are not invented.

Original code is **MIT** licensed. Original papers, documentation and data are **CC BY 4.0**. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

## Publication and corrections

[START_HERE.md](START_HERE.md) gives the first-time GitHub steps and the order of Zenodo, arXiv and journal submission. [CONTRIBUTING.md](CONTRIBUTING.md) explains how to report a mathematical or computational issue. [docs/Research_Assistance.md](docs/Research_Assistance.md) records substantive AI assistance without inventing a human verification history.

Prepared repository version: **1.0.0**. The accompanying research drafts are version **1.2**. Preparation does not imply journal acceptance, public DOI assignment or experimental hardware validation.
