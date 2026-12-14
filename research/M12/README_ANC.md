# Ancillary and byte-preservation manifest

## M12: `M12_v2_repaired`

The PDF, TeX, supplements, scripts and certificates are unchanged copies of finalized existing inputs. Existing filenames and relative paths are preserved. Only this packaging index, deposit sidecars, byte-binding records and checksum/checking files are new. No manuscript compilation, scientific checker, optimization, upload or network operation was performed during packaging.

## Results and reader materials

| Result | Materials | Existing reader command / status |
| --- | --- | --- |
| R06 / Proposition 6.4 — Original finite rectangular inputs, certificates and reader checker; historical generation code retained unchanged | `anc/rectangular_purity_experiments/README.md`; `anc/rectangular_purity_experiments/certificates.json`; `anc/rectangular_purity_experiments/certify.py`; `anc/rectangular_purity_experiments/even_cap.py`; `anc/rectangular_purity_experiments/even_cap_results.json`; `anc/rectangular_purity_experiments/finite.py`; 43 further exact paths in `ANCILLARY_INDEX.json` | `python3 -I -B anc/rectangular_purity_experiments/verify.py` (not run here) |
| V05–V07 — Six raw Gram witnesses, original certificates/spectra and existing rounded arrays | `evidence/original/rectangular/cert_3_211.json`; `evidence/original/rectangular/cert_3_809.json`; `evidence/original/rectangular/cert_4_211.json`; `evidence/original/rectangular/cert_4_809.json`; `evidence/original/rectangular/cert_5_211.json`; `evidence/original/rectangular/cert_5_809.json`; 22 further exact paths in `ANCILLARY_INDEX.json` | `OPENBLAS_NUM_THREADS=1 python3 evidence/recovered/replay-six-grams.py evidence/original/Cycle_6_Spectra_and_Certificates.zip` (not run here) |
| V14 — Original cubic inputs and existing directed logarithm enclosure package | `evidence/original/prime_and_moments.json`; `evidence/original/prime_and_moments.py`; `evidence/recovered/M12-V14-directed-enclosures.json`; `evidence/recovered/V14_prior_original_symbolic_acceptance.json`; `evidence/recovered/check-V14-directed.py` | Source / inherited evidence; no replay here |
| Imported M1 / M10 inputs — Existing exact source-page proof excerpts | `supporting_proofs/M10_required_primary_proofs.pdf`; `supporting_proofs/M1_required_proofs.pdf`; `supporting_proofs/README.md`; `supporting_proofs/SOURCE_PAGE_MAP.json` | Source / inherited evidence; no replay here |
| RecoveryChecks source catalogue — Unchanged historical source catalogue; not a new mathematical certificate | `anc/source_context/SOURCE_INDEX.json` | Source / inherited evidence; no replay here |
| R14–R16, R18–R19, Q-series supporting finite evidence — Existing shared original Cycle 3, Quartic/Loss and Cycle 5 assets; generation/search routines are not run | `anc/shared_original/Cycle_5_Finite_Certificates/README.md`; `anc/shared_original/Cycle_5_Finite_Certificates/affine_loss.json`; `anc/shared_original/Cycle_5_Finite_Certificates/affine_loss.py`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_crosscheck.json`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_crosscheck.py`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_inc_checks.json`; 43 further exact paths in `ANCILLARY_INDEX.json` | Source / inherited evidence; no replay here |

All existing Python/JSON/NPZ/CSV/JSONL files are enumerated with hashes in `ANCILLARY_INDEX.json`. Previous acceptance receipts retain their original scope; packaging does not convert inherited or conditional mathematics into independently verified results. Historical source-generation routines in the shared original folders are included unchanged and are not an instruction to run a new search.

## Literal manuscript file aliases

| Manuscript filename | Packaged path |
| --- | --- |
| `M12-V14-directed-enclosures.json` | `evidence/recovered/M12-V14-directed-enclosures.json` |
| `SOURCE_INDEX.json` | `anc/source_context/SOURCE_INDEX.json` |
| `certificates.json` | `anc/rectangular_purity_experiments/certificates.json` |
| `check-V14-directed.py` | `evidence/recovered/check-V14-directed.py` |
| `evidence/FILE_MANIFEST.json` | `evidence/FILE_MANIFEST.json` |
| `evidence/original/prime_and_moments.json` | `evidence/original/prime_and_moments.json` |
| `evidence/recovered/M12-V14-directed-enclosures.json` | `evidence/recovered/M12-V14-directed-enclosures.json` |
| `evidence/recovered/V14_prior_original_symbolic_acceptance.json` | `evidence/recovered/V14_prior_original_symbolic_acceptance.json` |
| `evidence/recovered/check-V14-directed.py` | `evidence/recovered/check-V14-directed.py` |
| `prime_and_moments.json` | `evidence/original/prime_and_moments.json` |
| `replay-six-grams.py` | `evidence/recovered/replay-six-grams.py` |
| `supporting_proofs/SOURCE_PAGE_MAP.json` | `supporting_proofs/SOURCE_PAGE_MAP.json` |

## Integrity check only

```sh
python3 -I -B verify_bundle.py
sha256sum -c SHA256SUMS.txt
```

`SHA256SUMS.txt` covers every other file in this folder. A checksum manifest cannot hash itself without a circular definition; the thread-level master manifest hashes this manifest and the complete ZIP. `INPUT_BINDINGS.json` binds all copied inputs to their original bytes and filenames. The older `MANIFEST_SHA256.json` remains unchanged and covers its original finalized subset.

## Deposit sidecars

`zenodo_metadata.json` and `hal_metadata.json` contain the exact title/creator, the verbatim TeX abstract, user-specified publication month `2026-12`, preprint resource type, suggested subject keywords, and twelve companion DOI placeholders. No licence was selected in the finalized sources, so the licence is explicitly unset. Companion DOIs are null placeholders, never fabricated identifiers. These two unresolved inputs and repository-specific validation must be completed by the author before a deposit; no upload-ready rights declaration or platform acceptance is claimed.

## Scope

This is a local, zero-edit release assembly, not a new mathematical review, certificate replay, submission clearance, or publication. The original integration records and prior source statuses remain intact.
