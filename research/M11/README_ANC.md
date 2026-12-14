# Ancillary and byte-preservation manifest

## M11: `M11_v2_repaired`

The PDF, TeX, supplements, scripts and certificates are unchanged copies of finalized existing inputs. Existing filenames and relative paths are preserved. Only this packaging index, deposit sidecars, byte-binding records and checksum/checking files are new. No manuscript compilation, scientific checker, optimization, upload or network operation was performed during packaging.

## Results and reader materials

| Result | Materials | Existing reader command / status |
| --- | --- | --- |
| W26 — Saved 13-place CSV, 1,031 intervals / 1,055 eigenvalues, and inherited precision receipts | `evidence/inherited_v2/M11-W26-fresh-rational-intervals.json`; `evidence/inherited_v2/W26_ReadOnly_Replay_Receipt.json`; `evidence/inherited_v2/W26_precision_acceptance.json`; `evidence/inherited_v2/W26_spectra_certified_13_places.csv` | Source / inherited evidence; no replay here |
| W26 supplement — Existing evidence supplement; historical pass statements remain historical | `evidence/inherited_v2/W26_evidence_supplement.pdf`; `evidence/inherited_v2/W26_evidence_supplement.tex` | Source / inherited evidence; no replay here |
| W26 exact inputs — Original polynomials, primal/dual matrices and rank factors | `evidence/original_cycle6/exact_witness_spectra.json`; `evidence/original_cycle6/mub/altrank_11.json`; `evidence/original_cycle6/mub/altrank_13.json`; `evidence/original_cycle6/mub/altrank_13_cbrt.npz`; `evidence/original_cycle6/mub/altrank_13_t2.npz`; `evidence/original_cycle6/mub/altrank_13_t3.npz`; 156 further exact paths in `ANCILLARY_INDEX.json` | Source / inherited evidence; no replay here |
| W26 reader code — Existing package check and bounded original-replay wrapper; not run in this packaging pass | `evidence/check_package.py`; `evidence/inherited_v2/recover-w26-intervals.py`; `evidence/original_cycle6/exact_spectra.py`; `evidence/original_cycle6/mub/certify.py`; `evidence/original_cycle6/mub/ranked.py`; `evidence/original_cycle6/mub/search_torus.py`; 3 further exact paths in `ANCILLARY_INDEX.json` | `python3 evidence/check_package.py` (not run here) |

All existing Python/JSON/NPZ/CSV/JSONL files are enumerated with hashes in `ANCILLARY_INDEX.json`. Previous acceptance receipts retain their original scope; packaging does not convert inherited or conditional mathematics into independently verified results. Historical source-generation routines in the shared original folders are included unchanged and are not an instruction to run a new search.

## Literal manuscript file aliases

| Manuscript filename | Packaged path |
| --- | --- |
| `M11-W26-fresh-rational-intervals.json` | `evidence/inherited_v2/M11-W26-fresh-rational-intervals.json` |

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
