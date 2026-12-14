# Ancillary and byte-preservation manifest

## M13: `M13_v2_repaired`

The PDF, TeX, supplements, scripts and certificates are unchanged copies of finalized existing inputs. Existing filenames and relative paths are preserved. Only this packaging index, deposit sidecars, byte-binding records and checksum/checking files are new. No manuscript compilation, scientific checker, optimization, upload or network operation was performed during packaging.

## Results and reader materials

| Result | Materials | Existing reader command / status |
| --- | --- | --- |
| L18 / Proposition 7.4 — Six original affine frequency sets and inherited 1,086-line acceptance | `anc/l18/L18_original_affine_loss.json`; `anc/l18/L18_prior_original_frequency_acceptance.json`; `anc/l18/README.md`; `anc/l18/verify_l18.py`; `checks/l18_acceptance.json` | `python3 -I -B anc/l18/verify_l18.py --check-expected` (not run here) |
| S22 / Theorem 10.2 — Existing M1 entropy proof excerpt and page/hash provenance | `anc/dependencies/M1_Theorem_5_2_proof.pdf`; `anc/dependencies/PROVENANCE.json`; `anc/dependencies/README.md` | Source / inherited evidence; no replay here |
| L-series / projective loss finite evidence — Existing shared Quartic/Loss and Cycle 5 original assets; historical generation/search routines are not run | `anc/shared_original/Cycle_5_Finite_Certificates/README.md`; `anc/shared_original/Cycle_5_Finite_Certificates/affine_loss.json`; `anc/shared_original/Cycle_5_Finite_Certificates/affine_loss.py`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_crosscheck.json`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_crosscheck.py`; `anc/shared_original/Cycle_5_Finite_Certificates/c5_inc_checks.json`; 21 further exact paths in `ANCILLARY_INDEX.json` | Source / inherited evidence; no replay here |

All existing Python/JSON/NPZ/CSV/JSONL files are enumerated with hashes in `ANCILLARY_INDEX.json`. Previous acceptance receipts retain their original scope; packaging does not convert inherited or conditional mathematics into independently verified results. Historical source-generation routines in the shared original folders are included unchanged and are not an instruction to run a new search.

## Literal manuscript file aliases

| Manuscript filename | Packaged path |
| --- | --- |
| `anc/l18/L18_original_affine_loss.json` | `anc/l18/L18_original_affine_loss.json` |
| `anc/l18/verify_l18.py` | `anc/l18/verify_l18.py` |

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
