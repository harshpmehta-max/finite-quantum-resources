# Ancillary and byte-preservation manifest

## M8: `M8_v2_repaired`

The PDF, TeX, supplements, scripts and certificates are unchanged copies of finalized existing inputs. Existing filenames and relative paths are preserved. Only this packaging index, deposit sidecars, byte-binding records and checksum/checking files are new. No manuscript compilation, scientific checker, optimization, upload or network operation was performed during packaging.

## Results and reader materials

| Result | Materials | Existing reader command / status |
| --- | --- | --- |
| ER03 / Proposition 5.3 — Uniform-rectangle source proof excerpt | `evidence/S1_uniform_rectangles_pp9-10.pdf` | Source / inherited evidence; no replay here |
| A8 / conditional rank-393 branch — Actual Paper 2 source excerpt; dependency remains conditional as printed | `evidence/DEPENDENCIES.md`; `evidence/Paper2_Theorem5_2_pp12-14.pdf` | Source / inherited evidence; no replay here |
| ER06 and A3 — Previously finalized verification supplement | `evidence/M8-verification-supplement.md` | Source / inherited evidence; no replay here |
| A13 / M9 endpoint antecedents — Existing handoff only; no M9 manuscript edits | `evidence/M9_Endpoint_Antecedents_Handoff_v1.md`; `evidence/M9_Endpoint_Antecedents_Handoff_v1.pdf`; `evidence/M9_Endpoint_Antecedents_Handoff_v1.tex` | Source / inherited evidence; no replay here |

All existing Python/JSON/NPZ/CSV/JSONL files are enumerated with hashes in `ANCILLARY_INDEX.json`. Previous acceptance receipts retain their original scope; packaging does not convert inherited or conditional mathematics into independently verified results. Historical source-generation routines in the shared original folders are included unchanged and are not an instruction to run a new search.

## Literal manuscript file aliases

No literal `.py` / `.json` reference occurs in the main manuscript. No standalone M8 research checker was invented to fill that absence.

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
