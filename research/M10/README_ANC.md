# Ancillary and byte-preservation manifest

## M10: `M10_v2_repaired`

The PDF, TeX, supplements, scripts and certificates are unchanged copies of finalized existing inputs. Existing filenames and relative paths are preserved. Only this packaging index, deposit sidecars, byte-binding records and checksum/checking files are new. No manuscript compilation, scientific checker, optimization, upload or network operation was performed during packaging.

## Results and reader materials

| Result | Materials | Existing reader command / status |
| --- | --- | --- |
| F08, F09, F24 — q4/F3/F4 finite algebra and eleven rational brackets | `anc/cycle8_certificate/verify_cycle8_algebra.py`; `checks/cycle8_algebra.txt` | `python3 -I -B anc/cycle8_certificate/verify_cycle8_algebra.py` (not run here) |
| F13 — Rank-six contraction certificate; rank five stays unresolved | `anc/cycle8_certificate/mini1_q3_rank6_data.json`; `anc/cycle8_certificate/verify_mini1_q3_rank6.py`; `checks/mini1_rank6.txt` | `python3 -I -B anc/cycle8_certificate/verify_mini1_q3_rank6.py` (not run here) |
| F18–F20 — Two feasible noisy isometries and analytic polar transfer; not optima | `anc/cycle8_certificate/mini2_q3_c3_r13_rational.npz`; `anc/cycle8_certificate/mini2_q3_c4_r17_rational.npz`; `anc/cycle8_certificate/mini2_verified_report.json`; `anc/cycle8_certificate/verify_mini2_exact.py`; `checks/mini2_exact.json` | `python3 -I -B anc/cycle8_certificate/verify_mini2_exact.py` (not run here) |
| Original Cycle 8 evidence — Unchanged complete original finite-certificate archive | `anc/original_archives/Thread_3_Cycle_8_Exact_Certificates.zip` | Source / inherited evidence; no replay here |

All existing Python/JSON/NPZ/CSV/JSONL files are enumerated with hashes in `ANCILLARY_INDEX.json`. Previous acceptance receipts retain their original scope; packaging does not convert inherited or conditional mathematics into independently verified results. Historical source-generation routines in the shared original folders are included unchanged and are not an instruction to run a new search.

## Literal manuscript file aliases

| Manuscript filename | Packaged path |
| --- | --- |
| `anc/cycle8_certificate/mini1_q3_rank6_data.json` | `anc/cycle8_certificate/mini1_q3_rank6_data.json` |
| `anc/cycle8_certificate/verify_cycle8_algebra.py` | `anc/cycle8_certificate/verify_cycle8_algebra.py` |
| `anc/cycle8_certificate/verify_mini1_q3_rank6.py` | `anc/cycle8_certificate/verify_mini1_q3_rank6.py` |
| `anc/cycle8_certificate/verify_mini2_exact.py` | `anc/cycle8_certificate/verify_mini2_exact.py` |
| `mini2_verified_report.json` | `anc/cycle8_certificate/mini2_verified_report.json` |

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
