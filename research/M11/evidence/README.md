# M11 W26 reader materials

This directory packages inherited W26 evidence for the finite repair of the saved M11 v2. The saved intervals, accepted 13-place CSV, prior replay logs, and prior receipts are unchanged. Their mathematical verification status is inherited. This repair did not rerun a certificate, recover an interval, run an eigensolver, or perform an optimization.

All paths below are relative to the M11 paper directory, the directory containing `M11_v2_repaired.tex`.

| Reader material | Relative path | Status |
| --- | --- | --- |
| Accepted 13-place spectral CSV | `evidence/inherited_v2/W26_spectra_certified_13_places.csv` | Saved v2 bytes unchanged |
| Rational intervals | `evidence/inherited_v2/M11-W26-fresh-rational-intervals.json` | Saved v2 bytes unchanged; “fresh” is the historical filename |
| Precision acceptance | `evidence/inherited_v2/W26_precision_acceptance.json` | Inherited v2 acceptance, including five 14-place failures |
| Original exact-replay receipt | `evidence/inherited_v2/W26_ReadOnly_Replay_Receipt.json` | Inherited; its internal historical paths refer to the earlier pass |
| Four original replay logs | `evidence/inherited_v2/*readonly_replay.log` | Inherited output, not output from this repair |
| Earlier evidence supplement | `evidence/inherited_v2/W26_evidence_supplement.pdf` and `.tex` | Unchanged v2 supplement; statements about “this pass” belong to that earlier pass |
| Exact characteristic polynomials | `evidence/original_cycle6/exact_witness_spectra.json` | Byte-identical member of the original Cycle 6 archive |
| Original primary matrix and dual assets | `evidence/original_cycle6/mub/cert_*.npz` | 55 original files |
| Original rank factors | `evidence/original_cycle6/mub/rank_*.npz` | 55 original files |
| Original alternate factors | `evidence/original_cycle6/mub/altrank_*.npz` | 37 original files |
| Original checker code | `evidence/original_cycle6/exact_spectra.py`, `mub/certify.py`, `mub/ranked.py`, `mub/verify_submission.py` | Unchanged source, supplied for readers |
| Data encodings and source descriptions | `evidence/original_cycle6/mub/note.md`, `grid.md`, `primary_grid.json`, `mub_results.json`, `rank_results.json`, `altrank_*.json` | Original members |
| Byte manifests | `evidence/ORIGINAL_ASSET_MANIFEST.json`, `evidence/INHERITED_V2_MANIFEST.json` | Extraction/copy binding for this package |

The original archive is preserved at `../../baseline/evidence/original/Cycle_6_Spectra_and_Certificates.zip` in the full repair bundle. Its SHA-256 is `b0328da43a060da1fdc1dcefbb0e8f07d07f5bcb9f7d47122c398f2255e711f7`. Only the 171 W26 members needed to read these data and invoke the verification routines are extracted here. `mub/weilmub.py` and `mub/search_torus.py` are unchanged import dependencies; the latter supplies the original order/parameter definitions. Its search entry point is not invoked by the supplied reader wrapper. Unrelated Cycle 6 rectangular and cubic-search material has not been duplicated.

## Bounded package smoke check

```bash
python3 evidence/check_package.py
```

This standard-library-only command checks copied byte hashes, parses the saved CSV/JSON, and checks the fixed counts: **55 labels, 53 distinct parameter pairs, 1,031 intervals, and 1,055 eigenvalues counted with multiplicity**. It reads the inherited precision status without recertifying it. It performs no linear algebra or root isolation. The repair's output is saved in `checks/package_integrity_smoke.json`.

## Optional original mathematical replay for a reader

The following commands are supplied for readers and were **not executed in this repair**. They need the original Python dependencies NumPy, SciPy, and mpmath. No installation is part of this package.

```bash
python3 evidence/replay_original_w26.py --scope primal
python3 evidence/replay_original_w26.py --scope ranks
python3 evidence/replay_original_w26.py --scope polynomials
```

The wrapper calls unchanged original verification functions on the supplied saved fixtures. It does not call their discovery modes, regenerate `primary_grid.json`, or run their eigensolver display comparisons. The `primal` command checks the 55 primary/tangent-linear certificates; `ranks` checks the 55 stored factors and 37 alternate factors; `polynomials` compares the 52 exact characteristic-polynomial records and three analytic parity records. The wrapper is a reader entry point, not replacement evidence.

The unmodified original `mub/verify_submission.py` is included for provenance, but its main routine writes `primary_grid.json`; use the read-only wrapper above with this package. The inherited `recover-w26-intervals.py` is retained as historical source and is not a routine smoke check: it uses numerical eigensolvers to select brackets. The original `mub/README.md` likewise records historical discovery commands; no discovery run is needed to read or check the retained fixtures.

## Claim boundaries

The five rejected 14-place cells remain rejected. The CSV, full rational intervals, and printed spectral table retain the saved 13-place display precision. A primal witness and a rank witness in a row need not be the same matrix. Tangent linear duals do not certify global quadratic purity optima. Only the previously established analytic parity cases retain their original global-optimum scope.
