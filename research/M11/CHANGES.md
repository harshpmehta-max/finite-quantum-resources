# M11 finite repair of saved v2

## Basis and limit

The source basis is the actual saved `../../baseline/M11/M11_Paper_G_v2.tex`, with its 134-page PDF. `M11_v2_repaired.tex` is a separate successor. All baseline files remain unchanged. This pass implements the owner's specified M11 repairs; it is not a new research program, independent proof review, or readiness certification.

## 1. Explicit local Fourier hypothesis and propagation

The new unnumbered anchor `hyp:H_F` states the local Fourier assumptions used by Theorem 10.1 (`res:G08`) and Proposition 10.5 (`res:G14`): for every relevant `q=p^e`, `p>=7`, and `k>=1`, the normalized Fourier transform has generic rank `r_k=k-floor(k/p)>0`; it is lisse on `G_m` with no additional finite singularities, is tame at zero, and has slopes at infinity at most three; its normalized trace realization is pointwise pure of weight zero with trace `q^(-1/2) hat(U_{2k})` up to a common sign. The source's rank formula and local tame/slope assertions are retained exactly as assumptions. No local Fourier or monodromy proof is supplied.

Theorem 10.1 now explicitly assumes `H_F`. Its inverse-Fourier argument uses the assumed positive rank to exclude a punctual transform; the imported Airy monodromy statement remains separately identified. Proposition 10.5 now explicitly assumes all of `H_F`. The cohomological bound `dim H_c^1 <= 4klmn` and uniform remainder `O(q^(5/2) M^2)` are presented as deductions under those assumptions, not as unconditional recovered conclusions.

The qualification is propagated through the abstract, main-contribution text, exact-answers table, results, proofs, harmonic limitations, allocation/traceability statements, and the reproduced passages at:

- `guard:fourth-uniformity` / `recovered:G11`;
- `passage:G11_01_matrix_418-621`, especially original B5--B6 and B10;
- `passage:G11_02_c7_717-834`, especially original C3--C4 and its harmonic consequence.

G07 (`res:G07`) remains a conditional/open counting implication on its displayed full-set triple-intersection hypothesis. G11 (`res:G11`) remains conditional on the invariant pairing rule; its algebraic coefficient calculation is distinguished from the harmonic interpretation, which also requires `H_F`. G12 (`res:G12`) explicitly requires both `H_F` and the uniform invariant bound. The independent binomial identity G10, first-detector identity G13, and tensor-independence counterexample G09 are not promoted or weakened. No tensor independence is inferred from sheaf inequivalence.

## 2. Hereditary zero-frequency constant, in both copies

In the `recovered:G09` hereditary proof family, the source passage `passage:G09_04_RS_1-553` (Step 2 of 3R.3) and its reproduced check `passage:G09_05_audit_1102-1884` (section 2.11) now isolate the zero term exactly as `(1-chi(-1)) w_S(0)`. Its absolute value is bounded by **two**, not one.

Both copies now state `M_S <= |I_S| + 2 + 2 sqrt(M_S Delta_p z)` or the equivalent difference bound. Both downstream displays therefore have the additive constant **four**:

```text
(z/p) alpha^8 n^2 <= 2 n p^(-kappa) + 4 + 4 Delta_p z.
```

The source-local equation identifier `(3R.1)` is retained. The asymptotic conclusions, the strict `gamma_amp<1/164` range, all defect-rate assumptions, and all exponents are unchanged.

## 3. W26 inherited evidence and reader package

The saved `W26_spectra_certified_13_places.csv` and `M11-W26-fresh-rational-intervals.json` are copied byte-for-byte under `evidence/inherited_v2/`. They retain **1,031 intervals, 1,055 eigenvalues with multiplicity, 55 trace labels and 53 distinct parameter pairs**. The printed decimal table is unchanged. The five rejected 14-place cells are not restored.

The W26 discussion now identifies the prior exact replay, saved interval construction and v2 precision acceptance as inherited evidence. “Fresh” is retained where it is the historical filename or describes the earlier construction; it is not claimed as a computation in this repair.

The package extracts 171 relevant original reader/checker assets from the preserved Cycle 6 archive: the polynomial records, the original checker source and import dependencies, 55 primary certificate files, 55 rank factors, 37 alternate factors, and their data/encoding descriptions. Per-member SHA-256 bindings and the original archive hash are recorded in `evidence/ORIGINAL_ASSET_MANIFEST.json`. Original assets are not modified. `evidence/README.md` gives relative paths and optional read-only replay commands. A wrapper avoids original entry points that write a fixture or perform a numerical display eigensolve.

Only a bounded hash/count/format smoke check was executed for the package. It does not repeat mathematical certificate verification or interval isolation. No recovery search, optimizer, eigensolver, external search, or installation was performed.

## 4. Build, traceability and remaining limits

The successor is compiled with the existing TeX toolchain. The exact label-to-page map is regenerated from the final auxiliary file in `M11_theorem_ID_map.csv`, and `integration_map.json` separates the new status qualifications from inherited evidence. `SOURCE_DIFF.patch` contains the complete LaTeX source diff. `checks/BUILD_CHECK.json` records the bounded build/reference/changed-page inspection.

The named results, allocation counts, characteristic restrictions, scope restrictions, and unresolved counterexample-text boundaries are preserved. The missing local Fourier argument and general tensor-invariant estimates remain missing; the repair makes their use explicit. It does not certify global quadratic optimality outside the original analytic cases or strengthen any asymptotic exponent.
