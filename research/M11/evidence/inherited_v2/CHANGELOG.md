# M11 publication integration v2

## Version and ownership

- New draft: `M11_Paper_G_v2.tex` and its compiled PDF.
- Frozen input: `m11_drafting/M11_Paper_G.tex`, SHA-256 `c66498c515767bd91fc8ae31fca429400e312ce93345c0820289aa93544caca1`.
- Recovery source: `Manuscript_Proof_and_Certificate_Recovery.zip`, SHA-256 `faa3b08cd17110e18dd9258b2f49774fe871816590e6a26d8c223937baf09e4c`.
- All 42 baseline `res:` labels remain. Recovered guard proofs are not counted as additional baseline records. G07, G11 and G12 remain conditional/open.
- All work is confined to the new M11 integration directory; the frozen manuscript and previous certificate evidence are unchanged.

## Verified changes

1. Replaced the twelve historical source-guard groups with 30 complete, source-located mathematical passage blocks. Each carries its original message identifier, source-local equation numbering and exact original line range. The JSON map records the SHA-256 of the extracted original text. Only typesetting and source markup were normalized; original mathematical scope is retained.
2. Integrated the uniform characteristic-p>=7 nonnegative detector proof, including the floor correction, positive part, variance denominator, symmetric-power coefficient identity, Swan estimate, additive-twist estimate and individual energy bound. The constant `1/(192 sqrt(2))`, eventual quantifier, defect normalization and characteristic-five exclusion are explicit. Proposition G04 now points to the recovered detector proof rather than an unresolved attachment.
3. Integrated the strict prime-field subconstant conclusion `gamma_amp<1/164`, with `Delta_align=o(p^(-4 gamma_amp))`, separately from the prime-power fixed-amplitude theorem. Preserved the arbitrary-field theorem's entropy and proper-subfield hypotheses, its unspecified numerical saving, the intermediate-subfield cases and the characteristic-three counterexample.
4. Integrated the unified prime p>=13 square-root-trace strictness proof; pencil-union floor with `c0^2+c0^3=1`; the linear mask/Schur lift/centered resolvent package; full quadratic-offset, twisted-idempotence, structured-set and hereditary-alignment passages.
5. Included the controlling referee corrections next to the affected families: factorized Cauchy-Schwarz for squared alignment; no positive-mass dyadic inference from failure of trimming; fixed-order versus growing-order conductor regimes; fixed GAP parameters; zero modes and computational-basis correction in twisted idempotence. The later p>=7 growing-detector source controls its own stronger uniformity.
6. Integrated the third-moment/weighted-defect passages and the uniform fourfold reduction `|H4-q^3 I_M|<=4 q^(5/2) S_M^4`, with arithmetic invariant traces. Ordinary sheaf inequivalence remains distinct from tensor independence; the general pairing rule has not been promoted.
7. W26 now binds recovered original matrices/polynomials/rank factors and the existing exact read-only replay receipts. The new supplied interval file has 55 labels, 1,031 rational intervals and 1,055 eigenvalues with multiplicity. An exact rational check in this pass confirms strict containment in every archived 13-place rounding cell; five fail at 14 places. All displayed W26 spectral decimals and the CSV therefore use 13 places only.
8. The W26 supplement distinguishes fresh intervals from historical evidence and tangent-linear certificates from quadratic global optimality. It includes the supplied checker, exact rational endpoints, a 13-place CSV, and the existing replay logs; no optimizer, field sweep or new eigenvalue-isolation campaign was run here.
9. Expanded the abstract, introduction, exact-answer table and bibliography/source locators to expose the recovered results. Updated stale statements that the W26 payload or the recovered proofs were unavailable. The original allocation and inter-manuscript boundaries remain unchanged.
10. Compiled the new manuscript and the W26 supplement; resolved theorem links, bibliography keys and page references. The versioned manuscript is standalone LaTeX and does not require the source archive for compilation. The original archived texts remain the provenance authority for the transcribed proof passages.

## Exact unresolved boundaries

- The standalone local-monodromy derivation of the generic-rank formula `r_k=k-floor(k/p)` and associated local rank/slope input has not been recovered. The original G08/G14 use of that input is retained and expressly identified as inherited. No substitute derivation is invented.
- The three distinct original witness texts for **subset-BSG saturation loss**, **single-point detector saturation**, and **Fourier-L-infinity mixing** remain unavailable as separate primary proofs. Related scoped arguments are retained but are not presented as substitutes for these three records.
- G07's averaged full-set triple-intersection estimate, G11's general fourfold invariant pairing rule, and G12's resulting moderate-defect conclusion remain conditional/open.
- Fixed-amplitude prime-power exclusion is not a quantitative subconstant prime-power theorem. The prime `1/164` result needs its stated rate; qualitative vanishing is not substituted for that rate.
- No global purity optimum or rank minimum is claimed from a finite W26 witness or its tangent dual except where the separate analytic theorem already proves it.

## Files and acceptance evidence

- `M11_theorem_ID_map.csv`: all 42 baseline IDs with new compiled numbers and pages.
- `integration_map.json`: source-group passage map, exact line ranges, message locators and original segment hashes.
- `M11_build_QA.json`: reference, bibliography, label, layout and pinned-version checks.
- `W26_evidence_supplement.tex` / `.pdf`: complete 13-place spectral display and provenance/acceptance explanation.
- `evidence/M11-W26-fresh-rational-intervals.json`: supplied exact rational intervals.
- `evidence/W26_spectra_certified_13_places.csv`: display values with exact rational bounds.
- `evidence/W26_precision_acceptance.json`: exact containment result, including the five 14-place failures.
- `evidence/W26_ReadOnly_Replay_Receipt.json` and logs: existing original acceptance evidence, reused without rerunning optimization.

These are versioned publication drafts and evidence bindings, not a statement of external publication clearance.
