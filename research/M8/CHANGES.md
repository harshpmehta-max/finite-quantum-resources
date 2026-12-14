# M8 — finite repairs to the saved version 2

This successor was made from the actual saved M8_Paper_E1_v2.tex. It is a bounded repair of the owner's specified items, not a new broad mathematical review or a publication-clearance decision.

## Baseline and output

- Baseline TeX SHA-256: ec7d9de780984c9d7b6aa6b060c69b01ee1baf6efa1ea715db2859a100c21d24.
- Baseline PDF SHA-256: 6fe135caef64d17cf344fe16a956e9e17c9dba0e72428e138993d30f5c4102f0.
- Successor: M8_v2_repaired.tex and M8_v2_repaired.pdf (88 pages; baseline 85).
- SOURCE_DIFF.patch is the complete unified source difference. The original files were not edited.

## Exact repair list

| Item | Labels and location | Change |
|---|---|---|
| Uniform-rectangle construction | res:ER03, Proposition 5.3; repaired pp. 15–16 | Included the actual Fourier-group construction and the Euclidean square/remainder recursion from S1 §4 and the saved M12 S13 proof. The proof now specifies cell normalization, orthogonal input columns, the group masses, both diagonal marginals, the entropy recurrence, and the induction giving 4/(e ln 2) < 3. Branch mixing and the original one-bit KMS symmetrization remain in place. |
| Rank-393 quantitative dependency | rec:M8-A8 and scope:M8-A8, Proposition 7.9 / Remark 7.10, §7.8; repaired pp. 58–61 | Replaced the overstatement that the external theorem had been confirmed with the recovered audit's actual limitation. Stated the required normalized Hilbert–Schmidt lower input with fixed distinguished-word separation, and a complete flat-bath upper hypothesis: exact unitaries in one normalized matrix bath, every sufficiently small half-diamond tolerance, fully counted dimension, and the claimed logarithmic size bound. Both the inherited flat-bath and transferred thermal rates are explicitly conditional on these inputs. |
| Preserved rank-393 implication | src:A8:why-arbitrary-gibbs-weights-do-not-erase-the-group-obstruction; repaired pp. 60–61 | Retained the source's weighted-to-single-component proof and wrote out its mass estimate q ≥ (1 − 4C′ε)/5. Kept low relation error and fixed separation together. Distinguished the lower-bound extraction from the conditional upper construction; the latter counts the flat bath and the flag-dephasing qubit, with dimension 2dδ. No replacement group theorem or numerical approximation was invented. |
| Exact Werner–Holevo input and norm convention | rec:M8-A9 and src:A9:m.5-a-genuinely-non-schur-cross-energy-obstruction; repaired pp. 64–65, 67 | Added Haagerup–Musat (2015), Theorem 5.6(2), its comparison class, and the cb/diamond conversion through adjoints and norm duality. Theorem 5.6(1) supplies a finite matrix factor attaining the gap. The existing extraction constant C = 20 and the 1/270 consequence remain confined to the stated degenerate three-dimensional register. |
| Literal Markdown heading | src:A9:effective-environment-hypothesis-and-padding-normalization; repaired p. 64 | Replaced the printed “### Step 3” text by an ordinary unnumbered LaTeX subheading. |

Only directly corresponding qualifications were propagated: the rank-393 comparison in the golden-ratio scope paragraph (p. 43), its regime-table row (p. 61), and the Paper 2 bridge (p. 84). The S1 reference now includes §4, and the exact Haagerup–Musat primary citation was added.

## Material deliberately retained

- The entire Full-Bohr operator-compatibility section is byte-for-byte unchanged.
- All of §7.7, including Theorem 7.8, the common-family requirement, the 7ε entrywise proof, the 7Nε transfer, and its scopes, is byte-for-byte unchanged.
- The no-mismatch example's lower bound ln s ≥ ln(1/ε) is unchanged.
- The 23 baseline result labels and all 13 recovered-package labels are retained without a new result allocation.
- The finite weighted-branch sufficient condition remains separate from the conditional rank-393 example. The Werner–Holevo environment and degeneracy qualifications are retained.

## Limited checks performed

The installed pdfLaTeX/latexmk runtime compiled the successor to reference stability. The final log contains no undefined references or citations, duplicate-label warnings, LaTeX/package warnings, or overfull boxes. There are 21 underfull horizontal-box notices in existing bibliography paragraphs; this is recorded rather than described as a warning-free typesetting log.

Static source checks found no duplicate labels, no missing internal-reference targets, and no lost original labels. The exact unchanged-section hashes, source/PDF hashes, counts, and result-number/page mappings are in checks/LIMITED_QA.json.

Rendered pages 16, 17, 43, 58–61, 64–67, 84, and 85 were visually inspected. The revised constructions, conditions, norm conversions, heading, and bibliography citation are legible and show no clipped or overlapping material on those pages.

No historical optimization, certificate search, certificate sweep, installation, paid API, or broad independent audit was run. The rank-393 external quantitative inputs remain an explicit conditional dependency. This repair makes no new readiness grade or publication-clearance claim.
