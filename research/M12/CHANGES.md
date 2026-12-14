# Exact M12 repair record

## Baseline and scope

Baseline: saved `M12/M12_Paper_H_v2.tex` and its 75-page PDF. Successor: `M12_v2_repaired.tex` and 76-page PDF. `SOURCE_DIFF.patch` is the unified TeX diff against that baseline. This record covers only the owner's finite M12 repair list. It does not claim a fresh independent mathematical review, publication readiness, a new certificate replay or new computational results.

## Mathematical correction and explicitly preserved claim

| Label / saved result | Repair and exact limit |
| --- | --- |
| `res:R19`, Proposition 17.2, saved and repaired PDF p.42 | The `nu=2` full-plane Fourier **floor-attainment clause** now explicitly requires characteristic two, in both statement and proof. The implication `m^2=k => |C|=q^2`, the fact that `nu=2` forces the whole coefficient plane, and the `nu>=3` bound `e(Q)<=log_2 D`, `D=q^(nu+2)`, `(nu+2)/(2nu+2)<=5/8` are unchanged. The result remains a limitation of this full-code family. No odd-characteristic floor-attainment claim is made by the repaired clause. |
| `res:R20`, Theorem 9.1, p.24 and proof continuing p.25 | No edit. The entire theorem and proof are byte-for-byte identical to saved v2. The bound is `0 <= e(Q)-e_unr(Q) < 2` when `m^2<=k`: less than two bits of **additional entropy**, not a two-bit saving. The thin-rectangle statement and rank inequalities are also preserved. |

## Essential supporting proof passages

Actual original PDF pages are supplied, with statements, assumptions and full proof passages, rather than summaries or invented replacement proofs. Appendix C (`app:imported-proofs`, pp.75–76), the bibliography entries for Paper 1/M10 and the R12/M10 bridge provide relative reader links and a page map.

- `supporting_proofs/M1_required_proofs.pdf`: Paper 1 pp.3–4 (row-Gram realization/alignment and square bounds), pp.13–16 (Theorem 5.2, complete pruning, Gaussian-chaos estimate, completion and entropy proof), p.19 (Theorem 5.7, complete fixed-table tensor-power proof). These support the weighted-cell lemma, S03–S04, S07–S08, R01, R23 and R30 and the square endpoint.
- `supporting_proofs/M10_required_primary_proofs.pdf`: R2 pp.3–5 (norm-cap purity/cancellation, paired attainment and all-size transfer for M10 R02, imported in M12 R12/R29); R2 pp.9–10 (M10 R09 Fourier/vector proof and characteristic scope, imported in R19); R3 p.7 (M10 R17 triangle criterion and cubic-cancellation proof, referenced after R18).

`supporting_proofs/SOURCE_PAGE_MAP.json` records source hashes and original/excerpt pages. Extracted page text matches the original pages. These imports add no allocated results and reproduce no entire companion manuscript. The requested essential proof passages were available. Their inherited external analytic citations are identified in the source note; no new retrieval or independent review of those external papers is asserted.

## Raw finite evidence and provenance

| Label / result | Delivered evidence and retained limit |
| --- | --- |
| `res:V06`, Lemma 25.5, p.63; `res:V05`, Proposition 25.6, pp.63–64 | All six raw original integer Gram arrays for `(q,seed)=(3,211),(3,809),(4,211),(4,809),(5,211),(5,809)`, original spectra/certificate JSON, and all six already supplied recovery-generated rounded `P,Q` arrays. The original archive and unchanged bounded recovery checker are included. Prior exact residual floors and canonical digests are preserved in `M12-six-gram-replay.jsonl`. No arrays were regenerated and no fixture was replayed in this repair. The results certify feasible entropy/purity/area bounds, not global optima or an exact rank saving. |
| `res:V14`, Proposition 26.7, pp.67–68 | Original stored cubic inputs, all three rational root brackets, multiplicities and zero padding; prior symbolic acceptance; unchanged rational directed-log checker; saved low-area interval `[0.001381880299253035823242, 0.001381880299253035823243]` and high-area interval `[0.667060985641890496898274, 0.667060985641890497207111]`. The original inputs and recovery-generated directed enclosures remain distinguished. Original historical tolerance metadata remains unrecovered. No enormous incidence table, search or new directed evaluation is claimed. |
| `app:recovered-evidence`, Appendix B, pp.74–75 | Clarifies that the present repair packages the pre-existing recovery outputs and checks bindings only. Earlier “new/fresh” language is tied to the supplied recovery work rather than this repair. Numeric bounds are unchanged. |

`evidence/README.md` provides relative paths, raw array conventions and the existing bounded acceptance commands. `evidence/FILE_MANIFEST.json` records byte digests and provenance. The authenticated original Cycle 6 archive is preserved unchanged, including its historical members; only the required M12 data/kernels are separately exposed.

## Verification performed

- Recompiled the successor to 76 pages using the existing local TeX runtime. No installation or paid tool was used.
- Final source/log checks: no duplicate labels, undefined references/citations, duplicate PDF destinations or overfull boxes; all 78 allocated `res:` labels are unchanged. The final log retains harmless underfull-box notices, including two inherited notices.
- Confirmed the entire R20 theorem/proof block is byte-identical to v2. The SHA-256 of that block is recorded in `checks/BUILD_QA.json`.
- Checked raw payload byte equality to the authenticated archive, all six stored rounded-array dimensions and canonical digests, and the stored V14 input/output bindings. This was a file/shape/digest check, not spectral or symbolic recomputation; see `checks/EVIDENCE_BINDINGS.json`.
- Rendered all pages whose extracted text differs from saved v2, including pagination/reflow changes. Inspected their six contact sheets, then the corrected p.42 and new evidence/proof-map pp.75–76 at page scale. No clipping, overlap or unreadable layout defect was observed. `checks/BUILD_QA.json` lists the changed-page set.

No optimization, field sweep, new research campaign or independent mathematical review was undertaken. Existing fixture outputs are supplied as existing evidence, with their limits retained.
