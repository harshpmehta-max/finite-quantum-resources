# Ancillary evidence

The exact paths and SHA-256 values for every ancillary file appear in [ANCILLARY_INDEX.csv](ANCILLARY_INDEX.csv).
The packaged reader instructions in [anc/README.txt](anc/README.txt) describe the original check modes. Use a scratch extraction for any script whose documented check mode writes outputs.

| Retained result or proof scope | Entry point | Representative fixed input or receipt |
|---|---|---|
| Example 9.1 | `anc/charts/check_X02.py` | `anc/charts/M6-X02-exact-witness.json` |
| Proposition 6.19 | `anc/contacts/verify_seven.py` | `anc/contacts/rational-seven.json` |
| Proposition 6.19 | `anc/contacts/cold_isolate.py` | `anc/contacts/cold-seven.json` |
| Proposition 6.19 | `anc/contacts/verify_algebraic.py` | `anc/contacts/fourfold-eight.json` |
| Proposition 6.20 | `anc/quaternion-trial/trial37_peak0.py` | `anc/quaternion-trial/trial37_peak0.json.gz` |
| Proposition 6.20 | `anc/quaternion-common/attack2_verify.py` | `anc/quaternion-common/attack2.json.gz` |
| Proposition 6.26 | `anc/three-objectives/closure_face_replay.py` | `anc/three-objectives/closure_search.json` |
| Proposition 6.26 | `anc/finite-membership/push_verify_primal.py` | `anc/finite-membership/push_primal.json` |
| Proposition 6.26 | `anc/higher-membership/c4_primal.py` | `anc/higher-membership/c4_primal.json` |
| Propositions 6.27–6.28 | `anc/collision/c5_cert.py` | `anc/collision/c5_bound_gram.npz` |
| Proposition 6.29 | `anc/fourier-seeds/c6_verify_sweep.py` | `anc/fourier-seeds/c6_equal_sweep.json` |
| Proposition 6.30 | `anc/fourier-seeds/c6_sharp.py` | `anc/fourier-seeds/c6d1_8_65_face.npz` |
| Proposition 6.30 | `anc/fourier-deformed/c7_deform.py` | `anc/fourier-deformed/c7_box1_8_1000.json` |
| Theorem 8.6 | `anc/rays/five/check_five.py` | `anc/rays/five/ray_65_face.npz` |
| Theorem 8.7 | `anc/rays/kl/check_pauli.py` | `anc/rays/kl/full_face.npz` |
| Theorem 8.9 | `anc/rays/closure_endpoint_check.py` | See detailed index |
| Theorem 5.4 | `anc/C8/c8_chamber.py` | See detailed index |
| Proposition 6.13 | `anc/C8/c8_hull.py` | See detailed index |
| Example 9.13 | `anc/C8/c8_17cut.py` | `anc/C8/c8_17cut.json` |
| §6 fixed wall data | `anc/C8/c8_matrixwall.py` | `anc/C8/c8_segment.json` |
| §6 fixed collision data | `anc/C8/c8_dwall.py` | `anc/C8/c8_flatsegment.json` |

The deposit sidecars preserve the LaTeX abstract verbatim and use the requested publication month. The licence field is unset pending the author's choice. Replace each of the twelve Concept DOI placeholders with an assigned DOI and select the actual relationship when preparing the deposit.

The U8 and C4–C7 fixed inputs are the named paths in the latest source package. The C8 wall, cut and continuation payloads come from the bound original C8 certificate archive. The original C8 orchestration driver references a private note, so the individual checked inputs are supplied with the entry-point map. No separately finalized U6 Python or certificate package was found; the U6 statements have their manuscript proof and report provenance.
