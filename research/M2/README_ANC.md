# Ancillary evidence

The exact paths and SHA-256 values for every ancillary file appear in [ANCILLARY_INDEX.csv](ANCILLARY_INDEX.csv).
The packaged reader instructions in [anc/README.txt](anc/README.txt) describe the original check modes. Use a scratch extraction for any script whose documented check mode writes outputs.

| Retained result or proof scope | Entry point | Representative fixed input or receipt |
|---|---|---|
| Theorems D.0–D.1 | `anc/check_construction.py` | `anc/expected/check_construction.txt` |
| Theorem 8.3, §8.2 | `anc/verify_cap13.py` | `anc/expected/verify_cap13.txt` |
| Appendix E | `anc/verify_dyadic_labels.py` | `anc/expected/verify_dyadic_labels.txt` |
| Theorems 2.3 and 7.1, §§7.2 and 9 | `anc/verify_final_formulas.py` | `anc/expected/verify_final_formulas.txt` |
| Proposition 6.4 and Theorem 8.2 | `anc/verify_marked_bath.py` | `anc/expected/verify_marked_bath.txt` |
| §5.3 and Appendix B | `anc/verify_masks.py` | `anc/expected/verify_masks.txt` |
| §7 and Theorem 8.2 | `anc/verify_transition_examples.py` | `anc/expected/verify_transition_examples.txt` |
| Theorem 6.2, §6.2 | `anc/verify_visibility.py` | `anc/expected/verify_visibility.txt` |

The deposit sidecars preserve the LaTeX abstract verbatim and use the requested publication month. The licence field is unset pending the author's choice. Replace each of the twelve Concept DOI placeholders with an assigned DOI and select the actual relationship when preparing the deposit.

The final-formulas JSON agrees with the recorded canonical stdout. The release_checks.json certificate is a byte-identical historical receipt for an earlier 38-page edition. The canonical integrated pair has 39 pages.
