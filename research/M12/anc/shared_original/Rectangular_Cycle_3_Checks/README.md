# Rectangular entropy and the simplex

Run `python verify_all.py` with Python 3.10 or later to regenerate the exact results and compare them byte-for-byte with the saved outputs. The verifier uses the Python standard library. The optional line-cover search additionally uses NumPy and SciPy with HiGHS. It is unnecessary for verification.

| Script | Scope |
| --- | --- |
| additive_groups.py | Checks the relative characters at all offsets in each selected slope pair and prints the resulting rank bounds. |
| quartic_moments.py | Counts secants, checks repeated directions and collision multiplicities, and computes the signed moment witnesses. |
| singleton_fibres.py | Checks all normalized nonzero mixtures of linear and cubic slope differences for the listed fields. |
| product_signs.py | Constructs binary signs or a parity contradiction for one label on the full nonzero-product slice. Indices in the contradiction are zero-based in the enumerated equation order. |
| fibre_split.py | Verifies the explicit endpoint labels and compares the four candidate spectra with integer and rational arithmetic. |
| clone_and_forest.py | Checks exact rational clone padding and examples of the dyadic-forest transport dual. |

**[PROVED]** The saved 16-line Fourier cover for the fixed-coefficient slice at field size four and coefficient one passes independent checks of point coverage and label counts. Its line identifiers use the field polynomial encoded by the integer seven.

**[PROVED]** At field size sixteen, 105 binary equations from the fixed-product signing system sum to a contradiction. The archive stores their identifiers, the two smaller-field satisfying assignments, and the deterministic elimination that verifies each.

**[FALSIFIED / BLOCKED]** The logs record exploratory line-cover searches in addition to the certificates. Pinning one specified line to weight one is justified by translation for an integral balanced partition. For fractional covers it restricts the search. The fractional supports of sizes 355 and 333 are results of a single objective on that restricted slice. Neither is certified minimal. A cutoff without a primal solution provides no infeasibility certificate. The proof note gives the analytic obstruction to rank eight. Solver-reported infeasibility at field size four concerns the specified integer partition model.
