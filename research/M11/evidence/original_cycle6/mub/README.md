# Weyl–MUB purity and rank grid

Run **OPENBLAS_NUM_THREADS=1 python verify_submission.py** for the exact arithmetic checks. Python, NumPy, SciPy and mpmath are used. The verifier compares floating spectral displays to the certified matrices; matrix positivity, trace, cap, rank and linear-objective dual feasibility are separately verified with integer and interval arithmetic.

**primary_grid.json** lists the best primary purity/spectrum, linearized SDP dual, global purity upper, and independent low-rank witness for each case. **mub_results.json** also includes the Gaussian-integer primary certificate values, exact purity trace term, cap reports, the raw spectral lists, the parity branch where applicable, and symmetry diagnostics. **grid.md** is a readable 55-case table. Every reported lower and upper can be read as the exact expressions in **note.md** evaluated at its algebraic trace. Rounded eigenvalues in the JSON correspond to exact characteristic polynomials defined by the witness matrices.

**cert_*.npz** encode primary primal and dual matrices at common denominator 2^36. Formulae are in **note.md**. **rank_*.npz** and **altrank_*.npz** store integer rectangular factors C as the arrays U=Re C and V=Im C of K=t CC*/tr(C*C). Storage of exact factors proves the upper bound on rank, and the verifier certifies full column rank of the factor. The optimum spectrum and the independent lowest-rank certificate in a row can come from distinct constructions.

The search can be reproduced in this directory in the following order:

1. python search_torus.py
2. python search_full.py
3. python alltop.py
4. python ranked.py --build
5. python rank_admm.py 7 9 11 13 17 19 23 25 27 29 31
6. python combine.py
7. python certify.py --build
8. python verify_submission.py

For duplicate trace values the best primary witness across the equivalent numerical inputs is retained. **torus_*.json**, **full_*.json**, **alltop_*.json** and **combined_*.json** preserve separate search diagnostics. The spectra on the exact parity branch are spectra of analytic global maximizing witnesses. Global optimality for the other finite cases is unresolved. The recorded highly ranked tangent SDP duals certify linearizations only.
