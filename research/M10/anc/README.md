# M10 original finite certificates

All original `cycle8_certificate/` members are copied byte-for-byte from the saved v2 archive. Its original `SHA256.json`, input data, checkers and acceptance notes are retained. No optimizer is shipped or required for the three commands below.

From this package root:

```sh
python3 -I -B anc/cycle8_certificate/verify_cycle8_algebra.py
python3 -I -B anc/cycle8_certificate/verify_mini1_q3_rank6.py
python3 -I -B anc/cycle8_certificate/verify_mini2_exact.py
```

The first two require Python 3 standard library; the third requires NumPy. The programs read their inputs and print results; omit the optional `--output` flag if read-only execution is desired. All three commands passed during this finite repair pass; their outputs are under `checks/`.

- Algebra: exact q=4 scalar isometry, F3/F4 cap determinants and eleven integer polynomial sign brackets.
- Rank six: exact dyadic center, positive pivots, Jacobian and contraction estimates; existence at rank at most six. Rank five remains open.
- Noisy witnesses: original integer matrices, exact support, accumulator safety, rational Gram and column-TV bounds, polar correction and strict direction witnesses. Rank 13 with TV<27/500 and rank 17 with TV<11/500 are feasible bounds, not optima or half-diamond statements.

This replay does not assert a global realization for the separate local four-cycle fixture or close the exponent window.
