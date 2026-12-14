#!/usr/bin/env python3
"""Exact small-instance checks for Construct and numerical headline arithmetic.

The matrix checks use fractions, not floating-point tolerances. They verify
specified finite examples; they are not a replacement for the general proofs.
Requires only Python's standard library. Prints a JSON acceptance report.
"""
from fractions import Fraction as F
from itertools import product
import json
import math
import platform


def mul(a, b):
    """GF(4), polynomial basis with x^2+x+1=0, labels 0..3."""
    ans = 0
    for _ in range(2):
        if b & 1:
            ans ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return ans


def dot(x, y):
    z = 0
    for a, b in zip(x, y):
        z ^= mul(a, b)
    return z


def canonical(v):
    first = next(a for a in v if a)
    inv = next(b for b in range(1, 4) if mul(first, b) == 1)
    return tuple(mul(inv, a) for a in v)


def gram(a):
    n = len(a[0])
    return [[sum(row[j]*row[k] for row in a) for k in range(n)] for j in range(n)]


def identity(n):
    return [[F(j == k) for k in range(n)] for j in range(n)]


def verify_affine_completion():
    q = 4
    pairs = list(product(range(q), repeat=2))
    incidence = [[int(y == (a ^ mul(b, x))) for a, b in pairs] for x, y in pairs]
    orthogonal = [[F(incidence[i][j], 2)-F(1, 8)+F(x == b, 4)
                   for j, (a, b) in enumerate(pairs)]
                  for i, (x, y) in enumerate(pairs)]
    assert gram(orthogonal) == identity(q*q)
    errors = [sum(abs(orthogonal[i][j]**2-F(incidence[i][j], q))
                  for i in range(q*q))/2 for j in range(q*q)]
    expected = F(2, q)-F(3, q*q)+F(1, q**3)
    assert set(errors) == {expected}
    return {"field_order": q, "matrix_shape": [16, 16],
            "orthogonal_exact": True, "every_column_TV": str(expected)}


def verify_projective_plane():
    q, n, d = 4, 21, 5
    points = sorted({canonical(v) for v in product(range(q), repeat=3) if any(v)})
    assert len(points) == n
    incidence = [[int(dot(l, p) == 0) for p in points] for l in points]
    assert all(sum(row) == d for row in incidence)
    g = gram(incidence)
    assert all(g[j][k] == q*int(j == k)+1 for j in range(n) for k in range(n))
    orthogonal = [[F(x, 2)-F(1, 14) for x in row] for row in incidence]
    assert gram(orthogonal) == identity(n)
    r0 = F(1, 36)
    h = 1/(d+(n-d)*r0)
    assert all(orthogonal[i][j]**2 == h*(incidence[i][j]+r0*(1-incidence[i][j]))
               for i in range(n) for j in range(n))
    loss = [[F(1, n) for _ in range(n)] for _ in range(n)]
    assert gram(loss) == loss
    total = [row[:] for row in loss]
    for row in incidence:
        support = [j for j, x in enumerate(row) if x]
        local = [[F(d, n)*int(j == k)-F(1, n) for k in support] for j in support]
        local_sq = gram(local)
        assert local_sq == [[F(d, n)*x for x in row] for row in local]
        assert sum(local[j][j] for j in range(d)) == F(n-1, n)
        for j, col in enumerate(support):
            for k, col2 in enumerate(support):
                total[col][col2] += local[j][k]
    assert total == identity(n)
    return {"order": q, "points_and_lines": n, "degree": d,
            "incidence_gram_exact": True, "warm_rank_one_ratio": str(r0),
            "critical_loss": "1/21", "row_effect_rank": q,
            "global_row_effect_sum_plus_loss_is_identity": True}


def headline_values():
    q = 128
    n = q*q+q+1
    ranks = [q, q+1, n+q+1]
    qubits = [(r-1).bit_length() for r in ranks]
    assert ranks == [128, 129, 16642] and qubits == [7, 8, 15]
    p = [5/8, 1/8, 1/8, 1/8]
    rate = -sum(x*math.log2(x) for x in p)/2
    lower = {}
    for denom in [10, 20, 100]:
        bound = F(2**(denom-1), denom)
        lower[str(F(1, denom))] = {"lower_ceiling": math.ceil(bound),
                                  "ladder_dimension": 2**denom-1}
    assert lower["1/10"]["lower_ceiling"] == 52
    assert lower["1/20"]["lower_ceiling"] == 26215
    return {"q128_inputs": n, "loss_ranks": ranks, "qubit_encodings": qubits,
            "rank_ratio": str(F(ranks[-1], ranks[0])),
            "norm_cap_affine_rank_ratio": q//2,
            "norm_cap_floor_TV": str(F(2,q)-F(3,q*q)+F(1,q**3)),
            "qubit_channel_rate_bits_per_use": rate,
            "R2_thermal_examples": lower}


if __name__ == "__main__":
    report = {"python": platform.python_version(),
              "affine_completion": verify_affine_completion(),
              "projective_plane": verify_projective_plane(),
              "headline_values": headline_values(),
              "status": "All stated finite checks passed"}
    print(json.dumps(report, indent=2))
