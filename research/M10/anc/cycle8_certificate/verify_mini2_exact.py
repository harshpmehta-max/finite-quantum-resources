#!/usr/bin/env python3
"""Exact integer/rational verification of two finite Miniature-2 witnesses.

This verifier performs no floating-point certificate calculations and no
optimization. NumPy is used for checked int64 matrix products and NPZ input.
All possibly large sums and final comparisons use Python integers/Fraction.
"""
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json

import numpy as np


CASES = (
    dict(c=3, r=13, delta_num=2868459283,
         eta_num=91104983131450, simple_num=27, simple_den=500,
         sha256="53bd72d299d5df27bc5fd48217482f3dcab7b19acf57af39dbe3723cfa9bc804"),
    dict(c=4, r=17, delta_num=3889218503,
         eta_num=36851086786192, simple_num=11, simple_den=500,
         sha256="ec0ff55b5f486c9d871416083a019f945785aada23458595739f69bc97f3877a"),
)


def rational(x):
    return {"numerator": x.numerator, "denominator": x.denominator}


def geometry(c):
    field_pairs = list(product(range(3), repeat=2))
    cap = [(0, 0), (1, 0), (0, 1)]
    if c == 4:
        cap.append((1, 1))
    columns = [(a, b, h) for a in field_pairs for b in field_pairs for h in cap]
    support = np.zeros((27, len(columns)), dtype=np.int8)
    for j, (a, b, h) in enumerate(columns):
        for x in range(3):
            y = tuple((a[t] + b[t] * x + h[t] * x * x) % 3 for t in range(2))
            support[9*x + 3*y[0] + y[1], j] = 1
    assert all(int(x) == 3 for x in support.sum(axis=0))
    assert all(int(x) == 9*c for x in support.sum(axis=1))
    return columns, support


def gram_integer(A, B):
    return A.T @ A + B.T @ B, A.T @ B - B.T @ A


def verify_case(folder, case):
    c, r = case["c"], case["r"]
    path = folder / f"mini2_q3_c{c}_r{r}_rational.npz"
    actual_hash = sha256(path.read_bytes()).hexdigest()
    assert actual_hash == case["sha256"], (path.name, "SHA-256 mismatch")
    with np.load(path, allow_pickle=False) as data:
        A, B = data["A"], data["B"]
        N = int(data["denominator"])
        stored_support = data["support"]
    columns, support = geometry(c)
    m, k = support.shape
    assert N == 2**24
    assert A.dtype == np.int64 and B.dtype == np.int64
    assert A.shape == B.shape == (m*r, k)
    assert np.array_equal(stored_support, support)
    den = N*N
    limit = 2**63 - 1
    amax = max(abs(int(x)) for x in A.flat)
    bmax = max(abs(int(x)) for x in B.flat)

    # This upper bound controls every dot-product accumulator, their sums and
    # differences, and the subtraction of N^2 on the diagonal.
    assert m*r*(amax+bmax)**2 + den < limit
    GR, GI = gram_integer(A, B)
    GR = GR - den*np.eye(k, dtype=np.int64)
    assert np.array_equal(GR, GR.T)
    assert np.array_equal(GI, -GI.T)
    delta_num = max(
        sum(abs(int(GR[j, ell])) + abs(int(GI[j, ell])) for ell in range(k))
        for j in range(k)
    )
    assert delta_num == case["delta_num"]
    delta = Fraction(delta_num, den)
    assert delta <= Fraction(1, 2)

    # Exact squared cell norms. The same accumulator check makes these safe.
    assert r*(amax*amax+bmax*bmax) < limit
    cell_num = np.sum(A.reshape(m, r, k)**2 + B.reshape(m, r, k)**2, axis=1)
    eta_num = max(
        sum(abs(3*int(cell_num[i, j]) - den*int(support[i, j])) for i in range(m))
        for j in range(k)
    )
    assert eta_num == case["eta_num"]
    eta_T = Fraction(eta_num, 6*den)
    eta_upper = eta_T + Fraction(5, 4)*delta
    target = Fraction(case["simple_num"], case["simple_den"])
    assert eta_upper < target

    # Non-covariance: in row (x,y)=(0,(0,0)), translate b by (1,0).
    row = 0
    supported = [j for j in range(k) if support[row, j]]
    lookup = {column: j for j, column in enumerate(columns)}
    translated = []
    for j in supported:
        a, b, h = columns[j]
        jp = lookup[(a, ((b[0]+1) % 3, b[1]), h)]
        assert support[row, jp]
        translated.append(jp)
    local_lookup = {j: n for n, j in enumerate(supported)}
    permutation = [local_lookup[j] for j in translated]
    AR = A[row*r:(row+1)*r, :][:, supported]
    BR = B[row*r:(row+1)*r, :][:, supported]
    LR, LI = gram_integer(AR, BR)
    differences = []
    for j in range(len(supported)):
        for ell in range(j+1, len(supported)):
            jp, lp = permutation[j], permutation[ell]
            for component, M in (("real", LR), ("imag", LI)):
                diff = int(M[j, ell]) - int(M[jp, lp])
                differences.append((abs(diff), j, ell, component, diff))
    magnitude, j, ell, component, signed_diff = max(differences)
    # Each Gram entry changes by at most (5/2) delta under polar correction;
    # comparing two translated entries changes their difference by <=5 delta.
    assert magnitude > 5*delta_num
    noncovariance = dict(
        row=row, b_translation=[1, 0],
        columns=[supported[j], supported[ell]],
        translated_columns=[translated[j], translated[ell]],
        component=component, difference_numerator=signed_diff,
        denominator=den, polar_error_numerator=5*delta_num,
    )

    # Non-single-label behavior: certify two nonorthogonal, independent cell
    # directions. Gershgorin gives a positive lower eigenvalue for their 2x2
    # rational Gram; perturbation of that Gram has norm <=5 delta.
    vector_witness = None
    for j in range(len(supported)):
        for ell in range(j+1, len(supported)):
            common_rows = [i for i in range(m)
                           if support[i, supported[j]] and support[i, supported[ell]]]
            if len(common_rows) != 2:
                continue
            re, im = int(LR[j, ell]), int(LI[j, ell])
            gersh = min(int(LR[j, j]), int(LR[ell, ell])) - abs(re) - abs(im)
            nonzero_component = max(abs(re), abs(im))
            if gersh > 5*delta_num and nonzero_component > 3*delta_num:
                vector_witness = dict(
                    row=row, columns=[supported[j], supported[ell]],
                    common_support_rows=common_rows,
                    gram_real_numerator=re, gram_imag_numerator=im,
                    diagonal_numerators=[int(LR[j, j]), int(LR[ell, ell])],
                    gershgorin_numerator=gersh, denominator=den,
                    polar_gram_error_numerator=5*delta_num,
                    polar_entry_error_bound_numerator=3*delta_num,
                )
                break
        if vector_witness is not None:
            break
    assert vector_witness is not None

    return dict(
        q=3, c=c, rank_budget=r, m=m, k=k,
        matrix_shape=list(A.shape), component_denominator=N,
        gram_operator_defect_upper=rational(delta),
        rational_template_table_error=rational(eta_T),
        exact_isometry_table_error_upper=rational(eta_upper),
        strict_simple_upper=rational(target),
        noncovariance_witness=noncovariance,
        nonorthogonal_independent_cell_witness=vector_witness,
        sha256=actual_hash, all_checks_passed=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Optional JSON verification report")
    args = parser.parse_args()
    report = {
        "arithmetic": "integer matrix products with proven int64 safety; arbitrary-precision integer sums and rational comparisons",
        "certifies": "existence of exact algebraic Stinespring isometries, not global optimality",
        "cases": [verify_case(Path(__file__).resolve().parent, case) for case in CASES],
    }
    result = json.dumps(report, indent=2)
    if args.output:
        args.output.write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
