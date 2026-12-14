"""Certify real signs or a binary contradiction on one fixed-product quartic slice."""
import itertools
import json


def multiply(a, b, q, modulus):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & q:
            a ^= modulus
    return out


def equations(q, modulus, slopes):
    for i, j in itertools.combinations(range(len(slopes)), 2):
        dx = multiply(slopes[i], slopes[j], q, modulus)
        dy = multiply(dx, slopes[i] ^ slopes[j], q, modulus)
        offset = dx*q + dy
        for row in range(q*q):
            paired = row ^ offset
            if row >= paired:
                continue
            equation = 1
            for slot in (i, j):
                for pt in (row, paired):
                    equation ^= 1 << (1 + slot*q*q + pt)
            yield equation


def test(q, modulus):
    slopes = list(range(1, q))
    rows = list(equations(q, modulus, slopes))
    pivots = {}
    result = dict(q=q, slopes=slopes, equation_count=len(rows))
    for index, raw in enumerate(rows):
        eq, used = raw, 1 << index
        while eq > 1:
            pivot = eq.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = eq, used
                break
            other, source = pivots[pivot]
            eq ^= other
            used ^= source
        if eq == 1:
            indices = [i for i in range(index+1) if (used >> i) & 1]
            parity = 0
            for i in indices:
                parity ^= rows[i]
            assert parity == 1
            return dict(result, real_signable=False, contradiction_indices=indices)
    solution = 1
    for pivot in sorted(pivots):
        eq, _ = pivots[pivot]
        if (eq & solution).bit_count() % 2:
            solution |= 1 << pivot
    assert all((eq & solution).bit_count() % 2 == 0 for eq in rows)
    return dict(result, real_signable=True, sign_bits_hex=hex(solution >> 1))


if __name__ == "__main__":
    print(json.dumps([test(q, modulus) for q, modulus in [(4, 7), (8, 11), (16, 19)]], indent=2))

