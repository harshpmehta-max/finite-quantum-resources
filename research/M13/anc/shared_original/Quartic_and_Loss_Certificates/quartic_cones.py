"""Exact finite-field checks of the quartic cone compression and signed row frames."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
import json

MODULUS = {2: 3, 4: 7, 8: 11, 16: 19, 32: 37, 64: 67, 128: 131, 256: 285}


class Field:
    def __init__(self, q):
        self.q = q
        self.h = q.bit_length() - 1
        self.product = [[self._multiply(a, b) for b in range(q)] for a in range(q)]
        self.inv = [0] + [self.product[a].index(1) for a in range(1, q)]
        self.square = [self.product[a][a] for a in range(q)]
        self.cube = [self.product[a][self.square[a]] for a in range(q)]
        self.fourth = [self.square[self.square[a]] for a in range(q)]

    def _multiply(self, a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            a <<= 1
            if a & self.q:
                a ^= MODULUS[self.q]
            b >>= 1
        return value

    def frobenius(self, x, r):
        for _ in range(r):
            x = self.square[x]
        return x

    def trace(self, x, r):
        value = 0
        for _ in range(r):
            value ^= x
            x = self.square[x]
        return value


def odd_degree(q):
    r = q.bit_length() - 1
    while r % 2 == 0:
        r //= 2
    return r


def verify(q):
    field = Field(q)
    product = field.product
    r = odd_degree(q)
    t = 1 << r
    subfield = [x for x in range(q) if field.frobenius(x, r) == x]
    assert len(subfield) == t
    sign_trace = {x: field.trace(x, r) for x in subfield}
    assert set(sign_trace.values()) == {0, 1}
    mask = next(mask for mask in range(q)
                if all((mask & x).bit_count() % 2 == v for x, v in sign_trace.items()))
    sign = [(-1)**((mask & x).bit_count() % 2) for x in range(q)]
    label = [min(x ^ y for y in subfield) for x in range(q)]

    signed = Counter()
    for x in subfield:
        signed[field.fourth[x] ^ field.cube[x]] += sign[x]
    assert all(total == 0 for total in signed.values())

    # Every offset pair for these slopes is checked at once, by an ordinate histogram.
    pairs = 0
    us = range(1, q) if q <= 16 else [1, q//2, q-1]
    for u in us:
        inv_u = field.inv[u]
        u2 = field.square[u]
        for b in range(q):
            for bp in range(b+1, q):
                delta = b ^ bp
                c_diff = product[u][delta]
                e_diff = product[u2][delta]
                bc_diff = product[u][field.square[delta]]
                histogram = Counter()
                for x in range(q):
                    H = x ^ inv_u
                    arg = product[product[b][H]][inv_u]
                    arg_p = product[product[bp][H]][inv_u]
                    if label[arg] != label[arg_p]:
                        continue
                    ordinate_diff = (product[delta][x] ^ product[c_diff][field.square[x]]
                                     ^ product[e_diff][field.cube[x]]
                                     ^ product[bc_diff][field.fourth[x]])
                    histogram[ordinate_diff] += sign[arg] * sign[arg_p]
                assert all(value == 0 for value in histogram.values())
                pairs += 1

    # Check the ranks and trace multiplicities independently of signs.
    row_check = {}
    for x in (0, 1):
        multiplicity = Counter()
        for u in range(1, q):
            H = x ^ field.inv[u]
            labels = Counter(label[product[product[b][H]][field.inv[u]]] for b in range(1, q))
            for nmodes in labels.values():
                multiplicity[nmodes] += q  # one block for each v
        multiplicity[1] += q*(2*q-1)
        assert sum(eig*count for eig, count in multiplicity.items()) == q**3
        row_check[x] = dict(sorted(multiplicity.items()))
    if t == q:
        assert row_check[0] == row_check[1]
        if q > 2:
            assert row_check[0][q-1] == q*(q-1)

    projections_checked = 0
    if q == t and q <= 32:
        for x in range(q):
            for xp in range(q):
                average = sum((q-1)*sign[product[u][x ^ xp]]+1 for u in range(1, q))
                assert average == (q*(q-1) if x == xp else 0)
                projections_checked += 1

    scalar_obstruction = None
    if q != t:
        nonzero_cubes = set(field.cube[1:])
        noncube = next(value for value in range(1, q) if value not in nonzero_cubes)
        size = Counter(field.fourth[x] ^ field.cube[x] for x in range(q))
        for diff in range(1, q):
            assert size[product[noncube][field.cube[diff]]] == 1
        scalar_obstruction = noncube

    return dict(q=q, odd_subfield=t, sign_mask=mask,
                slope_pairs_with_all_offsets_checked=pairs,
                output_projection_character_sums_checked=projections_checked,
                compressed_rank_upper=q*(q-1)*(q//t)+q*(2*q-1),
                base_rank=q**3, row_frame_eigenvalue_multiplicities=row_check,
                noncube_for_even_scalar_obstruction=scalar_obstruction)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("q", nargs="*", type=int, default=[4, 8, 16, 32, 64, 128])
    args = parser.parse_args()
    print(json.dumps([verify(q) for q in args.q], indent=2))
