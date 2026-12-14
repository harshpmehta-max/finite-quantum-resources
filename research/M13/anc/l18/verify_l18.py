#!/usr/bin/env python3
"""Accept the six stored L18 frequency sets; no search or file writes.

Standard library only. Run from any directory; inputs are resolved relative
to this script. --check-expected also compares the original exact occupancy
receipt. This bounded checker is newly packaged; the JSON inputs are original.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-expected', action='store_true')
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    source = here / 'L18_original_affine_loss.json'
    data = json.loads(source.read_text())
    previous = json.loads((here / 'L18_prior_original_frequency_acceptance.json').read_text())
    expected = [(5, 3, 11, 17), (7, 3, 15, 23), (11, 4, 29, 41),
                (13, 4, 32, 46), (17, 5, 56, 74), (19, 5, 58, 78)]
    assert len(data) == len(previous) == len(expected) == 6
    results = []
    total = 0
    for entry, original, target in zip(data, previous, expected):
        q, K, N, rank = target
        assert (entry['q'], entry['K'], entry['N'], entry['rank']) == target
        assert q > 1 and all(q % j for j in range(2, q))
        points = [tuple(p) for p in entry['points']]
        assert len(points) == len(set(points)) == N
        assert all(0 <= x < q and 0 <= y < q for x, y in points)
        occupancies = [sum(x == s for x, y in points) for s in range(q)]
        occupancies += [sum((y-u*x-s) % q == 0 for x, y in points)
                        for u in range(q) for s in range(q)]
        assert len(occupancies) == q * (q+1)
        assert max(occupancies) == K
        assert sum(occupancies) == N * (q+1)
        gamma = Fraction(q, (q+1)*K-N)
        delta = gamma * Fraction(N, q*q)
        a = delta + (1-delta)/Fraction(q+1)
        assert 0 < gamma <= 1 and 0 < delta < 1
        assert gamma * Fraction(K, q) == a
        assert Fraction(entry['affine_weight']) == gamma
        assert Fraction(entry['loss']) == delta
        assert rank == N+q+1
        defect = N*gamma*(1-gamma) + (q+1)*delta*(1-delta)
        n = q*q+q+1
        assert Fraction(entry['rank_over_trace']) == rank/(n*delta)
        assert Fraction(entry['defect_over_trace']) == defect/(n*delta)
        if args.check_expected:
            assert original['q'] == q and original['K'] == K and original['N'] == N
            assert original['points'] == entry['points']
            assert original['all_line_occupancies'] == occupancies
            assert Fraction(original['gamma']) == gamma
            assert Fraction(original['delta']) == delta
            assert original['rank'] == rank
            assert Fraction(original['defect']) == defect
        total += len(occupancies)
        results.append(dict(q=q, K=K, N=N, line_checks=len(occupancies),
                            gamma=str(gamma), delta=str(delta), a=str(a),
                            rank=rank, cap_equality=True))
    assert total == 1086
    print(json.dumps(dict(status='PASS', original_input_sha256=sha256(source.read_bytes()).hexdigest(),
                         total_line_checks=total, cases=results,
                         checks_original_receipt=args.check_expected,
                         scope='acceptance of six stored feasible witnesses; no optimality or search'), indent=2))


if __name__ == '__main__':
    main()
