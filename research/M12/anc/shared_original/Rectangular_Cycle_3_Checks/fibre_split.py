"""Exact cell and purity arithmetic for the 4 by 16 rectangular fibre split."""
from fractions import Fraction as F
from itertools import combinations


columns = []
for a, b in combinations(range(4), 2):
    if a // 2 == b // 2:
        columns.append({a: F(1, 2), b: F(1, 2)})
    else:
        columns.append({a: F(1, 4), b: F(3, 4)})
for a, count in enumerate([3, 3, 2, 2]):
    columns.extend({a: F(1)} for _ in range(count))
assert len(columns) == 16
assert all(sum(c.values()) == 1 for c in columns)
assert all(len(set(a).intersection(b)) <= 1 for a, b in combinations(columns, 2))
rows = [sorted((c.get(i, F(0)) for c in columns), reverse=True) for i in range(4)]
assert all(sum(r) == 4 for r in rows)
p = [sum(x, F(0)) / 16 for x in zip(*rows)]
assert p[:6] == [F(x, 32) for x in (8, 8, 7, 5, 3, 1)]
assert sum(p[6:]) == 0
purity = sum(x * x for x in p)
for pair in ((0, 1), (2, 3)):
    i, j = pair
    assert rows[i] == rows[j]
    assert rows[i].count(F(1, 2)) == 1
    assert min(abs(x - F(1, 2)) for x in rows[i] if x != F(1, 2)) == F(1, 4)
    assert sum(1 for c in columns if i in c and j in c) == 1
loss = 2 * (2 * F(1, 4) ** 2) / 16**2
assert purity == F(53, 256) and purity - loss == F(211, 1024)
print('aligned spectrum', p[:6])
print('input-only optimum purity', purity)
print('two-marginal purity upper', purity-loss)

# Support-function extremizers for the two orthogonal isolated-eigenvector pairs.
from math import prod
candidates = []
for shift_a in (-1, 1):
    for shift_b in (-1, 1):
        a = rows[1].copy()
        b = rows[3].copy()
        a[3], a[3 + shift_a] = a[3 + shift_a], a[3]
        b[4], b[4 + shift_b] = b[4 + shift_b], b[4]
        z = [4 * sum(x, F()) for x in zip(rows[0], a, rows[2], b)]
        assert all(x.denominator == 1 for x in z)
        candidates.append([int(x) for x in z if x])
winner = [16, 16, 14, 8, 8, 2]
assert winner == max(candidates, key=lambda z: prod(x**x for x in z))
assert winner == max(candidates, key=lambda z: sum(x*x for x in z))
slots = [(4, 5), (5, 4), (6, 5), (4, 3), (6, 3), (5, 4)]
for a, count in enumerate([3, 3, 2, 2]):
    slots.extend((j,) for j in range(1, count + 1))
row_slots = [set() for _ in range(4)]
weights = [F()] * 6
for col, dest in zip(columns, slots):
    assert len(dest) == len(set(dest)) == len(col)
    for (i, w), t in zip(col.items(), dest):
        assert t not in row_slots[i]
        row_slots[i].add(t)
        weights[t-1] += w
assert [4*x for x in weights] == winner
assert sum((w / 16)**2 for w in weights) == F(105, 512)
print('exact two-marginal spectrum:', [w / 16 for w in weights])
print('exact two-marginal purity:', F(105, 512))
