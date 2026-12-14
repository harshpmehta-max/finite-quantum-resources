"""Exact finite-size certificate for Theorem 5.8."""

from collections import Counter
from fractions import Fraction
from itertools import product


p = [Fraction(5, 8)] + [Fraction(1, 8)] * 3
target = [a * b for a, b in product(p, repeat=2)]
assert Counter(target) == {Fraction(25, 64): 1, Fraction(5, 64): 6, Fraction(1, 64): 9}
top_four = sum(sorted(target, reverse=True)[:4])
assert top_four == Fraction(5, 8)
candidate = [a * b for a, b in product(p, (1, 0, 0, 0))]
tv = sum(abs(a - b) for a, b in zip(target, candidate)) / 2
assert tv == 1 - top_four == Fraction(3, 8)
print("Theorem 5.8: spectrum multiplicities, top-four mass, and error 3/8 verified.")
