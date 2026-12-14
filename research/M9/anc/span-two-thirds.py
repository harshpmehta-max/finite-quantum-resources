from collections import Counter
from fractions import Fraction as Q

N, t = 5, 3
words = [format(i, "03b") for i in range(8)]
wt = lambda x: x.count("1")
C = Counter()

def add(h, x, y, c):
    if all(
        0 <= h + wt(x[:j]) - wt(y[:j]) <= N
        for j in range(t + 1)
    ):
        C[h, x, y] += c

def NF(h, x, c):
    for y in words:
        add(h, x, y, c)
    C["p", h] -= c

def NR(h, y, c):
    for x in words:
        add(h - wt(x) + wt(y), x, y, c)
    C["p", h] -= c

for h, x, c in [
    (0, "000", -3), (1, "000", -1),
    (2, "000", -1), (5, "001", 1),
    (5, "010", 1), (5, "111", -2)
]:
    NF(h, x, c)

for h, y in [
    (0, "011"), (0, "101"), (0, "111"),
    (1, "111"), (2, "111")
]:
    NR(h, y, 1)

# Forward prefix equality.
for y in words:
    if y[0] == "1":
        add(5, "100", y, 1)
        add(5, "111", y, -1)

# Negative reverse prefix equality.
for x in words:
    if x[-1] == "0":
        add(-wt(x), x, "000", -1)
        add(2-wt(x), x, "110", 1)

# Target path functional.
for h in range(N + 1):
    add(h, "000", "000", 4)
    for y in ("001", "010", "100"):
        add(h, "000", y, 1)
    for x in ("000", "001", "010", "100"):
        add(h, x, "111", -1)
    add(h, "111", "111", 3)

assert all(C["p", h] == 0 for h in range(N + 1))
assert all(v >= 0 for v in C.values())

a = Q(2, 3)
ideal = (
    7*(1-a)**3 + 3*a*(1-a)**2
    - a**3 - 3*a*a*(1-a)
)

assert ideal == -Q(7, 27)
assert -ideal / 11 == Q(7, 297)

print("Exact causal certificate verified.")
print("Ideal functional:", ideal)
print("Necessary error:", -ideal / 11)
