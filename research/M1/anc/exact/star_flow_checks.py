"""Exact integer certificates for star thresholds, the order-four tangent gap and Fano flow."""
from functools import lru_cache
from itertools import combinations, permutations
from math import prod


def star_thresholds():
    for m in range(2, 7):
        a, b, c = m*m-m, m*m-2*m+3, m+1
        A = [a] + [2]*m
        B = [b, c] + [2]*(m-2) + [0]
        assert sum(A) == sum(B) == m*(m+1)
        difference = sum(x*x for x in A) - sum(x*x for x in B)
        assert difference == 2*(m-1)*(m*m-4*m+1)
        assert (difference > 0) == (m >= 4)
        assert (16*a**a > b**b*c**c) == (m >= 6)
    print("Uniform-star switches: purity m=4, entropy m=6")


def determinant(a):
    n = len(a)
    value = 0
    for p in permutations(range(n)):
        inversions = sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
        value += (-1)**inversions * prod(a[i][p[i]] for i in range(n))
    return value


def phase_determinant():
    # Gauge two triangle edges to one. The remaining oriented edge has
    # gain z and its reverse has gain z^{-1}, giving integer Laurent coefficients.
    coefficients = {-1: 0, 0: 0, 1: 0}
    for p in permutations(range(3)):
        inversions = sum(p[i] > p[j] for i in range(3) for j in range(i+1,3))
        power = int(p[0] == 2) - int(p[2] == 0)
        coefficients[power] += (-1)**inversions * 4**sum(i == j for i,j in enumerate(p))
    assert coefficients == {-1:1, 0:52, 1:1}
    endpoint = [[4,1,-1],[1,4,1],[-1,1,4]]
    for x in range(4):  # a monic cubic is determined by four values
        polynomial = [[x*(i == j)-endpoint[i][j] for j in range(3)] for i in range(3)]
        assert determinant(polynomial) == (x-5)**2*(x-2)
    print("Four-mode mixed-unitary Gram: scaled determinant 52+z+1/z, endpoint spectrum 5,5,2")


def fourier_gap():
    # For each nonzero frequency check L - 4(I - 11^T/4) is PSD.
    perm = [1, 0, 2, 3]
    for b in (1, 2, 3):
        lap = [[0]*4 for _ in range(4)]
        for labels in (list(range(4)), perm):
            for i in range(4):
                u, v = labels[i], labels[(i-b) % 4]
                lap[u][u] += 1
                lap[v][v] += 1
                lap[u][v] -= 1
                lap[v][u] -= 1
        shift = [[lap[i][j] - 4*(i == j) + 1 for j in range(4)] for i in range(4)]
        for size in range(1, 5):
            for indices in combinations(range(4), size):
                assert determinant([[shift[i][j] for j in indices] for i in indices]) >= 0
    print("Order-four Fourier derivatives: combined gap >= 4 at all three frequencies")


def fano():
    triples = [(81,56,71), (63,88,57), (60,73,75), (64,84,60),
               (67,82,59), (51,68,89), (80,68,60)]
    rows = [{(i+j) % 7: w for j,w in zip((0,1,3), trip)} for i,trip in enumerate(triples)]
    assert all(sum(row.values()) == 208 for row in rows)
    assert all(sum(row.get(j,0) for row in rows) == 208 for j in range(7))
    assert all(len(a.keys() & b.keys()) <= 1 for a,b in combinations(rows,2))

    def optimum(k, required):
        @lru_cache(None)
        def rec(i, used):
            if i == len(rows):
                return 0
            best = None
            for size in range(k+1):
                for subset in combinations(rows[i],size):
                    if i == 2 and required is not None and (3 in subset) != required:
                        continue
                    if any(used[j] == k for j in subset):
                        continue
                    nxt = list(used)
                    for j in subset:
                        nxt[j] += 1
                    tail = rec(i+1, tuple(nxt))
                    if tail is not None:
                        value = sum(rows[i][j] for j in subset) + tail
                        best = value if best is None else max(best,value)
            return best
        return rec(0,(0,)*7)

    result = [[optimum(k,req) for req in (None,True,False)] for k in (1,2)]
    assert result == [[577,577,546],[1040,1029,1040]]
    print("Seven-point Fano capacities [unrestricted, required, forbidden]:", result)


if __name__ == "__main__":
    star_thresholds()
    phase_determinant()
    fourier_gap()
    fano()
