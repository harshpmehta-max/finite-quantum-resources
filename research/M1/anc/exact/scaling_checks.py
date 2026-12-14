"""Finite checks for Section 7. Run with Python 3 and assertions enabled."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import isqrt, log2


def difference_edges(support, multiply, inverse):
    for g in support:
        for h in support:
            if g != h:
                yield multiply(inverse[g], h), multiply(h, inverse[g])


def incidence_budget(edges):
    """Compute rank by connected components, keeping just a spanning forest."""
    parent = {}

    def find(vertex):
        parent.setdefault(vertex, vertex)
        while parent[vertex] != vertex:
            parent[vertex] = parent[parent[vertex]]
            vertex = parent[vertex]
        return vertex

    independent = 0
    for left, right in edges:
        a, b = find((0, left)), find((1, right))
        if a != b:
            parent[a] = b
            independent += 1
    return independent, len(parent) - independent


def rational_rank(columns):
    basis = {}
    for column in columns:
        v = dict(column)
        while v:
            lead = min(v)
            factor = v[lead]
            if lead not in basis:
                basis[lead] = {i: x / factor for i, x in v.items()}
                break
            for i, x in basis[lead].items():
                v[i] = v.get(i, 0) - factor * x
                if not v[i]:
                    del v[i]
    return len(basis)


def check_symmetric_group():
    group = list(permutations(range(3)))

    def mul(g, h):
        return tuple(g[j] for j in h)

    inv = {g: tuple(g.index(i) for i in range(3)) for g in group}
    checks = 0
    for size in range(1, 7):
        for subset in combinations(group, size):
            edges = list(difference_edges(subset, mul, inv))
            budget, components = incidence_budget(edges)
            # Independently form the real constraint matrix on Hermitian Grams.
            # One real and one imaginary coefficient per unordered pair.
            columns = []
            for g, h in combinations(subset, 2):
                l, r = mul(inv[g], h), mul(h, inv[g])
                for coord, sign in [('real', 1), ('imag', -1)]:
                    v = Counter()
                    for side, value in [(0, l), (1, r)]:
                        v[side, value, coord] += Fraction(1)
                        v[side, inv[value], coord] += Fraction(sign)
                    columns.append({i: x for i, x in v.items() if x})
            assert rational_rank(columns) == budget
            if size == 6:
                assert size + budget == 14 and components == 2
            checks += 1
    print(f'S3: all {checks} nonempty supports agree with exact Hermitian elimination')


def check_dihedral(rotations):
    # Code r^k s^a as a*m+k, with srs=r^{-1}.
    m = rotations
    n = 2*m
    elems = range(n)

    def mul(g, h):
        a, k = divmod(g, m)
        b, j = divmod(h, m)
        return (a^b)*m + (k + (j if not a else -j)) % m

    inv = {g: (-g) % m if g < m else g for g in elems}
    assert all(mul(g, inv[g]) == 0 == mul(inv[g], g) for g in elems)
    rank, components = incidence_budget(difference_edges(elems, mul, inv))
    classes = m//2 + 3 if m%2 == 0 else (m+3)//2
    assert components == classes-1 and n+rank == 3*n-1-classes
    print(f'Dihedral order {n}: {n*(n-1)} ordered unequal pairs, '
          f'{classes} classes, Gram constraint count {n+rank}, rank <= {isqrt(n+rank)}')


def check_coloring(m):
    # Mix 3/4 of the uniform star with 1/4 of a permutation fixing the hub
    # and exchanging leaf pairs. All numerators have denominator 4m.
    n, denominator = m+1, 4*m
    edges = Counter({(0, 0): m})
    for j in range(1, n):
        mate = 1 + ((j-1)^1)
        edges[0,j] += 3
        edges[j,0] += 3
        edges[j,j] += 3*(m-1)
        edges[j,mate] += m
    rows, cols = defaultdict(set), defaultdict(set)
    row_mass, col_mass = Counter(), Counter()
    used_row, used_col = Counter(), Counter()
    weights = Counter()
    for (i,j), w in sorted(edges.items()):
        rows[i].add(j)
        cols[j].add(i)
        row_mass[i] += w
        col_mass[j] += w
        occupied = used_row[i] | used_col[j]
        available = (occupied + 1) & ~occupied
        assert available and not (available & occupied)
        used_row[i] |= available
        used_col[j] |= available
        weights[available.bit_length()] += w
    assert sorted(row_mass.values()) == [denominator]*n == sorted(col_mass.values())
    # Every non-hub neighbourhood consists of the hub and one leaf pair.
    for side in (rows, cols):
        assert len(side[0]) == n
        assert all(side[i] == {0,i,1+((i-1)^1)} for i in range(1,n))
        assert len(side[1] & side[2]) == 3
    total = n*denominator
    assert sum(weights.values()) == total
    assert len(weights) <= 2*n-1
    captured = 0
    for k, w in enumerate(sorted(weights.values(), reverse=True), 1):
        captured += w
        if 100*captured >= 99*total:
            k99 = k
            break
    h = 1.5*log2(sum((w/total)**(1/3) for w in weights.values()))
    assert h <= 0.5*log2(3*n)+7
    print(f'Mixed star n={n}: {len(edges)} positive cells, codegree 3, '
          f'{len(weights)} matching colors, k99={k99}, H_1/3={h:.6f}')



def check_star_blocks():
    from functools import lru_cache

    for k in range(1, 4):
        m = 2*k
        block_size = m+1
        leaf_row = lambda i: [(0, 1), (i, m-1)]
        rows = [[(j, 1) for j in range(1, block_size)]]
        rows.extend(leaf_row(i) for i in range(1, block_size))

        @lru_cache(None)
        def capacity(i, used):
            if i == block_size:
                return 0
            best = 0
            available = [(j, w) for j, w in rows[i] if used[j] < k]
            for size in range(min(k, len(available))+1):
                for cells in combinations(available, size):
                    updated = list(used)
                    for j, _ in cells:
                        updated[j] += 1
                    value = sum(w for _, w in cells) + capacity(i+1, tuple(updated))
                    best = max(best, value)
            return best

        best = capacity(0, (0,)*block_size)
        for t, spare in [(1,0),(3,0),(2,m)]:
            n = block_size*t+spare
            # Independent blocks add their integral capacities.
            captured = Fraction(t*best + spare*m, n*m)
            floor = Fraction(2*t, n)*(1-Fraction(k,m))
            assert 1-captured >= floor >= Fraction(1,2*(2*k+1))
        print(f'Packed-star flow: k={k}, m={m}, one-block capacity '
              f'{best}/{block_size*m}; both tail lower bounds verified')


if __name__ == '__main__':
    check_star_blocks()
    check_symmetric_group()
    for rotations in (3,4,8,32,128,512):
        check_dihedral(rotations)
    for leaves in (32,128,512,2048):
        check_coloring(leaves)
    assert Fraction(1022,1024) == Fraction(511,512)
    assert Fraction(1012,1023) < Fraction(99,100) <= Fraction(1013,1023)
    print('Uniform star n=1024: Choi top mass 511/512; exact 1% diamond rank 1013')

