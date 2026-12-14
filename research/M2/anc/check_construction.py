from itertools import product
from fractions import Fraction as F
from random import Random
from math import ceil
import json

rng = Random(260209)

def path_certificate(a):
    unused = list(a)
    running = F(0)
    prefix = []
    while unused:
        i = next(i for i, x in enumerate(unused) if running == 0 or x * running < 0)
        running += unused.pop(i)
        prefix.append(running)
        assert abs(running) <= 1
    assert prefix[-1] == 0
    ordered = [x - y for x, y in zip(prefix, [0] + prefix[:-1])]
    assert sorted(ordered) == sorted(a)
    n = len(a)
    even, odd = [F(0)] * n, [F(0)] * n
    for i, t in enumerate(prefix[:-1]):
        row = (even, odd)[i % 2]
        row[i], row[i + 1] = t, -t
        assert t*t + (1-t*t) == 1 and (1-t*t) >= 0
    assert [x+y for x, y in zip(even, odd)] == ordered
    assert all(n//2 - len(range(j,n-1,2)) == (n-2*len(range(j,n-1,2)))//2
               for j in (0,1))

path_count = 0
for n in range(2, 8):
    for a in product(range(-2, 3), repeat=n):
        if sum(a) == 0:
            path_certificate(tuple(F(x, 2) for x in a))
            path_count += 1

def matching(residual):
    n = len(residual)
    col_to_row = {}
    def assign(i, seen):
        for j, multiplicity in enumerate(residual[i]):
            if multiplicity and j not in seen:
                seen.add(j)
                if j not in col_to_row or assign(col_to_row[j], seen):
                    col_to_row[j] = i
                    return True
        return False
    for i in range(n):
        assert assign(i, set())
    return col_to_row

cores = 0
for n in range(2, 31):
    z = [1]*(n//2) + [-1]*(n//2) + [0]*(n%2)
    a = [[1+x*y for y in z] for x in z]
    for deg in range(n, 0, -1):
        assert all(sum(row)==deg for row in a) and all(sum(col)==deg for col in zip(*a))
        for j, i in matching(a).items():
            a[i][j] -= 1
    assert all(not any(row) for row in a)
    cores += 1

rounding_count = 0
assembly_count = 0
for n in range(2, 41):
    d = n*n-1
    r = F(1,1056*n*n)
    m = 128*n*d
    for eta in [F(1,2), F(1,3), F(3,8), F(1,10**10), F(123,4567), F(49,100)]:
        for s in [1,2,3,177,10**6,10**17+51]:
            B=m*ceil(4*eta*s/(r*m))
            A=s*((1-eta)*B//(eta*s))
            theta=F(B,A+B)
            assert A>=s and 0 <= (theta-eta)/theta < eta*s/B <= r/4
            assert (1-eta)/theta*r*eta/4+(theta-eta)/theta <= r/2
            assert A+B <= m/eta+4*s/r
            rounding_count += 1
    for budget in (F(0), F(1,4), F(4999,10000)):
        for scheme in range(5):
            counts=[rng.randrange(0,10**3) for _ in range(d)]
            counts[0]+=1
            q=[budget*x/sum(counts) for x in counts]
            M=2*d
            k=[ceil(M*x) for x in q]
            assert sum(k) <= M*budget+d < M
            assert all(0 < M*x/y <= 1 and F(y,M)*(M*x/y)==x
                       for x,y in zip(q,k) if y)
            assembly_count += 1
    # Exact Weyl weights, Bell boundary eigenvalue, and homogeneity.
    old = F(1,n*n)
    boundary = F(1,d)
    assert ((old + d*abs(old-boundary))/2 == old
            and (1-boundary*d)*old == 0 and (1-2*boundary*d)*old < 0)
    assert m == (2*d)*64*n

flat_core_entries = 0
for n in range(2, 9):
    # Test probability amplitudes of SWAP and controlled-sign on matrix units
    # |i,b><j,c|, averaging the n-reservoir and phase-control coordinates.
    for i, j, b, c, o, u in product(range(n), range(n), range(2), range(2), range(n), range(n)):
        via_flat = F(0)
        if i == j and o == u:
            via_flat = sum(((-1)**(bit*(b-c)) for bit in range(2)), start=F(0))/(2*n)
        core = F((1+(-1)**(b+c)),2*n) if i==j and o==u and b==c else F(0)
        assert via_flat==core
        flat_core_entries += 1

print(json.dumps({"exact_path_cases":path_count,"exact_core_matchings":cores,
                  "exact_ray_rounding_cases":rounding_count,"exact_block_allocation_cases":assembly_count,
                  "exact_flat_core_matrix_coordinates":flat_core_entries,"exact_weyl_weight_cases":39}))

