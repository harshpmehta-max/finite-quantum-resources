"""Exact W22 certificates using integers and fractions; no floating point or external imports."""
from fractions import Fraction as F
from itertools import combinations


def transpose(a):
    return list(map(list, zip(*a)))


def matmul(a, b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]


def diag(values):
    return [[x if i == j else 0 for j in range(len(values))] for i,x in enumerate(values)]


def verify():
    rows = [{0:9,1:9,3:2}, {1:9,2:2,4:2,5:2,6:2,7:2,8:1},
            {0:9,2:2,9:2,10:2,11:2,12:2,13:1}, {0:2,4:18},
            {1:2,9:18}, {2:2,3:18}]
    pairs = [(5,2),(6,2),(7,2),(8,1),(10,2),(11,2),(12,2),(13,1)]
    rows += [{2:b, 14+k:20-b} for k,(_,b) in enumerate(pairs)]
    rows += [{14+k:b, t:20-b} for k,(t,b) in enumerate(pairs)]
    assert all(sum(row.values()) == 20 for row in rows)
    assert all(sum(row.get(j,0) for row in rows) == 20 for j in range(22))
    assert all(len(a.keys() & b.keys()) <= 1 for a,b in combinations(rows,2))
    above = [{j for j,w in row.items() if w>2} for row in rows]
    assert set.union(*above[:3]) == {0,1}
    assert all(above) and all(len(a|b) >= 2 for a,b in combinations(above,2))
    matching = [0,1,2,4,9,3] + list(range(14,22)) + [t for t,_ in pairs]
    assert sorted(matching) == list(range(22))
    assert min(row[j] for row,j in zip(rows,matching)) == 2
    assert min(rows[i][matching[i]] for i in range(3,22)) == 18
    s2 = F(9,80)
    # B = L T Q^{-1}, w = sqrt(2) Q^{-1} 1, rho = Q R Q/20.
    # Squared diagonal factors eliminate all radicals from the identities.
    t = [[1,1,0],[0,1,2],[1,0,2]]
    l2, q2 = [2,1,1], [1,1,6]
    gram = matmul(transpose(t), matmul(diag(l2), t))
    assert gram == [[q2[i]*(i == j)+2 for j in range(3)] for i in range(3)]
    for i in range(3):
        coeff2 = [s2*l2[i]*t[i][j]**2 / (q2[j]*F(rows[i][j],20))
                  for j in range(3) if j in rows[i]]
        assert sum(coeff2) == 1
    r = [[4,-3,-1],[-3,4,-1],[-1,-1,2]]
    assert all(sum(row)==0 for row in r)
    assert r == transpose(r) and all(r[i][j]<0 for i in range(3) for j in range(i))
    # R is a weighted graph Laplacian and R*1=0 gives rho*w=0.
    assert sum(q2[i]*r[i][i] for i in range(3)) == 20
    # Rowwise proportionality of sqrt(W)*(B rho) to the chosen coefficients.
    tr = matmul(t,r)
    for i in range(3):
        ratios = set()
        for j,w in rows[i].items():
            if j >= 3:
                continue  # Both extended top-block matrices are zero on these columns.
            numerator = F(w,20)*tr[i][j]*q2[j]
            if t[i][j]:
                ratios.add(numerator/t[i][j])
            else:
                assert numerator == 0
        assert len(ratios)==1
    assert 1-s2 == F(71,80) < 1-F(2,20)
    print("W22: bistochastic; C4-free; beta=1/10; min singular value squared=9/80")
    print("W22: primal density supported in the least singular subspace; residual overlaps vanish")
    print("Specified channel/comparator half-diamond distance = 71/80")


if __name__ == "__main__":
    verify()
