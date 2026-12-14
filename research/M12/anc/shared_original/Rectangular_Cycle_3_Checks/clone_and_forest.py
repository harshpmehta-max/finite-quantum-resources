"""Exact rational checks for clone padding, coarse-graining and the forest LP dual."""
from fractions import Fraction as F
from itertools import product


def parts(masses, dimension, scale):
    out = []
    unit = 1 / (scale * dimension)
    for index, mass in enumerate(masses):
        whole = int(mass // unit)
        out.extend((index, unit) for _ in range(whole))
        residue = mass - whole*unit
        if residue:
            out.append((index, residue))
    return out


def check(table, m_target, k_target):
    m, k = len(table), len(table[0])
    scale = 1 - F(m, m_target) - F(k, k_target)
    assert scale > 0
    rows = [sum(row) for row in table]
    cols = [sum(table[i][j] for i in range(m)) for j in range(k)]
    assert sum(rows) == sum(cols) == 1
    rc, cc = parts(rows, m_target, scale), parts(cols, k_target, scale)
    big = [[F() for _ in range(k_target)] for _ in range(m_target)]
    nr, nc = len(rc), len(cc)
    for u,(i,x) in enumerate(rc):
        for v,(j,y) in enumerate(cc):
            big[u][v] = scale * table[i][j]*x*y/(rows[i]*cols[j])
    for u in range(nr):
        extra = (F(1,m_target) - sum(big[u])) / (k_target-nc)
        assert extra >= 0
        for v in range(nc,k_target):
            big[u][v] = extra
    for v in range(nc):
        extra = (F(1,k_target)-sum(big[u][v] for u in range(nr))) / (m_target-nr)
        assert extra >= 0
        for u in range(nr,m_target):
            big[u][v] = extra
    for u in range(nr,m_target):
        extra = (F(1,m_target)-sum(big[u])) / (k_target-nc)
        assert extra >= 0
        for v in range(nc,k_target):
            big[u][v] = extra
    assert all(sum(row)==F(1,m_target) for row in big)
    assert all(sum(big[u][v] for u in range(m_target))==F(1,k_target) for v in range(k_target))
    folded = [[F() for _ in range(k)] for _ in range(m)]
    for u,(i,x) in enumerate(rc):
        for v,(j,y) in enumerate(cc):
            folded[i][j] += big[u][v]/scale
    assert folded == table
    print('clone',m,k,'target',m_target,k_target,'active',nr,nc,'mass',scale)


for table, dims in [([[F(3,8),F(1,8)],[F(0),F(1,2)]],(16,24)),
                    ([[F(1,101),F(0),F(97,101)],[F(0),F(2,101),F(1,101)]],(24,32)),
                    ([[F(1,4),F(),F()],[F(),F(1,4),F()],[F(),F(),F(1,2)]],(24,24))]:
    check(table,*dims)

for h in [2,4,8,16,32]:
    a=h.bit_length()-1
    log_sizes = [a]+[5*h+i for i in range(1,h+1)]
    dual = [a]+[v-a for v in log_sizes[1:]]
    assert all(dual[i]+dual[j]>=max(log_sizes[i],log_sizes[j])
               for i,j in product(range(h+1),repeat=2))
    weights=[F(1,2)]+[F(1,2*h)]*h
    assert 2*sum(p*x for p,x in zip(weights,dual))==F(sum(log_sizes[1:]),h)
    print('forest LP dual and objective verified at h =',h)

