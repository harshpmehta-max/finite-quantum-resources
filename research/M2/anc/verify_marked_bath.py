"""Exact checks for the marked-bath and finite-shot construction. Python 3 and NumPy."""
import json
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, isqrt

import numpy as np


def icosahedral_seidel():
    return [[0 if i == j else 1 if 5 in (i, j) or (i-j) % 5 in (1, 4) else -1
             for j in range(6)] for i in range(6)]


def sign_surd(a, b):
    """Sign of a+b*sqrt(2) over exact integers."""
    if a >= 0 and b >= 0:
        return int(a != 0 or b != 0)
    if a <= 0 and b <= 0:
        return -1
    d = a*a - 2*b*b
    return ((d > 0) - (d < 0)) * ((a > 0) - (a < 0))


def seidel_checks():
    s = icosahedral_seidel()
    assert all(sum(s[i][h]*s[h][j] for h in range(6)) == 5*(i == j)
               for i in range(6) for j in range(6))
    pairs = [(i, j, s[i][j]) for i in range(6) for j in range(i+1, 6)]
    coeffs = [(2, 0), (0, 1), (0, 0), (0, -1), (-2, 0), (0, -1), (0, 0), (0, 1)]
    witness8 = (0, 0, 1, 2, 2, 1)
    def grid_value(z):
        terms = [(sign*a, sign*b) for i, j, sign in pairs
                 for a, b in [coeffs[(z[i]-z[j]) % 8]]]
        return tuple(map(sum, zip(*terms)))
    top = grid_value(witness8)
    assert top == (6, 4)
    for z in product(range(8), repeat=5):
        a, b = grid_value((0,)+z)
        assert sign_surd(top[0]-a, top[1]-b) >= 0

    witness6 = (1, 5, 5, 0, 1, 0)
    cos_twice = (2, 1, -1, -2, -1, 1)
    assert sum(t*cos_twice[(witness6[i]-witness6[j]) % 6] for i, j, t in pairs) == 12
    # Global sign does not affect the action on Gram matrices.
    symmetries = []
    for p in permutations(range(6)):
        signs = [1]+[s[p[0]][p[j]]*s[0][j] for j in range(1, 6)]
        if all(signs[i]*signs[j]*s[p[i]][p[j]] == s[i][j] for i, j, _ in pairs):
            symmetries.append(p)
    assert len(symmetries) == 60
    assert len({(p[0], p[1]) for p in symmetries}) == 30
    return {"octagon_exact": "6+4*sqrt(2)", "octagon_witness": witness8,
            "sixth_root_witness": witness6, "sixth_root_value": 12,
            "signed_permutations_mod_sign": len(symmetries), "ordered_pair_orbit": 30}


def ceildiv(x, y):
    return -(-x//y)


def lattice64_upper():
    """Exact integer upper bound for the 64-gon, followed by polygon inclusion."""
    m = 64
    scale = 10**46
    lo = hi = 0
    for _ in range(4): # m=4,8,16,32,64, using 2cos(theta/2)=sqrt(2+2cos(theta))
        lo, hi = isqrt((2*scale+lo)*scale), isqrt((2*scale+hi)*scale)+1
    cos_lo = lo
    cosine = [(2*scale, 2*scale), (lo, hi)]
    for j in range(1, m//4-1):
        a, b = cosine[j]
        c, d = cosine[j-1]
        cosine.append((lo*a//scale-d, ceildiv(hi*b, scale)-c))
    cosine.append((0, 0))
    unit = 10**9
    upper, lower = [], []
    for k in range(m):
        h = min(k, m-k)
        a, b = cosine[h] if h <= m//4 else (-cosine[m//2-h][1], -cosine[m//2-h][0])
        lower.append(a*unit//scale)
        upper.append(ceildiv(b*unit, scale))
    assert max(u-l for l,u in zip(lower,upper)) <= 2
    u = np.array(upper, dtype=np.int64)
    v = -np.array(lower, dtype=np.int64)
    i, j, k = np.ogrid[:m,:m,:m]
    base = u[i]+u[j]+u[k]+u[(i-j)%m]+v[(i-k)%m]+u[(j-k)%m]
    mx = max(int((base+v[(i-a)%m]+u[(i-b)%m]+v[(j-a)%m]+v[(j-b)%m]
                  +u[(k-a)%m]+v[(k-b)%m]+u[(a-b)%m]+u[a]+u[b]).max())
             for a, b in product(range(m), repeat=2))
    # cos(pi/64)^2 = (2+2*cos(2*pi/64))/4.
    scalar_upper = F(mx,unit) * F(4*scale,2*scale+cos_lo)
    rt_lo = F(isqrt(5*scale*scale),scale)
    rt_hi = rt_lo+F(1,scale)
    gap_lo = (1-scalar_upper/(6*rt_lo))/2
    gap_hi = (1-2/rt_hi)/2
    assert gap_lo > F(5195,100000)
    assert gap_hi < F(528,10000)
    return {"grid_size": m, "integer_grid_upper_scaled_by_1e9": mx,
            "phase_optimum_upper": float(scalar_upper),
            "half_diamond_lower": float(gap_lo), "half_diamond_upper": float(gap_hi)}


def sqrt_bounds(x, scale=10**20):
    root = isqrt(int(x*scale*scale))
    return F(root,scale), F(root+1,scale)


def bintail(n, lo, hi, t):
    return sum(comb(n,k)*t**k*(1-t)**(n-k) for k in range(lo,hi+1))


def five_port_shots():
    a, b, u = F(595,1000), F(890,1000), F(46,1000)
    g_hi = sqrt_bounds(2*u)[1]
    min_a = sqrt_bounds(2*a-1)[0]
    assert min_a > g_hi and 6*min_a > 2*g_hi
    for t in (a,b):
        a_lo, a_hi = sqrt_bounds(2*t-1)
        assert (2-2*t)*(a_lo-g_hi)-2*u*(a_hi+F(1,2)) > 0
        assert (2-2*t)*a_lo*(a_lo-g_hi)-u > 0
    n, m = 128, 67
    tails = (bintail(n,86,n,a), bintail(n,0,107,b), (1-u/5)**(5*m))
    power = bintail(n,86,107,F(3,4))
    assert max(tails) < F(45218,10**6)
    assert power > F(97451064,10**8)
    return {"shot_count":n+4*m,"null_upper_each_case":[float(x) for x in tails],
            "maximum_null_upper":float(max(tails)),"power":float(power)}


if __name__ == "__main__":
    print(json.dumps({"seidel": seidel_checks(), "seidel_gap": lattice64_upper(),
                      "five_port": five_port_shots()}, indent=2))
