"""Exact rational verification of the 396-call five-port test.

The model and statistical argument are given in Paper II, Appendix F.
This checks the published sufficient budget, not its optimality.
"""

import json
from pathlib import Path
from fractions import Fraction as F
from math import comb, isqrt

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
    result=five_port_shots()
    allowed=[{1,2,4},{1,2,3},{2,5},{3,4},{1,5}]
    permutations=[(1,3,2,4,5),(4,1,2,3,5)]
    assert all(sorted(p)==list(range(1,6)) for p in permutations)
    assert all(p[i] in allowed[i] for p in permutations for i in range(5))
    assert permutations[0][0]==1 and permutations[1][0]!=1
    result["explicit_target"]={"permutation_columns_by_row":permutations,
        "weights":["3/4","1/4"],"flat_bath_dimension":4,
        "construction":"Controlled block diagonal with three first-permutation blocks and one second-permutation block"}
    result["arithmetic"]="Exact fractions; decimal output for readability"
    result["scope"]="Stationary independent calls; normalized flat bath of dimension at most two; ideal preparation/readout"
    text=json.dumps(result,indent=2)
    Path(__file__).with_name("five_port_results.json").write_text(text+"\n")
    print(text)
