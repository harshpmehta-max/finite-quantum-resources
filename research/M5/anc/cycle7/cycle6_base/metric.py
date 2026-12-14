"""Inverse pair-Gram metric on canonically represented tensor coefficients."""
from functools import lru_cache
from itertools import permutations
from math import lcm
from fractions import Fraction as F
import numpy as np
import sympy as s
from permutation_floor import typ
@lru_cache(None)
def inverse_metric(m):
    ps=list(permutations(range(m)));cs=sorted(set(map(typ,ps)))
    idx={p:cs.index(typ(p)) for p in ps};ii=lambda a,b:idx[tuple(a[k] for k in b)]
    inv=[tuple(p.index(i) for i in range(m)) for p in ps]
    cls=np.array([[ii(a,b) for b in ps] for a in inv])
    D=np.array([3**len(k) for k in cs])[cls]
    # Solve the four Moore-Penrose identities through a central convolution kernel.
    # G^2 H=G and H in ran(G) impose the spectral inverse on nonzero eigenvalues.
    M=s.zeros(len(cs))
    for i,k in enumerate(cs):
        v=next(j for j,p in enumerate(ps) if typ(p)==k)
        for j,p in enumerate(ps):
            M[i,int(cls[j,v])]+=int(D[0,j])
    ident=s.Matrix([int(len(k)==m) for k in cs]);target=M*ident
    z=(M**3).gauss_jordan_solve(target)[0];z=z.xreplace({a:0 for a in z.free_symbols})
    h=M*z
    assert M**2*h==target and M**3*z==target
    den=lcm(*(int(q.q) for q in h))
    K=np.array([int(q*den) for q in h],dtype=object)[cls]
    return K,den
def metric_cost(m,ids,res,counts):
    K,d=inverse_metric(m);q=lcm(*counts.values())
    z=np.array([int(res[i])*(q//counts[i]) for i in ids],dtype=object)
    return F(3**m*int(z@(K@z)),d*q*q)
