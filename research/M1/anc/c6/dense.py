"""Exact a posteriori existence certificate for prescribed real vector arrays. Separate discovery and replay."""
from pathlib import Path
HERE=Path(__file__).parent
import json, sys
from itertools import permutations, combinations
from fractions import Fraction as F
import numpy as np
Q=10**14
def masks(n):
    a=[sum(1<<((i+s)%7) for s in (1,2,4)) for i in range(7)]
    # Add every missing cell in a fixed order, independent of the Kraus coordinates.
    loc=sorted(((i,j) for i in range(7) for j in range(7) if not a[i]>>j&1),
               key=lambda p:((11*p[0]+17*p[1]+3*p[0]*p[1])%29,p))
    for i,j in loc[:n-21]:a[i]|=1<<j
    return a
def target(a,fano):
    per=[p for p in permutations(range(7)) if all(a[i]>>j&1 for i,j in enumerate(p))]
    m=[[0]*7 for _ in a];ts=0
    for p in per:
        d=1+sum((i+3)**2*(j+1)**3 for i,j in enumerate(p))%97;ts+=d
        for i,j in enumerate(p):m[i][j]+=d
    edges=[(i,j) for i in range(7) for j in range(7) if a[i]>>j&1]
    w=[F(m[i][j],ts)/20+F(19,20)*(F(int((j-i)%7 in (1,2,4)),3) if fano else int(per[0][i]==j)) for i,j in edges]
    assert all(w) and all(sum(v for (i,j),v in zip(edges,w) if i==k)==sum(v for (i,j),v in zip(edges,w) if j==k)==1 for k in range(7))
    eq=[[(z,z)] for z in range(len(edges))]
    for s in [0,1]:
        for i,j in combinations(range(7),2):
            pairs=[(z,v) for z,p in enumerate(edges) for v,r in enumerate(edges) if p[s]==i and r[s]==j and p[1-s]==r[1-s]]
            if pairs:eq.append(pairs)
    return eq,w+[F(0)]*(len(eq)-len(w)),len(edges)
def system(x,eq):
    a=np.zeros((len(eq),*x.shape),dtype=x.dtype);g=np.zeros(len(eq),dtype=x.dtype)
    for r,pairs in enumerate(eq):
        for i,j in pairs:
            g[r]+=x[i]@x[j];a[r,i]+=x[j];a[r,j]+=x[i]
    return a.reshape(len(eq),-1),g
def validate(a,ff,xi,bi):
    eq,target,n=globals()['target'](a,ff)
    A,g=system(np.array(xi,dtype=object),eq);B=np.array(bi,dtype=object)
    res=max(abs(F(z,Q**2)-w) for z,w in zip(g,target))
    err=F(max(np.sum(abs(A@B-Q**2*np.eye(len(eq),dtype=object)),axis=1)),Q**2)
    norm=F(max(np.sum(abs(B),axis=1)),Q)
    radius=max(2*res,F(1,Q**2))
    k=err+84*norm**2*radius
    assert k<F(1,2) and res+k*radius<=radius,(float(res),float(err),float(k))
    return [str(res),str(err),str(norm),str(k)]
def main():
    if '--verify' in sys.argv:
        for o in json.loads((HERE/'dense_cert.json').read_text()):
            assert validate(o['m'],o['f'],o['x'],o['b'])==o['bounds']
        return

if __name__=='__main__':
    assert '--verify' in sys.argv
    main()
