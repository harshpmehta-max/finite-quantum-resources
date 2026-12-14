from pathlib import Path
import sys
from fractions import Fraction as F
from collections import Counter
from math import factorial,lcm
from itertools import permutations
from functools import lru_cache
import json
import numpy as np
import sympy as sp
HERE=Path(__file__).resolve().parent
BASE=HERE/'cycle4_base'
sys.path.insert(0,str(BASE))
from cone import diagrams,constraints,perms

@lru_cache(None)
def weingarten(k):
    ps=list(permutations(range(k)))
    def cycles(p):
        rem=set(range(k)); n=0
        while rem:
            j=next(iter(rem));n+=1
            while j in rem:rem.remove(j);j=p[j]
        return n
    mat=sp.Matrix([[3**cycles(tuple(q.index(y) for y in p)) for q in ps] for p in ps])
    # Only the identity row of the central generalized inverse is needed.
    inv=mat.inv() if k<=3 else mat.pinv()
    return ps,{p:F(inv[0,i]) for i,p in enumerate(ps)}
@lru_cache(None)
def haar(k,sw):
    m=k+int(sw);ps,w=weingarten(m);out=Counter()
    for p in ps:
        for r in ps:
            val=w[tuple(p.index(y) for y in r)]
            wires=[v for i in range(m) for v in (2*p[i],2*r[i]+1)]
            mapping=[];used=set()
            for i in range(2*k):
                v=wires[i]
                while v>=2*k:
                    used.add(v);v=wires[2*k+1-(v-2*k)]
                mapping.append(v)
            loops=0
            for v in range(2*k,2*m):
                if v in used:continue
                loops+=1
                while v not in used:
                    used.add(v);v=wires[2*k+1-(v-2*k)]
            out[tuple(mapping)]+=val*3**loops
    return out
def one(k,eta):
    a=haar(k,False);b=haar(k,True)
    # Haar E s = 1, E s^2 = 2 for s=sum bar(U_ij) U_ji.
    return {p:a[p]+4*(eta-1)*(b[p]-a[p]) for p in set(a)|set(b)}
def exact(maps,n,eta):
    tables=[one(i,eta) for i in range(4)];vs=[None]*n
    for sk,ids in maps.items():
        if all(vs[i] is not None for i in ids):continue
        pp=[i for i in range(2*len(sk)) if sk[i//2]%2]
        nn=[i for i in range(2*len(sk)) if not sk[i//2]%2]
        orig=[[i for i,v in enumerate(pp) if sk[v//2]//2==t] for t in range(2)]
        dest=[[i for i,v in enumerate(nn) if sk[v//2]//2==t] for t in range(2)]
        for p,ix in zip(perms(len(sk)),ids):
            if vs[ix] is not None:continue
            if any(sk[pp[i]//2]//2!=sk[nn[j]//2]//2 for i,j in enumerate(p)):vs[ix]=F(0);continue
            val=F(1)
            for t in range(2):
                key=tuple(dest[t].index(p[j]) for j in orig[t])
                val*=tables[len(key)//2].get(key,0)
            vs[ix]=val
    return vs
def integral_blocks(x,den):
    g=np.fromfile(BASE/'gram.bin',dtype=np.int32).reshape(-1,3)
    hs=json.loads((BASE/'highest.json').read_text())
    ar=np.zeros(sum(len(h)*(len(h)+1)//2 for h in hs),dtype=object);xx=np.array(x,dtype=object)
    for r in range(0,len(g),50000):
        i,j,k=g[r:r+50000].T;np.add.at(ar,i,xx[j]*k.astype(object))
    j=0
    for b in hs:
        m=len(b);ii,jj=np.triu_indices(m);a=np.empty((m,m),dtype=object)
        a[ii,jj]=a[jj,ii]=ar[j:j+len(ii)];j+=len(ii)
        yield a
def main():
    maps,n=diagrams();out=[]
    for eta in map(F,('2/5','11/25','12/25','99/200')):
        vs=exact(maps,n,eta);den=lcm(*(x.denominator for x in vs));x=[int(v*den) for v in vs]
        rows,b,cut=constraints(maps,probe_eta=eta)
        def dot(row):return F(sum(x[i]*k for i,k in row),den)
        nonzero=sum(dot(r)!=y for r,y in zip(rows,b));neg=[]
        for i,a in enumerate(integral_blocks(x,den)):
            for j in range(len(a)):
                if a[j,j]<0: neg.append([i,j,str(F(a[j,j],den))]);break
        out.append(dict(eta=str(eta),equalities=len(b),nonzero=nonzero,cap=str(dot(cut)),gram_negative_diagonal=neg))
        print(out[-1],flush=True); assert nonzero==0 and dot(cut)==3
    (HERE/'signed_records.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()

