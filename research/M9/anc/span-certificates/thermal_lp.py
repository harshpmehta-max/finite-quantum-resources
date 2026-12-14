"""Forward/reverse conserving sector-path LP and a physical fresh-slot inner LP.
Solve numerically, then verify feasible primal and dual in rational arithmetic.
The forward objective is worst forced-word total variation (static tester).
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import gzip
import os
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

def words(t):
    return list(product(range(2), repeat=t))

class Model:
    def __init__(self):
        self.names = {}
        self.eq, self.le = [], []

    def var(self, key):
        if key not in self.names:
            self.names[key] = len(self.names)
        return self.names[key]

    def row(self, rows, terms, rhs):
        coeff = {}
        for i, x in terms:
            coeff[i] = coeff.get(i, 0) + x
        rows.append((coeff, rhs))

    def solve(self, obj, cap):
        n = len(self.names)
        def matrix(rows):
            ii, jj, vv = [], [], []
            for i, (co, _) in enumerate(rows):
                for j, v in co.items():
                    ii.append(i); jj.append(j); vv.append(float(v))
            return coo_matrix((vv,(ii,jj)),shape=(len(rows),n)).tocsr()
        c=np.zeros(n); c[obj]=1
        res=linprog(c, A_eq=matrix(self.eq), b_eq=[float(b) for _,b in self.eq],
                    A_ub=matrix(self.le), b_ub=[float(b) for _,b in self.le],
                    method='highs-ds')
        assert res.success, res.message
        def rat(x):
            if abs(x)<1e-11: return F(0)
            return F(float(x)).limit_denominator(cap)
        primal=list(map(rat,res.x))
        y=list(map(rat,res.eqlin.marginals))
        z=list(map(rat,res.ineqlin.marginals))
        lhs=[F(0)]*n
        dual=F(0)
        for rows,coeff in ((self.eq,y),(self.le,z)):
            for (row,b),v in zip(rows,coeff):
                if v:
                    dual+=b*v
                    for i, k in row.items(): lhs[i]+=k*v
        dual_ok=all(v<=0 for v in z) and all(v<=int(i==obj) for i,v in enumerate(lhs))
        def good(rows, eq):
            for row,b in rows:
                value=sum(k*primal[i] for i,k in row.items() if k and primal[i])
                if (eq and value!=b) or (not eq and value>b): return False
            return True
        primal_ok=min(primal)>=0 and good(self.eq,True) and good(self.le,False)
        path=os.environ.get('THERMAL_CERT_PREFIX')
        if path:
            def sparse(values):
                return {str(i):str(v) for i,v in enumerate(values) if v}
            record=dict(obj=obj,n=n,equalities=len(self.eq),inequalities=len(self.le))
            if dual_ok: record.update(y=sparse(y),z=sparse(z),dual=str(dual))
            if primal_ok: record.update(primal=sparse(primal),val=str(primal[obj]))
            name=Path(path+'_'+str(n)+'.json.gz')
            name.write_bytes(gzip.compress(json.dumps(record,sort_keys=True).encode(),mtime=0))
        return dict(estimate=float(res.fun),dual=str(dual) if dual_ok else None,
                    primal=str(primal[obj]) if primal_ok else None,
                    matched=bool(primal_ok and dual_ok and primal[obj]==dual),
                    variables=n)

def target(x,y,a):
    k=sum(i!=j for i,j in zip(x,y))
    return a**k*(1-a)**(len(x)-k)

def shell(t,N,a,ground_only=False,equilibrium=False,facets=(),hook=None):
    m=Model()
    p=[m.var(('p',h)) for h in range(N+1)]
    m.row(m.eq,[(v,1) for v in p],1)
    masses={}
    def walk(reverse,h0,h,x,y):
        if len(x)==t:
            if reverse:
                return m.var(('f',h,y[::-1],x[::-1]))
            leaf=m.var(('f',h0,x,y))
            masses.setdefault((x,y),[]).append(leaf)
            return leaf
        node=m.var(('r' if reverse else 's',h0,x,y)) if x else p[h0]
        for i in range(2):
            terms=[(node,-1)]
            for j in range(2):
                hh=h+i-j
                if 0<=hh<=N:
                    terms.append((walk(reverse,h0,hh,x+(i,),y+(j,)),1))
            m.row(m.eq,terms,0)
        return node
    for reverse in (False,True):
        for h in range(N+1): walk(reverse,h,h,(),())
    def branch(j,h,u,v,alpha,delta):
        x=alpha+v; y=u+delta
        initial=h-sum(alpha)+sum(u)
        return m.names.get(('f',initial,x,y))
    if equilibrium:
        for j in range(1,t):
            u=(0,)*j; v=(0,)*(t-j)
            for h in range(N+1):
                terms=[(p[h],-1)]
                for alpha in words(j):
                    for delta in words(t-j):
                        i=branch(j,h,u,v,alpha,delta)
                        if i is not None: terms.append((i,1))
                m.row(m.eq,terms,0)
    for h,coeff,cap_ in facets:
        m.row(m.le,[(p[h],-cap_)]+[(m.names[key],c) for key,c in coeff.items() if key in m.names],0)
    err=m.var('eps')
    for x in ([(0,)*t] if ground_only else words(t)):
        deficits=[]
        for y in words(t):
            d=m.var(('d',x,y)); deficits.append(d)
            m.row(m.le,[(v,-1) for v in masses.get((x,y),[])]+[(d,-1)],-target(x,y,a))
        m.row(m.le,[(v,1) for v in deficits]+[(err,-1)],0)
    if hook is not None:return hook(m,err)
    return m.solve(err,10**8)

def slots(t,N,a):
    # Conditional independent switches, a separate physical word ladder for each time.
    # Symmetrize over coordinate permutations so only sorted length tuples are needed.
    from itertools import combinations_with_replacement, permutations
    from math import comb
    m=Model(); cols=[]
    for nn in combinations_with_replacement(range(N+1),t):
        if sum(nn)>N: continue
        probs=[F(1)]
        for n in nn:
            f=F(n,n+1)
            probs=[(probs[k]*(1-f) if k<len(probs) else 0)+(probs[k-1]*f if k else 0)
                   for k in range(len(probs)+1)]
        cols.append((m.var(nn),probs))
    m.row(m.eq,[(v,1) for v,_ in cols],1)
    err=m.var('eps'); deficits=[]
    for k in range(t+1):
        d=m.var(('d',k)); deficits.append(d)
        m.row(m.le,[(v,-probs[k]) for v,probs in cols]+[(d,-1)],-comb(t,k)*a**k*(1-a)**(t-k))
    m.row(m.le,[(v,1) for v in deficits]+[(err,-1)],0)
    return m.solve(err,10**8)

if __name__=='__main__':
    t,N,p,q=map(int,sys.argv[1:5])
    print(json.dumps(dict(t=t,N=N,a=str(F(p,q)),outer=shell(t,N,F(p,q)),
                          physical=slots(t,N,F(p,q))),indent=2))
