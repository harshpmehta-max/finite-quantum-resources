"""Separate rational four-setting cut inequalities for t=3. Never a quantum sufficiency test."""
from itertools import permutations, product
import json
import sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from fractions import Fraction as F
from thermal_lp import shell, words
from pathlib import Path
import os

def approx(m,obj):
    def conv(rows):
        triples=[(i,j,float(v)) for i,(row,_) in enumerate(rows) for j,v in row.items() if v]
        i,j,v=zip(*triples)
        return coo_matrix((v,(i,j)),shape=(len(rows),len(m.names))).tocsr()
    c=np.zeros(len(m.names));c[obj]=1
    res=linprog(c,A_eq=conv(m.eq),b_eq=[float(b) for _,b in m.eq],
                A_ub=conv(m.le),b_ub=[float(b) for _,b in m.le],method='highs-ds')
    assert res.success
    return dict(zip(m.names,res.x)),res.fun

def inequality(t,spec):
    j,h,left,right,fb,assign=spec
    left=list(map(tuple,left));right=list(map(tuple,right))
    out={}
    for i,u in enumerate(left):
        for k,v in enumerate(right):
            c=1 if i==k==1 else -3
            for a in words(1):
                for b_idx,b in enumerate(words(t-1)):
                    if (a[0]^fb[i])==assign[k][b_idx]:continue
                    if j==1: U,V,A,B=u,v,a,b
                    else: U,V,A,B=v,u,b,a
                    key=('f',h-sum(A)+sum(U),A+V,U+B)
                    out[key]=out.get(key,0)+c
    return h,out,0

def separate(t,N,weights,known,limit=45):
    assert t==3
    excess=[]
    for j in (1,2):
        for h in range(N+1):
            P=np.zeros((2,4,2,4))
            for i,u in enumerate(words(1)):
                for k,v in enumerate(words(2)):
                    for ai,a in enumerate(words(1)):
                        for bi,b in enumerate(words(2)):
                            if j==1: U,V,A,B=u,v,a,b
                            else: U,V,A,B=v,u,b,a
                            P[i,k,ai,bi]=weights.get(('f',h-sum(A)+sum(U),A+V,U+B),0.)
            for l in ((0,1),(1,0)):
                for fb in ((0,0),(0,1)): # simultaneous complement does not change disagreements
                    for v0,v1 in permutations(range(4),2):
                        right=(v0,v1);score=0.;assign=[]
                        for k,v in enumerate(right):
                            vals=np.zeros((2,4))
                            for i,li in enumerate(l):
                                coeff=1 if i==k==1 else -3
                                for bo in range(2): vals[bo]+=coeff*P[li,v,1^bo^fb[i]]
                            chosen=np.argmax(vals,axis=0)
                            score+=float(vals[chosen,np.arange(4)].sum())
                            assign.append(tuple(map(int,chosen)))
                        if score<1e-9:continue
                        spec=(j,h,tuple(words(1)[i] for i in l),tuple(words(2)[i] for i in right),fb,tuple(assign))
                        if spec not in known:excess.append((score,spec))
    return [s for _,s in sorted(excess,reverse=True)[:limit]]

def run(N,a,steps=18):
    t=3; all_specs=[]; diagnostics=[]
    for _ in range(steps):
        cuts=[inequality(t,s) for s in all_specs]
        w,value=shell(t,N,a,equilibrium=True,facets=cuts,hook=approx)
        added=separate(t,N,w,set(all_specs))
        diagnostics.append([float(value),len(added)])
        if not added:break
        all_specs.extend(added)
    tag=f'cut_n{N}_a{a.numerator}-{a.denominator}'
    root=Path(__file__).resolve().parent
    os.environ['THERMAL_CERT_PREFIX']=str(root/'certificates'/tag)
    result=shell(t,N,a,equilibrium=True,facets=[inequality(t,s) for s in all_specs])
    os.environ.pop('THERMAL_CERT_PREFIX',None)
    return dict(N=N,t=t,a=str(a),tag=tag,exact=result,diagnostics=diagnostics,cuts=all_specs)

if __name__=='__main__':
    n,p,q=map(int,sys.argv[1:4]); path=Path(__file__).resolve().parent/f'cut_n{n}_a{p}-{q}.json'
    out=run(n,F(p,q));path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(json.dumps([out['exact'],len(out['cuts']),out['diagnostics']]))
