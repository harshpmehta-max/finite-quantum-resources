"""Three-round inner LP with a common micro-permutation in each conserved shell."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,sys,os
from thermal_lp import Model,words,target

def physical(N,a,hook=None):
    m=Model(); profiles=[m.var(('p',h)) for h in range(N+1)];m.row(m.eq,[(v,1) for v in profiles],1)
    def valid_l(h,L): return all(0<=h+y-L[y]<=N for y in (0,1))
    def valid_r(h,R): return all(0<=h+x-R[x]<=N for x in (0,1))
    LL=[(h,L) for h in range(N+1) for L in words(2) if valid_l(h,L)]
    RR=[(h,R) for h in range(N+1) for R in words(2) if valid_r(h,R)]
    l={(h,L):m.var(('L',h,L)) for h,L in LL}
    r={(h,R):m.var(('R',h,R)) for h,R in RR}
    for h in range(N+1):
        for bank in (l,r):
            m.row(m.eq,[(v,1) for (b,_),v in bank.items() if b==h]+[(profiles[h],-1)],0)
        for x in range(2):
            m.row(m.eq,[(v,1) for (b,L),v in l.items() for y in (0,1) if L[y]==x and b+y-x==h]+[(profiles[h],-1)],0)
        for y in range(2):
            m.row(m.eq,[(v,1) for (b,R),v in r.items() for x in (0,1) if R[x]==y and b+x-y==h]+[(profiles[h],-1)],0)
    records={};incoming={};outgoing={}
    for h,L in LL:
        for x,y in product(range(2),repeat=2):
            j=h+x-y
            for hh,R in RR:
                if j!=hh:continue
                v=m.var(('T',h,L,x,y,R))
                incoming.setdefault((h,L,x),[]).append(v);outgoing.setdefault((j,R,y),[]).append(v)
                for u,w in product(range(2),repeat=2):
                    key=((L[u],x,w),(u,y,R[w]))
                    records.setdefault(key,[]).append(v)
    for h,L in LL:
        for x in range(2):m.row(m.eq,[(v,1) for v in incoming.get((h,L,x),[])]+[(l[h,L],-1)],0)
    for h,R in RR:
        for y in range(2):m.row(m.eq,[(v,1) for v in outgoing.get((h,R,y),[])]+[(r[h,R],-1)],0)
    err=m.var('eps')
    for x in words(3):
        ds=[]
        for y in words(3):
            d=m.var(('d',x,y));ds.append(d)
            m.row(m.le,[(v,-1) for v in records.get((x,y),[])]+[(d,-1)],-target(x,y,a))
        m.row(m.le,[(d,1) for d in ds]+[(err,-1)],0)
    if hook:return hook(m,err)
    return m.solve(err,10**8)

if __name__=='__main__':
    n,p,q=map(int,sys.argv[1:4]);root=Path(__file__).resolve().parent
    tag=f'transducer_n{n}_a{p}-{q}'
    os.environ['THERMAL_CERT_PREFIX']=str(root/'certificates'/tag)
    res=physical(n,F(p,q));z=dict(t=3,N=n,a=str(F(p,q)),exact=res,tag=tag)
    (root/(tag+'.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(z))
