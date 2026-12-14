from universal_support import *
import sys,json,gzip
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from flint import fmpz_mat,arb,acb
D0=Path(__file__).resolve().parent
sys.path.insert(0,str(D0/'basis/mn'))
from cert import coeffs
from sparse import solve

def face(S,case,tar):
    n=len(S);coords=sorted({key(minus(y,x)) for x,y in combinations(S,2)})
    look={v:i for i,v in enumerate(coords)}
    loc=[[(i,i,1) for i in range(n)]]+[[] for _ in range(2*len(coords))]
    for i,x in enumerate(S):
        for j,y in enumerate(S):
            if i==j:continue
            v=minus(y,x);k=key(v);a=look[k];s=1 if k==v else -1
            loc[1+2*a].append((i,j,1));loc[2+2*a].append((i,j,s*1j))
    _,h,H,_=tar
    c=[arb(0)]*len(loc);c[0]=h
    vs=[zero]+e
    for i,j in combinations(range(5),2):
        if H[i,j]==0:continue
        v=minus(vs[j],vs[i]);k=key(v);s=1 if k==v else -1;a=look[k]
        c[1+2*a]-=2*H[i,j].real;c[2+2*a]+=2*s*H[i,j].imag
    return SimpleNamespace(A=None,N=n,nv=len(loc),loc=loc,c=c,h=h)

def check(f,y,d):
    n=f.N; re=[[int(i==j)*d for j in range(n)] for i in range(n)];im=[[0]*n for _ in range(n)]
    for k,ls in enumerate(f.loc[1:]):
        for i,j,b in ls:
            re[i][j]+=int(complex(b).real)*y[k];im[i][j]+=int(complex(b).imag)*y[k]
    mat=[[re[i%n][j%n] if (i<n)==(j<n) else (-1 if i<n else 1)*im[i%n][j%n] for j in range(2*n)] for i in range(2*n)]
    for m in range(1,2*n+1):
        if fmpz_mat([r[:m] for r in mat[:m]]).det()<=0:return False
    return (f.h+sum(c*arb(v)/d for c,v in zip(f.c[1:],y)))<0

def run(case,k):
    S,keys=data(case,k);tar=coeffs(case);good=[];un=[]
    for i,s in enumerate(S):
        f=face(s,case,tar)
        val,x,status=solve(f,2000)
        d=2**32
        ok=False
        if val<-1.e-6:
            for j in (16,12,20,9):
                y=[round(z*d*(1-2**-j)) for z in x]
                if check(f,y,d):
                    ok=True;good.append([s,y]);break
        if not ok:un.append([s,float(val)])
    with gzip.open(D0/('support_'+case+str(k)+'.json.gz'),'wt') as fp:json.dump([good,un],fp)
    print(case,k,len(good),'certificates;',len(un),'survivors',sorted(round(z[1],8) for z in un)[:20],flush=True)
if __name__=='__main__':
    for case in ('trans','cyc'):run(case,int(sys.argv[1]))

