"""Reduced tracial moment spaces on signed rows; all acceptance arithmetic is integral."""
import itertools as it
from pathlib import Path
import numpy as np
import scipy.sparse as ss
from fractions import Fraction as F
D=Path(__file__).resolve().parent
def adj(w):return tuple(-v for v in reversed(w))
def red(w):
    r=[]
    for v in w:
        if r and r[-1]==-v:r.pop()
        else:r.append(v)
    return tuple(r)
def cyc(w):
    w=red(w)
    while len(w)>1 and w[0]==-w[-1]:w=w[1:-1]
    return min((w[k:]+w[:k] for k in range(len(w))),default=())
def moment(w):
    a,b=cyc(w),cyc(adj(w))
    return (a,1) if a<=b else (b,-1)
def rows(plus):
    gen=(1,2,3,4,-1,-2,-3,-4)
    w=[()]+[(i,) for i in gen]+[(i,j) for i in gen for j in gen if i!=-j]
    if plus:w.extend([(1,-2,3),(1,-2,4)])
    return w
edges=list(it.combinations(range(5),2))
def matrix(h):
    m=np.zeros((5,5),complex)
    for (i,j),z in zip(edges,h):m[i,j]=z;m[j,i]=z.conjugate()
    return m
class Model:
    def __init__(self,plus=False,sector=False):
        self.w=w=rows(plus)
        ch=lambda w:sum(1 if i>0 else -1 for i in w)
        groups=[[v for v in w if ch(v)==k] for k in range(-2,3)] if sector else [w]
        self.groups=groups
        keys=sorted({moment(adj(a)+b)[0] for block in groups for a in block for b in block})
        self.idx=idx={k:2*j-2 for j,k in enumerate(keys) if k}
        self.nv=2*len(idx)
        raw=[]
        for block in groups:
            n=len(block)
            for j in range(2*n):
                for i in range(j,2*n):
                    k,s=moment(adj(block[i%n])+block[j%n]);im=(i>=n)!=(j>=n)
                    raw.append(((-2 if im else -1) if not k else idx[k]+im,s if im else 1,i,j))
        self.ix,self.sign,self.ii,self.jj=np.array(raw).T
        ix=self.ix; ok=ix>=0
        self.scale=sf=np.where(self.ii==self.jj,1,np.sqrt(2.))
        self.A=ss.csc_matrix((-sf[ok]*self.sign[ok],(np.flatnonzero(ok),ix[ok])),shape=(len(ix),self.nv))
        self.b=(ix==-1)*sf
        self.cone=dict(s=[2*len(z) for z in groups])
    def objective(self,h):
        c=np.zeros(self.nv)
        for (i,j),z in zip(edges,h):
            if z==0:continue
            k,s=moment(adj(self.w[i])+self.w[j])
            c[self.idx[k]]+=2*z.real;c[self.idx[k]+1]-=2*z.imag*s
        return c
    def solve(self,h,iters=1100,tol=2e-6):
        import scs
        return scs.solve(dict(A=self.A,b=self.b,c=-self.objective(h)),self.cone,eps_rel=tol,eps_abs=tol,max_iters=iters,verbose=False)
    def moments(self,x):
        g=[]
        for i,j in edges:
            k,s=moment(adj(self.w[i])+self.w[j])
            if k not in self.idx:g.append(0);continue
            p=self.idx[k];g.append(x[p]+1j*s*x[p+1])
        return np.array(g)
    def factor(self,y,den=2**24):
        T=[];i0=0
        for block in self.groups:
            n=len(block)*2; size=n*(n+1)//2; sl=slice(i0,i0+size); i0+=size
            P=np.zeros((n,n));P[self.ii[sl],self.jj[sl]]=y[sl]/self.scale[sl]
            P[self.jj[sl],self.ii[sl]]=P[self.ii[sl],self.jj[sl]]
            ev,V=np.linalg.eigh(P)
            T.append(np.rint(V*np.sqrt(np.maximum(ev,0))*den).astype(np.int64))
        return T
    def upper(self,hnum,hden,T,den=2**24):
        c=np.rint(self.objective(hnum)).astype(np.int64)
        chunks=[];i0=0
        for t in T:
            n=len(t);size=n*(n+1)//2;sl=slice(i0,i0+size);i0+=size
            assert n*int(np.max(abs(t)))**2<2**63
            G=t@t.T;chunks.extend(G[self.ii[sl],self.jj[sl]].tolist())
        coeff=[0]*self.nv;const=0
        for g,i,s,k,l in zip(chunks,self.ix,self.sign,self.ii,self.jj):
            val=g*(1 if k==l else 2)*int(s)
            if i==-1:const+=val
            if i>=0:coeff[i]+=val
        err=sum(abs(v*hden+int(a)*den**2) for v,a in zip(coeff,c))
        return F(const*hden+err,hden*den**2)

