"""Exact trace-normalized low-rank frames found by greedy torus support deletion."""
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from weilmub import Field
from search_torus import ORDERS,params
from certify import roots,trange,pos,H,dot,ints
ROOT=Path(__file__).resolve().parent
def find(L,t,a,initial):
    q=L.shape[1]
    def fit(keep):
        r=len(keep)
        if r<=t:return None
        sol=linprog(np.r_[np.zeros(r),-1.],A_ub=np.c_[L[:,keep],np.ones(len(L))],
                   b_ub=np.full(len(L),a),A_eq=[np.r_[np.ones(r),0]],b_eq=[t],
                   bounds=[(0,1-2e-5)]*r+[(None,None)],method='highs')
        return (sol.x[-1],sol.x[:-1]) if sol.success else None
    keep=np.arange(q)
    for h in range(int(np.ceil(t))+1,q):
        ix=np.sort(np.argsort(initial)[::-1][:h])
        s=fit(ix)
        if s and s[0]>2e-6:
            keep=ix; break
    while True:
        choices=[]
        for j in range(len(keep)):
            ix=np.delete(keep,j)
            sol=fit(ix)
            if sol is not None and sol[0]>2e-6:choices.append((sol[0],ix,sol[1]))
        if not choices:break
        slack,keep,w=max(choices,key=lambda z:z[0])
    slack,w=fit(keep)
    good=w>1e-9
    return keep[good],w[good],slack
def verify(F,Csn,t0,t1,U,V):
    q=F.q
    gram=U.T@U+V.T@V; imag=U.T@V-V.T@U; N=int(np.trace(gram))
    pos(gram,imag); pos(-gram,-imag,int(Fraction(N,1)/t1))
    M=U@U.T+V@V.T; I=V@U.T-U@V.T
    assert int(np.max(np.abs(M)))*q*q<2**52 and int(np.max(np.abs(I)))*q*q<2**52
    mx=Fraction(int(np.max(np.diag(M))),1);cs,sn=Csn
    for basis in F.phase:
        for ph in basis.T:
            dr=(ph[None,:]-ph[:,None])%F.p
            ar=ints(np.bincount(dr.ravel(),weights=M.ravel(),minlength=F.p))
            ai=ints(np.bincount(dr.ravel(),weights=I.ravel(),minlength=F.p))
            top=dot(ar,cs)-dot(ai,sn)+2*(sum(map(abs,ar))+sum(map(abs,ai)))
            mx=max(mx,Fraction(top,q*H))
    assert t1*mx/N<(t0+1)/(q+1)
    A=sum(int(x)**2 for x in gram.ravel())+sum(int(x)**2 for x in imag.ravel())
    return N,float(t1*mx/N),Fraction(A,N*N)
def main(build):
    res=[]
    for q in ORDERS:
        F=Field(q);F.mub();c,S,L,ix=F.torus(F.mub());cs=roots(F.p)
        for name,t in params(q).items():
            path=ROOT/f'rank_{q}_{name}.npz'
            if build:
                init=np.load(ROOT/f'torus_{q}_{name}.npz')['lam']
                use,w,slack=find(L,t,(t+1)/(q+1),init)
                B=S[:,use]*np.sqrt(w)[None,:]*(1<<20)
                U=np.rint(B.real).astype('int64');V=np.rint(B.imag).astype('int64')
                np.savez_compressed(path,U=U,V=V)
            else:
                d=np.load(path);U,V=d['U'],d['V']
            t0,t1=trange(q,name)
            N,mx,r=verify(F,cs,t0,t1,U,V)
            spec=np.linalg.eigvalsh((U+1j*V).conj().T@(U+1j*V))[::-1]*t/N
            res.append(dict(q=q,name=name,t=t,rank=U.shape[1],cap=(t+1)/(q+1),cap_upper=mx,
                         purity=t*t*float(r),purity_trace_squared_multiplier=str(r),positive_spectrum=spec.tolist(),gram_trace=N))
        print(q,[(x['name'],x['rank']) for x in res if x['q']==q],flush=True)
    if build:(ROOT/'rank_results.json').write_text(json.dumps(res,indent=1))
if __name__=='__main__':
    import sys
    main('--build' in sys.argv)
