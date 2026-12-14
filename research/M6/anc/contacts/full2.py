"""Full cyclic SDP. Integer residual bounds certify each upper bound independently of SCS status."""
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
import scipy.sparse as ss
from screen import cases,HERE

def adj(w):return tuple(-i for i in w[::-1])
def red(w):
    a=[]
    for i in w:
        if a and a[-1]==-i:a.pop()
        else:a.append(i)
    return tuple(a)
def cyclic(w):
    w=red(w)
    while len(w)>1 and w[0]==-w[-1]:w=w[1:-1]
    return min((w[i:]+w[:i] for i in range(len(w))),default=())
def moment(w):
    a,b=cyclic(w),cyclic(adj(w))
    return (a,1) if a<=b else (b,-1)
W=[()]
for k in (1,2):W.extend(w for w in itertools.product((1,2,3,4,-1,-2,-3,-4),repeat=k) if red(w)==w)
N=len(W)
keys=sorted({moment(adj(a)+b)[0] for a in W for b in W})
idx={k:2*j-1 for j,k in enumerate(keys) if k}
nv=2*len(idx)
assert (N,nv)==(65,780)
# One (signed) coordinate per lower-triangle entry of realification.
entries=[]
for j in range(2*N):
    for i in range(j,2*N):
        k,s=moment(adj(W[i%N])+W[j%N])
        im=(i>=N)!=(j>=N)
        entries.append(((-2 if im else -1) if not k else idx[k]-1+im,s if im else 1,i,j))
t=np.array(entries)
ix=t[:,0]; sign=t[:,1]; ii=t[:,2]; jj=t[:,3]
scale=np.where(ii==jj,1,np.sqrt(2.))
has=ix>=0
A=ss.csc_matrix((-scale[has]*sign[has],(np.flatnonzero(has),ix[has])),shape=(len(t),nv))
b=(ix==-1)*scale

def functional(H):
    c=np.zeros(nv,dtype=int)
    for i,j in itertools.combinations(range(5),2):
        k,s=moment(adj(W[i])+W[j]);v=H[i,j]
        c[idx[k]-1]+=round(2*v.real);c[idx[k]]+=round(-2*s*v.imag)
    return c

def run(name,H,unit=1,fine=False):
    c=functional(H*unit)
    tol=1e-9 if fine else 2e-7
    import scs
    res=scs.solve(dict(A=A,b=b,c=-c.astype(float)/unit),dict(s=[2*N]),eps_abs=tol,eps_rel=tol,max_iters=6000 if fine else 2200,verbose=False)
    # Round a real Gram factor to integers, then repair every coefficient
    # mismatch by the universal full-L2 bound |Re/Im L(w)|<=1.
    P=np.zeros((2*N,2*N));P[ii,jj]=res["y"]/scale;P[jj,ii]=P[ii,jj]
    e,V=np.linalg.eigh(P)
    D=2**30 if fine else 2**22
    T=np.rint((V*np.sqrt(np.maximum(e,0)))*D).astype(np.int64)
    if fine:T=T.astype(object)
    else:assert 2*N*int(np.max(abs(T)))**2 < 2**61
    G=T@T.T
    weights=(G[ii,jj]*(1+(ii!=jj))*sign).astype(object)
    constant=int(sum(weights[ix==-1]))
    coeff=np.zeros(nv,dtype=object)
    np.add.at(coeff,ix[has],weights[has])
    err=sum(abs(coeff*unit+c.astype(object)*D**2))
    upper=Fr(constant*unit+int(err),D**2*unit)
    # Strict primal repair: round independent moments, shift by a multiple
    # of the free trace. Validate via an integer Gram and row residual.
    K=2**25
    x=np.rint(res["x"]*K).astype(np.int64)
    M=np.zeros_like(P,dtype=np.int64)
    M[ii[has],jj[has]]=sign[has]*x[ix[has]]
    M=M+np.tril(M,-1).T
    M+=K*np.eye(2*N,dtype=np.int64)
    shift=max(0,int(np.ceil(-np.linalg.eigvalsh(M)[0])))+100
    while True:
        test=M+(shift//2 if shift>200 and np.linalg.eigvalsh(M)[0]>-shift//2 else shift-50)*np.eye(2*N,dtype=np.int64)
        e,V=np.linalg.eigh(test)
        U=np.rint(V*np.sqrt(np.maximum(e,0))*256).astype(np.int64)
        rem=(M+shift*np.eye(2*N,dtype=np.int64))*65536-U@U.T
        if min(np.diag(rem)-np.sum(abs(rem),axis=1)+abs(np.diag(rem)))>0:break
        shift*=2
    lower=Fr(int(c.astype(object)@x),(K+shift)*unit)
    np.savez_compressed(HERE/(name+"_cert.npz"),T=T.astype(np.int64),x=x,U=U,shift=shift,D=D)
    return dict(status=res["info"]["status"],iterations=res["info"]["iter"],upper=str(upper),lower=str(lower),upper_float=float(upper),lower_float=float(lower),dual_residual_cost=float(Fr(int(err),D**2*unit)))

if __name__=="__main__":
    out={}
    for name,H in cases().items():
        if name=="circle":continue # algebraic coefficients; exact existing certificate
        out[name]=run(name,H)
        print(name,out[name],flush=True)
        (HERE/"full2.json").write_text(json.dumps(out,indent=2))
