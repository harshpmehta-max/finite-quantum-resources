"""Exact coefficient folding, interval positivity and rank tests for the two boundary faces."""
from pathlib import Path
from fractions import Fraction as F
from itertools import product, combinations
from math import lcm
import numpy as np
import sympy as sp
from flint import arb,acb,acb_mat,arb_mat,nmod_mat,ctx
import json
ctx.prec=160
D=Path(__file__).resolve().parent
def adj(w):return tuple(-v for v in w[::-1])
def cyc(w):
    t=[]
    for a in w:
        if t and t[-1]==-a:t.pop()
        else:t.append(a)
    while len(t)>1 and t[0]==-t[-1]:t=t[1:-1]
    return min(tuple(t[i:]+t[:i]) for i in range(len(t))) if t else ()
def key(w):
    a,b=cyc(w),cyc(adj(w));return (a,1) if a<=b else (b,-1)
def ex(w):return tuple(w.count(i)-w.count(-i) for i in range(1,5))
GG=(1,2,3,4,-1,-2,-3,-4);W=[()]+[(i,) for i in GG]+[(i,j) for i in GG for j in GG if i!=-j]
def jetrows(es,flat):
    if not flat:
        g=(3+4*sp.I)/5;p=np.array([1,-1,0,0])
        return sp.Matrix([[1]*len(es),list(map(int,es@np.array([1,-1,1,-1]))),*[[sp.expand_complex(g**int(q)) for q in es@np.roll(p,j)] for j in range(4)]])
    rows=[np.ones(len(es),dtype=int),es[:,0]-es[:,2],es[:,1]-es[:,3]]
    for s in [1,-1]:
        a=es@np.array([1,s,-1,-s]);b=es@np.array([-2*s,2*s,-2*s,2*s]);rows.append(-a*a+1j*b)
    return sp.Matrix([[int(complex(v).real)+sp.I*int(complex(v).imag) for v in row] for row in rows])
def direct(flat, inside=False, right=False):
    name='c8_flatwall50' if flat else ('c8_right50' if right else 'c8_inside50' if inside else 'c8_wall50');dat=json.loads((D/(name+'.json')).read_text());ids=dat['active'];ws=[W[i] for i in ids]
    assert len(ws)==50 and all(0<=ex(w)[3]<=1 for w in ws)
    es=np.array([ex(w) for w in ws])
    if inside or right:
        h=(12+5*sp.I)/13;g=(3+4*sp.I)/5
        z=[g*h,sp.conjugate(g*h),sp.conjugate(h),h];rows=[[1]*len(ws)]
        if right:
            z=[sp.I,-sp.I,(4-3*sp.I)/5,(4+3*sp.I)/5]
            rows+=list([es@np.array([1,0,-1,0]),es@np.array([0,1,0,-1])])
        for j in range(4):
            zz=z[j:]+z[:j];rows.append([sp.expand_complex(sp.prod(t**int(a) for t,a in zip(zz,y))) for y in es])
        J=sp.Matrix(rows)
    else:J=jetrows(es,flat)
    T=sp.Matrix.hstack(*J.nullspace());td=dat['basis_den'];Ti=T*td
    def arr(Z):return np.vectorize(int,otypes=[object])(np.array(Z).astype(object))
    tr,ti=arr(Ti.applyfunc(sp.re)),arr(Ti.applyfunc(sp.im))
    assert Ti==sp.Matrix(tr)+sp.I*sp.Matrix(ti)
    e=T.cols
    ind=[(i,i,0) for i in range(e)]+[(i,j,t) for i in range(e) for j in range(i+1,e) for t in (0,1)]
    v=list(map(F,dat['coords']));den=lcm(*(q.denominator for q in v));assert len(v)==len(ind)
    a=np.zeros((e,e),object);b=a.copy();S=acb_mat(e,e)
    for (i,j,k),q in zip(ind,v):
        val=q.numerator*(den//q.denominator);x=arb(q.numerator)/q.denominator
        if k:b[i,j]=val;b[j,i]=-val;S[i,j]+=acb(0,x)
        else:a[i,j]=val;a[j,i]=val;S[i,j]+=acb(x)
        S[j,i]=S[i,j].conjugate()
    bound=max(sum(abs(a[i,j])+abs(b[i,j]) for j in range(e)) for i in range(e))
    assert bound<100*den
    for i in range(e):S[i,i]-=arb(1)/10**10
    for j in range(e):
        assert S[j,j].real>0
        for k in range(j+1,e):
            for i in range(j+1,e):S[k,i]-=S[k,j]*S[j,i]/S[j,j]
    real0=tr@a-ti@b;imag0=tr@b+ti@a
    qr=real0@tr.T+imag0@ti.T;qi=imag0@tr.T-real0@ti.T;den*=td**2
    allkeys=sorted({key(adj(x)+y)[0] for x in ws for y in ws}-{()});kix={k:1+2*j for j,k in enumerate(allkeys)}
    nv=1+2*len(allkeys);got=[0]*nv
    for i,x in enumerate(ws):
        for j,y in enumerate(ws):
            k,s=key(adj(x)+y)
            if k:got[kix[k]]+=qr[i,j];got[kix[k]+1]+=s*qi[i,j]
            else:got[0]+=qr[i,j]
    A,B,C,E=(4,1,2,2) if flat else (tuple(map(sp.Rational,['3146/4617','131/342','653/722','1'])) if inside else (3,1,1,4))
    if right:A,B,C,E=sp.Rational(4,3),1,5,2
    U=sp.Matrix([[sp.I**(-m*j) for j in range(4)] for m in range(4)]);H=sp.zeros(5)
    for j in range(1,5):H[0,j]=H[j,0]=A
    H[1:,1:]=-U.H*sp.diag(A+B,0,C,E)*U/4
    for i in range(5):H[i,i]=0
    tar=[F(0)]*nv;tar[0]=F(sum(H))
    for i,j in combinations(range(5),2):
        k,s=key(adj(W[i])+W[j]);tar[kix[k]]-=F(2*sp.re(H[i,j]));tar[kix[k]+1]+=F(2*s*sp.im(H[i,j]))
    assert all(F(x,den)==y for x,y in zip(got,tar))
    print(name,'rank',e,'score',tar[0],'all',nv,'coefficients verified',flush=True)
    return ws, kix, allkeys, J, T, np.asarray(tr,dtype=np.int64),np.asarray(ti,dtype=np.int64),ind,dat
def continuation():
    ws,ix,keys,J,T,tr,ti,ind,dat=direct(False);N=len(ws);nv=1+2*len(keys);nr=dat['map_rank'];assert (nv,nr)==(649,619)
    prime=1009;I=int(sp.sqrt_mod(-1,prime));pows=np.array([int((3+4*I)*pow(5,-1,prime)%prime),int((3-4*I)*pow(5,-1,prime)%prime),1,1])
    es=[(0,0,0,0)]+[ex(k) for k in keys for _ in [0,1]];ds=np.array(es);masks=[np.ones(4,dtype=int)]+[np.roll(pows,j) for j in range(4)]
    jets=[]
    def jr(p,dirs):
        row=[]
        for i,l in enumerate(ds):
            t=np.prod([pow(int(x),int(a),prime) for x,a in zip(p,l)],dtype=object)%prime
            z=(int(t)*pow(I,len(dirs),prime))%prime;zz=(pow(int(t),-1,prime)*pow(-I,len(dirs),prime))%prime
            fact=np.prod([sum(a*b for a,b in zip(l,y)) for y in dirs],dtype=object)
            row.append(int(fact*((z+zz)*pow(2,-1,prime) if i==0 or i%2 else (z-zz)*pow(2*I,-1,prime)))%prime)
        return row
    ey=np.eye(4,dtype=int);h=[1,-1,1,-1]
    for p in masks:
        jets.append(jr(p,[]));jets.extend(jr(p,[v]) for v in ey)
    jets.extend(jr(masks[0],[h,v]) for v in ey);jets.append(jr(masks[0],[h,h,h]))
    assert nmod_mat(jets,prime).rank()==30
    # Coefficient map in free Hermitian coordinates at the rational parameter.
    U=tr+1j*ti
    def column(i,j,t):
        q=np.outer(U[:,i],U[:,j].conjugate())*(1j if t else 1)
        if i!=j:q=q+q.conj().T
        return q
    rr=dat['rows'];cc=dat['cols'];L=[]
    kr=np.zeros((50,50),int);sign=kr.copy()
    for i,x in enumerate(ws):
        for j,y in enumerate(ws):
            k,s=key(adj(x)+y);kr[i,j]=ix.get(k,0);sign[i,j]=s*int(bool(k))
    for k in cc:
        Q=column(*ind[k]);col=np.bincount(kr.ravel(),weights=Q.real.ravel(),minlength=nv)+np.bincount((kr+1).ravel(),weights=(Q.imag*sign).ravel(),minlength=nv)
        assert max(abs(col))<2**48 and np.array_equal(col,np.rint(col));L.append(np.rint(col[rr]).astype(np.int64))
    M=np.array(L).T;assert nmod_mat((M%prime).tolist(),prime).rank()==nr or nmod_mat((M%1013).tolist(),1013).rank()==nr
    # Verify a floating inverse proposal with an integer fixed-point residual. Scaling by td^2 restores T.
    td=dat['basis_den'];from scipy.linalg import inv
    V=inv(M.astype(float)/float(td)**2);grid=2**36
    Y=np.rint(V*grid).astype('int64');rmax=int(abs(Y).max());mmax=int(abs(M).max());assert rmax<2**50 and mmax<2**40
    # Base 2^12 limbs keep matrix products and row sums exact in machine integers.
    def parts(A):
        a=abs(A);sg=np.sign(A);out=[]
        while np.any(a):
            out.append(sg*(a%4096));a=a//4096
        return out
    accum={}
    for i,Yi in enumerate(parts(Y)):
        for j,Mj in enumerate(parts(M)):
            k=i+j
            product=Yi@Mj
            accum[k]=product if k not in accum else accum[k]+product
    R=np.zeros(M.shape,dtype=object)
    for k,part in accum.items():R+=part.astype(object)*(4096**k)
    den=grid*td**2;R-=np.eye(nr,dtype=int).astype(object)*den
    err=max(np.sum(abs(R),axis=1));assert 2*err<den
    K=2*max(np.sum(abs(Y.astype(object)),axis=1))//grid+2
    piv=J.rref()[1];ji=J[:,piv].inv();u=max(sum(abs(sp.re(q))+abs(sp.im(q)) for q in ji.row(j)) for j in range(6))
    tb=max(sum(abs(sp.re(q))+abs(sp.im(q)) for q in T.row(j)) for j in range(50))
    print('jets 30, selected minor 619, inverse infinity bound',K,'kernel pivot inverse',u,'kernel bound',tb,flush=True)
    assert K<10**7 and u<1000 and tb<1000
if __name__=='__main__':continuation();direct(True);direct(False,True);direct(False,right=True)

