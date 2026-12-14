from c5_poly import *
from c4_endpoint import sub
from push_face import StrikeFace
from flint import acb,arb,arb_mat,ctx
import scipy.linalg as la,numpy as np
def scalar(v,rho):
    pol=sp.Poly(v,r)
    return sum((arb(int(a.p))/int(a.q)*rho**n[0] for n,a in pol.terms()),arb(0))
def absolute(poly,rho):
    f=sp.Poly(poly,x,y);m,n=f.degree_list();dic=f.as_dict()
    # d(P dx/f+Q dy/f)=0, bidegree logarithmic derivative bounds.
    ms=[(i,j) for i in range(m) for j in range(n+1)];ns=[(i,j) for i in range(m+1) for j in range(n)]
    dic={k:scalar(v,rho) for k,v in dic.items()}
    A=arb_mat(4*m*n,len(ms)+len(ns))
    for l,(i,j) in enumerate(ms+ns):
        for (u,v),cf in dic.items():
            if l<len(ms):a,b,factor=i+u,j+v-1,j-v
            else:a,b,factor=i+u-1,j+v,u-i
            if factor:A[a*(2*n)+b,l]+=cf*factor
    a=np.array(A.tolist(),float);rr=list(map(int,la.qr(a.T,pivoting=True)[2][:A.ncols()-1]));cc=list(map(int,la.qr(a[rr],pivoting=True)[2][:len(rr)]))
    M=sub(A,rr,cc);P=np.array(M.tolist(),float);im=np.linalg.inv(P)
    # Approximate preconditioner reduces interval growth in determinant.
    pre=arb_mat([[arb(float(b)) for b in row] for row in im]);Z=pre*M
    err=max(sum(abs(Z[i,j]-int(i==j)) for j in range(Z.ncols())) for i in range(Z.nrows()))
    print('bidegree',m,n,'certified logarithmic matrix rank',len(rr),'preconditioned error',float(err));assert err<1
def run():
    f=StrikeFace('trans',list(range(5)));rho=f.r;print('rho',rho)
    poly=F.as_expr()
    absolute(poly.subs(z,0),rho)
    # Any pure z factor would divide every polynomial in z obtained by specialization.
    a=sp.Poly(poly.subs({x:0,y:0}),z);b=sp.Poly(poly.subs({x:1,y:2}),z)
    g=sp.resultant(a.as_expr(),b.as_expr(),z);v=scalar(g,rho);assert not v.contains(0);print('no content in z')
    for nm,rule in [('contact',{z:-y}),('ordinary',{z:0})]:
        ff=sp.Poly(poly.subs(rule),x,y);print(nm,'total',ff.total_degree(),'bidegree',ff.degree_list())
    pts=f.pts[1];print('finite cot contact',*[str((q.imag/(1-q.real))) for q in pts])
    assert all((a-b.conjugate()).contains(0) for a,b in zip(pts,pts[::-1]))
    # Normalization of the real contact and its projected Hessian.
    h=f.h;H=-f.H if hasattr(f,'H') else None
if __name__=='__main__':run()
