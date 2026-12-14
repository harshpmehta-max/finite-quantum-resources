"""Exact dyadic primal and linear SDP dual certificates, with integer principal-minor checks."""
from pathlib import Path
import json,math,sys
from fractions import Fraction
import numpy as np
import mpmath as mp
from weilmub import Field
from search_torus import ORDERS, params
ROOT=Path(__file__).resolve().parent
S=1<<36
H=1<<50
def roots(p):
    mp.iv.dps=65
    def approx(fun,j):
        v=fun(mp.iv.pi*2*j/p)*H
        z=int(v.a)
        assert v.a>=z-2 and v.b<=z+2
        return z
    return tuple([[approx(fun,j) for j in range(p)] for fun in (mp.iv.cos,mp.iv.sin)])
def trange(q,name):
    power,n=(2,q) if name=='sqrt' else (3,q) if name=='cbrt' else (1,int(name[1:]))
    d=1<<60
    value=n*d**power
    l,u=0,(q+1)*d
    while u-l>1:
        m=(u+l)//2
        if m**power<=value:l=m
        else:u=m
    return Fraction(l,d),Fraction(l if l**power==value else u,d)
def pos(A,B,shift=0):
    """Bareiss/Sylvester strictly positive principal minors over Gaussian integers."""
    R=[[int(x) for x in row] for row in A]
    I=[[int(x) for x in row] for row in B]
    n=len(R);prev=1
    for i in range(n):R[i][i]+=int(shift)
    for k in range(n):
        d=R[k][k];assert d>0,(k,d)
        for i in range(k+1,n):
            for j in range(k+1,i+1):
                v=d*R[i][j]-R[i][k]*R[j][k]-I[i][k]*I[j][k]
                w=d*I[i][j]-I[i][k]*R[j][k]+R[i][k]*I[j][k]
                R[i][j],I[i][j]=v//prev,w//prev
        prev=d
def rint(X):
    return np.rint(X*S).astype(np.int64)
def ints(x):
    return [int(v) for v in x]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def caps(F,pq,A,B,t1,Csn):
    q,p=F.q,F.p
    c,s=Csn
    target=Fraction(q-t1,q*(q+1))
    bound=Fraction(int(max(np.diag(A))),S)
    for basis in F.phase:
        for phases in basis.T:
            diff=(phases[None,:]-phases[:,None])%p
            ar=np.bincount(diff.ravel(),weights=A.ravel(),minlength=p).astype(np.int64)
            ai=np.bincount(diff.ravel(),weights=B.ravel(),minlength=p).astype(np.int64)
            x,y=ints(ar),ints(ai)
            z=dot(x,c)-dot(y,s)+2*(sum(map(abs,x))+sum(map(abs,y)))
            bound=max(bound,Fraction(z,q*H*S))
    assert bound<=target,(bound,target)
    return bound
def assemble(F,y,Csn):
    # lower-level coefficient aggregation uses exact sums < 2^53
    q,p=F.q,F.p;c,s=Csn; A=np.zeros((q,q),dtype=np.int64);B=A.copy()
    assert np.sum(y)<2**52
    for i in range(q):
        for j in range(i+1):
            delta=(F.phase[:,i,:]-F.phase[:,j,:])%p
            w=ints(np.bincount(delta.ravel(),weights=y[:-1].ravel(),minlength=p).astype(np.int64))
            A[i,j]=dot(w,c)//(q*H)+(int(y[-1,i]) if i==j else 0)
            B[i,j]=dot(w,s)//(q*H) if i!=j else 0
            A[j,i]=A[i,j];B[j,i]=-B[i,j]
    err=3*q+(3*int(np.sum(y))+H-1)//H
    return A,B,err
def pack(q,name,candidate,save=True):
    F=Field(q);V=F.mub();Q=V.conj().swapaxes(1,2)
    c,S0,L,ix=F.torus(V)
    tor=json.loads((ROOT/f'torus_{q}.json').read_text())
    full=json.loads((ROOT/f'full_{q}.json').read_text())
    choice0,source_name=candidate
    table=tor if choice0=='torus' else (full if choice0=='full' else json.loads((ROOT/f'combined_{q}.json').read_text()))
    row=table[source_name]
    t=row['t'];a=(t+1)/(q+1); t0,t1=trange(q,name)
    data=np.load(ROOT/f'{choice0}_{q}_{source_name}.npz')
    k=data['K']
    if choice0=='torus':
        flat=np.abs(Q@S0).reshape(-1,q)**2
        y=np.zeros(len(flat))
        for i,idx in enumerate(ix):
            cell=np.abs(flat-flat[idx]).max(axis=1)<1e-8
            y[cell]+=row['lin_cap_duals'][i]/np.sum(cell)
        y=y.reshape(q+1,q)
    else:y=data['y']
    k0=(k-t/q*np.eye(q))*(1-3e-7)
    A=rint(k0.real);B=rint(k0.imag)
    A[-1,-1]-=np.trace(A)
    boundlo=(S*t0/q).__floor__(); boundhi=(S*(1-t1/q)).__floor__()
    pos(A,B,boundlo); pos(-A,-B,boundhi)
    cSn=roots(F.p)
    over=caps(F,None,A,B,t1,cSn)
    y=rint(np.maximum(0,y))
    X,Y,err=assemble(F,y,cSn)
    C=((A-X)+1j*(B-Y))/S
    vv,U=np.linalg.eigh(C)
    tau=round(float(vv[::-1][int(t)])*S)
    z=(U*np.maximum(vv-tau/S,0))@U.conj().T
    Z=rint(z.real);W=rint(z.imag)
    Z+=np.eye(q,dtype=np.int64)*(err+3*q)
    pos(Z,W);pos(Z+X-A,W+Y-B,tau-err)
    norm=sum(int(x)**2 for x in A.ravel())+sum(int(x)**2 for x in B.ravel())
    low=t*t/q+norm/S**2
    bound=t*t/q+t*tau/S+a*int(np.sum(y))/S+int(np.trace(Z))/S
    fullup1=min(t,math.floor(t)+(t%1)**2)
    j=math.floor(t/a+1e-10)
    fullup2=(q+1)*(j*a*a+(t-j*a)**2)-t*t
    cup=min(fullup1,fullup2)
    eigen=np.linalg.eigvalsh((A+1j*B)/S)[::-1]+t/q
    records=dict(q=q,param=name,trace=t,source=row.get('origin',choice0),source_parameter=source_name,
                 purity=low,certified_lin_sdp_upper=bound,global_purity_upper=cup,
                 defect_ratio_feasible=1-low/t,defect_ratio_global_lower=max(0,1-cup/t),
                 spectrum=eigen.tolist(),exact_dyadic_purity_trace_term=str(Fraction(norm,S**2)),
                 dyadic_denominator=S,lin_dual_tau_offset_numerator=tau,lin_dual_traceZ_numerator=int(np.trace(Z)),
                 lin_dual_cap_sum_numerator=int(np.sum(y)),cap_bound_float=float(t1/q+over),cap=a,
                 witness_rank=q,minimum_eigenvalue=eigen[-1],maximum_eigenvalue=eigen[0],
                 unrounded_numerical_rank=int(np.sum(np.linalg.eigvalsh(k)>1e-5)),
                 antisymmetric_mass_ratio=float((t-np.trace(k[F.neg]).real)/(2*t)),
                 weil_generator_commutator=float(np.linalg.norm(V[c]@k-k@V[c])/np.linalg.norm(k)))
    # Exact, analytically diagonalized optimal solution on the parity branch overrides the witness.
    h=(q-1)//2
    if t>=h:
        u=(t-h)/(h+1);val=h+(h+1)*u*u
        records['parity_global_exact']=dict(purity=val, spectrum=[1.]*h+[u]*(h+1),rank=q if u else h,
                    linear_sdp_dual=val,normalized_defect=1-val/t)
    if save:np.savez_compressed(ROOT/f'cert_{q}_{name}.npz',A=A,B=B,y=y,Z=Z,W=W,tau=np.int64(tau))
    return records
def verify(q,name):
    F=Field(q);F.mub();t0,t1=trange(q,name);cSn=roots(F.p)
    d=np.load(ROOT/f'cert_{q}_{name}.npz')
    A,B,y,Z,W,tau=[d[k] for k in ('A','B','y','Z','W','tau')]
    assert np.all(A==A.T) and np.all(B==-B.T) and int(np.trace(A))==0
    assert np.all(Z==Z.T) and np.all(W==-W.T) and np.all(y>=0)
    assert max(np.abs(A).max(),np.abs(B).max())*q*q<2**52
    pos(A,B,math.floor(S*t0/q));pos(-A,-B,math.floor(S*(1-t1/q)))
    caps(F,None,A,B,t1,cSn)
    X,Y,err=assemble(F,y,cSn)
    pos(Z,W);pos(Z+X-A,W+Y-B,int(tau)-err)
    return Fraction(sum(int(x)**2 for x in A.flat)+sum(int(x)**2 for x in B.flat),S*S)
def main(make):
    res=[]
    for q in ORDERS:
        tor=json.loads((ROOT/f'torus_{q}.json').read_text());full=json.loads((ROOT/f'full_{q}.json').read_text())
        for name,t in params(q).items():
            if not make:
                val=verify(q,name);continue
            c=[]
            for typ,table in [('torus',tor),('full',full),('combined',json.loads((ROOT/f'combined_{q}.json').read_text()))]:
                for n,rr in table.items():
                    if abs(rr['t']-t)<1e-10:c.append((round(rr['purity'],10),-round(rr.get('lin_dual',1e99),8),typ,n))
            _,_,ty,nm=max(c);res.append(pack(q,name,(ty,nm)))
        print('certified',q,flush=True)
    if make:(ROOT/'mub_results.json').write_text(json.dumps(res,indent=1))
if __name__=='__main__':main('--build' in sys.argv)
