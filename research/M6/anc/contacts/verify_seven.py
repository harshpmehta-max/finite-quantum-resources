"""A posteriori exact rank, coefficient-repair and positivity verifier. No SDP solver."""
from fractions import Fraction as F
from math import isqrt
from margin import *
from seven import jets,modrank
from scipy.sparse import csr_matrix

def inv(A):
    n=len(A);a=[[F(int(x)) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        pivot=next(i for i in range(j,n) if a[i][j]);a[j],a[pivot]=a[pivot],a[j]
        d=a[j][j];a[j]=[x/d for x in a[j]]
        for i in range(n):
            if i!=j:
                t=a[i][j];a[i]=[x-t*y for x,y in zip(a[i],a[j])]
    return np.array([r[n:] for r in a],dtype=object)

def iround(A):return np.rint(A).astype(np.int64)
def rd(A,s):return np.array([[round(v*s) for v in row] for row in A],dtype=np.int64)
def idisk(A):
    return int(min(np.diag(A)*2-np.sum(abs(A),axis=1)))
def psdlower(A,D,offset):
    # A is an integer real symmetric matrix with denominator D^2.
    V=np.linalg.cholesky(A.astype(float)/D**2-offset*np.eye(len(A)))
    L=iround(V*D)
    assert int(abs(L).max())**2*len(A)<2**62
    residual=A-L@L.T
    return F(idisk(residual),D**2)

def verify():
    Z=contacts()
    E0=evals(Z)*625
    E=iround(E0.real).astype(object);I=iround(E0.imag).astype(object)
    assert np.max(abs(E0-E.astype(float)-1j*I.astype(float)))<1e-9
    # Coordinates of Z have denominator five, anchored phases denominator 25.
    # This rounding recovers exact word values; cross-check input using integer products below.
    zn=iround(5*Z.real)+1j*iround(5*Z.imag)
    zn=zn*zn[:,:1].conj()
    def wval(w):
        a=np.ones(len(Z),complex)
        for l in w:a*=zn[:,abs(l)] if l>0 else zn[:,-l].conj()
        return a*25**(2-len(w))
    assert np.array_equal(np.array([wval(w) for w in W]).T,E.astype(float)+1j*I.astype(float))
    assert np.all(I@E.T==E@I.T)
    B=inv(E@E.T+I@I.T)
    pr=np.eye(N,dtype=int).astype(object)-E.T@B@E-I.T@B@I
    pi=I.T@B@E-E.T@B@I
    # Hermite coefficient rows at those rational characters. No numerical rank premise.
    J=np.zeros((35,781),np.int64);den=25**4
    for a in range(7):
        J[5*a,0]=den
        for k in keys[1:]:
            v=1+0j
            for l in k:v*=zn[a,abs(l)] if l>0 else zn[a,-l].conj()
            v*=25**(4-len(k))
            J[5*a,idx[k]:idx[k]+2]=[int(v.real),int(v.imag)]
            for j in range(1,5):
                d=1j*(k.count(j)-k.count(-j))*v
                J[5*a+j,idx[k]:idx[k]+2]=[int(d.real),int(d.imag)]
    target=np.r_[42,-functional(model()*4)]
    assert np.all(J@target==0) and modrank(J)==35
    assert modrank(iround(25*jets(Z)))==20
    assert modrank(iround(25*jets(Z)[::5]))==7
    # Exact dyadic frame approximation. Each matrix coefficient class is disjoint
    # in the real Frobenius product. Its squared norm is at most 65 (checked).
    M=operators();norm2=int(np.max(np.sum(abs(M)**2,axis=(1,2))))
    flat=csr_matrix(M.reshape(781,-1).conj())
    D=2**18
    p=rd(pr,D)+1j*rd(pi,D)
    nnz=max(np.count_nonzero(m) for m in M)
    assert 4*nnz**2*(D+1)**2<2**53
    # All intermediate integer operations in these binary64 products are exact
    # by the preceding bound, including partial sums.
    S=iround((flat@(p@M@p).reshape(781,-1).T).real)
    jd=iround(J.astype(float)*D/den)
    assert np.max(abs(jd*den-J*D))*2<=den
    S+=jd.T@jd
    lb=psdlower(S,D,.15)
    # Bound frame and jet errors by spectral norms. Projection error <=65/D,
    # jet error <=sqrt(35*781)/(2D). Bound ||J|| by Frobenius norm.
    normJ=isqrt(int(np.sum(J.astype(object)**2)))//den+1
    ep=F(65,D);ej=F(83,D)
    sigma2=lb-norm2*ep*(2+ep)-ej*(2*normJ+ej)
    assert sigma2>F(1,100)
    opt="--optimize" in sys.argv
    X=np.load(HERE/("seven_opt.npz" if opt else "seven_gram.npz"))["X"]
    h=2**40 if opt else 2**30
    xr=iround(h*(X.real+X.real.T)/2);xi=iround(h*(X.imag-X.imag.T)/2)
    x=(xr+1j*xi)/h
    # Check positivity on the true contact annihilator. Add I-P on the complement.
    if opt:D=2**22
    pd=rd(pr,D)+1j*rd(pi,D)
    m=x+np.eye(N)-pd/D
    real=np.block([[m.real,-m.imag],[m.imag,m.real]])
    gram_floor=psdlower(iround(real*D**2),D,.00744 if opt else .0035)-F(65,D)-F(130,D**2)
    assert gram_floor>F(3,1000)
    # Exact high-precision dyadic projected coefficient residual.
    pp=rd(pr,h).astype(object);pp_i=rd(pi,h).astype(object)
    u=pp@xr-pp_i@xi;v=pp@xi+pp_i@xr
    tr=u@pp-v@pp_i;ti=v@pp+u@pp_i
    coeff=[]
    for m in M:
        i,j=np.nonzero(m);mr=iround(m[i,j].real).astype(object);mi=iround(m[i,j].imag).astype(object)
        coeff.append(sum(mr*tr[i,j]+mi*ti[i,j]))
    er=np.array(coeff,dtype=object)-target.astype(object)*h**3
    E0=F(isqrt(sum(int(n)**2 for n in er))+1,h**3)
    nx=F(isqrt(sum(int(n)**2 for n in xr.flat)+sum(int(n)**2 for n in xi.flat))+1,h)
    ep2=F(65,h)
    error=E0+(isqrt(norm2)+1)*nx*ep2*(2+ep2)
    # Smallest singular value of coefficient map on ker J > 1/10.
    floor=gram_floor-10*error
    assert floor>F(1,400)
    print("rank 746; frame lower",float(sigma2),"initial floor",float(gram_floor),"coefficient repair bound",float(10*error),"certified floor",float(floor),"normalized",float(floor/42))
    if opt:
        # Rational dual direction on the exact annihilator. A rational ambient
        # positive-definiteness test uses an explicit projection and a complement ridge.
        den=2**32;dy=iround(np.load(HERE/"seven_opt.npz")["y"]*den)
        YY=(dy@M.reshape(781,-1)).reshape(N,N)
        yr=iround(YY.real).astype(object);yi=iround(YY.imag).astype(object)
        eta=F(2,10**7);bound=F(isqrt(norm2*sum(int(k)**2 for k in dy))+1,den)
        u=pp@yr-pp_i@yi;v=pp@yi+pp_i@yr
        gr=u@pp-v@pp_i;gi=v@pp+u@pp_i
        s=den*h*h
        def ff(a):return np.array([[float(F(t,s)) for t in r] for r in a])
        pr0=rd(pr,h);pi0=rd(pi,h)
        # Encode the test at denominator s, plus eta I. Every displayed entry
        # below is exact prior to the Cholesky proposal.
        gr+=(np.eye(N,dtype=int).astype(object)*h-pr0)*den*h
        gi-=pi0.astype(object)*den*h
        S0=np.block([[gr,-gi],[gi,gr]])
        shift=int(eta*s);S0+=shift*np.eye(2*N,dtype=int).astype(object)
        Z0=ff(S0);L=iround(np.linalg.cholesky(Z0-1e-7*np.eye(2*N))*den).astype(object)
        res=S0*den**2-(L@L.T)*s
        low=F(idisk(res),s*den**2)
        assert low>ep2*(1+bound*(2+ep2))
        # Trace(PY) linear in the exact projector, accumulated as Fractions.
        trace=sum(pr[i,j]*int(yr[i,j])+pi[i,j]*int(yi[i,j]) for i in range(N) for j in range(N))/den
        top=(F(int(dy.astype(object)@target),den)+eta*42)/(trace+eta*58)/42
        print("normalized margin upper",float(top))
if __name__=="__main__":verify()
