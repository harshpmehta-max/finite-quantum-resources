"""Interval verification for algebraic characters and exact-affine compressed certificates."""
from verify_seven import *
from intervals import eight_data,cz,cj,mul,add,iv,I,S
from itertools import combinations
from scipy.linalg import qr

def raw_data(Z,H,mean,D):
    Z=[[mul(t,cj(z[0])) for t in z] for z in Z]
    def val(z,w):
        y=cz(1)
        for l in w:y=mul(y,z[abs(l)] if l>0 else cj(z[-l]))
        return y
    def snap(A,k):return np.array([[v[k].snap(D) for v in row] for row in A],dtype=np.int64)
    ev=[[val(z,w) for w in W] for z in Z]
    E=snap(ev,0);T=snap(ev,1)
    J=np.zeros((len(Z)*5,781),np.int64);b=np.zeros(781,np.int64);b[0]=mean.snap(D)
    for n,z in enumerate(Z):
        J[5*n,0]=D
        for k in keys[1:]:
            re,im=val(z,k);j=idx[k]
            J[5*n,j:j+2]=[re.snap(D),im.snap(D)]
            for l in range(1,5):
                a=k.count(l)-k.count(-l)
                J[5*n+l,j:j+2]=[(-im*a).snap(D),(re*a).snap(D)]
    for i,j in combinations(range(5),2):
        k,s=moment(adj(W[i])+W[j]);r,im=H[i][j]
        b[idx[k]:idx[k]+2]=[(-2*r).snap(D),(2*s*im).snap(D)]
    return E,T,J,b

def rbound(A,rank,err):
    # A approximates the true real matrix entrywise within err, in scaled integer units.
    i=qr(A.astype(float).T,pivoting=True)[2][:rank]
    j=qr(A[i].astype(float),pivoting=True)[2][:rank]
    m=A[i][:,j].astype(object);d=2**38
    floor=np.linalg.eigvalsh((m@m.T).astype(float)/float(d*d))[0]
    assert psd_lower_obj(m@m.T,d,floor/2)>F((rank*err)**2,d*d)

def psd_lower_obj(A,d,offset):
    n=len(A);scale=2**33
    L=iround(np.linalg.cholesky(A.astype(float)/float(d*d)-offset*np.eye(n))*scale).astype(object)
    return F(idisk(A*(scale*scale)-(L@L.T)*(d*d)),(d*scale)**2)

def validate(tag,Z,H,mean):
    scale=2**38
    E,T,J,b=raw_data(Z,H,mean,scale);k=len(Z);n=N-k
    c=[0]
    for i,j in combinations(range(5),2):
        key,_=moment(adj(W[i])+W[j]);c.extend([idx[key],idx[key]+1])
    rbound(J[:,c],20,1)
    # Check each coefficient cut directly when requested.
    if tag in ("eight","cold_refined"):
        for z in Z:
            # Anchored Hessian of the slack. A strictly positive lower bound
            # on each principal pivot is checked by an integer Gram test.
            Wt=[[2*mul(mul(cj(z[i]),H[i][j]),z[j])[0] if i!=j else iv(0) for j in range(5)] for i in range(5)]
            L=np.array([[(sum(Wt[i]) if i==j else -Wt[i][j]).snap(scale) for j in range(1,5)] for i in range(1,5)],dtype=object)
            f=np.linalg.eigvalsh(L.astype(float)/scale)[0]
            assert psd_lower_obj(L,2**19,f*.8)>F(4,scale)
        for pair in combinations(range(5),2):
            cols=[i for i in range(5) if i not in pair];i,j=pair
            assert any(any(t.l>0 or t.u<0 for t in add(mul(H[i][a],H[j][b]),mul(cz(-1),mul(H[i][b],H[j][a])))) for a,b in combinations(cols,2))
        # Check full singleton rank through the complex realification.
        V=E[:,:5];U=T[:,:5];rbound(np.block([[V,-U],[U,V]]),10,1)
        if tag=="cold_refined":
            V=E[:,:9];U=T[:,:9];rbound(np.block([[V,-U],[U,V]]),2*k,1)
    E=E.astype(object);T=T.astype(object);g=E@E.T+T@T.T
    assert np.all(T@E.T==E@T.T)
    # A posteriori lower bound for singular values of E0 (and then Etrue).
    gfloor=np.linalg.eigvalsh(g.astype(float)/float(scale**2))[0]
    gmin=psd_lower_obj(g,scale,.8*gfloor)
    assert gmin>F(1,1000000)
    B=inv(g)
    pr=np.eye(N,dtype=int).astype(object)-E.T@B@E-T.T@B@T;pi=T.T@B@E-E.T@B@T
    # Both directed projector gaps bounded by ||delta E|| / lower singular value.
    gap=F(100000,scale)
    if gmin>F(1,4):gap=F(150,scale)
    M=operators();norm2=int(np.max(np.sum(abs(M)**2,axis=(1,2))))
    flat=csr_matrix(M.reshape(781,-1).conj())
    D=2**23;p=rd(pr,D)+1j*rd(pi,D)
    # Split dyadic projector coordinates to keep every integer BLAS sum exact.
    high=np.trunc(p.real/256)+1j*np.trunc(p.imag/256);low=p-256*high
    def product(a,b):
        assert 4*65**2*max(abs(a.real).max(),abs(a.imag).max())*max(abs(b.real).max(),abs(b.imag).max())<2**53
        return iround((flat@(a@M@b).reshape(781,-1).T).real)
    ss=product(high,high)*65536+256*(product(high,low)+product(low,high))+product(low,low)
    js=iround(J.astype(float)*D/scale);assert max(abs((js*scale-J*D).astype(object)).flat)<=scale
    ss=ss.astype(object)+js.T.astype(object)@js.astype(object)
    # Recompute rounding residual using Python integers to avoid int64 overflow.
    assert max(abs(js.astype(object)*scale-J.astype(object)*D).flat)<=scale
    approx=np.linalg.eigvalsh(ss.astype(float)/D**2)[0]
    lb=psd_lower_obj(ss,D,max(1e-9,approx*.95))
    nj=isqrt(sum(int(x)**2 for x in J.flat))//scale+2
    ep=gap+F(65,D);ej=F(200,D)
    sig=lb-norm2*ep*(2+ep)-ej*(2*nj+ej)
    print("frame bound",float(sig),"J norm",nj,"aug floor",approx,flush=True)
    assert sig>F(1,10000)
    # Hermite rank for coefficient map codimension; independent rows by a minor.
    rbound(J,5*k,1)
    opt=np.load(HERE/(tag+"_opt.npz"));X=opt["X"]
    h=2**38;xr=iround(h*(X.real+X.real.T)/2);xi=iround(h*(X.imag-X.imag.T)/2)
    pp=rd(pr,h).astype(object);qq=rd(pi,h).astype(object);eps=gap+F(65,h)
    Dm=xr.astype(object)+np.eye(N,dtype=int).astype(object)*h-pp
    Im=xi.astype(object)-qq
    ambient=np.block([[Dm,-Im],[Im,Dm]])
    approx=np.linalg.eigvalsh(ambient.astype(float)/h)[0]
    # Convert matrix at h to denominator d^2 for Cholesky residual.
    lower=psd_lower_obj(ambient,2**19,approx*.98)-eps
    u=pp@xr-qq@xi;v=pp@xi+qq@xr
    gr=u@pp-v@qq;gi=u@qq+v@pp
    out=[]
    for m in M:
        i,j=np.nonzero(m);out.append(sum(iround(m[i,j].real).astype(object)*gr[i,j]+iround(m[i,j].imag).astype(object)*gi[i,j]))
    residual=np.array(out,dtype=object)-b.astype(object)*h*h
    nr=F(isqrt(sum(int(v)**2 for v in residual))+1,h**3)+F(28,h)
    nx=F(isqrt(sum(int(k)**2 for k in xr.flat)+sum(int(k)**2 for k in xi.flat))+1,h)
    invsigma=isqrt(sig.denominator//sig.numerator)+1
    repair=invsigma*(nr+(isqrt(norm2)+1)*nx*eps*(2+eps))
    floor=lower-repair
    print("order",n,"rank",781-5*k,"certified floor",float(floor),"normalized floor",float(floor/(F(int(b[0]),h)+F(1,h))),flush=True)
    assert floor>0
    # A dual direction in cyclic coefficient space bounds the maximum possible floor.
    yd=2**32;dy=iround(opt["y"]*yd);eta=F(1,1000000)
    mat=(dy@M.reshape(781,-1)).reshape(N,N)
    yr=iround(mat.real).astype(object);yi=iround(mat.imag).astype(object)
    ny=F(isqrt(norm2*sum(int(q)**2 for q in dy))+1,yd)
    u=pp@yr-qq@yi;v=pp@yi+qq@yr
    gr=u@pp-v@qq;gi=u@qq+v@pp;s=yd*h*h
    gr+=(np.eye(N,dtype=int).astype(object)*h-pp)*h*yd;gi-=qq*h*yd
    C=np.block([[gr,-gi],[gi,gr]])+int(eta*s)*np.eye(2*N,dtype=int).astype(object)
    lo=psd_lower_obj(C,isqrt(s),float(eta)/2)
    assert lo>eps*(1+(2+eps)*ny)
    trace=F(sum(pp[i,j]*yr[i,j]+qq[i,j]*yi[i,j] for i in range(N) for j in range(N)),h*yd)
    trace-=N*eps*ny
    rhs=F(int(dy.astype(object)@b),yd*h)+F(sum(abs(int(q)) for q in dy),yd*h)
    mlo,mhi=F(int(b[0])-1,h),F(int(b[0])+1,h)
    upper=(rhs+eta*mhi)/(trace+eta*n)/mlo
    print("margin upper",float(upper),flush=True)
if __name__=="__main__":validate("eight",*eight_data())
