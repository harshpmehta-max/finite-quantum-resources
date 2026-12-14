"""Polynomial Gram identity on the rational wall segment. Acceptance uses exact rational folding and positive LDL."""
from c8_verify import *
import scipy.linalg as la, scipy.sparse as ss
from flint import fmpz_mat,fmpq
from functools import lru_cache
def setup(half):
    ii=[i for i,w in enumerate(W) if ex(w)[3] in (0,1)];ws=[W[i] for i in ii];es=np.array([ex(w) for w in ws]);n=len(ii)
    keys=sorted({key(adj(x)+y)[0] for x in ws for y in ws}-{()});ix={k:1+2*j for j,k in enumerate(keys)};nv=1+2*len(keys)
    kr=np.zeros((n,n),int);sg=kr.copy()
    for i,x in enumerate(ws):
        for j,y in enumerate(ws):
            k,t=key(adj(x)+y);kr[i,j]=ix.get(k,0);sg[i,j]=t*int(bool(k))
    def frame(d):
        t=sp.symbols('t');v=sp.Rational(1,2)+sp.Rational(half.numerator,half.denominator)*t
        U=1+sp.I*v;V=1-sp.I*v;D0=half.denominator*2
        nums={k:sp.Poly(sp.expand((D0*U)**(2+k)*(D0*V)**(2-k)),t).all_coeffs()[::-1] for k in range(-2,3)}
        J=[]
        for j0 in range(d+1):
            for row in [np.ones(n,dtype=int),es@np.array([1,-1,1,-1])]:
                K=[0]*((d+1)*n);K[j0*n:(j0+1)*n]=list(map(int,row));J.append(K)
        for j in range(4):
            qq=es@np.roll([1,-1,0,0],j)
            for ell in range(5+d):
                J.append([nums[int(k)][ell-g] if 0<=ell-g<=4 else 0 for g in range(d+1) for k in qq])
        from c8_fastframe import frame as exact_frame
        return exact_frame(J)
    input0=None
    # Exact Fourier coefficient function for v(1-v) times the Cycle 7 unnormalized deficit.
    def target(v):
        a,b,c,d=1-v*v,v*(1-v),v*(1-v),2*v
        U=sp.Matrix([[sp.I**(-j*k) for k in range(4)] for j in range(4)]);H=sp.zeros(5)
        for j in range(1,5):H[0,j]=H[j,0]=sp.Rational(a)
        H[1:,1:]=-U.H*sp.diag(*map(sp.Rational,[a+b,0,c,d]))*U/4
        for j in range(5):H[j,j]=0
        h=[F(0)]*nv;h[0]=F(sum(H))
        for i,j in combinations(range(5),2):
            k,t=key(adj(W[i])+W[j]);h[ix[k]]-=2*F(sp.re(H[i,j]));h[ix[k]+1]+=2*t*F(sp.im(H[i,j]))
        return np.array(h,object)
    mid=target(F(1,2));l=target(F(1,2)-half);r=target(F(1,2)+half);rhs=np.r_[mid,(r-l)/2,(r+l)/2-mid]
    def fold(Q):
        c=np.bincount(kr.ravel(),weights=Q.real.ravel(),minlength=nv)+np.bincount((kr+1).ravel(),weights=(sg*Q.imag).ravel(),minlength=nv)
        assert abs(c).max()<2**45 and np.array_equal(c,np.rint(c))
        return c.astype('int64')
    parts=[];zz=[];ds=[];frames=[];shapes=[]
    for j,d in enumerate((1,0)):
        T,den,free=frame(d);assert max(np.max(abs(T.real)),np.max(abs(T.imag))) < 4096;size=T.shape[1];frames.append((T,den,free));shapes.append(size)
        S=input0['Q' if d else 'R'][np.ix_(free,free)] if input0 is not None else np.zeros((size,size))
        index=[(i,i,0) for i in range(size)]+[(i,k,t) for i in range(size) for k in range(i+1,size) for t in (0,1)]
        M=np.zeros((len(index),3*nv),dtype=np.int64)
        for l,(i,k,t) in enumerate(index):
            Q=np.outer(T[:,i],T[:,k].conj())*(1j if t else 1)
            if i!=k:Q+=Q.conj().T.copy()
            if d:
                M[l,:nv]=fold(Q[:n,:n]);M[l,nv:2*nv]=fold(Q[:n,n:]+Q[n:,:n]);M[l,2*nv:]=fold(Q[n:,n:])
            else:
                co=fold(Q);M[l,:nv]=co;M[l,2*nv:]=-co
            zz.append(S[i,k].imag if t else S[i,k].real);ds.append(int(den[i])*int(den[k]))
        parts.append(M);print('polynomial basis',j,size,'den',max(den),'entries',abs(M).max(),flush=True)
    return np.vstack(parts).T,np.array(ds),np.array(zz),rhs,shapes
def verify(M,ds,rhs,shapes,nums):
    den=lcm(*(v.denominator*int(d) for v,d in zip(nums,ds)),*(v.denominator for v in rhs))
    x=np.array([v.numerator*(den//(v.denominator*int(d))) for v,d in zip(nums,ds)],object)
    # Sparse exact folding avoids a dense array of very large integers.
    M=ss.csr_matrix(M)
    for i,v in enumerate(rhs):
        a,b=M.indptr[i:i+2];assert sum(int(t)*x[k] for t,k in zip(M.data[a:b],M.indices[a:b]))==v.numerator*(den//v.denominator)
    pos=0
    for e in shapes:
        index=[(i,i,0) for i in range(e)]+[(i,k,t) for i in range(e) for k in range(i+1,e) for t in (0,1)]
        S=acb_mat(e,e)
        for i,j,t in index:
            f=nums[pos];pos+=1;v=arb(f.numerator)/f.denominator;S[i,j]+=acb(0,v) if t else acb(v);S[j,i]=S[i,j].conjugate()
        for i in range(e):S[i,i]-=arb(1)/10**14
        for j in range(e):
            assert S[j,j].real>0,(e,j,S[j,j])
            for k in range(j+1,e):
                for i in range(j+1,e):S[k,i]-=S[k,j]*S[j,i]/S[j,j]
    print('ALL polynomial coefficients exact; both free Gram matrices positive',shapes,flush=True)
def run(verify_only):
    M,ds,zz,rhs,shapes=setup(F(1,6))
    path=D/'c8_segment.json'
    return verify(M,ds,rhs,shapes,list(map(F,json.loads(path.read_text()))))
if __name__=='__main__':run(True)
