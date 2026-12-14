import numpy as np
from scipy.linalg import null_space,eigh
from full2 import *
from seven import contacts,model

def operators():
    m=np.zeros((781,N,N),complex)
    for i,a in enumerate(W):
        for j,b in enumerate(W):
            k,s=moment(adj(a)+b)
            if not k:m[0,i,j]=1
            else:
                m[idx[k],i,j]=1
                m[idx[k]+1,i,j]=1j*s
    return m

def evals(z):
    z=z/z[:,:1]
    return np.array([[np.prod([r[abs(i)] if i>0 else np.conj(r[-i]) for i in w]) for w in W] for r in z])

def solve(z,target,tag):
    E=evals(z)
    B=null_space(E)
    M=operators()
    K=B.conj().T@M@B
    n=B.shape[1]
    # Frobenius coordinates. Off-diagonal real and imaginary rows get sqrt(2).
    i,j=np.triu_indices(n,1)
    def pack(Y):return np.concatenate([Y.diagonal(axis1=-1,axis2=-2).real,np.sqrt(2)*Y[...,i,j].real,np.sqrt(2)*Y[...,i,j].imag],axis=-1)
    def unpack(x):
        X=np.diag(x[:n].astype(complex));a,b=np.split(x[n:],2)
        X[i,j]=(a+1j*b)/np.sqrt(2);X[j,i]=X[i,j].conj()
        return X
    F=pack(K)
    s,T=eigh(F@F.T)
    keep=s>1e-7
    print("compressed order, rank, singular^2 floor, rhs miss",n,sum(keep),min(s[keep]),np.linalg.norm(T[:,~keep].T@target),flush=True)
    R=(T[:,keep].T@F)/np.sqrt(s[keep,None])
    base=(T[:,keep].T@target/np.sqrt(s[keep]))@R
    x=base.copy()
    floor=target[0]*.0005
    for step in range(2401):
        A=unpack(x);e,V=eigh(A)
        if min(e)>floor*.8:break
        bad=e<floor
        corr=pack((V[:,bad]*(floor-e[bad]))@V[:,bad].conj().T)
        x+=1.55*(corr-(R@corr)@R)
    X=B@unpack(x)@B.conj().T
    np.savez_compressed(HERE/(tag+"_gram.npz"),X=X)
    print("steps, lambda, residual",step,min(e),np.max(abs(F@x-target)),flush=True)
    if "--optimize" in sys.argv:
        mean=target[0];base/=mean
        z=x/mean;u=np.zeros_like(z);rho=.007
        best=-1.;upper=1.;chosen=None;dual_y=None
        for it in range(10001):
            v=z-u
            x=base+v-(R@v)@R
            e,V=eigh(unpack(x+u));candidates=(rho+np.cumsum(e))/np.arange(1,n+1)
            level=np.min(candidates);d=np.maximum(0,level-e)
            Z=pack((V*d)@V.conj().T);z=x+u+Z;u=-Z
            if it%100==0:
                lo=eigh(unpack(x),eigvals_only=True,subset_by_index=[0,0])[0]
                if lo>best:best=lo;chosen=x.copy()
                y=T[:,keep]@((R@(Z/rho))/np.sqrt(s[keep]))
                gram=unpack(y@F);shift=max(0,-np.linalg.eigvalsh(gram)[0])+1e-10
                y[0]+=shift
                hi=(y@target/mean)/(np.trace(gram).real+n*shift)
                if hi<upper:upper=hi;dual_y=y.copy()
                if upper-best<2e-8:break
        print(tag,"optimized normalized diagnostic",best,upper,it,flush=True)
        np.savez_compressed(HERE/(tag+"_opt.npz"),X=mean*B@unpack(chosen)@B.conj().T,y=dual_y,lo=best,hi=upper)

if __name__=="__main__":
    solve(contacts(),np.r_[42,-functional(model()*4)],"seven")
