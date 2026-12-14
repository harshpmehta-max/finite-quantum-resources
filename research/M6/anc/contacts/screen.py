"""All inputs are Gaussian integers. H gives sum_ij H_ij <Ui,Uj>."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent
rng=np.random.default_rng(802751)

def objective(m):
    return m+m.conj().T

def cut(a,b,c,y,h):
    m=np.zeros((5,5),complex)
    m[0,1],m[0,2],m[1,2]=h
    m[3,4]=c
    m[3,:3]=np.conj(a)*np.array(y)
    m[4,:3]=np.conj(b)*np.array(y)
    return objective(m)

def cases():
    # Frustrated cuts range from exactly antiparallel to chiral avoided transitions.
    y=[3,2+1j,2-1j]
    h=[-4+2j,-3-1j,-2+3j]
    out={f"cut_{i}":cut(a,b,c,y,h) for i,(a,b,c) in enumerate([
        (1,1,-2),(2,2,-5+1j),(2,1,-3+1j),(1,1j,1-3j)])}
    w=np.exp(2j*np.pi/3)
    # Use the unitary rephasing of the character curve only in diagnostics below.
    r=np.array([1,-1,0,0,0])/2
    b=np.array([0,0,1,1,1])/3
    c=np.array([0,0,1,w,w*w])/3
    q=np.outer(r,r)-2*(np.outer(r,b)+np.outer(b,r))+3*(np.outer(b,b)+np.outer(c.conj(),c))
    out["circle"]=-q+np.diag(np.diag(q))
    gen=np.random.default_rng(2851)
    for i in range(6):
        m=np.triu(gen.integers(-4,5,(5,5))+1j*gen.integers(-4,5,(5,5)),1)
        m[np.triu_indices(5,1)]=np.where(m[np.triu_indices(5,1)]==0,1j,m[np.triu_indices(5,1)])
        out[f"cold_{i}"]=objective(m)
    m=np.zeros((5,5),complex)
    for i in range(5):
        m[i,(i+1)%5]=1+2j
        m[i,(i+2)%5]=-3+1j
    out["circulant"]=objective(m)
    return out

def scalar(H,n):
    def fg(x):
        z=np.exp(1j*np.r_[0,x])
        t=z.conj()*(H@z)
        return -sum(t.real),-2*t.imag[1:]
    best=None
    for x in rng.uniform(-np.pi,np.pi,(n,4)):
        a=minimize(fg,x,jac=True,method="BFGS",options={"gtol":2e-10})
        if best is None or a.fun<best.fun: best=a
    return -best.fun,best.x.tolist()

def unitary(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    u,_,vh=np.linalg.svd(a)
    return u@vh

def sweep(H,d,n):
    best=-np.inf
    for _ in range(n):
        z=np.array([unitary(d) for j in range(5)])
        old=-np.inf
        for k in range(450):
            for j in rng.permutation(5):
                u,_,vh=np.linalg.svd(np.einsum("k,kab->ab",H[j],z))
                z[j]=u@vh
            val=np.einsum("ij,iab,jab->",H,z.conj(),z).real/d
            if abs(val-old)<1e-11: break
            old=val
        if val>best:
            best=val
            sp=np.linalg.svd(3*z[0]+(2+1j)*z[1]+(2-1j)*z[2],compute_uv=False)
            rng_y=[min(sp),max(sp)]
    return [best,rng_y]

if __name__=="__main__":
    ans={}
    for key,H in cases().items():
        val,x=scalar(H,96)
        direct={d:sweep(H,d,10) for d in (3,4,5,6)} if key.startswith("cut") or key=="circle" else {}
        ans[key]=dict(scalar=val,angles=x,direct=direct)
        print(key,val,[round(v[0]-val,9) for v in direct.values()],flush=True)
        (HERE/"screen.json").write_text(json.dumps(ans,indent=2))
