"""A normalized rational 17-row pseudomoment tested against a true D=2B wall."""
from c8_verify import *
def run(build=False):
    w=[x for x in W if all(i in (0,1) for i in ex(x))];N=len(w)
    ks=sorted({key(adj(x)+y)[0] for x in w for y in w}-{()});idx={k:1+2*j for j,k in enumerate(ks)};n=1+2*len(ks)
    a,b,c,d=map(sp.Rational,[3,1,'7/3',2])
    U=sp.Matrix([[sp.I**(-j*k) for k in range(4)] for j in range(4)]);H=sp.zeros(5)
    for j in range(1,5):H[0,j]=H[j,0]=a
    H[1:,1:]=-U.H*sp.diag(a+b,0,c,d)*U/4
    for j in range(5):H[j,j]=0
    h=[0]*n;h[0]=sum(H)
    for i,j in combinations(range(5),2):
        k,t=key(adj(W[i])+W[j]);h[idx[k]]-=sp.re(H[i,j])*2;h[idx[k]+1]+=sp.im(H[i,j])*t*2
    def mat(y):
        return sp.Matrix([[y[idx.get(key(adj(x)+z)[0],0)]+(sp.I*key(adj(x)+z)[1]*y[idx[key(adj(x)+z)[0]]+1] if key(adj(x)+z)[0] else 0) for z in w] for x in w])
    file=D/'c8_17cut.json'
    if build:
        import scs
        from scipy.sparse import csc_matrix
        A=np.zeros((n,N,N),complex)
        for i,x in enumerate(w):
            for j,z in enumerate(w):
                k,t=key(adj(x)+z);A[idx.get(k,0),i,j]=1
                if k:A[idx[k]+1,i,j]=1j*t
        blk=np.concatenate([np.concatenate([A.real,-A.imag],axis=2),np.concatenate([A.imag,A.real],axis=2)],axis=1)
        rr,cc=np.triu_indices(2*N);sc=np.where(rr==cc,1,np.sqrt(2));M=(blk[:,rr,cc]*sc).T
        sol=scs.solve(dict(A=csc_matrix(np.vstack([np.eye(1,n),-M])),b=np.r_[1,np.zeros(len(rr))],c=np.array(h,float)),dict(z=1,s=[2*N]),verbose=False,eps_abs=1e-9,eps_rel=1e-9,max_iters=50000)
        y=sol['x'];print('candidate loss',np.array(h,float)@y,flush=True)
        cap=10**8;out=np.rint((1-1e-6)*y*cap).astype(int);out[0]=cap;file.write_text(json.dumps(out.tolist()))
    y=sp.Matrix(json.loads(file.read_text()));res=sp.Matrix(h).dot(y)/y[0];assert res<0,res
    K=mat(y);assert K==K.H;norm=y[0]
    assert all(K[:j,:j].det(method='domain-ge')>0 for j in range(1,N+1))
    print('strict 17-word failure: normalized deficit',res,'exact strictly positive principal pivots',N)
if __name__=='__main__':
    import sys
    run('--build' in sys.argv)

