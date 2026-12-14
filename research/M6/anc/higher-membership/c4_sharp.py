from c4_nu import *
import scipy.linalg as la,itertools as it,json,sys
from flint import acb,arb,acb_mat,ctx,fmpq,fmpz_mat
def setup(W,eps):
    n=len(W);m=n-2
    weights=np.array([exp(k)[0]-exp(k)[1] for k in W[2:]])
    N=np.vstack([weights-1,-weights,np.eye(m,dtype=int)])
    keys=sorted({moment(adj(w)+v)[0] for w in W for v in W});l=1+2*(len(keys)-1)
    ix={k:2*i-1 for i,k in enumerate(keys) if k}; size=m*m
    def cv(M):
        v=np.zeros(l,int)
        for i,j in zip(*M.nonzero()):
            k,s=moment(adj(W[i])+W[j]);c=M[i,j]
            if not k:v[0]+=round(c.real)
            else:v[ix[k]]+=round(c.real);v[ix[k]+1]+=s*round(c.imag)
        return v
    cols=list((i,i,1) for i in range(m))+[(i,j,a) for i in range(m) for j in range(i+1,m) for a in (1,1j)]
    G=np.zeros((l,size),int);X=np.zeros((m,m,size),complex)
    for k,(i,j,c) in enumerate(cols):
        X[i,j,k]=c;X[j,i,k]=np.conjugate(c);G[:,k]=cv(N@X[:,:,k]@N.T)
    H=B.T*coll(eps=eps)*B;den=int(sp.ilcm(*[int(sp.denom(q)) for z in H for q in [sp.re(z),sp.im(z)]]))
    M=np.zeros((n,n),complex);M[:5,:5]=np.array(H*den,complex);tar=cv(M)
    return X,G,tar,den
def propose(W,eps):
    X,G,c,den=setup(W,eps);m,_,nv=X.shape;rid=la.qr(G.T,pivoting=True)[2][:np.linalg.matrix_rank(G)]
    U=[];T=[]
    for j in range(2*m):
        for i in range(j,2*m):
            row=(X[i%m,j%m].imag if (i>=m)!=(j>=m) else X[i%m,j%m].real);s=1 if i==j else np.sqrt(2.)
            U.append(np.r_[-s*row,float(i==j)]);T.append(0.)
    F=ss.vstack([ss.csc_matrix(np.column_stack([G[rid],np.zeros(len(rid))])),ss.csc_matrix(np.array(U))],format='csc')
    rr=scs.solve({'A':F,'b':np.r_[c[rid]/den,T],'c':np.r_[np.zeros(nv),-1.]},{'z':len(rid),'s':[2*m]},eps_rel=5e-8,eps_abs=5e-8,max_iters=4000,verbose=False)
    x=rr['x'][:-1];R=np.max(abs(G@x-c/den));print('words',len(W),'eps',eps,'estimated face margin',rr['x'][-1],'residual',R,flush=True)
    if R>1e-5 or rr['x'][-1]<1e-9:return
    scale=den*max(1,2**47//den);v=np.rint(scale*x).astype(np.int64);pt=np.array([int(t)*int(scale//den) for t in c],dtype=np.int64)
    piv=la.qr(G[rid],pivoting=True)[2][:len(rid)];A=fmpz_mat(G[rid][:,piv].tolist());diff=pt-G@v
    d=A.solve(fmpz_mat(diff[rid,None].tolist()))
    Q=[fmpq(int(a)) for a in v]
    for i,j in enumerate(piv):Q[j]+=d[i,0]
    data={'words':W,'eps':str(eps),'x':[str(v/scale) for v in Q]}
    if verify(data):
        (Path(__file__).parent/'c4_sharp.json').write_text(json.dumps(data));return True
def verify(data):
    W=[tuple(z) for z in data['words']];eps=sp.Rational(data['eps']);X,G,c,den=setup(W,eps)
    xx=[fmpq(s) for s in data['x']]
    assert all(sum((int(v)*xx[j] for j,v in enumerate(row) if v),fmpq(0))==fmpq(int(t),den) for row,t in zip(G,c))
    from math import lcm
    d=lcm(*(int(x.q) for x in xx));numbers=[int(t*d) for t in xx];n=X.shape[0]
    integer=sp.diag(*numbers[:n]);k=n
    for i,j in it.combinations(range(n),2):
        integer[i,j]=numbers[k]+sp.I*numbers[k+1];integer[j,i]=sp.conjugate(integer[i,j]);k+=2
    if not all(integer[:j,:j].det()>0 for j in range(1,n+1)):return False
    ctx.prec=260
    def exact(z):return arb(int(z.p))/int(z.q)
    M=acb_mat([[sum((acb(v)*exact(xx[k]) for k,v in enumerate(row) if v),acb(0)) for row in plane] for plane in X])
    for i in range(M.nrows()):
        if not M[i,i].real>0:return False
        for j in range(i+1,M.nrows()):
            for k in range(i+1,M.ncols()):M[j,k]-=M[j,i]*M[i,k]/M[i,i]
    print('exact active-face certificate',eps,len(W),flush=True);return True
def main():
    W=rows(False)
    sets=[list(range(5))+[37,38,39],list(range(9))+[37,38,39],list(range(5))+[W.index(j) for j in [(-1,),(-2,),(-3,)]+[(i,j) for i in [-1,-2,-3] for j in [1,2,3] if i!=-j]],list(range(9))+[i for i,w in enumerate(W) if len(w)==2 and w[0]<0<w[1]]]
    for s in sets:
        if propose([W[i] for i in s],sp.Rational(3514889,4000000)):return
if __name__=='__main__':
    if '--verify' in sys.argv:assert verify(json.loads((Path(__file__).parent/'c4_sharp.json').read_text()))
    else:main()
