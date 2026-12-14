from c4_endpoint import *
from scipy.optimize import minimize,minimize_scalar
import itertools
def gammas():
    V=[sp.Matrix(q) for q in [[1,1,0,0],[0,0,1,0],[0,0,0,1]]]
    gs=[a*a.T for a in V]+[a*b.T+b*a.T for a,b in it.combinations(V,2)]
    for i,j in it.combinations(range(4),2):
        if (i,j)==(0,1):continue
        g=sp.zeros(4);g[i,j]=sp.I;g[j,i]=-sp.I;gs.append(g)
    return [B.T*g*B for g in gs]
def jets(z):
    gs=gammas();js=[]
    for g in gs:
        f,j,_=differential(conv(g),z);js.append([f,*j])
    J=arb_mat(list(map(list,zip(*js))));cols=[0,3,5,6,10];extra=[i for i in range(11) if i not in cols]
    Q=-sub(J,list(range(5)),cols).solve(sub(J,list(range(5)),extra));S=arb_mat(11,6)
    for i,k in enumerate(cols):
        for j in range(6):S[k,j]=Q[i,j]
    for j,k in enumerate(extra):S[k,j]=1
    return S,gs
def design(a,b,z,S,gs):
    order=[a,b]+[i for i in range(5) if i not in (a,b)];zz=[z[i]/z[a] for i in order]
    h0=[0,1,-1,0,0];hh=np.array([h0[i]-h0[a] for i in order])
    ev=zz+[zz[i]/zz[1] for i in [2,3,4]];hs=[*hh,*[hh[i]-hh[1] for i in [2,3,4]]]
    E=acb_mat([[1]*8,list(map(int,hs)),[q.conjugate() for q in ev]])
    # E operates on columns of the Gram basis.
    ni=list(map(int,la.qr(np.array(E.tolist(),complex),pivoting=True)[2][:3]));jj=[i for i in range(8) if i not in ni]
    TT=-sub(E,range(3),ni).solve(sub(E,range(3),jj));T=acb_mat(8,5)
    for i,k in enumerate(ni):
        for j in range(5):T[k,j]=TT[i,j]
    for j,k in enumerate(jj):T[k,j]=1
    w=[rows(False)[i] for i in [0,1,2,3,4,37,38,39]]
    keys=sorted({moment(adj(i)+j)[0] for i in w for j in w});kix={k:2*i-1 for i,k in enumerate(keys) if k}
    def cv(H,ww):
        co=[arb(0) for _ in range(39)]
        for i,j in it.product(range(len(ww)),repeat=2):
            k,d=moment(adj(ww[i])+ww[j]);v=H[i,j]
            if k:co[kix[k]]+=v.real;co[kix[k]+1]+=d*v.imag
            else:co[0]+=v.real
        return co
    op=arb_mat(list(map(list,zip(*[cv(T*v*star(T),w) for v in h_basis(5)]))))
    cs=arb_mat(list(map(list,zip(*[cv(sub(conv(g),order,order),w[:5]) for g in gs]))))*S
    A=np.array(op.tolist(),float);RR=list(map(int,la.qr(A.T,pivoting=True)[2][:24]));CC=list(map(int,la.qr(A[RR],pivoting=True)[2][:24]));free=next(k for k in range(25) if k not in CC)
    H=sub(op,RR,CC);allc=arb_mat([[*[cs[k,j] for j in range(6)],-op[k,free]] for k in RR]);sol=H.solve(allc)
    vec=arb_mat(25,7)
    for i,k in enumerate(CC):
        for j in range(7):vec[k,j]=sol[i,j]
    vec[free,6]=1
    out=[sum((q*acb(vec[k,j]) for k,q in enumerate(h_basis(5))),acb_mat(5,5)) for j in range(7)]
    return out,op,cs,T
def raw(Z):return np.array([np.array(q.tolist(),complex) for q in Z])
def best(M,v):
    mat=np.einsum('i,ijk->jk',v,M[:-1]);D=M[-1]
    bound=10+2*la.norm(mat)/min(-la.eigvalsh(D)[0],la.eigvalsh(D)[-1])
    res=minimize_scalar(lambda t:-la.eigvalsh(mat+t*D)[0],bounds=(-bound,bound),method='bounded')
    return -res.fun,res.x
def main():
    z,e=isolate();S,gs=jets(z);Ms=[];ids=[]
    for a,b in it.permutations(range(5),2):
        if a>b:continue
        try:M,_,_,_=design(a,b,z,S,gs)
        except ZeroDivisionError:continue
        Ms.append(raw(M));ids.append((a,b))
    print('pivots',ids,flush=True)
    # Expose simple rays of the alternate cone using coordinate normals and trace normalization.
    trace=np.array([sum(complex(g[i,i]) for i in range(5)).real for g in gs])@np.array(S.tolist(),float)
    samples=[]
    for i,M in enumerate(Ms):
        for j in range(6):
            for sig in [-1,1]:
                dirs=np.r_[np.eye(6)[j]*sig,0.]
                A=[];rhs=[]
                for k in range(10):
                    for l in range(k,10):
                        row=M[:,l%5,k%5];row=row.imag if (k>=5)!=(l>=5) else row.real
                        A.append(-row*(1 if l==k else 2**.5));rhs.append(-1e-5*(l==k))
                d=dict(A=ss.csc_matrix(np.vstack((np.r_[trace,0],A))),b=np.r_[1,rhs],c=dirs)
                sol=scs.solve(d,{'z':1,'s':[10]},verbose=False,max_iters=3000,eps_abs=1e-7,eps_rel=1e-7)
                v=sol['x'][:6]
                if np.all(np.isfinite(v)) and best(M,v)[0]>-1e-5:samples.append((best(Ms[0],v)[0],i,v,sol['x'][-1]))
    samples.sort(key=lambda x:x[0]);print('best candidates',[(t,ids[i],v.tolist(),s) for t,i,v,s in samples[:3]],flush=True)
    np.savez(Path(__file__).parent/'c5_scan.npz',M=Ms,ids=ids,vals=[q[0] for q in samples],ii=[q[1] for q in samples],vec=[q[2] for q in samples])
if __name__=='__main__':main()
