from c5_boundary import *
def direction_tests(W,pts):
    keys,_=space(W);exps=[exp(k) for k in keys];J=[];h=[1,-1,0,0]
    def jet(pt,der):
        v=[]
        for i,a in enumerate(exps):
            p=acb(1)
            for j,k in enumerate(a):p*=pt[j+1]**int(k)
            for d in der:p*=acb(0,sum(x*y for x,y in zip(a,d)))
            v.extend([p.real,-p.imag] if i else [p.real])
        return v
    E=np.eye(4,dtype=int).tolist();unit=[acb(1)]*5
    for ds in [[]]+[[d] for d in E]+[[h,d] for d in E]+[[h,h,h]]:J.append(jet(unit,ds))
    for q in pts:
        for ds in [[]]+[[d] for d in E]:J.append(jet(q,ds))
    J=arb_mat(J);ids=list(map(int,la.qr(np.array(J.tolist(),float),pivoting=True)[2][:J.nrows()]));assert not rect(J,range(J.nrows()),ids).det().contains(0)
    return J
def checkpsd(X,floor):
    Z=X-acb_mat([[acb(floor) if i==j else 0 for j in range(X.ncols())] for i in range(X.nrows())])
    for j in range(Z.nrows()):
        if not Z[j,j].real>0:return False
        for k in range(j+1,Z.nrows()):
            for i in range(j+1,Z.nrows()):Z[k,i]-=Z[k,j]*Z[j,i]/Z[j,j]
    return True
def cut(z,M):
    S,gs=jets(z);_,op,_,T=design(0,1,z,S,gs);W=[rows(False)[j] for j in [0,1,2,3,4,37,38,39]]
    # Use the same cyclic labels in every representation of the target.
    _,cv=space(W);c=cv(M,W[:5]);A=np.array(op.tolist(),float)
    rr=list(map(int,la.qr(A.T,pivoting=True)[2][:24]));cc=list(map(int,la.qr(A[rr],pivoting=True)[2][:24]));j=next(k for k in range(25) if k not in cc)
    s=rect(op,rr,cc).solve(arb_mat([[c[k],-op[k,j]] for k in rr]));basis=list(h_basis(5))
    Q=sum((basis[col]*acb(s[k,0]) for k,col in enumerate(cc)),acb_mat(5,5));D=basis[j]+sum((basis[col]*acb(s[k,1]) for k,col in enumerate(cc)),acb_mat(5,5))
    q,d=raw([Q,D]);val,t=best(np.array([q,d]),[1])
    pts=[]
    for side in [-1,1]:
        v=la.eigh(q+(t+side*.002)*d)[1][:,0]
        b=acb_mat([[acb(int(round(a.real*1e6)),int(round(a.imag*1e6)))/10**6] for a in v]);pts.append(((star(b)*Q*b)[0,0].real,(star(b)*D*b)[0,0].real,(star(b)*b)[0,0].real))
    pts.sort(key=lambda u:float(u[1]));(u,l,n),(v,h,m)=pts
    assert l<0<h and (h*u-l*v)<-(h*n-l*m)/200
    print('eight-word normalized separator expectation',(h*u-l*v)/(h*n-l*m),flush=True)
def cert():
    z,M,B0=inputs();z1,eta=root3(M,B0);H=M-acb(eta)*B0;cut(z,H)
    dat=np.load(Path(__file__).parent/('c5_proposed_gram.npz' if '--candidate' in sys.argv else 'c5_bound_gram.npz'));W=wordset(int(dat['k']));T=kernel(W,z,z1)
    A,c=assemble(W,T,H,True);rr=[int(k) for k in dat['rr']];cc=[int(k) for k in dat['cc']];extra=[k for k in range(A.ncols()) if k not in cc]
    jmat=direction_tests(W,[z,z1]);assert jmat.nrows()==A.nrows()-len(rr)
    Z=arb_mat([[arb(int(k))/10**13] for k in dat['free']]);rhs=rect(c,rr,[0])-rect(A,rr,extra)*rect(Z,extra,[0])
    out=rect(A,rr,cc).solve(rhs)
    for i,j in enumerate(cc):Z[j,0]=out[i,0]
    X=sum((q*acb(Z[i,0]) for i,q in enumerate(h_basis(T.ncols()))),acb_mat(T.ncols(),T.ncols()))
    ok=checkpsd(X,arb(1)/10**7)
    print('boundary cyclic gram',len(W),T.ncols(),len(rr),'positive',ok,'actual min diagnostic',la.eigvalsh(np.array(X.tolist(),complex))[0],flush=True)
    assert ok
    assert arb(28667337536661)/10**18<eta<arb(28667337536663)/10**18
    assert differential(B0,z1)[0]>0
    evals=acb_mat([[1]*5,z,z1]);assert any(not rect(evals,range(3),cols0).det().contains(0) for cols0 in it.combinations(range(5),3))
    S,gs=jets(z);cols=[]
    for g in gs:
        val,grad,_=differential(conv(g),z1);cols.append([val,*grad])
    J=arb_mat(list(map(list,zip(*cols))))*S
    assert not rect(J,[0,4,1,2],[2,4,3,5]).det().contains(0)
    assert all(H[i,i].real>0 for i in range(5)) and not (H[0,1]*H[1,2]*H[2,0]).imag.contains(0)
    for pair in it.combinations(range(5),2):assert any(not rect(H,pair,other).det().contains(0) for other in it.combinations(set(range(5))-set(pair),2))
    # Moment kernels on this support, in evaluation-column orientation.
    hs=[exp(w)[0]-exp(w)[1] for w in W]
    def vals(q):return [np.prod([q[i+1]**p for i,p in enumerate(exp(w))]) for w in W]
    K=acb_mat(list(map(list,zip([1]*len(W),hs,vals(z),vals(z1)))))
    aa=[]
    for y in h_basis(4):
        M=K*y*star(K);lhs=[];groups={}
        for i,u in enumerate(W):
            for j,v in enumerate(W):
                lbl,sg=moment(adj(v)+u);g=M[i,j] if sg==1 else M[i,j].conjugate()
                if lbl in groups:lhs.extend([(g-groups[lbl]).real,(g-groups[lbl]).imag])
                else:groups[lbl]=g
        aa.append(lhs)
    C=arb_mat(list(map(list,zip(*aa))));V=np.array(C.tolist(),float);rr=list(map(int,la.qr(V.T,pivoting=True)[2][:12]));cc=list(map(int,la.qr(V[rr],pivoting=True)[2][:12]));assert not rect(C,rr,cc).det().contains(0)
    print('optimal moments project to a triangle; twelve independent constraints')
if __name__=='__main__':cert()
