from c5_face import *
from model import red
from functools import lru_cache
VEC=[1452822,35964,33205,95948,969073,25403]
def inputs():
    z,e=isolate();S,gs=jets(z);co=S*arb_mat([[arb(q)/10**7] for q in VEC])
    M=sum((conv(g)*acb(co[i,0]) for i,g in enumerate(gs)),acb_mat(5,5))
    return z,M,base+change*acb(e)
def root3(M,B0):
    def sy(x):
        z=[acb(1)]+[acb(0,q).exp() for q in x[:4]];f,g,h=differential(M-B0*acb(x[4]),z);ef,eg,_=differential(-B0,z)
        return arb_mat([[v] for v in g+[f]]),arb_mat([v+[eg[i]] for i,v in enumerate(h)]+[g+[ef]])
    x=[arb(q)/10**6 for q in [-505001,1313136,-1384810,733899,29]]
    for _ in range(6):
        f,J=sy(x);v=J.solve(f);x=[(q-v[k,0]).mid() for k,q in enumerate(x)]
    rad=arb(2)**-88;box=[q+arb(0,rad) for q in x];f,J=sy(x);inv=J.inv();_,J1=sy(box)
    assert norm(arb_mat([[int(i==j) for j in range(5)] for i in range(5)])-inv*J1)<arb(1)/2 and norm(inv*f)<rad/2
    center=[arb(q)/10**12 for q in [-505000843732,1313136372497,-1384809947735,733899460002,28667338]]
    wide=arb(2)/10**12;tile=[p+arb(0,wide) for p in center]
    f2,J2=sy(center);inv2=J2.inv();_,J3=sy(tile)
    assert norm(arb_mat([[int(i==j) for j in range(5)] for i in range(5)])-inv2*J3)<arb(1)/2 and norm(inv2*f2)<wide/2
    assert all(a.contains(b) for a,b in zip(tile,box))
    print('third contact',*[str(q) for q in box]);return [acb(1)]+[acb(0,q).exp() for q in box[:4]],box[-1]
def pivot(a,b):
    Z=[()]+[(j,) for j in range(1,5)]
    return [red(adj(Z[k])+Z[j]) for k in (a,b) for j in range(5) if j!=a]
def wordset(k):
    a=sorted(set(pivot(0,1)+pivot(1,3)),key=lambda v:(len(v),v))
    if k==0:return a
    if k==1:return sorted(set(a+pivot(2,3)),key=lambda v:(len(v),v))
    if k==2:return rows(False)[:5]+[(i,j) for i in [-1,-2,-3,-4] for j in [1,2,3,4] if i!=-j]
    if k==3:return list(dict.fromkeys(wordset(2)+rows(False)[:9]))
    if k==4:return list(dict.fromkeys(wordset(3)+[adj(t) for t in wordset(0)] + [(1,2),(1,3),(1,4)]))
    if k in (6,7,8):return list(dict.fromkeys(wordset(4)+[q for q in rows(False) if len(q)==2 and (q[0] in ({-1,-3} if k==6 else ({1,2,3,4} if k==7 else {-1,-2,-3,-4})))]))
    return rows(False)
def rect(A,r,c):return sub(A,list(r),list(c))
def space(W):
    keys=sorted({moment(adj(i)+j)[0] for i in W for j in W});kix={k:2*i-1 for i,k in enumerate(keys) if k}
    def co(H,w):
        v=[arb(0)]*(2*len(keys)-1)
        for i,j in it.product(range(len(w)),repeat=2):
            k,d=moment(adj(w[i])+w[j]);x=H[i,j]
            if k:v[kix[k]]+=x.real;v[kix[k]+1]+=d*x.imag
            else:v[0]+=x.real
        return v
    return keys,co
def kernel(W,z,z1):
    ex=np.array([exp(k) for k in W]);hs=ex[:,0]-ex[:,1]
    def ev(z):return [np.prod([z[i+1]**int(-k) for i,k in enumerate(p)]) for p in ex]
    E=acb_mat([[1]*len(W),list(map(int,hs)),ev(z),ev(z1)])
    ix=[5,9,11,20] if W==wordset(4) else list(map(int,la.qr(np.array(E.tolist(),complex),pivoting=True)[2][:4]));rest=[j for j in range(len(W)) if j not in ix];T=acb_mat(len(W),len(rest))
    sol=-rect(E,range(4),ix).solve(rect(E,range(4),rest))
    for j,k in enumerate(rest):T[k,j]=1
    for j,k in enumerate(ix):
        for l in range(len(rest)):T[k,l]=sol[j,l]
    return T
def assemble(W,T,H,ball):
    keys,co=space(W);c=co(H,rows(False)[:5]);t=np.array(T.tolist(),complex)
    if ball:
        A=arb_mat(list(map(list,zip(*[co(T*q*star(T),W) for q in h_basis(T.ncols())]))));return A,arb_mat([[v] for v in c])
    n=len(W);X=np.array([t@np.array(q.tolist(),complex)@t.conj().T for q in h_basis(T.ncols())])
    A=np.zeros((len(c),len(X)));kk={k:2*i-1 for i,k in enumerate(keys) if k}
    for i,j in it.product(range(n),repeat=2):
        k,s=moment(adj(W[i])+W[j]);v=X[:,i,j]
        if k:A[kk[k]]+=v.real;A[kk[k]+1]+=s*v.imag
        else:A[0]+=v.real
    return A,np.array(c,float)
def discover():
    z,M,B0=inputs();z1,eta=root3(M,B0);H=M-acb(eta)*B0
    for k in range(5):
        W=wordset(k);T=kernel(W,z,z1);A,c=assemble(W,T,H,False);n=T.ncols();rank=np.linalg.matrix_rank(A,tol=1e-8)
        rr=la.qr(A.T,pivoting=True)[2][:rank];cc=la.qr(A[rr],pivoting=True)[2][:rank]
        residual=max(abs(A[:,cc]@la.solve(A[rr][:,cc],c[rr])-c))
        print('pool',k,len(W),n,A.shape,rank,'codim',len(c)-rank,'residual',residual,flush=True)
        if residual>1e-7:continue
        basis=np.array([np.array(b.tolist(),complex) for b in h_basis(n)]);C=[];D=[]
        for j in range(2*n):
            for i in range(j,2*n):
                row=basis[:,i%n,j%n];row=row.imag if (i>=n)!=(j>=n) else row.real
                C.append(np.r_[-row*(1 if i==j else 2**.5),float(i==j)])
        aa=ss.csc_matrix(np.vstack((np.column_stack((A[rr],np.zeros(rank))),C)))
        sol=scs.solve(dict(A=aa,b=np.r_[c[rr],np.zeros(len(C))],c=np.r_[np.zeros(n*n),-1]),{'z':int(rank),'s':[2*n]},verbose=False,max_iters=6000,eps_abs=3e-8,eps_rel=3e-8)
        v=sol['x'];print('face margin',v[-1],flush=True)
        if v[-1]>1e-8 and len(c)-rank==20:
            np.savez(Path(__file__).parent/'c5_preliminary.npz',k=k,rr=rr,cc=cc,free=np.rint(v[:-1]*10**13).astype(np.int64));break
if __name__=='__main__':discover()
