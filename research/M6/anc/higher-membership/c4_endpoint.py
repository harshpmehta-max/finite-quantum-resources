from c4_sharp import *
from flint import arb_mat,acb_mat,arb,acb,ctx,fmpz_mat
from scipy.optimize import minimize_scalar
ctx.prec=300
def star(M):return M.conjugate().transpose()
def sub(M,rr,cc):return type(M)([[M[i,j] for j in cc] for i in rr])
def conv(L):return acb_mat([[acb(int(sp.re(v)*128),int(sp.im(v)*128))/128 for v in line] for line in L.tolist()])
base=conv(B.T*coll(eps=0)*B);change=conv(B.T*(coll(eps=1)-coll(eps=0))*B)
def differential(H,z):
    u=acb_mat([[q] for q in z]);g=H*u
    energy=(star(u)*g)[0,0].real
    grad=[2*(acb(0,-1)*z[k].conjugate()*g[k,0]).real for k in range(1,5)]
    hess=[[2*(z[i].conjugate()*(H[i,j]*z[j]-(g[i,0] if i==j else 0))).real for j in range(1,5)] for i in range(1,5)]
    return energy,grad,hess
def system(x):
    z=[acb(1)]+[acb(0,q).exp() for q in x[:4]]
    f,g,h=differential(base+change*acb(x[4]),z);ef,eg,_=differential(change,z)
    return arb_mat([[v] for v in g+[f]]),arb_mat([v+[eg[k]] for k,v in enumerate(h)]+[g+[ef]])
def norm(M):return max(sum(abs(M[i,j]) for j in range(M.ncols())) for i in range(M.nrows()))
def isolate():
    x=[2*(arb(a)/b).atan() for a,b in [(-5197,6724),(1670,6519),(5985,7801),(103,9158)]]+[arb(878722)/1000000]
    for _ in range(8):
        F,J=system(x);v=J.solve(F);x=[(q-v[k,0]).mid() for k,q in enumerate(x)]
    rad=arb(2)**-160;box=[q+arb(0,rad) for q in x];F,J=system(x);P=J.inv();_,Jbox=system(box)
    assert norm(arb_mat([[int(i==j) for j in range(5)] for i in range(5)])-P*Jbox)<arb(1)/2 and norm(P*F)<rad/2
    z=[acb(1)]+[acb(0,q).exp() for q in box[:4]]
    ef,_,_=differential(change,z);assert ef<0
    print('isolated x',*[str(q) for q in box],flush=True)
    centers=[-1315997281569,501562488701,1308848833344,22493037620,878722258643]
    cent=[arb(q)/10**12 for q in centers];wide=arb(2)/10**12;tile=[q+arb(0,wide) for q in cent]
    F,J=system(cent);P=J.inv();_,JJ=system(tile)
    assert norm(arb_mat([[int(i==j) for j in range(5)] for i in range(5)])-P*JJ)<arb(1)/2
    assert norm(P*F)<wide/2 and all(tile[i].contains(box[i]) for i in range(5))
    assert box[-1]>arb(8787222586433875173)/10**19 and box[-1]<arb(8787222586433875174)/10**19
    return z,box[-1]
def flat(M):
    return [M[i,i].real for i in range(M.nrows())]+[q for i,j in it.combinations(range(M.nrows()),2) for q in (M[i,j].real,M[i,j].imag)]
def h_basis(n):
    for i in range(n):
        H=acb_mat(n,n);H[i,i]=1;yield H
    for i,j in it.combinations(range(n),2):
        for z in [acb(1),acb(0,1)]:
            H=acb_mat(n,n);H[i,j]=z;H[j,i]=z.conjugate();yield H
def main():
    z,e=isolate();W=[rows(False)[j] for j in [0,1,2,3,4,37,38,39]]
    _,G,t0,d0=setup(W,0);_,_,t1,d1=setup(W,1)
    assert fmpz_mat(G.tolist()).rank()==fmpz_mat(np.column_stack((G,t0,t1)).tolist()).rank()==29
    GA=arb_mat(G.tolist());c=arb_mat([[arb(int(u))/d0+(arb(int(v))/d1-arb(int(u))/d0)*e] for u,v in zip(t0,t1)])
    weights=np.array([-1,0,0,-2,-1,-1])
    N=acb_mat(np.vstack((weights-1,-weights,np.eye(6,dtype=int))).tolist())
    val=[*z,*[z[j]/z[1] for j in [2,3,4]]]
    ev=acb_mat([[q.conjugate() for q in val]])*N
    p=3;assert not ev[0,p].contains(0);comp=[i for i in range(6) if i!=p];T=acb_mat(6,5)
    for l,j in enumerate(comp):T[j,l]=1;T[p,l]=-ev[0,j]/ev[0,p]
    cols=[flat(T*b*star(T)) for b in h_basis(5)]
    op=GA*arb_mat(list(map(list,zip(*cols))));sop=np.array(op.tolist(),float)
    rr=[0,34,7,23,8,31,1,37,38,24,2,15,16,17,29,18,30,13,20,5,11,4,28,12]
    cc=[16,10,14,13,17,6,23,7,24,15,11,5,12,19,20,8,21,22,1,9,18,0,3,2]
    j=4
    # The five contact jets are independent when restricted to the old 29-dimensional coefficient image.
    ex=np.array([exp(w) for w in W]);J=[]
    for b6 in h_basis(6):
        H=N*b6*star(N);cv=acb_mat([[q] for q in val]);Hz=H*cv
        J.append([(star(cv)*Hz)[0,0].real]+[(sum((acb(0,-int(ex[i,k]))*val[i].conjugate()*Hz[i,0] for i in range(8)),acb(0))*2).real for k in range(4)])
    jets=arb_mat(list(map(list,zip(*J))));inds=list(map(int,la.qr(np.array(jets.tolist(),float),pivoting=True)[2][:5]));assert not sub(jets,list(range(5)),inds).det().contains(0)
    print("rank-24 selected coefficient rows",rr,"columns",cc,"free index",j,"eliminated contact index",p,flush=True)
    A=sub(op,rr,cc);D=A.solve(arb_mat([[c[l,0],-op[l,j]] for l in rr]))
    sol=[arb(0)]*25;direction=[arb(0)]*25;direction[j]=arb(1)
    for i,l in enumerate(cc):sol[l]=D[i,0];direction[l]=D[i,1]
    basis=list(h_basis(5))
    def matrix(v):return sum((b*acb(t) for b,t in zip(basis,v)),acb_mat(5,5))
    Q=matrix(sol);Q1=matrix(direction);t=302339
    Z=Q+Q1*acb(arb(t)/10**6);floor=arb(1)/8;Z-=acb_mat([[acb(floor) if i==j else 0 for j in range(5)] for i in range(5)])
    for i in range(5):
        assert Z[i,i].real>0
        for k in range(i+1,5):
            for l in range(i+1,5):Z[k,l]-=Z[k,i]*Z[i,l]/Z[i,i]
    # Positive optimal moment matrices in the three-column Gram kernel.
    # The entire 11-dimensional grounded collision section lies in the old image.
    keys=sorted({moment(adj(i)+j)[0] for i in W for j in W});kix={k:2*i-1 for i,k in enumerate(keys) if k}
    frame=[sp.Matrix(v) for v in [[1,1,0,0],[0,0,1,0],[0,0,0,1]]]
    gammas=[a*a.T for a in frame]+[a*b.T+b*a.T for a,b in it.combinations(frame,2)]
    for i,j in it.combinations(range(4),2):
        if (i,j)==(0,1):continue
        g=sp.zeros(4);g[i,j]=sp.I;g[j,i]=-sp.I;gammas.append(g)
    gcols=[];gjet=[]
    for g in gammas:
        full=B.T*g*B;cvec=[0]*G.shape[0]
        for i,j in it.product(range(5),repeat=2):
            k,sig=moment(adj(W[i])+W[j]);v=full[i,j]
            if k:cvec[kix[k]]+=int(sp.re(v));cvec[kix[k]+1]+=sig*int(sp.im(v))
            else:cvec[0]+=int(sp.re(v))
        gcols.append(cvec);fval,gval,_=differential(conv(full),z);gjet.append([fval,*gval])
    assert fmpz_mat(np.vstack((G.T,gcols)).tolist()).rank()==29
    JJ=arb_mat(list(map(list,zip(*gjet))));ic=list(map(int,la.qr(np.array(JJ.tolist(),float),pivoting=True)[2][:5]));assert not sub(JJ,range(5),ic).det().contains(0)
    print('eleven grounded directions in the 29-dimensional coefficient image; second contact imposes five independent conditions')
    K=acb_mat([[1,k,z0] for k,z0 in zip([0,1,-1,0,0,-2,-1,-1],val)])
    cert_cols=[]
    for Y in h_basis(3):
        M=K*Y*star(K);lhs=[];groups={}
        for i,wi in enumerate(W):
            for k,wj in enumerate(W):
                lbl,sgn=moment(adj(wj)+wi);g=M[i,k] if sgn==1 else M[i,k].conjugate()
                if lbl in groups:lhs.extend([(g-groups[lbl]).real,(g-groups[lbl]).imag])
                else:groups[lbl]=g
        cert_cols.append(lhs)
    aff=arb_mat(list(map(list,zip(*cert_cols))));af=np.array(aff.tolist(),float)
    idr=list(map(int,la.qr(af.T,pivoting=True)[2][:6]));idc=list(map(int,la.qr(af[idr],pivoting=True)[2][:6]))
    assert not sub(aff,idr,idc).det().contains(0)
    H=base+change*acb(e)
    assert all(H[i,i].real>0 for i in range(5)) and not (H[0,1]*H[1,2]*H[2,0]).imag.contains(0)
    for rr in it.combinations(range(5),2):
        assert any(not sub(H,rr,cc).det().contains(0) for cc in it.combinations(set(range(5))-set(rr),2))
    print('rank-six affine constraints on the three-column face; ten full-rank cuts; slope',differential(change,z)[0])
    print('five-dimensional exact face positive with margin > 1/8; endpoint',e,flush=True)
if __name__=='__main__':main()
