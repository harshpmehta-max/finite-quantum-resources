"""Independent exact rank checks for an open two-dimensional patch of the coexistence surface."""
from c8_verify import *
def run():
    ws,ix,keys,J,T,tr,ti,ind,dat=direct(False,True)
    p=1009;i0=int(sp.sqrt_mod(-1,p));u=lambda a,b,c: (a+b*i0)*pow(c,-1,p)%p
    a=u(3,4,5)*u(12,5,13)%p;b=u(12,5,13);pts=[a,pow(a,-1,p),pow(b,-1,p),b]
    ds=np.array([(0,0,0,0)]+[ex(k) for k in keys for _ in (0,1)]);rows=[]
    for z in [[1]*4]+[pts[j:]+pts[:j] for j in range(4)]:
        pa=[np.prod([pow(int(x),int(d),p) for x,d in zip(z,k)],dtype=object)%p for k in ds]
        for j in range(-1,4):
            row=[]
            for h,g in enumerate(pa):
                h0=(g if j<0 else i0*g)%p;h1=(pow(int(g),-1,p)*(1 if j<0 else -i0))%p
                d=1 if j<0 else int(ds[h,j])
                row.append(int(d*((h0+h1)*pow(2,-1,p) if not h or h%2 else (h0-h1)*pow(2*i0,-1,p)))%p)
            rows.append(row)
    assert nmod_mat(rows,p).rank()==25
    kr=np.zeros((50,50),int);sg=kr.copy()
    for i,x in enumerate(ws):
        for j,y in enumerate(ws):
            k,t=key(adj(x)+y);kr[i,j]=ix.get(k,0);sg[i,j]=t*int(bool(k))
    tt=tr%p+1j*(ti%p);r=dat['rows'];c=dat['cols'];M=[]
    for h in c:
        i,j,b0=ind[h];B=np.outer(tt[:,i],tt[:,j].conj())*(1j if b0 else 1)
        if i!=j:B+=B.conj().T.copy()
        v=np.bincount(kr.ravel(),weights=B.real.ravel(),minlength=649)+np.bincount((kr+1).ravel(),weights=(sg*B.imag).ravel(),minlength=649)
        M.append((np.rint(v[r]).astype('int64')%p).tolist())
    assert nmod_mat(M,p).rank()==624
    print('exact ranks 25 independent contact jets and 624 independent folded coefficients')
if __name__=='__main__':run()
