"""Contact-jet rank and exact minor on the higher-C branch at h=4."""
from c8_verify import *
from itertools import combinations_with_replacement
def verify():
    ws,ix,keys,J,T,tr,ti,ind,dat=direct(False,right=True)
    p=1009;i0=int(sp.sqrt_mod(-1,p));a=(4-3*i0)*pow(5,-1,p)%p
    pts=[i0,-i0,a,pow(a,-1,p)]
    es=[(0,)*4]+[ex(k) for k in keys for _ in (0,1)];rows=[]
    eye=np.eye(4,dtype=int);n0=[(1,0,-1,0),(0,1,0,-1)]
    def jets(z,dirs):
        out=[];j=len(dirs)
        for idx,k in enumerate(es):
            g=int(np.prod([pow(int(x),int(d),p) for x,d in zip(z,k)],dtype=object)%p)
            l=g*pow(i0,j,p);r=pow(g,-1,p)*pow(-i0,j,p);dk=np.prod([np.dot(k,s) for s in dirs],dtype=object)
            out.append(int(dk*((l+r)*pow(2,-1,p) if idx==0 or idx%2 else (l-r)*pow(2*i0,-1,p)))%p)
        return out
    g=[1]*4
    for z in [g]+[pts[j:]+pts[:j] for j in range(4)]:
        rows.append(jets(z,[]));rows.extend(jets(z,[v]) for v in eye)
    rows.extend(jets(g,[x,y]) for x in n0 for y in eye)
    rows.extend(jets(g,z) for z in combinations_with_replacement(n0,3))
    assert nmod_mat(rows,p).rank()==36
    kr=np.zeros((50,50),int);sg=kr.copy()
    for i,x in enumerate(ws):
        for j,y in enumerate(ws):
            k,t=key(adj(x)+y);kr[i,j]=ix.get(k,0);sg[i,j]=t*int(bool(k))
    tt=tr%p+1j*(ti%p);r=dat['rows'];c=dat['cols'];M=[]
    for h in c:
        i,j,b0=ind[h];B=np.outer(tt[:,i],tt[:,j].conj())*(1j if b0 else 1)
        if i!=j:B+=B.conj().T.copy()
        z=np.bincount(kr.ravel(),weights=B.real.ravel(),minlength=649)+np.bincount((kr+1).ravel(),weights=(sg*B.imag).ravel(),minlength=649)
        M.append((np.rint(z[r]).astype('int64')%p).tolist())
    assert nmod_mat(M,p).rank()==613
    print('36 independent contact-jet constraints and 613 independent folded coefficients')
if __name__=='__main__':verify()
