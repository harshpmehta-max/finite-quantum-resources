from c6_contacts import *
from c5_boundary import wordset,space,exp,rows,moment,adj
from faces import hball,isolate,star,l1
import scipy.sparse as ss,json,sys
from math import isqrt
class Center:
 def __init__(self,w):
    self.w=w;n=self.n=len(w);self.keys,co=space(w);self.co=co
    ix={k:2*i-1 for i,k in enumerate(self.keys) if k};self.nv=nv=2*len(self.keys)-1
    Pn=n*np.eye(n,dtype=np.int64)-1
    self.P=Pn/n
    A=np.zeros((nv,n,n),complex)
    for i,a in enumerate(w):
        for j,b in enumerate(w):
            k,s=moment(adj(a)+b)
            if k:A[ix[k],i,j]=1;A[ix[k]+1,i,j]=1j*s
            else:A[0,i,j]=1
    self.A=ss.csr_matrix(A.reshape(nv,-1).conj());self.At=self.A.conj().T
    # Integer coefficient maps use sum Re/Im, not a half-pair convention.
    oj=1;J=np.zeros((nv,5),np.int64);J[0,0]=1
    for k,j in ix.items():J[j,0]=1;J[j+1,1:]=exp(k)
    B=np.rint((self.A@(Pn@A@Pn).reshape(nv,-1).T).real).astype(np.int64)
    self.B=B/(n*n);K=B+n*n*J@J.T
    assert np.array_equal(K,K.T)
    self.inv=la.inv(K/(n*n));den=2**28;R=np.rint(self.inv*den).astype(np.int64)
    imax=lambda Q:int(abs(Q).max())
    assert nv*imax(K)*imax(R)+den*n*n<2**63
    res=R@K-np.eye(nv,dtype=np.int64)*den*n*n
    self.safe=arb(den)/(4*(den+max(sum(abs(int(y)) for y in v) for v in R)))
    self.lb=.5/(1+max(sum(abs(int(y)) for y in v)/den for v in R))
    assert max(sum(abs(int(y)) for y in v) for v in res)*2<den*n*n
    self.basis=la.null_space(np.ones((1,n)))
 def fit(self,c,max_iter):
    p=self.P;op=self.At;nv=self.nv;n=self.n
    co=lambda v:(self.A@v.ravel()).real
    proj=lambda y:p@(op@(self.inv@y)).reshape(n,n)@p
    q=p*0j;d=q.copy();E=self.basis
    for k in range(max_iter):
        y=q-d;v=y+proj(c-co(y));e,U=la.eigh(E.T@(v+d)@E)
        q=E@((U*np.maximum(e,4e-6))@U.conj().T)@E.T;d+=v-q
        if k%20==0 and la.norm(c-co(q))<1e-8:return q
    return None
 def verify(self,c,z,q):
    # Integer PSD factor and exact projection, plus reserve on the complement.
    n=self.n;d=10**12;Q=n*np.eye(n,dtype=np.int64)-1
    e,U=la.eigh(q-self.P*1e-6);F=U*np.sqrt(np.maximum(e,0));a=np.rint(F.real*d).astype(np.int64);b=np.rint(F.imag*d).astype(np.int64)
    assert a.dtype==np.int64 and b.dtype==np.int64
    Ar=a.astype(object);Ai=b.astype(object)
    T=Q.astype(object);re=T@(Ar@Ar.T+Ai@Ai.T)@T+T*(n*d*d//10**6);im=T@(Ai@Ar.T-Ar@Ai.T)@T
    # exact integer fold; diagonal reserve equals P/10**6
    den=n*n*d*d;keys=self.keys;ix={k:2*i-1 for i,k in enumerate(keys) if k};rr=[0]*self.nv
    for i,u in enumerate(self.w):
        for j,v in enumerate(self.w):
            k,t=moment(adj(u)+v)
            if not k:rr[0]+=re[i,j]
            else:rr[ix[k]]+=re[i,j];rr[ix[k]+1]+=t*im[i,j]
    err=sum((v-arb(int(t))/den)**2 for v,t in zip(c,rr)).sqrt()
    return arb(1)/10**6-err/self.safe.sqrt()
def run(tag):
    data=json.loads((D/f'c6_{tag}.json').read_text());results={};objs={}
    for q in data:
        name=q['label'];row=dict(h=q['h'],den=4096);theta=np.angle(np.array([a*(1+1j*b/1e9)/(1-1j*b/1e9) for a,b in q['t']]))[1:]
        try:z,h,L=isolate(row,theta)
        except (AssertionError,ZeroDivisionError):continue
        if l1(L):results[name]=5;continue
        H=hball(row);H=-acb_mat([[z[i].conjugate()*H[i,j]*z[j] for j in range(5)] for i in range(5)])
        # Insert the supporting diagonal (as a constant).
        H[0,0]+=h
        objs[name]=(H,z)
    print('exact elliptope',len(results),'pending',len(objs),flush=True)
    for key,w,iters in [(8,rows(False)[:5]+[(-1,2),(-1,3),(-1,4)],300),(24,wordset(4),500),(65,rows(False),1600)]:
        if not objs:break
        cc=Center(w);print('fixed linear map certified',key,cc.lb,flush=True)
        for name in list(objs):
            H,z=objs[name];c=cc.co(H,rows(False)[:5]);q=cc.fit(np.array(c,float),iters)
            if q is None:continue
            floor=cc.verify(c,z,q)
            if floor>0:
                results[name]=key;del objs[name]
                np.savez_compressed(D/('c6gram_'+tag+'_'+name.replace('/','_')+'.npz'),q=q)
        print(key,'certified',len(results),'remaining',len(objs),flush=True)
        (D/f'c6_equal_{tag}.json').write_text(json.dumps(results))
    print('complete',tag,len(data),len(results),flush=True)
if __name__=='__main__':run(sys.argv[1])



