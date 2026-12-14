"""Contact-centered cyclic or commutative sum-of-squares construction and interval verification."""
from model import *
from radial import isolate as radial_root,characters,labels
from faces import isolate as phase_root,matH,optima,eye,star
from flint import acb,arb
import scipy.linalg as la
import json,sys
def degree(w,n):return tuple(w.count(i)-w.count(-i) for i in range(1,n+1))
def powers(z,ex):
    v=acb(1)
    for a,k in zip(z,ex):
        if k:v*=a**int(k)
    return v
class Face:
    def __init__(self,name):
        nc=(name=='bargmann' or name.startswith(('box_','dir_')));n=4 if nc else 5
        if nc:
            self.w=rows(False);ex=list(map(lambda w:degree(w,n),self.w))
            prod=lambda i,j:moment(adj(self.w[i])+self.w[j])
            keydeg=lambda k:degree(k,n)
            row=(json.loads((D/('directions.json' if name.startswith('dir_') else 'box.json')).read_text())[int(name[4:])] if name.startswith(('box_','dir_')) else json.loads((D/'global.json').read_text())[name]);a=np.angle(optima(matH(row))[0][1][1:])
            z,h,_=phase_root(row,a);self.pts=[z[1:]]
            hs=[acb(a,b)/row['den'] for a,b in row['h']]
            pairs=edges
        else:
            gen=[tuple(int(i==j)*s for j in range(n)) for i in range(n) for s in (-1,1)]
            ex=sorted(set([tuple([0]*n)]+gen+[tuple(a+b for a,b in zip(g,k)) for k in gen for g in gen]));self.w=ex
            def prod(i,j):
                d=tuple(b-a for a,b in zip(ex[i],ex[j]));r=tuple(-k for k in d)
                return (d,1) if d<=r else (r,-1)
            keydeg=lambda k:k
            x,z=radial_root(name);self.pts=[t[1:] for t in characters(name,z)];h=x[-5]
            pairs=[];hs=[]
            for k,v in enumerate(labels(name)):
                for e in v:pairs.append(e);hs.append(acb(x[k-4]/(2*len(v))))
        self.ex=ex;N=len(ex);self.N=N
        keys=sorted({prod(i,j)[0] for i in range(N) for j in range(N)})
        zero=prod(0,0)[0];keys=[k for k in keys if k!=zero]
        idx={k:2*j+1 for j,k in enumerate(keys)}
        self.nv=nv=1+2*len(keys)
        self.deg=[tuple([0]*n)]+[keydeg(k) for k in keys for _ in range(2)]
        self.loc=loc=[[] for _ in range(nv)]
        for i in range(N):
            for j in range(N):
                k,s=prod(i,j)
                if k==zero:loc[0].append((i,j,1))
                else:loc[idx[k]].append((i,j,1));loc[idx[k]+1].append((i,j,1j*s))
        rr=[];cc=[];vv=[]
        for k,items in enumerate(loc):
            for i,j,v in items:rr.append(k);cc.append(i*N+j);vv.append(complex(v).conjugate())
        self.A=ss.csr_matrix((vv,(rr,cc)),shape=(nv,N*N))
        c=[arb(0)]*nv;c[0]=h
        ix=list(range(n+1)) if nc else [ex.index(tuple([0]*n))]+[ex.index(tuple(int(k==j) for j in range(n))) for k in range(n)]
        for (i,j),v in zip(pairs,hs):
            k,s=prod(ix[i],ix[j]);c[idx[k]]-=2*v.real;c[idx[k]+1]+=2*s*v.imag
        self.c=c; self.h=h;self.name=name
    def spaces(self):
        E=acb_mat([[powers(z,tuple(-v for v in w)) for z in self.pts] for w in self.ex])
        P=eye(self.N)-E*(star(E)*E).inv()*star(E)
        jj=[];n=len(self.ex[0])
        for z in self.pts:
            v=[powers(z,d) for d in self.deg]
            for l in range(n+1):
                w=v if l==0 else [t*acb(0,d[l-1]) for t,d in zip(v,self.deg)]
                jj.append([t.real if j==0 or j%2 else t.imag for j,t in enumerate(w)])
        return P,list(zip(*jj))
    def fit(self):
        P,J=self.spaces();p=np.array([[complex(P[i,j]) for j in range(self.N)] for i in range(self.N)])
        j=np.array([[float(t) for t in row] for row in J]);b=self.A.toarray().conj().reshape(-1,self.N,self.N)
        B=(self.A@(p@b@p).reshape(self.nv,-1).T).real;c=np.array([float(k) for k in self.c])
        mat=B+j@j.T;ev=np.linalg.eigvalsh(mat)
        print('spectrum',self.name,self.N,self.nv,ev[:4],np.max(abs(c@j)),flush=True)
        inv=la.pinvh(mat,rtol=1e-12);op=self.A.conj().T
        Pbasis=la.eigh(p)[1][:,len(self.pts):]
        coeff=lambda x:(self.A@x.ravel()).real
        corr=lambda x:p@(op@(inv@x)).reshape(self.N,self.N)@p
        q=p*0;d=q.copy();ridge=5e-6
        for k in range(12001):
            z=q-d;f=z+corr(c-coeff(z))
            e,V=la.eigh(Pbasis.conj().T@(f+d)@Pbasis)
            q=Pbasis@((V*np.maximum(e,ridge))@V.conj().T)@Pbasis.conj().T;d+=f-q
            if k%200==0:
                err=np.linalg.norm(c-coeff(q))
                if k%2000==0:print('fit',self.name,k,err,flush=True)
                if err<3e-10:break
        np.savez_compressed(D/(self.name+'_face.npz'),q=q)
        print('final',self.name,err)
    def verify(self):
        P,J=self.spaces();N=self.N;nv=self.nv;K=2**23
        def rnd(v):
            u=int(round(float(v)*K));assert abs(v-arb(u)/K)<arb(1)/K
            return u
        pr=np.array([[rnd(P[i,j].real) for j in range(N)] for i in range(N)],dtype=np.int64)
        pi=np.array([[rnd(P[i,j].imag) for j in range(N)] for i in range(N)],dtype=np.int64)
        assert (pr==pr.T).all() and (pi==-pi.T).all()
        j=np.array([[rnd(v) for v in row] for row in J],dtype=np.int64)
        ar=self.A.real.astype(np.int64);ai=-self.A.imag.astype(np.int64);ar.eliminate_zeros();ai.eliminate_zeros()
        B=np.zeros((nv,nv),dtype=np.int64)
        for k,ls in enumerate(self.loc):
            rr,cc,vs=zip(*ls);sg=np.array([int(complex(v).real) or int(complex(v).imag) for v in vs])
            r=pr[:,rr]*sg;s=pi[:,rr]*sg
            re=r@pr[cc,:]-s@pi[cc,:];im=r@pi[cc,:]+s@pr[cc,:]
            if complex(vs[0]).imag:re,im=-im,re
            B[:,k]=ar@re.ravel()+ai@im.ravel()
        cnt=max(map(len,self.loc));assert cnt*(K+2*N)**2<2**60
        assert max(sum(int(v)**2 for v in row) for row in j)<2**60
        B+=j@j.T;assert (B==B.T).all()
        # Choose a rational shift sized to the exact map conditioning.
        a=np.linalg.eigvalsh(B.astype(float)/K**2)[0];shift=2.**min(-1,int(np.floor(np.log2(max(a,1e-14))))-1)
        shift=F(shift);B-=int(shift*K*K)*np.eye(nv,dtype=np.int64)
        L=np.rint(la.cholesky(B.astype(float)/(K*K),lower=True)*K).astype(np.int64)
        assert max(sum(int(v)**2 for v in row) for row in L)<2**60
        R=B-L@L.T;dr=F(max(sum(abs(int(z)) for z in row) for row in R),K*K)
        # Bound operator perturbations using the actual Frobenius norm of J.
        dj=F(int(np.sqrt(j.size))+1,K);dp=F(2*N,K)
        jsize=int(np.ceil(np.linalg.norm(j.astype(float)/K)))+1
        assert sum(int(v)**2 for v in j.ravel())<jsize**2*K*K
        lb=shift-dr-cnt*dp*(2+dp)-dj*(2*jsize+dj)
        assert lb>0,(shift,dr,lb)
        q=np.load(D/(self.name+'_face.npz'))['q'];pc=np.array([[complex(P[i,j]) for j in range(N)] for i in range(N)])
        rho=arb(1)/10**6;e,V=la.eigh(q-pc*1e-6);f=V*np.sqrt(np.maximum(e,0))
        U=acb_mat([[acb(round(t.real*10**14),round(t.imag*10**14))/10**14 for t in row] for row in f])
        G=P*(U*star(U)+eye(N)*rho)*P
        rr=[]
        for k,ls in enumerate(self.loc):
            val=sum((G[i,j]*acb(int(complex(v).real),-int(complex(v).imag))).real for i,j,v in ls)
            rr.append(self.c[k]-val)
        err=sum(t*t for t in rr).sqrt();floor=rho-err/(arb(lb.numerator)/lb.denominator).sqrt()
        assert floor>arb(1)/2_000_000,(floor,err)
        print('exact',self.name,self.h,'Gram margin > 1/2000000','residual',err,flush=True)
from flint import acb_mat
if __name__=='__main__':
    for case in sys.argv[2:]:
        f=Face(case)
        if sys.argv[1]=='fit':f.fit()
        f.verify()


