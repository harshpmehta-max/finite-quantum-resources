from strike import *
import correct
from correct import Face,star,eye,powers,degree
from faces import sup
from model import rows,moment,adj
from flint import arb,acb,arb_mat,acb_mat,ctx
from fractions import Fraction
import scipy.sparse as ss
import json
ctx.prec=190
correct.D=D
def cyc_system(name,x):
    R=real(name);S=skew(name);r=x[4];n=4
    z=[acb(0,t).exp() for t in x[:4]];v=[1-t for t in z]
    L=[[acb(arb(float(R[i,j])),r*arb(float(S[i,j]))) for j in range(n)] for i in range(n)]
    V=[sum(row[k]*v[k] for k in range(n)) for row in L]
    dr=[sum(acb(0,arb(float(S[i,j])))*v[j] for j in range(n)) for i in range(n)]
    h=sum(t.conjugate()*s for t,s in zip(v,V)).real
    g=[2*(acb(0,1)*z[i].conjugate()*V[i]).real for i in range(n)]
    hess=[[2*(z[i].conjugate()*(L[i][j]*z[j]+(V[i] if i==j else 0))).real for j in range(n)] for i in range(n)]
    gr=[2*(acb(0,1)*z[i].conjugate()*dr[i]).real for i in range(n)]
    return arb_mat(5,1,g+[h]),arb_mat([row+[c] for row,c in zip(hess,gr)]+[g+[sum(t.conjugate()*s for t,s in zip(v,dr)).real]])
def coeffs(name):
    if name=='ray':
        p=(arb(6)*arb(2).sqrt()-1);r=(p+(p*p-48).sqrt())/12
        d=((1-r)/3).sqrt();w=acb(-1,arb(3).sqrt())/2
        x=(1+d+((1+d)**2-4*d*(1+d)).sqrt())/2;y=1+d-x
        pts=[[w**k]+[a+b*w**((j+k)%3)-d*w**((2*(j+k))%3) for j in range(3)] for a,b in [(x,y),(y,x)] for k in range(3)]
        P=[0,0,1,1,1];Q=[0,0,1,w**2,w];T=[acb(q).conjugate() for q in Q];N=acb_mat(5,5)
        for i in range(5):
            for j in range(5):
                N[i,j]=acb(((P[j] if i==0 else 0)+(Q[j] if i==1 else 0)))/6
        M=N+star(N)-acb_mat([[a.conjugate()*b/(18*d) for b in T] for a in T])
        h=1+d/2-sum(M[i,i].real for i in range(5))
        return r,h,M,pts
    data=np.load(D/(name+'.npz')); x=[arb(float(t)) for t in np.r_[data['points'][1],data['r']]]
    for _ in range(7):
        f,J=cyc_system(name,x);dx=J.solve(f);x=[(t-dx[i,0]).mid() for i,t in enumerate(x)]
    rad=arb(2)**-125;box=[t+arb(0,rad) for t in x];f,J=cyc_system(name,x);inv=J.inv();_,K=cyc_system(name,box)
    assert sup(arb_mat([[int(i==j) for j in range(5)] for i in range(5)])-inv*K)<arb(1)/2 and sup(inv*f)<rad/2
    r=box[-1]
    if name=='cyc':
        x=(arb(5).sqrt()-2).sqrt();c=2*x/(1+x*x);s1=(1-x*x)/(1+x*x)
        m=acb(x,(1-x*x).sqrt());d=acb(c,s1);a=m*d.conjugate();b=m*d
        rp=(1+x*x)/(4*x*(1-x*x));special=[a.conjugate(),a,b,b.conjugate()]
        assert box[-1].contains(rp) and all(t.contains(v.arg()) for t,v in zip(box[:4],special))
        r=rp
    R=real(name);S=skew(name);L=acb_mat([[acb(float(R[i,j]),r*arb(float(S[i,j]))) for j in range(4)] for i in range(4)])
    B=acb_mat([[1]+[-int(i==j) for j in range(4)] for i in range(4)]);M=-star(B)*L*B
    h=-sum(M[i,i].real for i in range(5)); phases=[acb(0,t).exp() for t in box[:4]]
    if name=='cyc':phases=special
    pts=[[acb(1)]*4,phases]
    if name=='cyc':pts.extend([phases[k:]+phases[:k] for k in range(1,4)])
    return r,h,M,pts
class StrikeFace(Face):
    def __init__(self,name,indices=None):
        r,h,H,pts=coeffs(name);self.r=r;self.h=h;self.pts=pts;self.case=name
        w=rows(False)
        self.ids=list(range(len(w))) if indices is None else list(indices)
        self.w=[w[i] for i in self.ids];self.N=N=len(self.w);self.ex=[degree(t,4) for t in self.w]
        prod=lambda a,b:moment(adj(a)+b)
        keys=sorted({prod(a,b)[0] for a in self.w for b in self.w if prod(a,b)[0]})
        idx={k:2*j+1 for j,k in enumerate(keys)}
        self.nv=nv=1+2*len(keys);self.deg=[(0,)*4]+[degree(k,4) for k in keys for _ in range(2)]
        self.loc=loc=[[] for _ in range(nv)]
        for i,a in enumerate(self.w):
            for j,b in enumerate(self.w):
                k,s=prod(a,b)
                if not k:loc[0].append((i,j,1))
                else:loc[idx[k]].append((i,j,1));loc[idx[k]+1].append((i,j,1j*s))
        rr=[];cc=[];vv=[]
        for k,items in enumerate(loc):
            for i,j,v in items:rr.append(k);cc.append(i*N+j);vv.append(complex(v).conjugate())
        self.A=ss.csr_matrix((vv,(rr,cc)),shape=(nv,N*N))
        c=[arb(0)]*nv;c[0]=h
        for i,j in edges:
            k,s=prod(w[i],w[j]);v=H[i,j]
            if k not in idx:assert v==0;continue
            c[idx[k]]-=2*v.real;c[idx[k]+1]+=2*s*v.imag
        self.c=c;self.name=name+'_'+str(N)
        for z in self.pts:
            zz=[acb(1)]+z
            assert (h-sum(2*(zz[i].conjugate()*H[i,j]*zz[j]).real for i,j in edges)).contains(0)
if __name__=='__main__':
    for name in sys.argv[2:]:
        f=StrikeFace(name)
        print(name,'isolated',f.r,'contacts',len(f.pts),flush=True)
        if sys.argv[1]=='fit':f.fit()
        f.verify()



