from push_kernel import rows,exp
from model import Model,edges,adj,moment
from c4_normals import coll,curve,B,sp
import numpy as np,scipy.sparse as ss,scs
from scipy.optimize import minimize
from pathlib import Path
from fractions import Fraction
class Abel(Model):
    def __init__(self):
        from push_mod import ex
        self.w=[tuple(j for j in w) for w in rows(False)];self.w=list(dict((exp(k),k) for k in self.w).values())
        n=len(self.w); ee=[exp(w) for w in self.w]
        def pair(i,j):
            v=tuple(b-a for a,b in zip(ee[i],ee[j]));u=tuple(-x for x in v);return (min(u,v),1 if v<=u else -1)
        keys=sorted({pair(i,j)[0] for i in range(n) for j in range(n)}-{(0,)*4});self.idx={k:2*i for i,k in enumerate(keys)};self.nv=2*len(keys);I=[];J=[];S=[];b=[]
        for j in range(2*n):
            for i in range(j,2*n):
                k,s=pair(i%n,j%n);im=(i>=n)!=(j>=n);sf=1 if i==j else np.sqrt(2.)
                if any(k):I.append(len(b));J.append(self.idx[k]+im);S.append(-sf*(s if im else 1))
                b.append(float(i==j))
        self.A=ss.csc_matrix((S,(I,J)),shape=(len(b),self.nv));self.b=np.array(b);self.cone={'s':[2*n]}
    def objective(self,h):
        out=np.zeros(self.nv);pts=np.vstack((np.zeros(4,int),np.eye(4,dtype=int)))
        for (i,j),x in zip(edges,h):
            v=tuple(pts[j]-pts[i]);u=tuple(-k for k in v);k,s=(v,1) if v<=u else (u,-1);l=self.idx[k]
            out[l]+=2*x.real;out[l+1]-=2*s*x.imag
        return out
def cov(m,L):
    M=np.array(B.T*L*B,complex)
    return np.r_[M.trace().real,m.objective([M[i,j] for i,j in edges])]
def numerics():
    for m in [Abel(),Model(),Model(True)]:
        n=len(m.w);v=ss.hstack((ss.csc_matrix(-m.b[:,None]),m.A),format='csc')
        for nm,L in [('collision',coll()),('split',coll(sp.Rational(1,4))),('circle',curve()),('invalid',coll(eps=1))]:
            cost=cov(m,L);d=dict(A=ss.vstack([v,-v],format='csc'),b=np.tile(m.b,2),c=-cost)
            sol=scs.solve(d,{'s':[2*n,2*n]},verbose=False,max_iters=3500,eps_abs=3e-7,eps_rel=3e-7)
            print(n,nm,'nuclear defect estimate',(-sol['info']['pobj']-cost[0])/2,sol['info']['status'],flush=True)
        base=cov(m,coll(eps=0));cross=cov(m,coll(eps=1))-base
        sol=scs.solve(dict(A=ss.vstack([ss.csr_matrix(cross[None,:]),v],format='csc'),b=np.r_[-1.,np.zeros(v.shape[0])],c=base),{'z':1,'s':[2*n]},verbose=False,max_iters=5000,eps_abs=5e-7,eps_rel=5e-7)
        print(n,'perturbation endpoint estimate',sol['info']['pobj'],sol['info']['status'],flush=True)
def atom():
    L=np.array(coll(eps=0),complex)
    def ratio(th):
        x=1-np.exp(1j*th)
        d=-2*(x[0].conjugate()*x[2]).imag
        return (x.conjugate()@L@x).real/d if d>1e-12 else 100+abs(d)
    xs=[minimize(ratio,s,method='BFGS',tol=1e-11) for s in [[-1.5,.6,1.5,0],[-2,1,1.5,.01],[1,-.4,-1.3,.3]]]
    res=min(xs,key=lambda x:x.fun);print('scalar contact ratio estimate',res.fun)
    pars=[Fraction(float(np.tan(t/2))).limit_denominator(10000) for t in res.x]
    z=[(1+1j*p)/(1-1j*p) for p in pars]
    ds=sp.Matrix([1-(1+sp.I*sp.Rational(p.numerator,p.denominator))/(1-sp.I*sp.Rational(p.numerator,p.denominator)) for p in pars])
    q=sp.simplify((ds.conjugate().T*coll(eps=0)*ds)[0]/(-2*sp.im(sp.conjugate(ds[0])*ds[2])))
    assert 0<q<1
    if pars==[Fraction(-5197,6724),Fraction(1670,6519),Fraction(5985,7801),Fraction(103,9158)]:assert q==sp.Rational(153367555517444898133104744042227,174534733823882928398461979268480)
    print('exact scalar upper',q, 'atom Cayley parameters',pars)
if __name__=='__main__':atom();numerics()
