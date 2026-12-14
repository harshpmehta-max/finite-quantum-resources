from push_primal import *
from c4_normals import coll,curve
import sympy as sp
from scipy.linalg import expm
from itertools import combinations
ctx.prec=300
def score(L,g):
 B=np.column_stack([np.ones(4),-np.eye(4)]).astype(int);M=sp.Matrix(B.tolist()).T*L*sp.Matrix(B.tolist())
 def num(v):
  v=sp.Rational(v);return arb(int(v.p))/int(v.q)
 def cc(v):return acb(num(sp.re(v)),num(sp.im(v)))
 return sum(cc(M[i,i]).real for i in range(5))+2*sum((cc(M[i,j])*v).real for (i,j),v in zip(edges,g))
def haar(d,rng):
 q,r=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)));v=np.diag(r);q=q*(v/abs(v));q[:,-1]/=np.linalg.det(q);return q
def chart(u):
 d=len(u);I=np.eye(d);ph=max((1,-1,1j,-1j),key=lambda v:np.linalg.svd(I+u/v,compute_uv=False)[-1]);v=u/ph;a=np.linalg.solve(I+v,I-v);a=(a-a.conj().T)/2;N=2**22
 return [int(ph.real),int(ph.imag),np.rint(a.real*N).astype(int).tolist(),np.rint(a.imag*N).astype(int).tolist()]
def unchart(data):
 pr,pi,R,J=data;d=len(R);assert all(R[i][j]==-R[j][i] and J[i][j]==J[j][i] for i,j in it.product(range(d),repeat=2))
 k=acb_mat([[acb(R[i][j],J[i][j])/2**22 for j in range(d)] for i in range(d)]);I=eye(d);u=acb(pr,pi)*(I+k).solve(I-k);det=u.det()
 for i in range(d):u[i,d-1]=u[i,d-1]/det
 return u
def herm(g,d):return np.array(g.tolist(),complex)
def ascend(L,us,steps=50):
 L=np.array(L,complex);d=us[0].shape[0];I=np.eye(d);u=np.array(us).copy()
 for k in range(steps):
  v=I-u
  grad=np.einsum('ij,jab->iab',L.conjugate(),v)
  X=u.conj().transpose(0,2,1)@grad;K=(X-X.conj().transpose(0,2,1))/2;K-=np.trace(K,axis1=1,axis2=2)[:,None,None]*I/d
  u=np.array([a@expm(.09*b) for a,b in zip(u,K)])
 return u
def test(u,d):
 # Every relative triple fails a necessary commutation condition for a common-translate two-basis model.
 for a,b,c in combinations(range(5),3):
  S=star(u[a])*u[b];T=star(u[a])*u[c]
  assert max(abs(q).lower() for q in (S*T-T*S).entries())>arb(1)/10**8
 # At least one relative unitary has d distinct eigenvalues.
 A=u[1];v=eye(d);powers=[v]
 for k in range(d-1):powers.append(powers[-1]*A)
 G=acb_mat([[tr(star(a)*b)/d for b in powers] for a in powers])
 assert G.det().real>0
def verify_law(atoms,g):
    assert len(atoms)==21
    cs=[]
    for a in atoms:
        z=phasevec(a);products=[z[i].conjugate()*z[j] for i,j in edges]
        cs.append([arb(1)]+[t for v in products for t in (v.real,v.imag)])
    M=arb_mat(list(zip(*cs)));b=arb_mat([[1]]+[[t] for v in g for t in (v.real,v.imag)])
    w=M.solve(b)
    assert all(q>0 for q in w.entries())
def main(replay=False):
 dest=D/'c4_primal.json';rng=np.random.default_rng(260411)
 params=[('collision',coll()),('split',coll(sp.Rational(1,4))),('curve',curve())];pool=robustgrid();M=np.array([features(np.exp(2j*np.pi*np.array(p)/6)) for p in pool])
 log=[] if not replay else json.loads(dest.read_text());idx=0
 for d in (6,8):
  for tag,L in params:
   if not replay:
    us=[haar(d,rng) for _ in range(4)];stages=[us,ascend(L,us,6),ascend(L,us,28)]
   last=None
   for stage in range(3):
    charts=log[idx]['charts'] if replay else [chart(v) for v in stages[stage]]
    u=[eye(d)]+[unchart(q) for q in charts];test(u,d);g=gram(u);val=score(L,g)
    assert val>0 and (last is None or val<last);last=val
    if not replay:
     try:atoms=law(g,pool,M)
     except (ValueError,ZeroDivisionError):atoms=None
     log.append(dict(d=d,tag=tag,stage=stage,charts=charts,atoms=atoms))
    atoms=log[idx]['atoms']
    if replay:verify_law(atoms,g)
    elif atoms:assert basis_check(atoms,g)>0
    print(d,tag,stage,'score',float(val),'phase law',bool(atoms),flush=True);idx+=1
 if not replay:dest.write_text(json.dumps(log))
if __name__=='__main__':main('--verify' in sys.argv)

