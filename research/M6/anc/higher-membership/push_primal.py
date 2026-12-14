from pathlib import Path
import itertools as it,sys,json
import numpy as np
from scipy.optimize import linprog
from flint import acb,arb,acb_mat,arb_mat,ctx
ctx.prec=220
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'referee/mn_certificates/kl'))
from search import phase,matrix,edges
def star(x):return x.conjugate().transpose()
def tr(x):return sum(x[i,i] for i in range(x.nrows()))
def eye(d):return acb_mat([[int(j==k) for j in range(d)] for k in range(d)])
def diag(v):return acb_mat([[v[j] if j==k else 0 for k in range(len(v))] for j in range(len(v))])
def rt(n,j=1):return acb(0,2*arb.pi()*(j%n)/n).exp()
def F(d):return acb_mat([[rt(d,i*j)/arb(d).sqrt() for j in range(d)] for i in range(d)])
def shift(d):return acb_mat([[int((j+1)%d==i) for j in range(d)] for i in range(d)])
def emb(g,d):return acb_mat([[g[i,j] if max(i,j)<g.nrows() else int(i==j) for j in range(d)] for i in range(d)])
def tensor(a,b):return acb_mat([[a[i//b.nrows(),j//b.ncols()]*b[i%b.nrows(),j%b.ncols()] for j in range(a.ncols()*b.ncols())] for i in range(a.nrows()*b.nrows())])
def family(tag):
 d=int(tag[-1]);I=eye(d);X=shift(d);Z=diag([rt(d,k) for k in range(d)]);T=F(d)
 if tag=='hesse3':
  v=acb_mat([[0],[1/arb(2).sqrt()],[-1/arb(2).sqrt()]]);vs=[X**i*Z**j*v for i,j in [(0,0),(0,1),(1,0),(2,1)]]
  return d,[g*star(g) for g in vs],'hesse'
 if tag.startswith('mub'):
  if d==4:
   b=F(2);frames=[I,tensor(b,b),tensor(diag([1,rt(4)])*b,diag([1,rt(4)])*b)]
  else:frames=[I,T,diag([rt(d,k*k) for k in range(d)])*T]
  R=T*diag([rt(19,(i+1)**2) for i in range(d)])*T*diag([rt(17,(i+1)**3) for i in range(d)])
  return d,[X,Z**(d//2),*[R*q for q in frames]],'pair'
 if tag.startswith('tet'):
  a=diag([rt(4),-rt(4)]);s=acb(1,1)/2;t=acb(1,1)/2;b=acb_mat([[s,t],[-t.conjugate(),s.conjugate()]])
  A,B=(emb(a,d),emb(b,d)) if d==3 else (tensor(a,eye(2)),tensor(b,eye(2))) # product representation, and no faithfulness assumption
 elif tag.startswith('a5') and d==3:
  g=(arb(5).sqrt()+1)/4;h=g-arb(1)/2
  A=acb_mat([[-arb(1)/2,g,h],[g,h,arb(1)/2],[h,arb(1)/2,-g]]);B=X
 elif tag.startswith('a5'):
  def perm(s):return acb_mat([[int(i==s[j]) for j in range(5)] for i in range(5)])
  v=acb_mat([[1/arb(5).sqrt()-int(i==4)] for i in range(5)])
  H=eye(5)-2*v*star(v)/(star(v)*v)[0,0]
  def restrict(s):
   b=H*perm(s)*H;return acb_mat([[b[i,j] for j in range(4)] for i in range(4)])
  A=restrict([1,2,3,4,0]);B=restrict([1,2,0,3,4])
 elif tag.startswith('psl'):
  A=emb(diag([rt(7,k) for k in [1,2,4]]),d)
  a,b,c=[2*(2*arb.pi()*k/7).sin()/arb(7).sqrt() for k in (1,2,3)]
  B=emb(acb_mat([[c,-b,-a],[-b,-a,c],[-a,c,-b]]),d)
 else:A=X;B=Z
 # A non-eigenbasis for the group action. Its columns carry reproducible spectral interpolations.
 seed=diag([rt(17,(i+1)**3) for i in range(d)])*T
 return d,[q*seed for q in [I,A,B,A*B,B*A]],'frames'
def make(tag,t):
 d,frames,mode=family(tag);ks=[1+(a*t+b)%14 for a,b in [(1,0),(3,5),(5,1),(9,4),(11,7)]]
 if mode=='hesse':us=[eye(d)]+[eye(d)+(rt(16,k)-1)*q for q,k in zip(frames,ks)]
 else:
  def gate(q,j):return q*diag([rt(17 if tag=='mubplus4' else 16,ks[j]*(k*k+(2*j+1)*k)) for k in range(d)])*star(q)
  us=[gate(q,j) if mode!='pair' or j>=2 else q for j,q in enumerate(frames)]
 return [star(us[0])*u for u in us]
def gram(us):return [tr(star(us[i])*us[j])/us[0].nrows() for i,j in edges]
def fluxes(g):
 vals={(i,j):t for (i,j),t in zip(edges,g)};vals.update({(j,i):t.conjugate() for (i,j),t in zip(edges,g)})
 out=[]
 for k in (3,4,5):
  values=[]
  for a in it.combinations(range(5),k):
   for b in it.permutations(a[1:]):
    if b[0]>b[-1]:continue
    v=(a[0],*b);s=acb(1)
    for i,j in zip(v,v[1:]+v[:1]):s*=vals[i,j]
    values.append(abs(s.imag))
  out.append(max(values,key=float))
 return out
def features(z):
 t=[z[i].conjugate()*z[j] for i,j in edges]
 return np.array([1.]+[k for v in t for k in (v.real,v.imag)],float)
def robustgrid():return [[0,*q] for q in it.product(range(6),repeat=4)]
def phasevec(p):return ([rt(6,k) for k in p] if isinstance(p[0],int) else [acb(s*(10**14-t*t),s*2*10**7*t)/(10**14+t*t) for s,t in p])
def basis_check(atom,g):
 b=arb_mat([[1]]+[[t] for z in g for t in (z.real,z.imag)]);cs=[]
 for p in atom:
  z=phasevec(p);v=[z[i].conjugate()*z[j] for i,j in edges];cs.append([arb(1)]+[t for x in v for t in (x.real,x.imag)])
 w=arb_mat(list(zip(*cs))).solve(b)
 return min(w.entries(),key=float)
def law(g,pool,A):
 target=np.array([1]+[float(v) for z in g for v in (z.real,z.imag)])
 # Work on the ray from the identity. A strict outward LP point gives room for a positive basis at the target.
 pn=list(pool);M=A.copy()
 for step in range(41):
  o=linprog(np.zeros(len(pn)),A_eq=M.T,b_eq=target,bounds=(0,None),method='highs')
  if o.success:
   active=np.flatnonzero(o.x>1e-9)
   if len(active)==21:
    atom=[pn[i] for i in active];v=basis_check(atom,g)
    if v>0:return atom
  rhs=np.zeros(21);rhs[0]=1
  R=np.column_stack([M.T,-(target-rhs)])
  radial=linprog([0]*len(pn)+[-1],A_eq=R,b_eq=rhs,bounds=(0,None),method='highs')
  if not radial.success:raise ValueError(radial.message)
  y=radial.eqlin.marginals[1:];h=(y[::2]-1j*y[1::2])/2
  if o.success:# break degeneracy with a deterministic generic scalar atom
   z=np.exp(2j*np.pi*np.r_[0,[(step+i+1)**3%97/97 for i in range(4)]])
   # subtract its small positive contribution, then use 22 atoms and a fixed weight
   bfeat=features(z)
  else:_,z=phase(h)
  p=[[s,round(10**7*s*a.imag/(1+s*a.real))] for a in z for s in [1 if a.real>=0 else -1]]
  pn.append(p);M=np.vstack([M,features(np.array(phasevec(p),complex))])
 raise ValueError('positive basis missing')
families=['hesse3','weyl3','tet3','a53','psl3','tet4','a54','psl4','weyl4','weyl5','mub3','mub4','mub5','mubplus4']
def main():
 pool=robustgrid();A=np.array([features(np.exp(2j*np.pi*np.array(p)/6)) for p in pool]);log=[]
 for tag in families:
  vv=[];bad=[]
  for t in range(8):
   us=make(tag,t);g=gram(us);v=fluxes(g)
   try:
    if tag=='hesse3':atom='exchangeable'
    elif tag.startswith('weyl'):atom='two-bases'
    else:atom=law(g,pool,A)
   except (ValueError,ZeroDivisionError) as e:atom=None;bad.append(t)
   vv.append([float(x) for x in v]);log.append(dict(tag=tag,t=t,flux=vv[-1],atoms=atom))
  print(tag,'max',np.max(vv,axis=0),'unsolved',bad,flush=True)
  (D/'push_primal.json').write_text(json.dumps(log))
if __name__=='__main__':main()


