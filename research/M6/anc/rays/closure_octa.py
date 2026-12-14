"""Octahedral symmetry reduction of exact cyclic-coefficient constraints."""
import sys,itertools as it
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D/'kl'))
from model import adj,moment
import numpy as np,scipy.linalg as la
oo=np.exp(1j*np.pi/4);sq=np.sqrt(2)
X=np.array([[1,0],[0,1],[1/sq,1/sq],[1/sq,1j/sq],[1/sq,-1/sq],[1/sq,-1j/sq]],complex).T
C=X.conj().T@X
def grp():
 trans=[]
 for g,anti in [(np.array([[1,1],[1,-1]])/sq,False),(np.diag([1,1j]),False),(np.eye(2),True)]:
  V=g@(X.conj() if anti else X);dot=X.conj().T@V;p=np.argmax(abs(dot),axis=0)
  e=np.rint(np.angle(dot[p,np.arange(6)])/(np.pi/4)).astype(int)%8
  trans.append((p,e,anti))
 return trans
def layout(keys):
 acts=grp();keys=set(keys);coords={():[(0,1,0)]};dim=1;roots=[]
 for root in sorted(keys):
  if root in coords:continue
  pars={root:(0,0)};todo=[root];valid=set(range(8)) # allowed complex phases of root in units pi/8 modulo pi
  while todo:
   w=todo.pop();aa,t=pars[w]
   for p,e,h in acts:
    w1=tuple((1+int(p[abs(i)-1]))*(1 if i>0 else -1) for i in w)
    k,sg=moment(w1);ss=-sum((1 if i>0 else -1)*int(e[abs(i)-1]) for i in w)
    # anti: conjugate m(w)=zeta^ss conj^b m(k)
    aa1=(((-1)**h)*aa-ss)*sg%8;t1=t^int(h)^int(sg<0)
    if k not in pars:pars[k]=(aa1,t1);todo.append(k)
    else:
     aa0,t0=pars[k]
     valid={l for l in valid if (2*aa1+(-1)**t1*l-2*aa0-(-1)**t0*l)%16==0}
  rr=[0,4] if len(valid)==8 else sorted(valid)
  assert len(rr)<=2
  if len(valid) not in (8,1,0):raise Exception(valid)
  for k,(aa,t) in pars.items():coords[k]=[(dim+i,1,(2*aa+(-1)**t*l)%16) for i,l in enumerate(rr)]
  roots.extend([(root,l) for l in rr]);dim+=len(rr)
 return dim,coords,roots
def setup(which):
 pos=range(1,7)
 N=[()]+[(-i,j) for i in pos for j in pos if i!=j]
 if which not in ('31','split'):N += [(i,-j) for i in pos for j in pos if i!=j]
 blocks=[N] if which!='split' else [N,[()]+[(i,-j) for i in pos for j in pos if i!=j]]
 if which=='full':blocks += [[(s*i,) for i in pos] for s in (1,-1)]+[[(s*i,s*j) for i in pos for j in pos] for s in (1,-1)]
 keys={moment(adj(a)+b)[0] for w in blocks for a in w for b in w}
 nv,coords,roots=layout(keys);ms=[];maps=[];objective=np.zeros(nv);objective[0]=9+3*np.sqrt(6)
 for i,j in it.product(pos,repeat=2):
  k,s=moment((-i,j))
  for l,_,e in coords[k]:objective[l]-=(C[i-1,j-1]*np.exp(1j*np.pi/8*e*s)).real
 for w in blocks:
  n=len(w);m=np.zeros((nv,n,n),complex);ls=[]
  for i,a in enumerate(w):
   for j,b in enumerate(w):
    k,s=moment(adj(a)+b)
    for l,_,e in coords[k]:
     m[l,i,j]=np.exp(1j*np.pi*(e*s%16)/8);ls.append((l,i,j,e*s%16))
  ms.append(m);maps.append(ls)
 zs=[]
 for nx,ny,nz in it.product((-1,1),repeat=3):
  u=np.array([np.sqrt((1+nz/np.sqrt(3))/2),(nx+1j*ny)/np.sqrt(6*(1+nz/np.sqrt(3)))])
  z=X.conj().T@u;z=z/abs(z);zs.append(z)
 def ev(w,z):return np.prod([z[abs(i)-1] if i>0 else z[abs(i)-1].conjugate() for i in w])
 ps=[];selpt=[]
 for w in blocks:
  v=np.array([[ev(a,z).conjugate() for z in zs] for a in w])
  rr=np.linalg.matrix_rank(v,1.e-8);cols=la.qr(v,pivoting=True)[2][:rr];S=la.orth(v[:,cols]);ps.append(np.eye(len(w))-S@S.conj().T);selpt.append(cols)
 return blocks,ms,objective,ps,maps,selpt
def fit(which):
 blocks,ms,c,ps,maps,selpt=setup(which)
 ds=[p@m@p for m,p in zip(ms,ps)];nv=len(c)
 a=np.concatenate([m.reshape(nv,-1) for m in ds],axis=1);B=(a.conj()@a.T).real
 ev,vc=la.eigh(B);keep=ev>1.e-7;inv=(vc[:,keep]/ev[keep])@vc[:,keep].T
 print(which,len(c),sum(keep),ev[:5],'incompat',np.linalg.norm(c-B@inv@c),flush=True)
 proj=lambda l:[np.einsum('i,ijk->jk',l,m) for m in ds]
 meas=lambda q:sum(np.einsum('ijk,jk->i',m.conj(),z).real for m,z in zip(ms,q))
 q=[0*p for p in ps];err=[p*0 for p in ps];ridge=0.0001;Us=[la.eigh(p)[1][:,len(cols):] for p,cols in zip(ps,selpt)]
 for t in range(3001):
  y=[a-b for a,b in zip(q,err)];cor=proj(inv@(c-meas(y)))
  f=[a+b for a,b in zip(y,cor)]
  for k,u in enumerate(Us):
   v,V=la.eigh(u.conj().T@(f[k]+err[k])@u)
   q[k]=u@((V*np.maximum(v,ridge))@V.conj().T)@u.conj().T
   err[k]+=f[k]-q[k]
  if t%25==0:
   res=np.linalg.norm(c-meas(q))
   if res<1e-9:break
   if t%500==0:print(t,res,flush=True)
 print('finished',which,res,flush=True)
 if res<1e-8:np.savez(D/('closure_octa_'+which+'.npz'),**{str(k):v for k,v in enumerate(q)})
if __name__=='__main__':
 for which in sys.argv[1:]:fit(which)


