from push_face import *
from cert import moment,adj
import itertools as it
def arrays(w):
 cls=[moment(adj(a)+b) for a in w for b in w]
 keys=sorted(set(k for k,s in cls))
 labs={k:2*i-1 for i,k in enumerate(keys) if k}
 ks=np.array([labs.get(k,0) for k,s in cls]).reshape(len(w),-1);sg=np.array([s for k,s in cls]).reshape(len(w),-1)
 return keys,ks,sg
f0=StrikeFace('trans')
K,ix,S=arrays(w);c=np.array(f0.c,float);E=np.prod(np.array(f0.pts,complex)[None,:,:]**(-np.array(f0.ex)[:,None,:]),axis=2)
def test(ids,r,rep=1):
 kk=ix[np.ix_(ids,ids)];ss=S[np.ix_(ids,ids)]
 labels=sorted(set(kk.flat)-{0});sel=[0]+[j+h for j in labels for h in (0,1)]
 if max(abs(np.delete(c,sel)),default=0)>1.e-8:return None
 u=la.null_space(E[ids].conj().T);n=u.shape[1]
 D=[np.eye(len(ids))]+[m for j in labels for m in ((kk==j).astype(complex),(kk==j)*(1j*ss))]
 b=u.conj().T@np.array(D)@u;cc=c[sel];v=b.reshape(len(cc),-1)
 mat=np.column_stack([v.real,v.imag]);q,R,rowsel=la.qr(mat.T,mode='economic',pivoting=True)
 rank=sum(abs(np.diag(R))>1e-8);ss0=rowsel[:rank]
 sol=la.lstsq(mat,cc,cond=1e-8)[0]
 if max(abs(mat@sol-cc))>1e-8:return None
 if rank==n*n:
  z=(sol[:n*n]+1j*sol[n*n:]).reshape(n,n);val=la.eigvalsh(z)
  if min(val)<-1e-7 or sum(val>1e-7)>r:return None
 a=b[ss0];target=cc[ss0];rng=np.random.default_rng(123)
 def un(y):return (y[:n*r]+1j*y[n*r:]).reshape(n,r)
 def fun(y):
  z=un(y);return np.einsum('aij,ij->a',a.conj(),z@z.conj().T).real-target
 def jac(y):
  j=(a@un(y)).reshape(rank,-1);return 2*np.column_stack([j.real,j.imag])
 best=9
 for j in range(rep):
  x=least_squares(fun,rng.normal(size=2*n*r)*.2,jac=jac,max_nfev=160)
  er=np.max(abs(fun(x.x)));best=min(best,er)
  if er<1e-7:
   z=u@un(x.x);np.savez(D0/f'push_trans_{len(ids)}_{r}.npz',ids=ids,Z=z)
   print('FOUND',r,ids,er,rank,np.linalg.matrix_rank(jac(x.x),tol=1e-7),flush=True)
   return 0
 return best
def run():
 piv=[w.index((-i,j)) for i,j in it.permutations(range(1,5),2)]
 anchors=list(range(5));sets=[tuple(anchors+list(g)) for g in it.combinations(piv,3)]
 fixed=[37,38,39];sets+= [tuple(anchors+fixed+[j]) for j in range(5,65) if j not in fixed]
 sets+= [tuple(anchors+fixed+list(a)) for a in it.combinations([5,6,7,8]+[v for v in piv if v not in fixed],2)]
 sets+= [tuple(anchors+piv),tuple(list(range(9))+piv)]
 result={}
 for ids in sets:
  for r in (2,3):
   val=test(list(ids),r)
   group=(len(ids),r);data=result.setdefault(group,[0,0,9]);data[0]+=1
   if val is not None:data[1]+=1;data[2]=min(val,data[2])
 print(result)
if __name__=='__main__':run()
