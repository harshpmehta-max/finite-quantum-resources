from pathlib import Path
from itertools import product
import numpy as np
from flint import nmod_mat
p=401;x=101;ii=20;b=53;D=Path(__file__).resolve().parent
inv=lambda a:pow(int(a)%p,-1,p)
ex=sorted(v for v in product(range(-2,3),repeat=4) if sum(map(abs,v))<=2)
e=np.eye(4,dtype=int);enc=np.array([1,9,81,729]);f=np.array(ex)@enc;ee=e@enc
xx=x*x%p;c=2*x*inv(1+xx)%p;ss=(1-xx)*inv(1+xx)%p;m=(x+ii*(1+xx)*inv(b))%p
h=(c+ii*ss)%p;a=m*inv(h)%p;b0=m*h%p;z=[inv(a),a,b0,inv(b0)]
sc=ii*(1+xx)*inv(4*x*(1-xx))%p
tar={0:8}
for i,ei in enumerate(ee):
 tar[ei]=tar[-ei]=-1
 v=ee[(i+1)%4]-ei;tar[v]=sc;tar[-v]=-sc
V=np.array([[1]+[np.prod([pow(z[(i+g)%4],t,p) for i,t in enumerate(tup)],dtype='int64')%p for g in range(4)] for tup in ex],dtype=np.int64)
B=np.array([[inv(v) for v in row] for row in V]);W=[(),(1,),(2,),(3,),(4,),(-2,),(-4,),(1,2),(1,4),(3,2),(3,4)]
def nmat(a):return nmod_mat(a.tolist(),p)
def null(A):
 m,n=nmat(A).nullspace()
 return np.array(m.tolist(),int)[:,:n]
def data(ids,words=None):
 # Q E = 0, Ebar^T Q = 0; Q is complexified freely
 v=V[ids];b=B[ids]
 if nmat(v).rank()!=5 or nmat(b).rank()!=5:return None
 l=null(b.T);r=null(v.T);n=len(ids)
 dif=f[ids][None,:]-f[ids][:,None]
 if words is None:ks=dif
 else:
  from push_kernel import cyc,adj
  ks=[[cyc(adj(a)+b) for b in words] for a in words]
 labels=sorted(set(t for row in ks for t in row));lookup={k:j for j,k in enumerate(labels)}
 A=np.zeros((len(labels),l.shape[1]*r.shape[1]+1),int)
 for i in range(n):
  for j in range(n):A[lookup[ks[i][j]],:-1]+=np.outer(l[i],r[j]).ravel()
 if words is None:coeff=tar
 else:
  coeff={():8}
  for i in range(1,5):
   coeff[(i,)]=coeff[(-i,)]=-1;j=i%4+1;coeff[cyc((-i,j))]=sc;coeff[cyc((-j,i))]=-sc
 if any(k not in lookup for k in coeff):return 'absent'
 A[:,-1]=[coeff.get(k,0) for k in labels]
 return A%p
def trial(A):
 if A is None:return False
 if isinstance(A,str):return True
 return nmat(A).rank()==A.shape[1]
def main():
 for k in [8,9,10]:
  left=[];src=D/f'push_cyc{k}.csv.left'
  for row in src.read_text().splitlines():
   ids=list(map(int,row.split(',')));A=data(ids)
   if not trial(A):left.append(row)
  (D/f'push_cyc{k}.final').write_text('\n'.join(left))
  print(k,'global survivors',len(left),flush=True)
if __name__=='__main__':main()
