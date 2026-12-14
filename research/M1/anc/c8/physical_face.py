"""Good-prime rank certificate on the supported TP row-Gram variation space."""
from itertools import product
from pathlib import Path
import numpy as np, json
D=Path.cwd()
import random
from sympy import sqrt_mod,isprime
def rref(A,p):
 A=A.copy()%p;i=0;pivs=[]
 for j in range(A.shape[1]):
  nz=np.flatnonzero(A[i:,j])
  if not len(nz):continue
  k=i+nz[0];A[[k,i]]=A[[i,k]];A[i]=A[i]*pow(int(A[i,j]),-1,p)%p
  c=A[:,j].copy();c[i]=0;A=(A-c[:,None]*A[i])%p;pivs.append(j);i+=1
  if i==len(A):break
 return A,pivs
def inverse(A,p):
 n=len(A);v,pi=rref(np.hstack([A,np.eye(n,dtype=int)]),p);assert pi[:n]==list(range(n));return v[:,n:]
def run(seed=174):
 p=10009;assert isprime(p);im=int(sqrt_mod(-1,p));sr=int(sqrt_mod(3,p));I=np.eye(7,dtype=np.int64);rng=random.Random(seed)
 X=np.array([[rng.randrange(-4,5) for j in range(7)] for i in range(7)],dtype=np.int64)
 Y=np.array([[rng.randrange(-4,5) for j in range(7)] for i in range(7)],dtype=np.int64)
 # A=(X-X.T)+i(Y+Y.T) is skew-adjoint. Cayley Q=(I-A)/(I+A).
 A=(X-X.T+im*(Y+Y.T))%p;Q=((I-A)@inverse(I+A,p))%p;QH=inverse(Q,p)
 supports=[I[:,:3]]
 for i in range(6):
  left=I[:,0]+(1 if i<3 else -1)*I[:,1];a,b=[(2,0),(-1,sr),(-1,-sr)][i%3];k=3+2*(i//3)
  last=a*I[:,k]+b*I[:,k+1];supports.append(np.stack([left,I[:,2],last],axis=1))
 # Complexification permits all matrix units on each support.
 cols=[];min_nonzero=True
 for i,T in enumerate(supports):
  left=QH@T%p;right=T.T@Q%p
  if np.any(np.all(right==0,axis=0)):min_nonzero=False
  for a,b in product(range(3),repeat=2):
   Z=left[:,a,None]*right[None,b,:]%p;di=np.zeros(49,dtype=np.int64);di[7*i:7*i+7]=np.diag(Z)
   cols.append(np.r_[di,Z.reshape(-1)])
 H=np.array(cols).T;_,ii=rref(H,p)
 o=dict(prime=p,i_root=im,sqrt3_root=sr,seed=seed,X=X.tolist(),Y=Y.tolist(),total_rank=len(ii),coordinates=len(cols),dense_nonzero=min_nonzero)
 print('physical face',o['total_rank'],o['coordinates'],min_nonzero,flush=True)
 assert o==json.loads((D/'physical_face.json').read_text());return o
if __name__=='__main__':run()

