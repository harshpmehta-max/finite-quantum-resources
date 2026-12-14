import sys,json,os
from pathlib import Path
import numpy as np
from scipy import linalg as la
from scipy.optimize import least_squares
D0=Path(__file__).resolve().parent
sys.path.insert(0,str(D0/'basis/mn'))
from cert import StrikeFace,D
def setup(case,ids):
 f=StrikeFace(case,ids);P,J=f.spaces()
 p=np.asarray(P.tolist(),complex);U=la.eigh(p)[1][:,len(f.pts):]
 basis=f.A.toarray().conj().reshape(f.nv,f.N,f.N)
 Op=U.conj().T@basis@U
 A=np.concatenate([Op.real.reshape(f.nv,-1),Op.imag.reshape(f.nv,-1)],axis=1)
 sel=la.qr(A.T,pivoting=True)[2][:np.linalg.matrix_rank(A,tol=1e-8)]
 return f,U,Op,sel,np.asarray(f.c,float)
def find(case,ids,r,starts=8):
 f,U,As,sel,c=setup(case,ids);n=U.shape[1];rng=np.random.default_rng(234+r)
 b=As[sel];c0=c[sel]
 def un(y):return (y[:n*r]+1j*y[n*r:]).reshape(n,r)
 def fun(y):
  z=un(y);return np.einsum('aij,ij->a',b.conj(),z@z.conj().T).real-c0
 def jac(y):
  z=un(y);j=(b@z).reshape(len(b),-1)
  return 2*np.column_stack([j.real,j.imag])
 best=999
 for rep in range(starts):
  y=least_squares(fun,rng.normal(size=2*n*r)*.25,jac=jac,method='trf',max_nfev=350,gtol=1e-13,ftol=1e-13,xtol=1e-13)
  z=un(y.x);err=max(abs(np.einsum('aij,ij->a',As.conj(),z@z.conj().T).real-c))
  if err<best:best=err
  if err<1e-8:
   sv=la.svdvals(jac(y.x));print(case,len(ids),r,'success',err,'row rank',len(sel),sum(sv>1e-8),'min singular',sv[-1],flush=True)
   if len(sv)>=len(sel) and sv[-1]>1e-5:
    np.savez(D0/(f'closure_{case}_{len(ids)}_{r}.npz'),Z=U@z,ids=ids)
    return True
   return False
 print(case,len(ids),r,'best',best,flush=True);return False
if __name__=='__main__':
 for case,ranks in [('trans',[2,3,4]),('cyc',[5,6,7,8])]:
  ids=json.loads((D/(case+'_slim.json')).read_text())
  for r in ranks:
   if find(case,ids,r,12 if case=='trans' else 3) and case=='cyc':break

