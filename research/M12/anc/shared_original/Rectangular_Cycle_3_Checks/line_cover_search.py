import argparse, itertools, json
import numpy as np
from scipy.sparse import coo_matrix, vstack
from scipy.optimize import Bounds, LinearConstraint, milp
def basis(q):
 pol={2:3,4:7,8:11,16:19,32:37,64:67,128:131,256:283}[q]
 def prod(a,b):
  c=0
  while b:
   if b&1:c^=a
   a<<=1
   if a&q:a^=pol
   b>>=1
  return c
 return np.array([[prod(a,b) for b in range(q)] for a in range(q)],dtype=int)
def line_cover(q,c,bmax=10,sl="c",integer=True):
 F=basis(q); xs=np.arange(q);x2=F[xs,xs];x3=F[xs,x2];x4=F[x2,x2]
 U=(xs if sl=="c" else x2)^F[c,x4]; V=x3
 points=[]; cols=[]; rhs=[]
 for x in xs:
  for b in xs:
   for t in xs:
    j=(x*q+b)*q+t;pts=(xs*q+(F[xs,U[x]]^b))*q+(F[xs,V[x]]^t)
    points.extend([*pts,q**3+x]); cols.extend([j]*(q+1))
 A=coo_matrix((np.ones(len(points)),(points,cols)),shape=(q**3+q,q**3)).tocsc()
 rhs=np.r_[np.ones(q**3),q*np.ones(q)]
 l=np.zeros(q**3); h=np.ones(q**3);l[0]=h[0]=1  # Integral covers can translate this line to the origin. Fractional runs use the pinned slice.
 rng=np.random.default_rng(1201)
 res=milp(rng.random(q**3)*1e-6,integrality=np.ones(q**3) if integer else None,bounds=Bounds(l,h),constraints=LinearConstraint(A,rhs,rhs),options={'time_limit':bmax,'mip_rel_gap':10.0})
 sol=None if res.x is None else np.asarray(np.flatnonzero(res.x>.5),dtype=int).tolist()
 if sol and len(sol)==q*q:
  assert np.all(np.asarray(A[:,sol].sum(axis=1)).ravel()==rhs)
 print(json.dumps(dict(q=q,c=c,sl=sl,status=res.status,message=res.message,objective=res.fun,active=None if res.x is None else int(np.sum(res.x>1e-8)),A_shape=A.shape,sol=sol)),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('q',type=int);p.add_argument('c',type=int);p.add_argument('limit',type=int);p.add_argument('slice',default='c',nargs='?');p.add_argument('--lp',action='store_true');a=p.parse_args();line_cover(a.q,a.c,a.limit,a.slice,not a.lp)
