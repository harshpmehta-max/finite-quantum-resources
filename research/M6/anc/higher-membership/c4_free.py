from c4_primal import *
from scipy.optimize import minimize
# Polynomials in Z4*Z4*Z4. A tuple (i,k) denotes generator i to the kth power.
orders=[(1,0),(0,2),(2,1,0)]
def append(w,i,k):
 if not k:return w
 if w and w[-1][0]==i:
  t=(w[-1][1]+k)%4;return w[:-1]+(((i,t),) if t else ())
 return w+((i,k),)
def formula(ph,root=1j):
 us=[{():1},{((0,1),(1,1)):1}];l=0
 for order in orders:
  p={():1}
  for i in order:
   sp0=ph[l:l+4];l+=4;c=[sum(v*root**((-k*j)%4) for j,v in enumerate(sp0))/4 for k in range(4)];q={}
   for w,a in p.items():
    for k,b in enumerate(c):
     word=append(w,i,k);q[word]=q.get(word,0)+a*b
   p=q
  us.append(p)
 return us
def inner(us):return [sum(a.conjugate()*us[j].get(w,0) for w,a in us[i].items()) for i,j in edges]
def freezing(theta):
 y=[]
 for v in np.exp(1j*theta):
  s=1 if v.real>=0 else -1;y.append([s,int(round(10**7*s*v.imag/(1+s*v.real)))])
 return y
def separation(ph):
 # A finite permutation representation witnesses nonzero group-algebra commutators.
 cyc=[[(0,1,2,3),(4,5,6,7)],[(1,5,2,7),(4,0,3,6)],[(0,5,4,3),(6,1,7,2)]]
 gs=[]
 for row in cyc:
  M=acb_mat(8,8)
  for circuit in row:
   for x,y in zip(circuit,circuit[1:]+circuit[:1]):M[y,x]=1
  gs.append(M)
 u=[eye(8),gs[0]*gs[1]];l=0
 for order in orders:
  T=eye(8)
  for i in order:
   v=ph[l:l+4];l+=4
   c=[sum(z*acb(0,1)**((-k*j)%4) for j,z in enumerate(v))/4 for k in range(4)]
   T=T*sum((gs[i]**k*z for k,z in enumerate(c)),acb_mat(8,8))
  u.append(T)
 for a,b,c in combinations(range(5),3):
  X=star(u[a])*u[b];Y=star(u[a])*u[c];assert max(abs(x).lower() for x in (X*Y-Y*X).entries())>arb(1)/10**9
def main(replay=False):
 L=curve();B=np.column_stack([np.ones(4),-np.eye(4)]);M=B.T@np.array(L,complex)@B
 def calc(th):
  g=inner(formula(np.exp(1j*th)));return M.trace().real+2*sum((M[i,j]*v).real for (i,j),v in zip(edges,g))
 def jac(th):return np.array([(calc(th+e*np.pi/2)-calc(th-e*np.pi/2))/2 for e in np.eye(len(th))])
 dest=D/'c4_free.json'
 if not replay:
  th=np.arange(28)*1.17+.28;xx=[th.copy()]
  for k in range(10):
   th=th-.15*jac(th)
   if k in (2,9):xx.append(th.copy())
  log=[{'ph':freezing(t)} for t in xx]
 else:log=json.loads(dest.read_text())
 last=None;pool=robustgrid();A=np.array([features(np.exp(2j*np.pi*np.array(p)/6)) for p in pool])
 for item in log:
  ph=phasevec(item['ph']);us=formula(ph,acb(0,1));g=[acb(x) for x in inner(us)];separation(ph)
  val=score(L,g);assert val>0 and (last is None or val<last);last=val
  if not replay:item['atoms']=law(g,pool,A)
  verify_law(item['atoms'],g);print('free-product expectation',val)
 if not replay:dest.write_text(json.dumps(log))
if __name__=='__main__':main('--verify' in sys.argv)
