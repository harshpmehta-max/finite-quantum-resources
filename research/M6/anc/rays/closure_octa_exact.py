import closure_octa as oc
from flint import ctx,arb,acb,arb_mat,acb_mat
from itertools import product
ctx.prec=360
def star(a):return a.transpose().conjugate()
def eye(n):return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
def pos(A):
 L=acb_mat(A.nrows(),A.ncols())
 for i in range(A.nrows()):
  for j in range(i):
   L[i,j]=(A[i,j]-sum(L[i,k]*L[j,k].conjugate() for k in range(j)))/L[j,j]
  v=(A[i,i]-sum(abs(L[i,k])**2 for k in range(i))).real
  assert v>0
  L[i,i]=v.sqrt()
def run():
 zeta=[acb(0,arb.pi()*k/8).exp() for k in range(16)]
 gen=[([2,4,0,5,1,3],[0,0,0,1,0,7],False),([0,1,3,4,5,2],[0,2,0,0,0,0],False),([0,1,2,5,4,3],[0]*6,True)]
 oc.grp=lambda:gen
 s=arb(2).sqrt();I=acb(0,1);o=acb(1);zero=acb(0)
 X=acb_mat([[1,0,1/s,1/s,1/s,1/s],[0,1,1/s,I/s,-1/s,-I/s]])
 C=star(X)*X
 # Unitary/antiunitary generators come from Hadamard, phase, conjugation; permutations/phases are exact by direct inspection.
 units=[acb_mat([[1/s,1/s],[1/s,-1/s]]),acb_mat([[1,0],[0,I]]),eye(2)]
 for (p,e,h),T in zip(gen,units):
  V=T*(X.conjugate() if h else X)
  assert all(abs(V[a,i]-X[a,p[i]]*zeta[(2*e[i])%16])<arb(2)**-300 for a,i in product(range(2),range(6)))
 ns=range(1,7);bs=[[()]+[(t*i,-t*j) for i in ns for j in ns if i!=j] for t in (-1,1)]
 key=lambda a,b:oc.moment(oc.adj(a)+b)
 nv,coords,_=oc.layout({key(a,b)[0] for w in bs for a in w for b in w});assert nv==13
 c=[arb(0)]*nv;c[0]=9+3*arb(6).sqrt()
 for i,j in product(ns,repeat=2):
  k,t=oc.moment((-i,j))
  for l,_,e in coords[k]:c[l]-=(C[i-1,j-1]*zeta[t*e%16]).real
 phases=[]
 for a,b,d in product((-1,1),repeat=3):
  n=arb(3).sqrt();u=acb_mat([[((1+d/n)/2).sqrt()],[acb(a,b)/(6*(1+d/n)).sqrt()]])
  v=star(X)*u;phases.append([v[k,0]/abs(v[k,0]) for k in range(6)])
 DS=[];PS=[];MS=[]
 def ev(w,z):
  a=acb(1)
  for i in w:a*=z[abs(i)-1] if i>0 else z[abs(i)-1].conjugate()
  return a
 for w in bs:
  E=acb_mat([[ev(a,z).conjugate() for z in phases] for a in w])
  P=eye(31)-E*(star(E)*E).inv()*star(E)
  m=[acb_mat(31,31) for i in range(nv)]
  for i,a in enumerate(w):
   for j,b in enumerate(w):
    k,t=key(a,b)
    for l,_,e in coords[k]:m[l][i,j]=zeta[t*e%16]
  DS.append([P*v*P for v in m]);PS.append(P);MS.append(m)
 def ip(a,b):return sum((x.conjugate()*y).real for x,y in zip(a.entries(),b.entries()))
 B=arb_mat([[sum(ip(m[i],d[j]) for m,d in zip(MS,DS)) for j in range(1,nv)] for i in range(1,nv)])
 y=B.solve(arb_mat([[v] for v in c[1:]]))
 for d,P in zip(DS,PS):
  Q=sum((acb(y[j,0])*d[j+1] for j in range(12)),acb_mat(31,31))
  pos(Q+eye(31)-P-acb(arb(1)/25)*eye(31))
 print('Two 31-row blocks, 13 invariant real coefficients, invertible 12x12 system, both Q+I-P > I/25. Constant fixed by octahedral contact orbit.')
if __name__=='__main__':run()
