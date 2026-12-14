from push_face import *
import closure_cycle_exact as ce
import push_mod
from push_kernel import exp,cyc,adj
from itertools import product
import json
zero=ce.zero
def run():
 rr={};ii={}
 for a in range(-100,101):
  for b in range(-36,37):
   v=(ce.one*a+b*ce.rt)/16;rr[round(float(ce.ball(v).real),8)]=v
 for a in range(-8,9):
  for b in range(-8,9):
   v=(a*ce.j+b*ce.s)/2;ii[round(float(ce.ball(v).imag),8)]=v
 supports=json.loads((D0/'push_free10.json').read_text());save=[]
 for ix in [*supports,ids]:
  ww=[w[j] for j in ix];ie=[push_mod.ex.index(exp(t)) for t in ww]
  A=push_mod.data(ie,ww);assert push_mod.nmat(A[:,:-1]).rank()==(len(ix)-5)**2
  f,u,b,sel,c=setup('cyc',ix);r=u.shape[1];v=b.reshape(len(c),-1);q=u@la.lstsq(v.conj(),c)[0].reshape(r,r)@u.conj().T
  M=[[rr[round(t.real,8)]+ii[round(t.imag,8)] for t in line] for line in q];coeff={}
  for i,k in product(range(len(ix)),repeat=2):
   assert M[k][i]==ce.bar(M[i][k]);t=cyc(adj(ww[i])+ww[k]);coeff[t]=coeff.get(t,zero)+M[k][i]
  tar={():ce.one*8}
  for i in range(1,5):
   tar[(i,)]=tar[(-i,)]=-ce.one;j=i%4+1;tar[cyc((-i,j))]=ce.s;tar[cyc((-j,i))]=-ce.s
  assert all(coeff.get(t,zero)==tar.get(t,zero) for t in set(coeff)|set(tar))
  if len(ix)==10:save.append({'words':ww,'upper':[[[str(v) for v in M[i][j].to_list()] for j in range(i,len(ix))] for i in range(len(ix))]})
  rank=0
  for i in range(len(ix)):
   d=M[i][i]
   if not d:assert not any(M[i][i:]);continue
   assert ce.ball(d).real>0;rank+=1
   for j,k in product(range(i+1,len(ix)),repeat=2):M[j][k]-=M[j][i]*M[i][k]/d
  assert rank==5
 (D0/'push_exact_grams.json').write_text(json.dumps(save))
 print('16 distinct minimum 10-row supports and specified 11-row support: unique sharp Gram on every one, exact rank five.')
if __name__=='__main__':run()
