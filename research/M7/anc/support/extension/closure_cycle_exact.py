import sympy as sp
from sympy import QQ
from flint import acb,arb,ctx
from itertools import product
from pathlib import Path
import json
ctx.prec=150
T=sp.symbols('T')
K=QQ.alg_field_from_poly(sp.Poly(T**4-4*T**2-1,T),'T');v=K.unit
one=K.one;zero=K.zero
rt=2-v*v;a=(rt-1)/8;b=a+one/4;c=one/2-2*a
s=-(1-v*v)/(4*v*(1+v*v));j=-v*v*s
def bar(q):
 out=zero
 for t in q.to_list():out=out*(-v)+K.convert(t)
 return out
def ball(q):
 x=acb(0,(arb(5).sqrt()-2).sqrt());out=acb(0)
 for t in q.to_list():out=out*x+arb(int(t.numerator))/int(t.denominator)
 return out
def cyc(w):
 st=[]
 for k in w:
  if st and st[-1]==-k:st.pop()
  else:st.append(k)
 while len(st)>1 and st[0]==-st[-1]:st=st[1:-1]
 return min((tuple(st[k:]+st[:k]) for k in range(len(st))),default=())
def adj(w):return tuple(-i for i in w[::-1])
def run():
 w=[(),(1,),(2,),(3,),(4,),(-2,),(-4,),(1,2),(1,4),(3,2),(3,4)]
 rules=[
 [(7-3*rt)/2,-c,-c,-c,-c,0,0,a,a,a,a],
 [1+rt/4,-s,-one/4,s,-a,-a,-b+j,-b-j,0,0],
 [1+b,-s,-b,0,0,-b-j,0,-b+j,0],
 [1+rt/4,-s,-a,-a,0,0,-b-j,-b+j],
 [1+b,0,0,0,-b+j,0,-b-j],
 [a,a,0,0,0,0],[a,0,0,0,0],
 [b,one/8-j/2,one/8+j/2,0],[b,0,one/8-j/2],[b,one/8+j/2],[b]]
 Q=[[zero]*11 for _ in w]
 for i,row in enumerate(rules):
  assert len(row)==11-i
  for k,val in enumerate(row):Q[i][i+k]=K.convert(val);Q[i+k][i]=bar(Q[i][i+k])
 # q uses the coefficient-map convention of the archived face (transpose in polynomial).
 def accumulate(o,k,t):o[k]=o.get(k,zero)+t
 coeff={};expected={}
 for i,k in product(range(11),repeat=2):accumulate(coeff,cyc(adj(w[i])+w[k]),Q[k][i])
 C=[[one if i==k else (s if (k-i)%4==1 else -s if (i-k)%4==1 else zero) for k in range(4)] for i in range(4)]
 for i,k in product(range(4),repeat=2):
  for left,right,sign in [((),(),1),((-i-1,),(),-1),((),(k+1,),-1),((-i-1,),(k+1,),1)]:
   accumulate(expected,cyc(left+right),sign*C[i][k])
 assert all(coeff.get(k,zero)==expected.get(k,zero) for k in set(coeff)|set(expected))
 count=0;bounds=[]
 for i in range(11):
  pivot=Q[i][i]
  if pivot==zero:
   assert all(x==zero for x in Q[i][i:]);continue
  assert pivot==bar(pivot) and ball(pivot).real>arb(1)/10
  count+=1;bounds.append(float(ball(pivot).real))
  for k in range(i+1,11):
   for l in range(i+1,11):Q[k][l]-=Q[k][i]*Q[i][l]/pivot
 assert count==5
 print('cycle exactly 11 active rows, rank 5. Positive pivots',bounds)
if __name__=='__main__':run()


