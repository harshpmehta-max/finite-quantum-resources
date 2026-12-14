"""Exact verification of the supplied sixteen Grams and both word maps."""
from pathlib import Path
from fractions import Fraction
import itertools, csv, json, ast
import sympy as sp
from sympy import QQ
D=Path(__file__).resolve().parent
x=sp.Symbol('x');K=QQ.alg_field_from_poly(sp.Poly(x**4-4*x**2-1,x),'v')
v=K.unit;one=K.one;zero=K.zero
def horner(row,arg):
 a=zero
 for c in row:a=a*arg+K.convert(sp.Rational(str(c)))
 return a
def bar(a):return horner(a.to_list(),-v)
def positive(a):
 assert a==bar(a)
 cs=[sp.Rational(str(c)) for c in a.to_list()][::-1]
 assert not any(cs[1::2])
 return (sum(c*(2-sp.sqrt(5))**h for h,c in enumerate(cs[::2]))).is_positive is True
def adj(w):return tuple(-a for a in reversed(w))
def cyc(w):
 b=[]
 for k in w:
  if b and b[-1]==-k:b.pop()
  else:b.append(k)
 while len(b)>1 and b[0]==-b[-1]:b=b[1:-1]
 return min((tuple(b[i:]+b[:i]) for i in range(len(b))),default=())
def add(d,key,a):d[key]=d.get(key,zero)+a
W=[ast.literal_eval(r['signed word']) for r in csv.DictReader((D/'ordered-free-rows.csv').open(encoding='utf-8-sig'))]
for n,loss in [(65,460),(67,584)]:
 cl={cyc(adj(a)+b) for a,b in itertools.product(W[:n],repeat=2)}
 ex={tuple(c.count(i)-c.count(-i) for i in range(1,5)) for c in cl}
 assert len(cl)-len(ex)==loss
 print(n,len(cl),len(ex),loss)
s=-(1-v*v)/(4*v*(1+v*v));target={}
for i,k in itertools.product(range(4),repeat=2):
 c=one if i==k else s if (k-i)%4==1 else -s if (i-k)%4==1 else zero
 for a,b,n in [((),(),1),((-i-1,),(),-1),((),(k+1,),-1),((-i-1,),(k+1,),1)]:add(target,cyc(a+b),n*c)
entries=json.loads((D/'push_exact_grams.json').read_bytes())
table=[ast.literal_eval(r['word list']) for r in csv.DictReader((D/'sixteen-minimum-cycle-supports.csv').open(encoding='utf-8-sig'))]
assert len(entries)==len(table)==16 and len({tuple(p) for p in table})==16
for g,wt in zip(entries,table):
 w=[tuple(x) for x in g['words']];assert w==wt and len(w)==10
 Q=[[zero]*10 for _ in w]
 for i,row in enumerate(g['upper']):
  assert len(row)==10-i
  for j,c in enumerate(row,i):Q[i][j]=horner(c,v);Q[j][i]=bar(Q[i][j])
 coeff={}
 for i,j in itertools.product(range(10),repeat=2):add(coeff,cyc(adj(w[i])+w[j]),Q[j][i])
 assert all(coeff.get(k,zero)==target.get(k,zero) for k in set(coeff)|set(target))
 rank=0
 for i in range(10):
  pivot=Q[i][i]
  if pivot==zero:
   assert all(a==zero for a in Q[i][i:]);continue
  assert positive(pivot);rank+=1
  for j,k in itertools.product(range(i+1,10),repeat=2):Q[j][k]-=Q[j][i]*Q[i][k]/pivot
 assert rank==5
print('16/16 ten-word Grams reproduce the cyclic polynomial and have exact positive rank five. No enumeration-completeness premise used.')
