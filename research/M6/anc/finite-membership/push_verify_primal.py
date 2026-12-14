from push_primal import *
from collections import defaultdict
def close(z):return z.contains(0) and abs(z)<arb(2)**-150
def expect(tag,t):
 d,frames,mode=family(tag);vals=[1+(a*t+b)%14 for a,b in [(1,0),(3,5),(5,1),(9,4),(11,7)]]
 if mode=='hesse':
  us=[]
  for n,p in [(0,arb(1)/6),(1,arb(1)/3),(2,arb(1)/2)]:
   comb=list(it.combinations(range(4),n))
   for k in comb:us.append((p/len(comb),[acb(1)]+[rt(16,vals[i]) if i in k else acb(1) for i in range(4)]))
 else:
  sp=[]
  for j in range(5):
   base=frames[[0,1,0,1,1][j]]
   M=star(base)*frames[j];gate=diag([rt(16,vals[j]*(k*k+(2*j+1)*k)) for k in range(d)]);G=M*gate*star(M)
   assert all(close(G[a,b]) for a in range(d) for b in range(d) if a!=b)
   sp.append([G[k,k] for k in range(d)])
  U=star(frames[0])*frames[1]
  us=[(abs(U[a,b])**2/d,[sp[j][[a,b,a,b,b][j]] for j in range(5)]) for a,b in it.product(range(d),repeat=2)]
 return [sum(w*z[i].conjugate()*z[j] for w,z in us) for i,j in edges]
def main():
 log=json.loads((D/'push_primal.json').read_text());out=defaultdict(list);non=hi=lp=alg=0
 for row in log:
  tag,t=row['tag'],row['t'];d=int(tag[-1]);u=make(tag,t);g=gram(u);v=fluxes(g);out[d].append(v)
  assert all(close(x) for a in u for x in (star(a)*a-eye(d)).entries())
  c0=any(abs(q)>arb(1)/10**8 for a,b in it.combinations(u,2) for q in (a*b-b*a).entries());non+=c0;hi+=c0 and min(v,key=float)>arb(1)/10**8
  if isinstance(row['atoms'],str):
   assert all(close(a-b) for a,b in zip(expect(tag,t),g));alg+=1
  else:assert basis_check(row['atoms'],g)>0;lp+=1
 for d,rows0 in out.items():
  caps=[]
  for k in range(3):
   v=max((x[k] for x in rows0),key=float);q=int(float(v)*10**5)
   assert v>arb(q)/10**5 and all(x[k]<arb(q+1)/10**5 for x in rows0);caps.append(q)
  print(d,'number',len(rows0),'flux maxima lower numerators / 1e5',caps)
 print('laws structural / positive LP',alg,lp,'verified noncommuting',non,'and all cycle sizes above 1e-8',hi)
if __name__=='__main__':main()

