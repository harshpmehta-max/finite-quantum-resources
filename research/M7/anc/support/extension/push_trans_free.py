from universal_faces import *
from cert import StrikeFace,rows,moment,adj
from push_kernel import exp
from itertools import product
from sparse import solve
def supports(bad):
 w=rows(False);code={v:i for i,v in enumerate(ex)};wl={v:[j for j,a in enumerate(w) if exp(a)==v] for v in ex};S=set()
 for group in bad:
  a=np.array([ex[j] for j in group])
  for sig,rev in product((-1,1),(-1,1)):
   b=sig*a[:,::rev];b=b-b[0]
   for v in ex:
    q=[tuple(x) for x in (b+v)]
    if all(x in code for x in q):S.add(tuple(sorted(code[x] for x in q)))
 return sorted({tuple(sorted(k)) for s in S for k in product(*[wl[ex[i]] for i in s])})
def grouping(sets):
 # Reversal changes sign of skew and complex conjugation restores it. Adjointing all factors, or reversing word order by anti-automorphism and conjugation of coefficients, preserves support feasibility.
 w=rows(False);allsets=set(sets);orbits=[]
 for s in sets:
  if s not in allsets:continue
  orb=set()
  for rev,sg,ag in product((False,True),(-1,1),(False,True)):
   ww=[tuple(sg*(1 if j>0 else -1)*(5-abs(j) if rev else abs(j)) for j in (w[k][::-1] if ag else w[k])) for k in s]
   orb.add(tuple(sorted(w.index(x) for x in ww)))
  assert orb.issubset(set(sets))
  orbits.append((s,len(orb)));allsets-=orb
 return orbits
def main():
 with gzip.open(D0/'push_trans8_ob.json.gz','rt') as fp:_,bad=json.load(fp)
 sets=supports(bad);orbs=grouping(sets);print('free supports, orbits',len(sets),len(orbs),flush=True)
 good=[];left=[];absent=[];w=rows(False);tar=coeffs('trans');den=2**32
 for ids,mult in orbs:
  try:f=StrikeFace('trans',ids)
  except AssertionError:
   ks={moment(adj(w[a])+w[b])[0] for a in ids for b in ids}
   assert any(moment(adj(w[i])+w[j])[0] not in ks for i,j in combinations(range(5),2));absent.append((ids,mult));continue
  val,x,status=solve(f,2300)
  for k in (13,9,17,6):
   y=[round(v*den*(1-2**-k)) for v in x]
   if val<0 and check(f,y,den):good.append([ids,mult,y]);break
  else:left.append([ids,mult,float(val)])
 with gzip.open(D0/'push_trans_free.json.gz','wt') as fp:json.dump([absent,good,left],fp)
 print('absent,negative,remain orbits',len(absent),len(good),len(left),flush=True)
 print('residual orbits',left[:30])
if __name__=='__main__':main()
