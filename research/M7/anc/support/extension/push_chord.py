from push_rank_search import *
from push_kernel import exp,cyc,adj
from functools import lru_cache
import gzip
def prepare(ix):
 ww=[w[i] for i in ix];N=len(ix);D={};target={}
 for i,j in it.combinations(range(5),2):target[moment(adj(w[i])+w[j])[0]]=1
 for i,j in it.combinations(range(N),2):
  k=moment(adj(ww[i])+ww[j])[0];D.setdefault(k,[]).append((i,j))
 vb=np.array([exp(v) for v in ww]);E=np.vstack([np.zeros(4,int),np.eye(4,dtype=int)]);E={tuple(r) for r in E}
 ok=[]
 for q in range(1<<N):
  p=[a for i,a in enumerate(vb) if q>>i&1]
  ok.append(not p or any(all(tuple(sg*(a-p[0])+b) in E for a in p) for b in map(np.array,E) for sg in (1,-1)))
 adj0=[1<<i for i in range(N)];opt=[];groups=[]
 for k,pairs in D.items():
  if len(pairs)==1:
   if k in target:
    i,j=pairs[0];adj0[i]|=1<<j;adj0[j]|=1<<i
  else:
   start=len(opt);opt+=pairs;mask=((1<<len(pairs))-1)<<start
   groups.append((mask,k in target))
 return adj0,opt,groups,ok
def certify(ix,r):
 adj0,opt,groups,ok=prepare(ix);n=len(ix);full=(1<<n)-1;surv=[]
 @lru_cache(None)
 def elim(a,ids):
  if not ids:return True
  for i in range(n):
   if not (ids>>i&1):continue
   nei=a[i]&ids
   if ok[nei]:
    new=tuple((a[j]|nei) if nei>>j&1 else a[j] for j in range(n))
    if elim(new,ids^(1<<i)):return True
  return False
 def feasible(g):
  for i in range(n):
   z=full^g[i]
   if r==2:
    zs=[g[j] for j in range(n) if z>>j&1]
    if len(set(zs))>1:return False
   else:
    for j in range(i):
     if g[j]==g[i]:continue
     common=z&(full^g[j]);a=None
     for h in range(n):
      if common>>h&1:
       if a is not None and a!=g[h]:return False
       a=g[h]
  return True
 def walk(j,mask):
  if j==len(groups):
   g=adj0.copy()
   for k,(i,l) in enumerate(opt):
    if mask>>k&1:g[i]|=1<<l;g[l]|=1<<i
   if feasible(g) and not elim(tuple(g),full):surv.append(mask)
   return
  bits,must=groups[j];part=bits
  while True:
   if (part!=0 if must else part.bit_count()!=1):walk(j+1,mask|part)
   if not part:break
   part=(part-1)&bits
 walk(0,0)
 return len(opt),surv
def main():
 _,_,left=json.load(gzip.open(D0/'push_trans_free.json.gz','rt'));out=[]
 for ix,_,_ in left:
  res=[certify(ix,r)[1] for r in (2,3)];out.append([ix,res]);print(ix,*map(len,res),flush=True)
 (D0/'push_chord.json').write_text(json.dumps(out))
if __name__=='__main__':main()
