"""Compiler-free exhaustive enumeration and row test. The default Windows path uses the equivalent compiled loops."""
from push_mod import *
from itertools import combinations,islice
from collections import Counter
def enumeration(k,case):
 def image(g,i):
  t=ex[i];v=[0]*4
  for j in range(4):v[(g%4+(-j if g%8>=4 else j))%4]=(-1 if g>=8 else 1)*t[j]
  return ex.index(tuple(v))
 perms=[np.array([image(g,i) for i in range(41)]) for g in range(16) if case=='cyc' or g%8 in (0,7)]
 shifts=[1,9,81,729,8,72,648,728,80,720];flags=np.array([[0 if abs(a-b) not in shifts else 1<<shifts.index(abs(a-b)) for b in f] for a in f],np.int16)
 mask=255 if case=='cyc' else 1023
 seen=set();sub=iter(combinations(range(41),k))
 with (D/f'push_{case}{k}.csv').open('w') as fp:
  while True:
   batch=list(islice(sub,24000))
   if not batch:break
   a=np.array(batch,np.int8);bits=np.zeros(len(a),np.int16)
   for i,j in combinations(range(k),2):bits|=flags[a[:,i],a[:,j]]
   for s in a[bits&mask==mask]:
    images=[p[s] for p in perms];ks=[sum(1<<int(i) for i in v) for v in images]
    if ks[0]!=min(ks):continue
    q=min(tuple(sorted(f[v]-min(f[v]))) for v in images)
    if q not in seen:seen.add(q);fp.write(','.join(map(str,s))+'\n')
def rowtest(k):
 path=D/f'push_cyc{k}.csv'
 with path.open() as fp,Path(str(path)+'.left').open('w') as out:
  for line in fp:
   ids=list(map(int,line.strip().split(',')));u=f[ids];counts=Counter((u[:,None]-u[None,:]).ravel());reject=False
   for i in range(k):
    unknown=[j for j in ids if counts[f[j]-u[i]]>1];fixed=[j for j in ids if counts[f[j]-u[i]]==1 and (f[j]-u[i]) in tar]
    cols=[V[j] for j in unknown]
    if fixed:cols.append(sum(tar[f[j]-u[i]]*V[j] for j in fixed)%p)
    if len(cols)<=5 and nmat(np.array(cols)).rank()==len(cols):reject=True;break
   if not reject:out.write(line)
if __name__=='__main__':
 for k in (8,9,10):enumeration(k,'cyc');rowtest(k)
 enumeration(8,'trans')

