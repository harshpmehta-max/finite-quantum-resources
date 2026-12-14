from universal_faces import *
from itertools import combinations
from collections import Counter
import scipy.linalg as la
def main():
 tar=coeffs('trans');r=tar[0];ph=tar[-1][1];den=2**32
 V=[]
 for a in ex:
  v=acb(1)
  for z,k in zip(ph,a):v*=z**k
  V.append(v)
 enc=np.array([1,9,81,729]);F=np.array(ex)@enc;freq=F[None,:]-F[:,None];np0=F.tolist()
 h,H=tar[1:3];cs={}
 ax=[0,*enc]
 for i,j in combinations(range(5),2):
  key=ax[j]-ax[i];cs[key]=-H[i,j];cs[-key]=-H[j,i]
 # For grounded directional tests use the actual polynomial -offdiag(H).
 keys=[list(map(int,s.split(','))) for s in (D0/'push_trans8.csv').read_text().splitlines()]
 hard=[]
 for ids in keys:
  fr=freq[np.ix_(ids,ids)];cnt=Counter(fr.ravel());kill=False
  for i in range(8):
   ks=[j for j in range(8) if cnt[fr[i,j]]>1]
   if len(ks)>2:continue
   b=[(j,cs[fr[i,j]]) for j in range(8) if cnt[fr[i,j]]==1 and fr[i,j] in cs]
   aa=sum((z for j,z in b),acb(0));bb=sum((z*V[ids[j]] for j,z in b),acb(0))
   if len(ks)==1:
    if aa.real>=0 or not aa.imag.contains(0) or not (bb-aa*V[ids[i]]).contains(0):kill=True;break
   else:
    j=next(j for j in ks if j!=i);det=V[ids[i]]-V[ids[j]]
    if det.contains(0):continue
    di=(aa*V[ids[j]]-bb)/det
    if di.real<=0 or not di.imag.contains(0):kill=True;break
  if not kill:hard.append(ids)
 (D0/'push_trans8.hard').write_text(json.dumps(hard));print('2-contact local active-row exact exclusions',len(keys)-len(hard),'remaining',len(hard),flush=True)
if __name__=='__main__':main()
