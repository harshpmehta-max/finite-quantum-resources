from push_mod import *
from push_kernel import rows,exp,cyc,adj
from itertools import product
import gzip,json,itertools as it
def expand(groups):
 w=rows(False);code={v:i for i,v in enumerate(ex)};ids={v:[j for j,a in enumerate(w) if exp(a)==v] for v in ex}
 S=set()
 for group in groups:
  a=np.array([ex[j] for j in group])
  for sign,rot,rev in product((-1,1),range(4),(-1,1)):
   a0=sign*a[:,[(rot+rev*j)%4 for j in range(4)]];aa=a0-a0[0]
   for v in ex:
    q=[tuple(x) for x in (aa+np.asarray(v))]
    if all(x in ids for x in q):S.add(tuple(sorted(code[x] for x in q)))
 sets={tuple(sorted(choice)) for s in S for choice in product(*[ids[ex[i]] for i in s])}
 return S,sorted(sets)
def main():
 w=rows(False)
 with gzip.open(D/'push_duals10.json.gz','rt') as s:_,bad=json.load(s)
 shapes,sets=expand([j for j,v in bad]);left=[]
 print('placements, free supports',len(shapes),len(sets),flush=True)
 for s in sets:
  a=[w[j] for j in s];ids=[ex.index(exp(t)) for t in a];mat=data(ids,a)
  if not trial(mat):left.append(s)
 print('pass free affine test',len(left),left[:4],flush=True)
 (D/'push_free10.json').write_text(json.dumps(left))
if __name__=='__main__':main()
