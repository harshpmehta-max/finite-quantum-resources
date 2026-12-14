from push_patterns import *
from sparse import ss,scs
def basis_cliques(ix,mask):
 g,opt,_,_=prepare(ix)
 for k,(a,b) in enumerate(opt):
  if (mask>>k)&1:g[a]|=1<<b;g[b]|=1<<a
 p=next(t for t in it.combinations(range(8),3) if all(not (g[i]>>j&1) for i,j in it.combinations(t,2)))
 return [[j for j in range(8) if g[i]>>j&1] for i in p]
def solveblocks(f,blocks):
 lookup={}
 for l,ls in enumerate(f.loc):
  for i,j,z in ls:lookup[(i,j,bool(complex(z).imag))]=l,z
 nz=[];rs=[];cs=[];rhs=[]
 for block in blocks:
  n=len(block)
  for j in range(2*n):
   for i in range(j,2*n):
    im=(i>=n)!=(j>=n);ent=lookup.get((block[i%n],block[j%n],im));sf=1 if i==j else 2**.5
    if ent and ent[0]:rs.append(len(rhs));cs.append(ent[0]-1);nz.append(-sf*(complex(ent[1]).imag if im else complex(ent[1]).real))
    rhs.append(sf if ent and ent[0]==0 else 0)
 out=scs.solve(dict(A=ss.csc_matrix((nz,(rs,cs)),shape=(len(rhs),f.nv-1)),b=np.array(rhs,float),c=np.array(f.c[1:],float)),dict(s=[2*len(b) for b in blocks]),verbose=False,max_iters=10000,eps_rel=1e-9,eps_abs=1e-9)
 return out['x'],out['info']['pobj']+float(f.h)
def checks(f,blocks,ys,den):
 from universal_faces import check
 from types import SimpleNamespace
 for q in blocks:
  loc=[[(q.index(i),q.index(j),v) for i,j,v in ls if i in q and j in q] for ls in f.loc]
  assert check(SimpleNamespace(N=len(q),loc=loc,c=f.c,h=f.h),ys,den)
def main():
 cases=json.loads((D0/'push_chord.json').read_text());out=[]
 for ix,(_,m) in cases:
  if len(m)!=1:continue
  blocks=basis_cliques(ix,m[0]);f=StrikeFace('trans',ix);y,val=solveblocks(f,blocks);print(blocks,val)
  for k in (12,16,20):
   ys=[round(x*(1-2**-k)*2**32) for x in y]
   try:checks(f,blocks,ys,2**32);out.append([ix,m[0],ys]);break
   except AssertionError:pass
 (D0/'push_cliques.json').write_text(json.dumps(out))
if __name__=='__main__':main()

