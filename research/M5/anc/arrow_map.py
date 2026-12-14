from common8 import *
def build():
 maps,n=sa.diagrams()
 @lru_cache(None)
 def loc(w):
  sk=shape(w);p=[];q=[]
  for a,s in zip(w,sk):(p if s%2 else q).extend(divmod(a%9,3))
  return tuple(maps[sk][i] for i in matches(tuple(p),tuple(q)))
 ws=[()]+[(letter(2*h+b,i//3,i%3),letter(2*h+1-b,j//3,j%3)) for h,b,i,j in product(range(2),range(2),range(9),range(9))]
 rows=[];cols=[];dat=[];keys=[]
 def add(key,c):
  if not any(c.values()):return
  row=len(keys);keys.append(key)
  for j,v in c.items():
   if v:rows.append(row);cols.append(j);dat.append(v)
 for i,w0 in enumerate(ws):
  w=adj(w0)
  for j in range(i+1):add([0,i,j,0],Counter(loc(w+ws[j])))
  for s in range(9):
   a,b=divmod(s,3)
   for v,rr in enumerate([[(0,1)],[(1,1),(3,-1)]]):
    co=Counter()
    for r,sign in rr:
     c,d=divmod(r,3)
     for o,p in product(range(3),repeat=2):
      for j in loc(w+(letter(2,o,b),letter(0,p,a),letter(1,p,c),letter(3,o,d))):co[j]+=sign
     if s==r:
      for j in loc(w):co[j]-=sign
    add([1+v,i,s,0],co)
 A=sparse.coo_matrix((np.asarray(dat,dtype=np.int64),(rows,cols)),shape=(len(keys),n)).tocsr()
 sparse.save_npz(D/'arrow_map.npz',A);np.save(D/'arrow_keys.npy',np.array(keys));print('map',A.shape,A.nnz,flush=True)
 N,free=tangent();AN=A@N;AN.eliminate_zeros();sparse.save_npz(D/'arrow_chart.npz',AN);print('free map',AN.shape,AN.nnz,flush=True)
if __name__=='__main__':build()

