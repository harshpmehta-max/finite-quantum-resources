from common8 import *
from itertools import permutations
import sympy as sp
def reps(alt):
 ws=[()]+[(letter(2*h+b,i//3,i%3),letter(2*h+1-b,j//3,j%3)) for h,b,i,j in product(range(2),range(2),range(9),range(9))]
 vec=[(1,1),(3,-1)] if alt else [(0,1)]
 zs=[];ranks=[]
 for sk in range(5):
  ix=np.array([0] if sk==0 else list(range(1+81*(sk-1),1+81*sk)));per=list(permutations(range(2 if sk==0 else 4)))
  T=np.zeros((len(ix),9,len(per)),dtype=np.int64)
  for k,i in enumerate(ix):
   w=adj(ws[i]);pos=[];neg=[]
   for a,s in zip(w,shape(w)):(pos if s%2 else neg).extend(divmod(a%9,3))
   for s in range(9):
    a,b=divmod(s,3);nn=neg+[a,b]
    for r,sgn in vec:
     c,d=divmod(r,3);pp=pos+[c,d]
     for j,p in enumerate(per):
      if all(pp[l]==nn[t] for l,t in enumerate(p)):T[k,s,j]+=sgn
  A=T.reshape(-1,len(per));ii=list(sp.Matrix(A.T@A).rref()[1]);ranks.append(len(ii));t=np.zeros((325,9,len(ii)),dtype=np.int64);t[ix]=T[:,:,ii];zs.append(t)
 B=np.concatenate(zs,axis=2)
 return B,ranks
def make():
 keys=np.load(D/'arrow_keys.npy');h=sparse.load_npz(D/'arrow_map.npz');base=sparse.load_npz(D/'arrow_chart.npz')
 stack=[];norms=[];out=[]
 for alt in (0,1):
  B,ranks=reps(alt);n=B.shape[2]+1;i,j=np.triu_indices(n)
  # Every lower entry is an integer multiple of a moment in the existing old map.
  R=np.zeros((len(i),len(keys)),np.int32)
  for k,(which,row,col,_) in enumerate(keys):
   if which==0:
    A=B[row].T@B[col];A=(A+A.T) if row!=col else A;sel=i>0;R[sel,k]=A[i[sel]-1,j[sel]-1]
   elif which==alt+1:
    R[1:n,k]=B[row,col]
  m=np.r_[1+alt,(B*B).sum(axis=(0,1))]
  stack.append(sparse.csr_matrix(R));norms.append(m.tolist());out.append(dict(phase=alt,multiplicities=ranks,block=n))
 R=sparse.vstack(stack,format='csr').astype(np.int64);A=R@h;A.eliminate_zeros();T=R@base;T.eliminate_zeros()
 sparse.save_npz(D/'reduced_original.npz',A);sparse.save_npz(D/'reduced_chart.npz',T);(D/'arrow_sizes.json').write_text(json.dumps(dict(norms=norms,data=out)));print(out,A.nnz,T.nnz,flush=True)
if __name__=='__main__':make()

