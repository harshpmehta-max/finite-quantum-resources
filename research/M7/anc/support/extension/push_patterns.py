from push_chord import *
from cert import arb,acb,arb_mat,acb_mat
def assemble(ix,mask):
 f=StrikeFace('trans',ix);n=8;adj0,opt,groups,ok=prepare(ix)
 pairs=[(i,j) for i,j in it.combinations(range(8),2) if adj0[i]>>j&1]+[p for l,p in enumerate(opt) if (mask>>l)&1]
 mats=[];indices=[]
 for i,j in [(i,i) for i in range(8)]+pairs:
  for mode in range(1+(i!=j)):
   m=np.zeros((8,8),complex);m[i,j]=1j if mode else 1;m[j,i]=m[i,j].conjugate();mats.append(m);indices.append((i,j,mode))
 mats=np.array(mats)
 A=(f.A@mats.reshape(len(mats),64).T).real
 zz=np.array(f.pts,complex)
 E=np.prod(zz[None,:,:]**(-np.array(f.ex)[:,None,:]),axis=2)
 jet=(mats@E).reshape(len(mats),-1).T
 A=np.vstack([A,jet.real,jet.imag]);c=np.r_[np.array(f.c,float),np.zeros(32)]
 return f,indices,mats,A,c
def run():
 cases=json.loads((D0/'push_chord.json').read_text());res={};table={}
 for ix,(_,masks) in cases:
  for mask in masks:
   f,ixx,mats,A,c=assemble(ix,mask)
   u,ss,v=la.svd(A,full_matrices=False);rank=sum(ss>1e-8)
   sol=v[:rank].T@((u[:,:rank].T@c)/ss[:rank]);err=c-A@sol
   if max(abs(err))>1e-6:status='inconsistent'
   else:
    q=np.einsum('i,ijk->jk',sol,mats);null=np.einsum('ai,ijk->ajk',v[rank:],mats)
    status=('feasible',len(mats)-rank)
    for I in it.combinations(range(8),4):
     for J in it.combinations(range(8),4):
      q0=q[np.ix_(I,J)]
      if (len(null)==0 or max(abs(null[:,I,:][:,:,J]).ravel())<1e-8) and abs(la.det(q0))>1e-7:
       status='fixed_minor';break
     if status=='fixed_minor':break
   res[str(status)]=res.get(str(status),0)+1
  print(ix,res,flush=True)
if __name__=='__main__':run()
