from push_patterns import *
from cert import powers
def verify(f,idx,ys):
 n=len(f.w);base=len(f.c);e=[[powers(z,tuple(-v for v in s)) for z in f.pts] for s in f.ex]
 y=[int(v) for v in ys]
 b=sum(q*v for q,v in zip(f.c,y));bound=arb(0)
 lkup={(i,j,v!=1): (k,int(complex(v).imag) if v!=1 else 1) for k,row in enumerate(f.loc) for i,j,v in row}
 for i,j,im in idx:
  v=arb(0)
  for a,k,sg in [(i,j,1)]+([] if i==j else [(j,i,-1 if im else 1)]):
   t,ss=lkup[a,k,bool(im)];v+=y[t]*ss*sg
   for h in range(2):
    c=e[k][h]*acb(0,sg) if im else e[k][h]*sg
    off=base+2*a+h;v+=c.real*y[off]+c.imag*y[off+2*n]
  bound+=abs(v)
 return abs(b)>8*bound
def main():
 cases=json.loads((D0/'push_chord.json').read_text());rest=[];accepted=[]
 for ix,(_,masks) in cases:
  for mask in masks:
   f,idx,ms,A,c=assemble(ix,mask);s=la.lstsq(A,c,cond=1e-8)[0];y=c-A@s
   if max(abs(y))<1e-6:rest.append([ix,mask]);continue
   yy=[round(z/(max(abs(y)))*2**32) for z in y];assert verify(f,idx,yy)
   accepted.append([ix,mask,yy])
 with gzip.open(D0/'push_pattern_duals.json.gz','wt') as fp:json.dump(accepted,fp)
 cl=json.loads((D0/'push_cliques.json').read_text());assert sorted(rest)==sorted([[i,m] for i,m,_ in cl]);print(len(accepted),'rigorous linear inconsistencies and',len(rest),'clique certificates')
if __name__=='__main__':main()
