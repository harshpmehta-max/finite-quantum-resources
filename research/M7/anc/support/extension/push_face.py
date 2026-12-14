from closure_factor import *
from cert import rows
w=rows(False);W=[(),(1,),(2,),(3,),(4,),(-2,),(-4,),(1,2),(1,4),(3,2),(3,4)]
ids=[w.index(t) for t in W]
if __name__=='__main__':
 for case,ii in [('cyc',ids),('trans',list(range(5))+[37,38,39])]:
  f,u,a,sel,c=setup(case,ii);print(case,ii,'rows kernel',u.shape,'coefficient-rank',len(sel),'constraints',len(c))
  n=u.shape[1];v=a.reshape(len(c),-1);z=la.lstsq(v.conj(),c)[0].reshape(n,n);print(la.eigvalsh(z))

