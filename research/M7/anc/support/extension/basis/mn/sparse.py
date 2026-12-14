from cert import *
from scipy import linalg as la
import scs
# Scalar multiplier variables are real and imaginary parts of independent free trace moments.
# The dual of this small moment program supplies row-deletion tests.
def solve(f,iters=1000):
    N=f.N; nv=f.nv-1
    A=f.A; nz=[];rs=[];cs=[];b=[]
    idx={}
    for k,items in enumerate(f.loc):
        for i,j,val in items:idx[(i,j,complex(val).imag!=0)]=(k,val)
    row=0
    for j in range(2*N):
        for i in range(j,2*N):
            im=(i>=N)!=(j>=N);t=idx.get((i%N,j%N,im))
            scale=1 if i==j else np.sqrt(2)
            b.append(0 if t is None or t[0] else scale)
            if t and t[0]:
                rs.append(row);cs.append(t[0]-1);nz.append(-scale*(complex(t[1]).imag if im else complex(t[1]).real))
            row+=1
    obj=np.array([float(v) for v in f.c[1:]])
    As=ss.csc_matrix((nz,(rs,cs)),shape=(row,nv))
    out=scs.solve(dict(A=As,b=np.array(b,dtype=float),c=obj),dict(s=[2*N]),eps_abs=4e-8,eps_rel=4e-8,max_iters=iters,verbose=False)
    x=out['x'];s=out['info'];val=float(f.h)+s['pobj']
    return val,x,s
def slim(name):
    current=list(range(65))
    for subset in [list(range(5)),list(range(9)),[0,1,2,3,4]+[j for j,w in enumerate(rows(False)) if len(w)==2 and w[0]<0 and w[1]>0],list(range(9))+[j for j,w in enumerate(rows(False)) if len(w)==2 and w[0]<0 and w[1]>0]]:
        try:f=StrikeFace(name,subset);v,_,_=solve(f)
        except AssertionError:continue
        print('start',name,len(subset),v,flush=True)
        if v>-.00000035:current=subset;break
    for j in list(reversed(current)):
        S=[k for k in current if k!=j]
        try:f=StrikeFace(name,S);v,_,_=solve(f)
        except AssertionError:continue
        if v>-.00000035:current=S
    print('slim',name,current,flush=True)
    (D/(name+'_slim.json')).write_text(json.dumps(current))
    f=StrikeFace(name,current);f.fit()
    try:f.verify()
    except Exception as e:print('verify failed',repr(e),flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]:slim(name)



