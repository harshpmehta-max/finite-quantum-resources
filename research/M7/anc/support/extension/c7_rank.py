from push_chord import prepare,certify
from push_face import *
from cert import acb_mat,arb_mat,arb,acb,powers,degree,star
from itertools import combinations
import c4_peel as peel
from pathlib import Path
D=Path(__file__).resolve().parent
parent=[0,1,2,3,4,37,38,39]
def sep(M,b,cf):
    A=np.array(M.tolist(),float);t=np.array(b.tolist(),float).ravel()
    z=la.lstsq(A,t,cond=1e-9)[0];v=t-A@z
    if max(abs(v))<1e-7:return False
    y=np.rint(v/max(abs(v))*10**8).astype(int)
    Y=arb_mat([[int(q) for q in y]])
    slack=abs((Y*b)[0,0])-8*sum(abs(q) for q in (Y*M).entries())
    if slack>0 and cf is not None:cf.append(list(map(int,y)))
    return slack>0
def mat(f):
    n=f.N
    A=f.A.toarray().reshape(f.nv,n,n)
    T=[powers(f.pts[1],tuple(-v for v in p)) for p in f.ex]
    out=[]
    for i in range(n):
        for j in range(i,n):
            for t in ([1] if i==j else [1,1j]):
                q=np.zeros((n,n),complex);q[i,j]=t;q[j,i]=np.conj(t)
                coeff=list(map(int,np.rint((A*q).sum((1,2)).real)))
                for v in ([acb(1)]*n,T):
                    a=[acb(0)]*n;a[i]=v[j]*acb(t);a[j]=v[i]*acb(t).conjugate()
                    coeff+= [s for b in a for s in (b.real,b.imag)]
                out.append(((i,j),coeff))
    b=arb_mat([[q] for q in f.c+[arb(0)]*(4*n)])
    return out,b
def run():
    peel.powers=powers;peel.degree=degree;pe=StrikeFace('trans')
    data={};witness={}
    for j in sorted(set(range(65))-set(parent)):
        if not peel.study('trans',parent,(j,)):continue
        ix=parent+[j];f=StrikeFace('trans',ix)
        adj,opt,groups,ok=prepare(ix);_,masks=certify(ix,3)
        out,b=mat(f);bad=[];passed=0;witness[j]={}
        for mask in masks:
            active={tuple(sorted((i,k))) for i in range(9) for k in range(9) if adj[i]>>k&1}|{t for h,t in enumerate(opt) if mask>>h&1}
            M=arb_mat(list(map(list,zip(*[a for edge,a in out if edge in active]))))
            record=[]
            if sep(M,b,record):passed+=1;witness[j][mask]=record[0]
            else:bad.append(mask)
        data[j]=[len(masks),passed,bad];print(j,len(masks),passed,len(bad),flush=True)
    (D/'c7_masks.json').write_text(json.dumps(data))
    import gzip
    with gzip.open(D/'c7_farkas.json.gz','wt',encoding='utf8') as f:json.dump(witness,f)
if __name__=='__main__':run()


