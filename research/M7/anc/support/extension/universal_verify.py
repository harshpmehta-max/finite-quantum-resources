"""Independent finite certificate verification. No discovery optimizer is used."""
from pathlib import Path
from itertools import combinations,product,islice
from collections import Counter
import json,gzip
import numpy as np
from flint import arb,acb,acb_mat,fmpz_mat,ctx
ctx.prec=170
BASE=Path(__file__).resolve().parent
Z=(0,)*4
AX=[tuple(int(i==j) for i in range(4)) for j in range(4)]
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def pos(x):return x if next((k for k in x if k),0)>=0 else tuple(-k for k in x)
def name(s):
    a=tuple(sorted(s))
    forward=tuple(diff(v,a[0]) for v in a)
    reverse=tuple(diff(a[-1],v) for v in a[::-1])
    return min(forward,reverse)
def compare_all(k):
    # Generate every subset of the scalar exponent ball directly, independently of the spoke-tree generator.
    ball=[x for x in product(range(-2,3),repeat=4) if sum(map(abs,x))<=2]
    verts=[Z]+AX
    shifts=[pos(diff(verts[j],verts[i])) for i,j in combinations(range(5),2)]
    wheel=sum(1<<h for h,(i,j) in enumerate(combinations(range(5),2)) if i==0 or (j-i)%2)
    complete=2**10-1
    flags=np.zeros((41,41),np.int16)
    for i,j in combinations(range(41),2):
        v=pos(diff(ball[j],ball[i]))
        if v in shifts:flags[i,j]=1<<shifts.index(v)
    keys={'cyc':set(),'trans':set()}
    subsets=iter(combinations(range(41),k)); pairs=list(combinations(range(k),2))
    while True:
        batch=list(islice(subsets,40000))
        if not batch:break
        a=np.asarray(batch,np.int8)
        mask=np.zeros(len(a),np.int16)
        for i,j in pairs:mask|=flags[a[:,i],a[:,j]]
        for label,target in [('cyc',wheel),('trans',complete)]:
            for subset in a[(mask&target)==target]:
                keys[label].add(name([ball[i] for i in subset]))
    return keys

def coeffs(case):
    if case=='cyc':
        x=(arb(5).sqrt()-2).sqrt();s=(1+x*x)/(4*x*(1-x*x))
    else:
        s=arb('1.09614140789207319563','0.00000000000000000001')/(1+arb(2).sqrt())
    L=acb_mat(4,4)
    for i in range(4):
        L[i,i]=1
        for j in range(i+1,4):
            val=1 if case=='trans' or j-i==1 else -1 if j-i==3 else 0
            L[i,j]=acb(0,s*val);L[j,i]=L[i,j].conjugate()
    B=acb_mat([[1]+[-int(i==j) for j in range(4)] for i in range(4)])
    return B.transpose()*L*B

def check_one(shape,ys,M):
    n=len(shape);den=2**32
    ks=sorted({pos(diff(a,b)) for a,b in combinations(shape,2)})
    assert len(ys)==2*len(ks) and all(type(x)==int for x in ys)
    pairs={k:tuple(ys[2*i:2*i+2]) for i,k in enumerate(ks)}
    def get(x):
        if x==Z:return den,0
        k=pos(x);a,b=pairs[k]
        return a,(b if x==k else -b)
    rr=[];ii=[]
    for a in shape:
        row=[get(diff(b,a)) for b in shape]
        rr.append([p for p,q in row]);ii.append([q for p,q in row])
    R=[rr[i]+[-x for x in ii[i]] for i in range(n)]+[ii[i]+rr[i] for i in range(n)]
    assert R==list(map(list,zip(*R)))
    for d in range(1,2*n+1):
        assert fmpz_mat([v[:d] for v in R[:d]]).det()>0
    s=sum(M[i,i].real for i in range(5));vs=[Z]+AX
    for i,j in combinations(range(5),2):
        if M[i,j]!=0:s+=2*(M[i,j]*acb(*get(diff(vs[j],vs[i])))).real/den
    assert s<0
    return s.upper()

def main():
    for k in (6,7):
        keys=compare_all(k)
        for case in ('cyc','trans'):
            with gzip.open(BASE/('support_'+case+str(k)+'.json.gz'),'rt') as f:data,un=json.load(f)
            assert un==[]
            M=coeffs(case); found=set();largest=arb(-99)
            for raw,ys in data:
                sh=tuple(map(tuple,raw))
                assert name(sh)==sh and sh not in found
                found.add(sh);score=check_one(sh,ys,M)
                if score>largest:largest=score
            assert found==keys[case]
            print('verified',case,k,len(found),'strict certificates; largest upper <',largest,flush=True)
if __name__=='__main__':main()

