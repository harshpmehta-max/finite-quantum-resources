"""Check every forward and reversed causal branch of an exact-product false positive."""
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
import json

def check(n):
    a=F(n,n+1); b=1-a; L=3*n; N=2*n+L
    # i,j are the two ladder levels at the intermediate cut.
    layouts=list(product(range(n+1),range(n+1),range(L+1)))
    mass=F(1,len(layouts)); level=defaultdict(F); base=defaultdict(F)
    for i,j,k in layouts:
        h=i+j+k;level[h]+=mass
        for u,v in product(range(2),repeat=2):
            A=(i==0 if u==0 else i==n)
            B=(j==0 if v==0 else j==n)
            base[h,u,v,int(A),int(B)]+=mass
    box=dict(base)
    for h in range(2*n,3*n+1):
        for u,v,A,B in product(range(2),repeat=4):
            Q=(b if A else a)*(b if B else a)
            bad=(1-2*b)*int(A==B==0)+b*int((A^B)==(u*v))
            assert base[h,u,v,A,B]==level[h]*Q
            val=bad if h==2*n else ((n+1)*Q-bad)/n
            assert val>=0
            box[h,u,v,A,B]=level[h]*val
    leaf=defaultdict(F); rev=defaultdict(F);system=defaultdict(F)
    for (h,u,v,A,B),f in box.items():
        if not f: continue
        x=u if A else 1-u; y=v if B else 1-v
        initial=h-x+u; final=h+v-y
        assert 0<=initial<=N and 0<=final<=N
        leaf[initial,x,v,u,y]+=f;rev[final,y,u,v,x]+=f;system[x,v,u,y]+=f
    for table in (leaf,rev):
        for h in range(N+1):
            for x,v in product(range(2),repeat=2):
                assert sum(table[h,x,v,u,y] for u,y in product(range(2),repeat=2))==level[h]
                for u in range(2):
                    assert sum(table[h,x,v,u,y] for y in range(2))==sum(table[h,x,1-v,u,y] for y in range(2))
    for x,v,u,y in product(range(2),repeat=4):
        assert system[x,v,u,y]==(b if x==u else a)*(b if y==v else a)
    h=2*n
    e=[sum(box.get((h,u,v,A,1-A),0) for A in range(2))/level[h] for u,v in product(range(2),repeat=2)]
    assert e==[0,0,0,2*b]
    return dict(a=str(a),span=N,cut=h,normalized_disagreements=list(map(str,e)),
                product_channel_sector_entries=16,forward_and_reverse_causality='exact')
if __name__=='__main__':
    print(json.dumps([check(n) for n in (3,4)],indent=2))
