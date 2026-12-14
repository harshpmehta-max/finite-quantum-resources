"""Exact label permutations, sector feedback and Gibbs counts. Standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb
import json

def run(t,M,L):
    labels=[]
    for word in product((-1,0,1),repeat=t):  # -1 is R
        k=t-word.count(-1)
        if k<=L:
            for stack in product(range(1,M-1),repeat=L-k):
                labels.append((word,stack))
    assert len(labels)==sum(comb(t,k)*2**k*(M-2)**(L-k) for k in range(L+1))
    def height(label):
        word,stack=label
        return sum(stack)+word.count(1)*(M-1)
    def step(j,x,label):
        v,stack=label
        f=v[j]
        if f==-1 and not stack:
            return x,label
        if f==-1:
            z,stack=stack[0],stack[1:]
        else:
            z=f*(M-1)
        y=x
        if x==1 and z<M-1:
            y,z=0,z+1
        elif x==0 and z>0:
            y,z=1,z-1
        if z in (0,M-1):
            f=int(z!=0)
        else:
            f=-1
            stack=(z,)+stack
        return y,(v[:j]+(f,)+v[j+1:],stack)
    lookup={label:n for n,label in enumerate(labels)}
    moves={}
    for j in range(t):
        images=set()
        for n,label in enumerate(labels):
            for x in (0,1):
                y,dest=step(j,x,label)
                assert dest in lookup and height(label)+x==height(dest)+y
                assert step(j,y,dest)==(x,label)
                images.add((y,dest))
                moves[j,x,n]=y,lookup[dest]
        assert len(images)==2*len(labels)
    good=[sum(min(z,M-1-z) for z in stack)>t for _,stack in labels]
    assert any(good)
    table={}
    fixed=F(0)
    for xs in product((0,1),repeat=t):
        counts=Counter()
        for start,(word,_) in enumerate(labels):
            n=start
            bits=[]
            for j,x in enumerate(xs):
                y,n=moves[j,x,n]
                bits.append(y^x)
                if good[start]:
                    assert y==(1-x if word[j]==-1 else word[j])
            counts[tuple(bits)]+=1
        tv=F(0)
        for bits in product((0,1),repeat=t):
            target=F((M-1)**sum(bits),M**t)
            diff=abs(target-F(counts[bits],len(labels)))
            table[xs,bits]=diff/2
            tv+=diff/2
        fixed=max(fixed,tv)
    @lru_cache(None)
    def adaptive(xs,bits):
        if len(bits)==t:
            return table[xs,bits]
        return max(sum(adaptive(xs+(x,),bits+(f,)) for f in (0,1)) for x in (0,1))
    bound=1-F(sum(good)*(M-2)**(t-L),M**t)
    assert fixed<=adaptive((),())<=bound
    # All-R initial heights near the top cause the prescribed long failure run.
    for start,(word,stack) in enumerate(labels):
        if word==(-1,)*t and sum(M-1-z for z in stack)<=t//2:
            n=start
            for j in range(t):
                y,n=moves[j,1,n]
                if j>=t//2: assert y==1
    return dict(t=t,M=M,L=L,labels=len(labels),permutation_transitions=len(moves),
                word_record_tests=len(table),uniformly_safe_labels=sum(good),
                fixed_sector_tv=str(fixed),adaptive_sector_tv=str(adaptive((),())),
                exact_coupling_bound=str(bound),height_max=max(map(height,labels)))

print(json.dumps([run(4,9,2),run(5,9,3)],indent=2))
