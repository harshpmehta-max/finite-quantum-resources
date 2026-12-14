"""Replay the macro surgery and unitary packet lift; exact probability bound for sharp width."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
import json

def mul(a,b,mod):
    high=1<<(mod.bit_length()-1)
    v=0
    while b:
        if b&1:v^=a
        b>>=1
        a<<=1
        if a&high:a^=mod
    return v

def power(a,n,mod):
    v=1
    while n:
        if n&1:v=mul(v,a,mod)
        a=mul(a,a,mod);n>>=1
    return v

def rank_mod(rows,p):
    active={}
    for row in rows:
        row=list(row)
        for j in range(len(row)):
            if row[j]%p==0:continue
            if j not in active:
                inv=pow(row[j],-1,p)
                active[j]=[(x*inv)%p for x in row]
                break
            scale=row[j]
            row=[(x-scale*y)%p for x,y in zip(row,active[j])]
    return len(active)

def macro():
    L,M,mod=8,63,67
    powers=[power(2,j,mod) for j in range(M)]
    assert len(set(powers))==M
    log={v:j for j,v in enumerate(powers)}
    sub=[z for z in range(64) if power(z,L,mod)==z]
    core={log[2^z] for z in sub}
    assert len(core)==L and 2 not in sub
    differences=Counter((x-y)%M for x in core for y in core if x!=y)
    assert all(v==1 for v in differences.values()) and len(differences)==56
    orig=[{(b+x)%M for x in core} for b in range(M)]
    missing=next(a for a in range(9) if all(x%9!=a for x in core))
    class_a=(-missing)%9
    class_b=(class_a+1)%9
    A={x for x in range(M) if x%9==0}
    B={b for b in range(M) if b%9==class_b}
    P={b for b in range(M) if b%9==class_a}|{M}
    blocks=[]
    for b,S in enumerate(orig):
        if b in B:
            assert len(S&A)==1
            blocks.append((S-A)|{M})
        else:
            blocks.append(S)
    blocks.append(A|{M})
    assert all(len(S)==L for S in blocks)
    assert all(len(x&y)<=1 for x,y in combinations(blocks,2))
    rows=[[int(i in S) for S in blocks] for i in range(L*L)]
    assert all(sum(row)==L and sum(row[b] for b in P)==1 for row in rows)
    assert rank_mod(rows,1009)==63
    return blocks,dict(relative_difference_set=sorted(core),rank_mod_1009=63,parallel_class=sorted(P))

def local():
    L=8; N=16
    # The word's first coordinate x is encoded in the low two bits.
    def tr4(x):return x^mul(x,x,7)
    def f(x):
        return tr4(mul(2,mul(x&3,x>>2,7),7))
    def g(x):
        return tr4(mul(x&3,x>>2,7))
    pairs=[(x,L+mul(2,x,11)) for x in range(L)]
    assert len({x^y for x,y in pairs})==L
    base=[0]*(2*N)
    for x in range(N):base[x+N*f(x)]=(-1)**g(x)
    columns=[[base[i^j] for i in range(2*N)] for j in range(2*N)]
    assert all(sum(v*w for v,w in zip(a,b))==(N if i==j else 0)
               for i,a in enumerate(columns) for j,b in enumerate(columns))
    patterns=[sum(int(col[x+N]!=0)<<x for x in range(N)) for col in columns]
    assert len(set(patterns))==2*N
    affine={sum((((x&a).bit_count()^b)&1)<<x for x in range(N))
            for a in range(N) for b in range(2)}
    assert {p^patterns[0] for p in patterns}==affine
    masks=[]
    used=set()
    for mask in range(1<<N):
        if mask not in used:
            masks.append(mask)
            used.update(mask^e for e in affine)
            if len(masks)==2*N:break
    trajectories=[]
    for mask in masks:
        for p in patterns:
            patt=mask^p
            bits=[]
            for x,y in pairs:
                bits.extend([patt>>x&1,2+(patt>>y&1)])
            trajectories.append(bits)
    assert len(set(map(tuple,trajectories)))==(2*N)**2
    return trajectories,dict(local_unitary_dimension=2*N,local_gram_multiple=N,
                             pair_differences_distinct=True,mask_coset_count=len(masks))

def chance(L):
    b=(L+11)//12
    term=4**L*comb(4*L,b)*(4*L*Fraction(3,4)**L)**b
    collision=comb(4*L,2)*Fraction(4*L,2**(2*L))
    failure=term+collision
    if L>=128:assert failure<1
    return dict(L=L,q=2*L,b=b,existence_certified=failure<1,
                failure_at_most_one_over_two_to=max(0,(failure.denominator//failure.numerator).bit_length()-1))
def main():
    blocks,outer=macro()
    patterns,inner=local()
    seen=set()
    counts=[0]*256
    for block in blocks:
        pts=sorted(block)
        for row in patterns:
            support=0
            for i,x in enumerate(pts):
                for site in (4*x+row[2*i],4*x+row[2*i+1]):
                    counts[site]+=1
                    support|=1<<site
            assert support.bit_count()==16 and support not in seen
            seen.add(support)
    assert len(seen)==65536 and set(counts)=={4096}
    data=dict(m=256,k=65536,d=16,D=4096,distinct_input_supports=len(seen),
              macro=outer,packet=inner,exact_floor_rank=256,deterministic_min_width_lower=4,
              attained_width_upper=7,scalar_width_one_rank=32*15,
              large_order_existence=[chance(L) for L in (8,32,128,512)])
    print(json.dumps(data,indent=2))
if __name__=='__main__':main()
