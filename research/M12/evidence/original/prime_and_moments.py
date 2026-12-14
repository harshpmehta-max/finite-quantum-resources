"""Integer incidence and rational matched moment checks; Python standard library only."""
import json
from fractions import Fraction as F
from itertools import product
from math import log

def prime_check(p):
    h=(p-1)//2
    allowed=[]
    for r in range(1,p):
        if (p-r)%(r+1)==0:
            z=(p-r)//(r+1)
            zeros=list(range(z))
            slopes={int((x+y)%p) for x in zeros for y in range(p) if y!=x}
            assert len(slopes)==(p-1 if z==1 else p)
            if z==1:allowed.append(r)
    assert allowed==[h]
    count=0
    for x0,b0 in product(range(p),repeat=2):
        mask=[(s,(b0-2*x0*s)%p) for s in range(p)]
        for u in range(p):
            counts=[0]*p
            for s,b in mask:counts[(u*s+b)%p]+=1
            assert (max(counts)==p) if u==2*x0%p else (min(counts)==max(counts)==1)
        count+=1
    return dict(prime=p,nontrivial_projection_rank=h,displaced_masks=count)

def polyval(coef,x):
    v=F(0)
    for c in coef:v=v*x+c
    return v

def witness(exponent,L=3):
    # eta=2/3, gamma=15/16, integral exponents at multiples of 48.
    assert exponent%48==0
    q=2**exponent
    high_count=2**(exponent//3)
    scale=2**(15*exponent//16)
    centers=list(range(1,L+1))
    B=q-scale*sum(centers)
    low=F(B,q-L)
    high=F(B,high_count)
    # Low list with original outliers; high list with repaired outliers.
    target=[None]
    for j in range(1,L+1):
        target.append(sum(F(x)**j for x in centers)+((q-L)*low**j-high_count*high**j)/scale**j)
    elementary=[F(1)]
    for j in range(1,L+1):
        elementary.append(sum((-1)**(i-1)*elementary[j-i]*target[i] for i in range(1,j+1))/j)
    coef=[(-1)**j*x for j,x in enumerate(elementary)]
    brackets=[]
    midpoints=[]
    for x in centers:
        lo,hi=F(x)-F(1,4),F(x)+F(1,4)
        assert polyval(coef,lo)*polyval(coef,hi)<0
        for _ in range(50):
            mid=(lo+hi)/2
            if polyval(coef,lo)*polyval(coef,mid)<=0:hi=mid
            else:lo=mid
        brackets.append([str(lo),str(hi)])
        midpoints.append(float((lo+hi)/2))
    assert target[1]==sum(centers)
    def area(mult,entry,peak):
        return (mult*float(entry)*max(0,log(float(entry),q))+sum(v*scale*log(v*scale,q) for v in peak))/q
    return dict(q=str(q),L=L,bulk_trace=str(B),power_sums_scaled=[str(x) for x in target[1:]],
                monic_polynomial=[str(x) for x in coef],isolating_brackets=brackets,
                areas=[area(q-L,low,centers),area(high_count,high,midpoints)])
if __name__=='__main__':
    print(json.dumps(dict(primes=[prime_check(p) for p in [3,5,7,11,13,17,19,23,29,31]],
                     moment_checks=[witness(n) for n in [48,96,192]]),indent=2))
