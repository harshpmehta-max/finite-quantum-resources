"""Exact finite checks for projective-plane loss; optional floating Singer compression diagnostics."""
import json
from fractions import Fraction
from collections import Counter


def square_plane(s):
    q=s*s
    nonsquares=set(range(1,s))-{x*x%s for x in range(1,s)}
    d=min(nonsquares)
    def add(a,b):
        return (a%s+b%s)%s+s*((a//s+b//s)%s)
    def neg(a):
        return (-a%s)%s+s*((-(a//s))%s)
    def mul(a,b):
        a0,a1=a%s,a//s
        b0,b1=b%s,b//s
        return (a0*b0+d*a1*b1)%s+s*((a0*b1+a1*b0)%s)
    nonzero_squares={mul(x,x) for x in range(1,q)}
    C=next(c for c in range(1,q) if c not in nonzero_squares)
    masks=[{add(mul(C,mul(a,a)),h) for h in range(s)} for a in range(q)]
    hist=Counter()
    for v in range(q):
        counts=[0]*q
        for a in range(q):
            shift=neg(mul(a,v))
            for k in masks[a]:
                counts[add(k,shift)]+=1
        hist.update(counts)
    assert hist=={1:q*s,s+1:q*q-q*s}
    n=q*q+q+1; deg=q+1
    delta=Fraction(q,deg*s+q); t=1-delta
    sig=t*q/(deg*s)
    assert t/deg+sig*(s+1)==1
    assert t/deg+sig+s*sig==1
    assert q*s*s*sig+deg*delta==n*delta
    assert delta**4<1/Fraction(n)
    return dict(s=s,q=q,irreducible_radical=d,quadratic_coefficient=C,count_histogram=hist,delta=str(delta),loss_rank=q*s+deg,ordinary_row_rank=s+1)


def tiny(q):
    n=q*q+q+1; d=q+1
    output=[]
    for c in [Fraction(0),Fraction(1,4),Fraction(1,2),Fraction(1)]:
        delta=c/n;t=1-delta;a=delta+t/d;b=(1-n*delta)/d
        good=[a]*q+[b]; post=[v/t for v in good]; full=[a+delta]+[a]*(q-1)+[b]
        assert sum(full)==sum(post)==1 and min(post)>=0
        assert good==sorted(good,reverse=True) and full==sorted(full,reverse=True)
        assert b==a-d*delta
        assert sum(x>0 for x in post)==sum(x>0 for x in full)==q+(c!=1)
        if c==1: assert (post[0],full[0])==(Fraction(1,q),Fraction(q+2,n))
        output.append(dict(c=str(c),post_top=str(post[0]),post_bottom=str(post[-1]),full_top=str(full[0]),rank=sum(x>0 for x in full)))
    impossible=[]
    for r in range(1,min(n,10)):
        kor=Fraction(d*(n-r),n+q*r)
        if kor.denominator!=1:impossible.append(r)
    return dict(q=q,n=n,cases=output,projection_ranks_excluded=impossible)


if __name__=='__main__':
    print(json.dumps(dict(tiny=[tiny(q) for q in [2,3,4,5,7,9,11,13]],square_order=[square_plane(s) for s in [3,5,7,11,13]]),indent=2))
