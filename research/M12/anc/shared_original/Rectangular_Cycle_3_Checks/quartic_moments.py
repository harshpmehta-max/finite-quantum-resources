"""Exact GF(2^h) checks of the restricted quartic slice and full-table moment witnesses."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import itertools
import json
MOD={4:7,8:11,16:19,32:37,64:67}
def ff(q):
    def mul(a,b):
        out=0
        while b:
            if b&1: out^=a
            a <<= 1
            if a&q:a^=MOD[q]
            b >>=1
        return out
    return [[mul(a,b) for b in range(q)] for a in range(q)]
def record(q):
    F=ff(q); xs=range(q); sq=[F[x][x] for x in xs]
    cub=[F[x][sq[x]] for x in xs]; qt=[sq[sq[x]] for x in xs]
    def trace(x):
        out=0
        for _ in range(q.bit_length()-1):
            out^=x;x=sq[x]
        assert out<2
        return out
    secants=[]
    for c in ([0,1] if q in [8,32] else [0]):
        u=[x^F[c][qt[x]] for x in xs]
        assert len(set(zip(u,cub)))==q
        hist=Counter()
        for B,E in [(0,1)]+[(1,e) for e in xs]:
            hits=Counter(F[B][u[x]]^F[E][cub[x]] for x in xs)
            for y in xs:hist[hits[y]]+=1
        N=hist[3]; assert N==((q-1)*(q-2)//6 if c==0 else (q-2)//2)
        secants.append(dict(c=c,secants={str(k):v for k,v in sorted(hist.items())},purity_upper=str(Fraction(1,q)-Fraction(6*N,q**4))))
    ordinary=[]
    if (q.bit_length()-1)%2==0:
        for c in range(1,q):
            u=[x^F[c][qt[x]] for x in xs]
            table=Counter(zip(u,cub))
            assert all((table[(u[x],cub[x])]>1)==(F[c][cub[x]]==1) for x in xs)
            horizontal=[x for x in xs if x and F[c][cub[x]]!=1]
            assert all(table[(u[x],cub[x])]==1 and cub.count(cub[x])==3 for x in horizontal)
            delta=int(any(F[c][v]==1 for v in cub))
            assert len(horizontal)==q-1-3*delta
            ordinary.append(dict(c=c,delta=delta,three_secant_positions=len(horizontal),
                                 purity_upper=str(Fraction(1,q)-Fraction(2*len(horizontal),q**4))))
    raw2=raw3=raw4=0
    for b in xs:
        sqrt_b=sq.index(b);cohorts=Counter(trace(F[sqrt_b][t]) for t in xs)
        tau=1 if b==0 else 2
        for r in range(1,q):
            if trace(F[sqrt_b][r])!=0:continue
            roots=[x for x in range(1,q) if F[r][1^F[b][sq[x]]]==x]
            assert len(roots)==tau
        for n in cohorts.values():
            # q^2 choices of a and c+e^2 per class
            raw2+=q*q*Fraction(n*(n-1)*(tau+1),tau)
            raw3+=q*q*n*(n-1)*(n-2)
            raw4+=q*q*((n-1)**4+n-1+Fraction(n*(n-1),tau**3))
    Z=1+raw2/q**5; U=Fraction(raw3,q**5); M4=raw4/q**5
    assert Z==1+Fraction((q-1)*(3*q+2),4*q*q)
    assert U==Fraction((q-1)*(q-2)+(q-1)*(q//2-1)*(q//2-2),q*q)
    distributed=[]
    for s in xs:
        if s in [0,1]:
            distributed.append({"s":s,"groups_per_root_ordinate":0,"local_U":"0"})
            continue
        A=1^s; C=sq[s]; good=0
        for bs in xs:
            B=bs^cub[s]
            if trace(F[A][B]):continue
            good+=1
            for r in range(1,q):
                if trace(F[F[A][C]][r]):continue
                beta=B^F[C][r]
                actual=[h for h in range(1,q) if h^A^F[beta][sq[h]]==0]
                assert len(actual)==(1 if beta==0 else 2)
                for h in actual:
                    # verify directly on t=0,u=r columns, each translated to root ordinate zero
                    x=h^s
                    def f(t,w):
                        b=bs^F[C][t]; c=s^t
                        return F[b][w]^F[c][sq[w]]^F[t][cub[w]]^F[F[b][c]][qt[w]]
                    assert f(0,x)^f(0,s)^f(r,x)^f(r,s)==0
        assert good==q//2
        n=q//2
        distributed.append({"s":s,"groups_per_root_ordinate":2*good,"local_U":str(Fraction(2*good*n*(n-1)*(n-2),q**3))})

    return dict(q=q,distributed_root_rows=distributed,slices=secants,even_horizontal=ordinary,Z=str(Z),U=str(U),fourth=str(M4))
if __name__=='__main__':
    print(json.dumps([record(q) for q in MOD],indent=2))
