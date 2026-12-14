#!/usr/bin/env python3
"""Exact finite-field and rational checks for Cycle 8. Standard library only."""
from itertools import product, combinations

def mul4(a,b):
    ans=0
    while b:
        if b&1: ans^=a
        b>>=1
        a<<=1
        if a&4: a^=7
    return ans

def trace4(a):
    z=a^mul4(a,a)
    assert z in (0,1)
    return z

def mini1_q4():
    cols=list(product(range(4), repeat=3))
    M=[[0]*64 for _ in range(64)]
    kappa=2
    assert trace4(kappa)==1
    for j,(a,b,h) in enumerate(cols):
        sh=mul4(h,h)
        env=b^sh
        for x in range(4):
            y=a^mul4(b,x)^mul4(h,mul4(x,x))
            sign=1-2*trace4(mul4(kappa,mul4(sh,x)))
            M[4*(4*x+y)+env][j]=sign
    for j in range(64):
        for ell in range(64):
            assert sum(row[j]*row[ell] for row in M)==(4 if j==ell else 0)
        for x in range(4):
            assert sum(M[4*(4*x+y)+e][j]**2 for y in range(4) for e in range(4))==1
    print('PASS: q=4 Miniature 1 exact rank-floor unitary V=M/2, M^T M=4I_64.')

def cap_checks():
    cap3=[(0,0),(1,0),(0,1),(1,1)]
    for a,b,c in combinations(cap3,3):
        assert ((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))%3
    cap4=[(0,0),(0,1),(1,0),(1,2),(2,1),(2,2)]
    det=[]
    for a,b,c in combinations(cap4,3):
        z=mul4(b[0]^a[0],c[1]^a[1])^mul4(b[1]^a[1],c[0]^a[0])
        assert z
        det.append(z)
    assert det.count(1)==10 and det.count(2)==10
    print('PASS: F_3 four-cap and explicit affine F_4 six-cap.')

def lower_curve_checks():
    N=10**9
    rows=[(27,279,9,7164595),(27,279,10,4264192),(27,279,11,2369489),
          (27,279,12,1120027),(27,279,13,296915),(36,316,12,6326454),
          (36,316,13,4305792),(36,316,14,2841284),(36,316,15,1772036),
          (36,316,16,988893),(36,316,17,416096)]
    for D,K,r,n in rows:
        def numerator(t):
            A=D*(N*N-t*t)**2
            B=r*N**4
            return (A-B)*(A-2*B)-3*t*t*B*B//(N*N)-K*t*B*B//N
        assert numerator(n)>0 and numerator(n+1)<0
    print('PASS: all eleven finite-noise polynomial root brackets, exact integers.')

if __name__=='__main__':
    mini1_q4()
    cap_checks()
    lower_curve_checks()
