"""Independent finite checks of the qubitized one-boundary phase construction."""
from fractions import Fraction as F
import json


def selectors(n):
    for s in range(16):
        dest = []
        sign = []
        for j in range(n):
            k, e = j, 1
            if s<4:
                k=j^1
            elif s<8:
                if j not in (0,n-1):
                    k=j+1 if j&1 else j-1
            elif s>=11:
                e=1 if j==0 and s<14 else -1
            dest.append(k)
            sign.append(e)
        assert all(dest[dest[j]]==j and sign[j]*sign[dest[j]]==1 for j in range(n))
        yield dest,sign


def verify(n):
    h=[[F(0) for _ in range(n)] for _ in range(n)]
    for dest,sign in selectors(n):
        for j,k in enumerate(dest):
            h[k][j]+=F(sign[j],16)
    w=[F(2,5)**j for j in range(n)]
    r=[]
    for j,row in enumerate(h):
        refdiag=F(1,2) if j==0 else F(1,8) if j==n-1 else -F(1,8)
        assert all(v==(refdiag if k==j else F(1,4) if abs(j-k)==1 else 0)
                   for k,v in enumerate(row))
        r.append(sum(v*u for v,u in zip(row,w))-F(3,5)*w[j])
    assert all(x==0 for x in r[:-1])
    assert r[-1]==F(3,20)*w[-1]
    # Nonnormalized rational squared spectral residual divided by norm squared.
    return {"dimension":n,"residual_last":str(r[-1]),"residual_squared_normalized":str(
        sum(x*x for x in r)/sum(u*u for u in w))}


if __name__=="__main__":
    print(json.dumps([verify(n) for n in (4,8,16,32)],indent=2))
