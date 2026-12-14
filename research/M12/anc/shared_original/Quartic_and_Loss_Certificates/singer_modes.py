"""Integer checks of the cyclic projective difference set and feasible two-mode rank plateaus."""
from fractions import Fraction as F
import json

def prime_factors(n):
    out=[];p=2
    while p*p<=n:
        if n%p==0:
            out.append(p)
            while n%p==0:n//=p
        p+=1
    if n>1:out.append(n)
    return out

def difference_set(q):
    n=q*q+q+1
    # Irreducible monic x^3 + ax + b with no roots over prime q.
    a,b=next((a,b) for a in range(q) for b in range(1,q) if all((x**3+a*x+b)%q for x in range(q)))
    def mul(v,w):
        c=[0]*5
        for i,x in enumerate(v):
            for j,y in enumerate(w):c[i+j]+=x*y
        for i in (4,3):
            c[i-2]-=a*c[i];c[i-3]-=b*c[i]
        return tuple(z%q for z in c[:3])
    def pw(v,k):
        s=(1,0,0)
        while k:
            if k&1:s=mul(s,v)
            v=mul(v,v);k>>=1
        return s
    def scalar(v):return v[1:]==(0,0)
    primes=prime_factors(n)
    g=next((x,y,z) for z in range(q) for y in range(q) for x in range(q) if (x or y or z) and all(not scalar(pw((x,y,z),n//p)) for p in primes))
    assert scalar(pw(g,n))
    u=(1,0,0);D=[]
    for i in range(n):
        if not u[2]:D.append(i)
        u=mul(u,g)
    assert scalar(u) and len(D)==q+1
    counts=[0]*n
    for x in D:
        for y in D:counts[(x-y)%n]+=1
    assert counts==[q+1]+[1]*(n-1)
    return D,a,b,g

def check(q):
    n=q*q+q+1; d=q+1
    D,a,b,g=difference_set(q)
    # Exact tests of a feasible two-mode singular successful row: test the signed
    # determinant on the endpoints, then a real intermediate root is certified.
    rows=[]
    for c in [F(9,8),F(5,4),F(3,2),F(7,4),F(2)]:
        # n times the cap. The 2x2 weighted local Gram has trace d c and det (d^2-q) w(c-w).
        cap=(n+q*c)/d
        det=lambda w:cap*cap-cap*d*c+(d*d-q)*w*(c-w)
        low,high=det(c/2),det(F(1))
        # Need both eigenvalues below cap at the first endpoint.
        assert high<0
        works=low>=0 and 2*cap>=d*c
        rows.append(dict(c=str(c),equal_weight_determinant=str(low),saturated_weight_determinant=str(high),rank_q_two_mode_certificate=works))
    return dict(q=q,irreducible_linear=a,irreducible_constant=b,projective_generator=g,difference_set=D,two_mode=rows)

if __name__=='__main__':
    print(json.dumps([check(q) for q in [3,5,7,11,17,31,61,127]],indent=2))
