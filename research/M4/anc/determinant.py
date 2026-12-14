"""Exact G-lane witnesses. No external package is needed."""
from fractions import Fraction as F
from math import isqrt
import json

def log_unit(x, terms=40):
    z=(x-1)/(x+1)
    lo=2*sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    return lo,lo+2*z**(2*terms+1)/((2*terms+1)*(1-z*z))

LOG2=log_unit(F(2))
def ln(x):
    k=0
    while x<1:
        x*=2
        k-=1
    while x>2:
        x/=2
        k+=1
    low,high=log_unit(x)
    a,b=sorted(k*t for t in LOG2)
    return low+a,high+b
def hb(x):
    a,b=ln(x)
    c,d=ln(1-x)
    return (-(x*b+(1-x)*d)/LOG2[1],-(x*a+(1-x)*c)/LOG2[0])
def sqrt_bound(r):
    den=10**35
    low=isqrt((r*den**2).__floor__())
    return F(low,den), F(low+1,den)
def out(interval):
    unit=10**12
    lo=(interval[0]*unit).__floor__()
    hi=(interval[1]*unit).__ceil__()
    return [str(F(lo,unit)),str(F(hi,unit))]
def benchmark():
    x,p,g=F(39,100),F(1,4),F(1,4)
    y=(1-g)*x+g*p
    a,b=sqrt_bound((1-x)/(1-y))
    c,d=sqrt_bound(x/y)
    assert c>b
    norm=(1-g*p)/y+(1-g*(1-p))/(1-y)
    mi=((1-g)*(c-b)**2/(norm*LOG2[1]),(1-g)*(d-a)**2/(norm*LOG2[0]))
    h1,h2=hb(x); h3,h4=hb(y)
    val=(h1-h4+mi[0],h2-h3+mi[1])
    assert val[0]>F(27932613057,10**12)
    return {"input":"39/100","y":str(y),"MI_lower_test_bits_interval":out(mi),"entropy_gain_lower_test_interval":out(val),"arithmetic":"outward decimal grid 1e-12, encoded as rational endpoints"}
def extensions():
    # g=p=1/4. lambda_min(J) >= u*d/(2*(2-u-d)).
    u=F(1,16);d=F(3,16)
    lo=min(u/2,d/2,u*d/(2*(2-u-d)))
    alpha=lo/4
    assert lo-2*alpha>0
    for n in (2,3,5,17):
        diagonal=[F(2*j-n+1,n) for j in range(n)]
        assert len(set(diagonal))==n and sum(diagonal)==0
        for j in range(n):
            # The spectral interpolation polynomial p_j(D)=|j><j|.
            for s,entry in enumerate(diagonal):
                value=F(1)
                for l,other in enumerate(diagonal):
                    if l!=j:
                        value *= (entry-other)/(diagonal[j]-other)
                assert value==int(j==s)
        # The path adjacency half, sandwiched by neighboring projections,
        # produces a matrix unit with exact coefficient 1/2.
    return {"lower_J_eigenvalue":str(lo),"alpha":str(alpha),
            "positivity_margin_times_n":str(lo-2*alpha),"sizes_checked":[2,3,5,17]}
if __name__=='__main__':
    print(json.dumps({"strict_lower_test":benchmark(),"irreducible_extension":extensions()},indent=2))

