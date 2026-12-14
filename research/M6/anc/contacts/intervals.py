"""Outward dyadic fixed-point intervals; integer-only endpoints."""
from fractions import Fraction as F
from math import isqrt
S=1<<180
class I:
    def __init__(self,a=0):
        f=F(a);self.l=(f.numerator*S)//f.denominator;self.u=-((-f.numerator*S)//f.denominator)
    @classmethod
    def ends(cls,l,u):
        a=object.__new__(cls);a.l=l;a.u=u;return a
    def __add__(self,b):
        b=iv(b);return I.ends(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __neg__(self):return I.ends(-self.u,-self.l)
    def __sub__(self,b):return self+-iv(b)
    def __rsub__(self,b):return iv(b)+-self
    def __mul__(self,b):
        b=iv(b);v=[i*j for i in (self.l,self.u) for j in (b.l,b.u)]
        return I.ends(min(v)//S,-(-max(v)//S))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=iv(b);assert b.l*b.u>0
        return self*I.ends(S*S//b.u,-(-S*S//b.l))
    def __rtruediv__(self,b):return iv(b)/self
    def sqrt(self):
        assert self.l>=0
        return I.ends(isqrt(self.l*S),isqrt(self.u*S)+1)
    def snap(self,D):
        n=round(F((self.l+self.u)*D,2*S))
        assert max(abs(n*S-self.l*D),abs(n*S-self.u*D))<=S
        return n
def iv(x):return x if isinstance(x,I) else I(x)
def cz(x=0,y=0):return iv(x),iv(y)
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def cj(a):return a[0],-a[1]
def add(a,b):return a[0]+b[0],a[1]+b[1]
def eight_data():
    x1=I(F(1,8));x2=I(F(1,3));s=x1+x2;p=x1*x2
    d=1/((1-p)*(1-p)-s*s);h=1/(1-p+s);c=-d/h;b=-h-2*d*p*s;a=-h*b-d*p*p
    Z=[]
    for x in [x1,x2]:
        w=a.sqrt()/(x-b-c*x*x);r=w*(1+x*x).sqrt();assert r.l>0 and r.u<S
        for sig in [-1,1]:
            e=cz(1/(1+x*x).sqrt(),sig*x/(1+x*x).sqrt())
            for sign in [-1,1]:
                delta=(1-r*r).sqrt()*sign
                Z.append([cz(1),mul(cj(e),cz(r,delta)),mul(e,cz(r,sig*delta)),mul(cj(e),cz(r,-delta)),mul(e,cz(r,-sig*delta))])
    # Hub edges sqrt(a)/4. Ring edges (b-c)/16-i/16.
    H=[[cz() for _ in range(5)] for _ in range(5)]
    for k in range(4):
        i=k+1;j=(k+1)%4+1;l=(k+2)%4+1
        H[0][i]=H[i][0]=cz(a.sqrt()/4)
        H[i][j]=cz((b-c)/16,F(-1,16));H[j][i]=cj(H[i][j])
        H[i][l]=cz((b+c)/16)
    return Z,H,h-(b+c)/4
