import json,zipfile,sys,hashlib
from pathlib import Path
from fractions import Fraction as F
G=1<<384
def floor(x):return x.numerator//x.denominator
def ceil(x):return -floor(-x)
def series(t):
 l=u=0;p=t
 for j in range(128):
  a=2*p*G/(2*j+1);l+=floor(a);u+=ceil(a);p*=t*t
 u+=ceil(2*p*G/(257*(1-t*t)))
 return F(l,G),F(u,G)
L2,U2=series(F(1,3))
def term(x):
 x=F(x)
 if x<=1:return F(0),F(0)
 k=x.numerator.bit_length()-x.denominator.bit_length()
 if x<1<<k:k-=1
 y=x/(1<<k);l,u=series((y-1)/(y+1))
 return x*(k*L2+l),x*(k*U2+u)
def area(brackets,q,bulk,count):
 l=sum(term(x)[0] for x,_ in brackets)+count*term(bulk)[0]
 u=sum(term(y)[1] for _,y in brackets)+count*term(bulk)[1]
 S=10**24;lo=floor(l*S/(q*192*U2));hi=ceil(u*S/(q*192*L2))
 return [f'{lo//S}.{lo%S:024d}',f'{hi//S}.{hi%S:024d}']
path=Path(sys.argv[1])
assert hashlib.sha256(path.read_bytes()).hexdigest()=="b0328da43a060da1fdc1dcefbb0e8f07d07f5bcb9f7d47122c398f2255e711f7"
z=zipfile.ZipFile(path);data=json.loads(z.read('prime_and_moments.json'))
q=1<<192;h=1<<180;r=next(r for r in data['moment_checks'] if int(r['q'])==q)
b=int(r['bulk_trace']);assert b==q-6*h
B=[(F(x)*h,F(y)*h) for x,y in r['isolating_brackets']]
p=[F(c) for c in r['monic_polynomial']]
def v(x):
 y=p[0]
 for c in p[1:]:y=y*x+c
 return y
assert len(p)==4 and p[0]==1 and len(B)==3 and all(0<x<y<q and v(x/h)*v(y/h)<0 for x,y in B)
assert all(y<nx for (_,y),(nx,_) in zip(B,B[1:]))
u1,u2,u3=p[1:]
pows=[-u1,u1*u1-2*u2,-u1**3+3*u1*u2-3*u3]
ba,bb=F(b,q-3),F(b,1<<64)
assert 0<=ba<=q and 0<=bb<=q and 3+(1<<64)<=q
momA=[sum((j*h)**k for j in (1,2,3))+(q-3)*ba**k for k in (1,2,3)]
momB=[h**k*pows[k-1]+(1<<64)*bb**k for k in (1,2,3)]
assert momA==momB and momA[0]==q
print(json.dumps({'A':area([(h*j,h*j) for j in (1,2,3)],q,ba,q-3),'B':area(B,q,bb,1<<64),'trace_and_first_three_moments_verified':True,'outward_decimal_places':24,'original_tolerance_metadata_recovered':False},indent=2))
