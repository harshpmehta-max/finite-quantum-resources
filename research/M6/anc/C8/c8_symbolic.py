"""Direct algebraic identities for the phase partition, wall formulas and support-width tests."""
import sympy as s
from itertools import combinations,product
v,A,B,C,D,p,t,h=s.symbols('v A B C D p t h', real=True)
G=1+v*v;delta=D*(1-v)**2/(2*G);P=A+B+C*v*v-D*(1-v)**2/2
score=2*A*p-P*p*p-delta
def ident(a,b=0):assert s.factor(s.together(a-b))==0
ident(score,2*A*p-(A+B)*p*p-C*v*v*p*p-delta*(1-G*p*p))
ident(score.subs(p,A/P),A*A/P-delta)
ident(s.diff(A*A/P-delta,v)*(-P**2*G**2),A*A*s.diff(P,v)*G**2+D*(v*v-1)*P**2)
ell=s.symbols('ell')
ident((ell+delta-A*A/P)*G*P,(ell*G+D*(1-v)**2/2)*P-A*A*G)
r=B-delta
ident((score-(A-B)+A*(1-p)**2).subs(p,t/(1+t))*(1+t)**2,r*(1+2*t)-v*v*(C-delta)*t*t)
R=r+r*r/(v*v*(C-delta))
ident(R.subs(C,B),(B-D/2)*(1+1/v**2)+D/v)
ident(R.subs(C,B).subs(v,1-2*B/D),2*B*(D-B)/(D-2*B))
Rh=s.factor(R.subs({D:2*B,C:B*(1+h)})/B)
ident(Rh,2*(h*v+2)/(h*v*v+h+2*v))
ident(s.diff(Rh,v),-2*(h*v-h+2)*(h*v+h+2)/(h*v*v+h+2*v)**2)
ident(Rh.subs(v,1-2/h),h/(h-1))
t0=1-2*B/D
ident(P.subs({C:B,A:2*B*(D-B)/(D-2*B),v:t0})/(1+t0*t0),2*B*(D-B)/(D-2*B))
# New rational subcone. All listed triangular facets are supporting and nondegenerate.
Q=s.Rational
verts=list(map(s.Matrix,[(1,0,0),(0,0,1),(0,0,0),(Q(2,8),Q(1,8),Q(3,8)),(Q(3,9),Q(1,9),Q(1,9)),(Q(4,9),Q(1,9),Q(2,9))]))
fs=[(2,0,1),(2,3,1),(4,2,0),(4,2,3),(5,4,0),(5,4,3),(5,3,1),(5,0,1)]
faceplanes=set();planes=set();edges={}
for i,j,k in combinations(range(len(verts)),3):
    b=verts[i];n=(verts[j]-b).cross(verts[k]-b);d=[n.dot(u-b) for u in verts]
    if any(d) and (min(d)>=0 or max(d)<=0):faceplanes.add(tuple(v for v,x in enumerate(d) if not x))
vol=0
for i,j,k in fs:
    b=verts[i];n=(verts[j]-b).cross(verts[k]-b);d=[n.dot(u-b) for u in verts]
    assert any(d) and (min(d)>=0 or max(d)<=0)
    planes.add(tuple(v for v,x in enumerate(d) if not x));vol+=abs(n.dot(verts[2]-b))
    for edge in combinations(sorted((i,j,k)),2):edges[edge]=edges.get(edge,0)+1
assert planes==faceplanes and set(edges.values())=={2} and vol==Q(101,648)
# An origin-plus-roots support cannot have two distinct frequencies congruent modulo 3 or larger gcd.
R5=[(0,)*5]+[tuple(int(a==j)-int(a==k) for a in range(5)) for j,k in product(range(5),repeat=2) if j!=k]
from math import gcd
assert max(gcd(*(a-b for a,b in zip(x,y))) for x,y in combinations(R5,2))==2
X,Y,Z,T=s.symbols('X Y Z T',nonzero=True)
polys=[(X**4*Y**2+X**2*Y**4-3*X**2*Y**2+1,[X,Y],(4,2)),(X**6+Y**6+Z**6-sum(a**4*b**2 for a,b in product([X,Y,Z],repeat=2) if a!=b)+3*X**2*Y**2*Z**2,[X,Y,Z],(6,0,0)),(X**2*Y**2+Y**2*Z**2+Z**2*X**2+T**4-4*X*Y*Z*T,[X,Y,Z,T],(0,0,0,4))]
for f,x,k in polys:
    for sine in (True,False):
        val=s.expand(f.subs({a:((a-a**-1)/(2*s.I) if sine else (a+a**-1)/2) for a in x},simultaneous=True))
        lookup={tuple(term.as_powers_dict().get(a,0) for a in x):term for term in s.Add.make_args(val)}
        assert k in lookup and tuple(-i for i in k) in lookup and gcd(*(2*t for t in k))>=3
# A nonconstant last-phase pencil fitting the root support.
assert (3-2*s.sqrt(2))-Q(1,8)>0
print('phase derivatives, piecewise walls, rational cone volume 101/648, three Newton embeddings and affine splitting obstruction verified')

