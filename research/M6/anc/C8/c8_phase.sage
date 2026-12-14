# SageMath exact real-algebraic phase map. Input four positive rational weights; normalization is optional.
import sys
A,B,C,D=map(QQ,sys.argv[1:5])
assert min(A,B,C,D)>0
R=PolynomialRing(QQ,'v')
v=R.gen();G=1+v*v;d=D/2;P=A+B+C*v*v-d*(1-v)^2
kb=QQ(1) if C>=B else A/(A+B-C)
value=2*A*kb-(A+B-C)*kb^2-C
def admissible(t):
    return P(t)>0 and P(t)^2>A^2*G(t)
def interior(t):
    return A^2/P(t)-d*(1-t)^2/G(t)
def roots(f):
    return [x for x,m in f.roots(AA) if 0<x<1]
F=(value*G+d*(1-v)^2)*P-A^2*G
E=A^2*P.derivative()*G^2+D*(v^2-1)*P^2
test=[AA(0),AA(1)]+(roots(F.derivative()) if F.derivative()!=0 else [])
edge_wins=all(F(t)>=0 for t in test if admissible(t))
candidates=[(AA(value),'s=1',AA(kb))]
for t in [AA(0),AA(1)]+roots(E):
    if admissible(t):candidates.append((interior(t),'s<1',t))
best=max(x[0] for x in candidates);winners=[x for x in candidates if x[0]==best]
assert edge_wins==(AA(value)==best)
print('support including the diagonal shift, divided by four', best)
print('all-one optimal:', kb==1 and edge_wins)
for score,kind,parameter in winners:print(kind,'k' if kind=='s=1' else 'v=tan(beta)',parameter,parameter.minpoly())

