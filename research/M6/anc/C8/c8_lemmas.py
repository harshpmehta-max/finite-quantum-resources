"""Checks supporting polynomial identities and the explicit dual/primal stress cases."""
from itertools import combinations
import sympy as s
I=s.I
def clean(expr):
    return s.simplify(s.expand_complex(expr))
e=s.eye(2)
q=[e[:,0],e[:,1],(e[:,0]+e[:,1])/s.sqrt(2),(e[:,0]+I*e[:,1])/s.sqrt(2)]
assert all(clean(v.dot(v.conjugate())-1)==0 for v in q)
assert q[2]-(q[0]+q[1])/s.sqrt(2)==s.zeros(2,1)
assert q[3]-(q[0]+I*q[1])/s.sqrt(2)==s.zeros(2,1)
assert 3-2*s.sqrt(2)>s.Rational(1,8)
u=[s.Symbol('z%d'%j,nonzero=True) for j in range(4)];z=[1]+u
q0=sum((z[j]**-1+z[4]**-1)*(z[j]+z[4]) for j in range(4))/128
b=sum(1/t for t in u[:3])+1
bb=sum(u[:3])+1
assert s.expand(q0-s.Rational(1,16)-b*z[4]/128-bb/(128*z[4]))==0
x=s.symbols('x:5',real=True); rr=s.symbols('r:5',real=True)
# After grounding, only linear and quadratic monomials of exp(ix)-1 enter the cubic.
for i,j in combinations(range(5),2):
    term=s.expand((-I*x[i]-x[i]**2/2)*I*(I*x[j]-x[j]**2/2))
    term+=term.conjugate()
    cubic=sum(q for q in s.Add.make_args(s.expand(term)) if s.degree(q,x[i])+s.degree(q,x[j])==3)
    assert s.expand(cubic-x[i]*x[j]*(x[i]-x[j]))==0
    assert s.expand(cubic.subs({x[i]:rr[j],x[j]:-rr[i]})+rr[i]*rr[j]*(rr[i]+rr[j]))==0
A,B,C=s.symbols('A B C',real=True)
m=s.Matrix([[A/2,B+I*C],[B-I*C,A/2]])
assert s.simplify(m*m+m.det()*s.eye(2)-A*m)==s.zeros(2)
p=s.ones(4,1);t=s.Matrix([1,I,-1,-I])
assert sum(p)==4 and sum(t)==0 and (p.row_join(t)).rank()==2 and s.sqrt(8)>2
print('base-affine obstruction, bounded identity, local cubic, matrix identity, and fifth-column stress case passed')
