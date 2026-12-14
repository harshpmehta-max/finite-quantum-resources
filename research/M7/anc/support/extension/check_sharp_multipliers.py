"""Check sharp scalar validity of the two printed raw skew multipliers."""
from itertools import combinations
from pathlib import Path
import sys

import sympy as sp
from flint import acb, acb_mat, arb

sys.path.insert(0, str(Path(__file__).resolve().parent / "basis" / "mn"))
import cert

# Check the exact cycle value and all first angular derivatives.
u,x=sp.symbols("u x",real=True)
cos_d=2*x/(1+x*x)
sin_d=(1-x*x)/(1+x*x)
m=x+sp.I*u; d=cos_d+sp.I*sin_d
a=m*sp.conjugate(d); b=m*d
z=sp.Matrix([sp.conjugate(a),a,b,sp.conjugate(b)])
delta=sp.ones(4,1)-z
S=sp.zeros(4)
for j in range(4):
 k=(j+1)%4
 S[j,k]=1
 S[k,j]=-1
F=(sp.eye(4)+sp.I*(1+x*x)/(4*x*(1-x*x))*S)*delta
checks=[sp.re((delta.conjugate().T*F)[0])]+[sp.re(sp.I*sp.conjugate(z[i])*F[i]) for i in range(4)]
for f in checks:
 n=sp.fraction(sp.cancel(f))[0]
 f=sp.rem(sp.rem(n,u*u+x*x-1,u),x**4+4*x*x-1,x)
 assert f==0

x, y, r = sp.symbols("x y r")
minimal_x = 59*x**10 - 4*x**8 - 270*x**6 - 100*x**4 + 299*x**2 + 64
minimal_r = 205379*r**10 - 236163*r**8 + 52486*r**6 - 2718*r**4 + 23*r**2 + 1
y_exact = x*(265441*x**8 + 81301*x**6 - 1071071*x**4 - 733081*x**2 + 755274)/330544
r_exact = -x*(4956*x**8 + 22379*x**6 - 21683*x**4 - 88843*x**2 - 60145)/165272

# Multiply f_t on (x,y,-y,-x) by the positive denominator (1+x²)^2(1+y²)^2/8.
t = [x, y, -y, -x]
num = sp.cancel((1+x*x)**2*(1+y*y)**2 * (
    sum(1/(2*(1+a*a)) for a in t)
    + r*sum((b-a)/((1+a*a)*(1+b*b)) for a,b in combinations(t,2))))
assert sp.denom(num) == 1
for expr in [num, sp.diff(num, x), sp.diff(num, y), minimal_r]:
    assert sp.rem(expr.subs({y: y_exact, r: r_exact}), minimal_x, x) == 0

def q(a):
    return arb(int(a.p))/int(a.q)

def evaluate(expr, box, variable):
    result = arb(0)
    for c in sp.Poly(expr, variable).all_coeffs():
        result = result*box + q(c)
    return result

target = tuple(map(sp.Rational, ["1.43265844419127", "1.43265844419128"]))
intervals = sp.Poly(minimal_x, x).intervals(eps=sp.Rational(1,10)**53)
[(lo, hi)] = [(a,b) for (a,b),m in intervals if m==1 and target[0]<a<b<target[1]]
x_box = arb(q((lo+hi)/2), q((hi-lo)/2))
y_box = evaluate(y_exact, x_box, x)
rho = evaluate(r_exact, x_box, x)
rho_interval = tuple(map(sp.Rational, ["0.45403663742763548199", "0.45403663742763548200"]))
assert sp.Poly(minimal_r, r).count_roots(*rho_interval) == 1
assert q(rho_interval[0]) < rho < q(rho_interval[1])
assert arb("0.66038755612328") < y_box < arb("0.66038755612329")

original = cert.coeffs
def coefficients(case):
    if case == "cyc":
        return original(case)
    assert case == "trans"
    imaginary = acb(0,1)
    phase = lambda z: (z+imaginary)/(z-imaginary)
    contact = [phase(z) for z in (x_box, y_box, -y_box, -x_box)]
    lam = acb_mat([[acb(int(i==j), rho*((j>i)-(j<i))) for j in range(4)]
                   for i in range(4)])
    B = acb_mat([[1]+[-int(i==j) for j in range(4)] for i in range(4)])
    objective = -cert.star(B)*lam*B
    return rho, -sum(objective[i,i].real for i in range(5)), objective, [[acb(1)]*4, contact]

cert.coeffs = coefficients
try:
    for case in ("cyc", "trans"):
        certificate = cert.StrikeFace(case)
        certificate.verify()
        # Ground is the initial contact. At the displayed non-ground zero, the
        # multiplier-dependent term equals minus the positive diagonal energy.
        moved = [1-z for z in certificate.pts[1]]
        assert sum(abs(z)**2 for z in moved) > 0
        print(case, "sharp multiplier", certificate.r)
finally:
    cert.coeffs = original
