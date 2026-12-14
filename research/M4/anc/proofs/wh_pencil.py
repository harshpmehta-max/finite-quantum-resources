"""Exact finite calculation for the distinct-weight pencil. Run with Python and SymPy."""
from sympy import SparseMatrix as S, eye, zeros, symbols, Poly, Rational as R
from itertools import product
def pt(x):
    return S(9,9,lambda i,j:x[3*(j//3)+i%3,3*(i//3)+j%3])
F=S(9,9,lambda i,j:int(i==3*(j%3)+j//3))
P3=pt(F)
u=3*F-2*P3
D=zeros(81); J=zeros(81)
for i,j in product(range(9),repeat=2):
    b=S(9,9,{(i,j):1}); a=u*b; k=9*i+j
    D[k,:]=(a-pt(a)).reshape(1,81);J[k,:]=(b*P3).reshape(1,81)
T=S(81,81,lambda i,j:int(i==9*(j%9)+j//9))
I=S(eye(81));M=S(D*D.T-30*I-10*J);M2=T*M*T
y=symbols('y')
for r in range(9):
    q=r+1;d=r-1
    p=(2*y+3*q)*(6*y+5*q)*y*((6*y+2*q)**2-9*d*d)*(144*y**3+312*q*y**2+(169*q*q-45*d*d)*y-30*q*d*d)
    cs=Poly(p,y).all_coeffs();A=r*M+M2;v=cs[0]*I
    for j,a in enumerate(cs[1:],1):v=v*A+36**j*a*I
    assert v==zeros(81)
L=(M+M2)/36
mom=[(L**k).trace() for k in range(5)]
assert mom==[81,-96,168,-R(962,3),R(5813,9)]
ev=[0,-3,-R(13,6),-R(5,3),-R(2,3)]
assert all(sum(n*x**k for n,x in zip([17,1,16,27,20],ev))==mom[k] for k in range(5))
print('Integer interpolation at r=0,...,8: all nine matrices zero. Kernel dimension 17. Exact traces:',mom)
