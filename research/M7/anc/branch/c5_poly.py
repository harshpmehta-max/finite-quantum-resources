import sympy as sp
from pathlib import Path
from itertools import combinations
x,y,z,r=sp.symbols('x y z r',real=True)
ts=(x,y,z);p=[1+t**2 for t in ts];P=sp.prod(p)
L=sum(sp.prod(p[k] for k in range(3) if k!=i) for i in range(3))
M=sum(ts[i]*sp.prod(p[k] for k in range(3) if k!=i) for i in range(3))
N=L+2*r*sum((ts[j]-ts[i])*p[3-i-j] for i,j in combinations(range(3),2))
F=sp.Poly((N*N+(P-2*r*M)*N-r*r*L*L).expand(),x,y,z)
if __name__=='__main__':
 print('degree',F.degree_list(),F.total_degree(),'terms',len(F.terms()))
 for nm,rule in [('contact',{z:-y}),('plane',{z:0}),('diagonal',{z:y}),('ground slice',{z:sp.oo})]:
    if nm=='ground slice':continue
    f=sp.factor_list(F.as_expr().subs(rule),x,y);print(nm,[(sp.Poly(a,x,y).degree_list(),k) for a,k in f[1]])
    if nm=='contact':
        g=sp.factor(F.as_expr().subs(rule)/(1+y*y)**2)
        print('coefficient t1^4',sp.factor(sp.expand(F.as_expr().subs(rule)).coeff(x,4)))
        print('contact fact',str(f)[:500])

