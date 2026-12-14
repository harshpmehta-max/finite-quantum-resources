from c5_poly import *
m=205379*r**10-236163*r**8+52486*r**6-2718*r**4+23*r**2+1
f=F.as_expr().subs(z,0)
def good(p,a):
    if p==2:return 'inseparable double cover'
    G=sp.Poly(f.subs(r,a),x,y,modulus=p).as_expr()
    disc=sp.Poly(sp.discriminant(G,x),y,modulus=p)
    B=sp.Poly(1+y*y,y,modulus=p)
    d,rem=divmod(disc,B**4)
    if rem or d.degree()!=16 or d.gcd(B).degree()!=0 or d.gcd(d.diff()).degree()!=0:
        return ('degenerate branching',[(g.degree(),n) for g,n in disc.sqf_list()[1]])
    # local two cluster test with the explicit characteristic-zero identities
    if (a*(4*a*a+1)*(9*a*a+1))%p==0 or p==3:return 'special cusp coefficients'
    return 'good'
if __name__=='__main__':
 for p in sp.primerange(2,81):
    for a in range(p):
        if int(m.subs(r,a))%p==0:print(p,a,int(m.diff(r).subs(r,a))%p,good(p,a))

