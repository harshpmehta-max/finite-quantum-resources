from c5_algebra import *
from scipy.optimize import root
def checked():
    face=StrikeFace('trans',list(range(5)));rho=face.r
    contact=face.pts[1];y0=contact[1].imag/(1-contact[1].real);Rho=sp.symbols('rho')
    m=205379*r**10-236163*r**8+52486*r**6-2718*r**4+23*r**2+1
    p=F.as_expr().subs(z,-y);d=sp.factor_list(sp.discriminant(p,x),y)[1];g8=d[1][0];g12=d[2][0]
    def evaluate(poly):
        return sum((scalar(v,rho)*y0**k[0] for k,v in sp.Poly(poly,y).terms()),arb(0))
    assert not evaluate(g8).contains(0) and not evaluate(sp.Poly(p,x).LC()).contains(0)
    assert not scalar(sp.diff(m,r),rho).contains(0) and sp.Poly(m,r).is_irreducible
    # A node forces both the degree-12 branch polynomial and its y derivative to vanish.
    g=sp.factor_list(sp.discriminant(g12,y),r)
    assert any(sp.rem(a,m,r)==0 for a,n in g[1])
    for a,n in g[1]:
        if sp.rem(a,m,r)!=0:assert not scalar(a,rho).contains(0)
    print('raw transitive multiplier degree ten; branch polynomial isolates it')
    def degmod(g,h):
        a=sp.Poly(g,y);b=sp.Poly(h,y)
        # Use primitive field arithmetic with an indeterminate root via a number-field representation.
        field=sp.QQ.alg_field_from_poly(sp.Poly(m,r),'t');t=field.unit
        def val(c):
            w=field.zero
            for v in sp.Poly(c,r,domain=sp.QQ).all_coeffs():w=w*t+field.convert(v)
            return w
        def co(a):return sp.Poly.from_dict({k:val(c) for k,c in a.terms()},(y,),domain=field)
        return co(a).gcd(co(b)).degree()
    for label,g in [('slice',F.as_expr().subs(z,0)),('contact',p)]:
        dt=sp.factor_list(sp.discriminant(g,x),y)[1]
        assert all(degmod(a,b)==0 for (a,_),(b,_) in combinations(dt,2))
        for a,n in dt:
            deg=sp.degree(a,y);dg=degmod(a,sp.diff(a,y));print(label,'factor degree, multiplicity, gcd derivative',deg,n,dg)
            assert dg==(1 if label=='contact' and deg==12 else 0)
        if label=='contact':
            absolute(g,rho)
            # At the eight exceptional y values certify two double roots, via subresultants.
            ss=sp.subresultants(g,sp.diff(g,x),x)
            by={sp.degree(s,x):s for s in ss}
            # A quartic specializes to a quadratic gcd at roots of the octic.
            for aa in sp.Poly(by[1],x).all_coeffs():assert sp.rem(aa,g8,y).expand()==0
            assert degmod(g8,sp.Poly(by[2],x).LC())==0
            assert degmod(g8,sp.discriminant(by[2],x))==0
            assert degmod(g8,sp.Poly(g,x).LC())==0
        # Fiber at generic y=2 gives a squarefree quartic, hence a genus-one double cover.
        assert not scalar(sp.discriminant(g.subs(y,2),x),rho).contains(0)
    ordinary=F.as_expr().subs(z,0)
    linear=(3*r+sp.I)*x+sp.I*r-1
    assert sp.expand(ordinary.subs(y,sp.I)+(x-sp.I)**2*linear**2)==0
    xi=(1-sp.I*r)/(3*r+sp.I)
    slope=sp.factor(sp.diff(ordinary,y).subs({x:xi,y:sp.I}),extension=sp.I)
    assert sp.cancel(slope+192*sp.I*r**4*(2*r+sp.I)**2/(3*r+sp.I)**4)==0
    assert sp.expand(p.subs(y,sp.I)+16*r**2*(x-sp.I)**2*(x+sp.I)**2)==0
    assert sp.expand(sp.Poly(p,y).LC()-(x*x-2*r*x+2-r*r))==0
    assert 0<rho<1 and arb('0.45403663742763548199')<rho<arb('0.45403663742763548200')
    print('geometric genera ordinary/contact: 7 / 11; genus one for the double cover over R(y)')
if __name__=='__main__':checked()
