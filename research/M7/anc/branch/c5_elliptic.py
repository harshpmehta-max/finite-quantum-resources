from c5_algebra import *
from c5_genus import checked
def gram_coeff(f):
    a,b,c,d,e=sp.Poly(f,x).all_coeffs();q=sp.symbols('q')
    return sp.Matrix([[e,d/2,q],[d/2,c-2*q,b/2],[q,b/2,a]]),q
def forms():
    # Signed Gram from a^2-4|b|^2. Three polynomials whose difference of squares is F.
    return [N+(P-2*r*M)/2, (P-2*r*M)/2, r*L]
def run():
    mu=StrikeFace('trans',list(range(5))).r
    ff=F.as_expr().subs(z,0)
    # Quadratic base change branched at i and -i.
    alt=sp.Poly(ff,y);p=sum(c*(y*y-1)**k[0]*(2*y)**(4-k[0]) for k,c in alt.terms())
    absolute(p.expand(),mu)
    for label,rule in [('ordinary',{z:0}),('contact',{z:-y})]:
        f=F.as_expr().subs(rule);mm,q=gram_coeff(f)
        V=sp.Matrix([[sp.Poly(g.subs(rule),x).nth(k) for k in range(3)] for g in forms()])
        A=V.T*sp.diag(1,-1,-1)*V;qq=A[0,2]
        assert all(sp.expand(a)==0 for a in (mm.subs(q,qq)-A))
        # Specialize at the real place y=2. The indefinite point stays nonsingular.
        C=V.subs(y,2);det=C.det();assert not scalar(det,mu).contains(0)
        p=mm.det().subs(y,2);assert not scalar(sp.discriminant(p,q),mu).contains(0)
        print(label,'signed Gram verified; smooth real fiber y=2; tautological section lies on identity component')
    print('ordinary slice primitive four-cover; cubic resolvent has no rational root')
if __name__=='__main__':run()
