from c5_poly import *
from c6_primes import m,good
from c6_primitive import *
import json
def identities():
    I=sp.I
    a=(N+(P-2*r*M)/2).subs(z,0).expand();b=((P-2*r*M)/2).subs(z,0);d=(r*L).subs(z,0)
    R=(sp.Rational(1,2)+I*r)*(x+I)*(y+I)-r*(x+y+2*I)
    assert sp.expand(b+I*d-(x-I)*(y-I)*R)==0
    Rm=sp.conjugate(R)
    poly=F.as_expr().subs(z,0);assert sp.expand(poly-(a*a-b*b-d*d))==0
    # R misses the plus cusp, is smooth of bidegree (1,1), and meets minus cusp in direction dx+dy=0.
    form=s.Matrix([[R.expand().coeff(x,i).coeff(y,j) for i in range(2)] for j in range(2)])
    assert s.expand(form.det()+r*r)==0 and R.subs({x:-I,y:-I})==0
    assert s.simplify(a.diff(x).subs({x:-I,y:-I})-a.diff(y).subs({x:-I,y:-I}))==-4*r
    alpha=(1-I*r)/(3*r+I)
    assert sp.cancel(poly.diff(y).subs({y:I,x:alpha})+192*I*r**4*(2*r+I)**2/(3*r+I)**4)==0
    for p0,b0 in [(11,1),(53,6),(59,7),(73,32),(79,25),(107,16)]:
        assert good(p0,b0)=='good' and int(m.diff(r).subs(r,b0))%p0!=0
    aa,jj=lattice('full');e=s.eye(11)
    Z=s.Matrix.hstack(e[:,0],e[:,1],e[:,2]+e[:,4],e[:,3]+e[:,5],e[:,6]+e[:,9],e[:,7]+e[:,10],e[:,2]+e[:,6]+e[:,7]+e[:,8])
    assert jj*Z==Z and (jj-s.eye(11)).rank()==4
    assert all(w%2==0 for w in Z.T*aa*Z) and all(w%4==0 for w in (Z.T*aa*Z).diagonal())
    T=vertical(1,6)
    for g in json.loads((D/'c6_sat_full.json').read_text())['groups']:
        if g['index']!=2:continue
        h=s.Matrix([v//4 for v in g['generators'][0]]);v=T(list(h))
        assert v is not None and (v.T*aa*v)[0]==-8 and all(i%2==0 for i in v-h)
        assert (aa*v)[1]==0
    print('divisor, invariant classes, good-prime and seven vertical-root checks passed')
if __name__=='__main__':identities()


