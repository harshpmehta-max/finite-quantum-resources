"""Exact all-one and best s=1 chamber test by sign-invariant cells on the rational v-axis."""
import sympy as s
import sys
v=s.symbols('v')
def edge(A,B,C,D):
    A,B,C,D=map(s.Rational,(A,B,C,D))
    assert min(A,B,C,D)>0
    G=1+v*v
    P=A+B+C*v*v-D*(1-v)**2/2
    kb=s.S.One if C>=B else A/(A+B-C)
    L=2*A*kb-(A+B-C)*kb**2-C
    F=s.expand((L*G+D*(1-v)**2/2)*P-A*A*G)
    sep=s.factor_list(s.expand(v*(1-v)*P*(P**2-A*A*G)))[1]
    if F!=0:sep+=s.factor_list(F)[1]
    factors={s.Poly(k,v).monic().as_expr() for k,m in sep}
    poly=s.Poly(s.prod(factors),v).sqf_part()
    bits=32
    while True:
        intervals=poly.intervals(eps=s.Rational(1,2**bits))
        all_boxes=[pair for pair,mult in intervals]
        if all(right<left for (_,right),(left,_) in zip(all_boxes,all_boxes[1:])):
            break
        bits*=2
    boxes=[(a,b) for (a,b) in all_boxes if 0<=a and b<=1]
    assert (0,0) in boxes and (1,1) in boxes
    pts=[s.Rational(0),s.Rational(1)]
    for (_,r),(t,_) in zip(boxes,boxes[1:]):
        assert r<t
        pts.append((r+t)/2)
    for x in pts:
        if P.subs(v,x)>0 and (P**2-A*A*G).subs(v,x)>0 and F.subs(v,x)<0:
            return False,False,x
    return kb==1,True,None
if __name__=='__main__':
    if len(sys.argv)==5:
        print('ground, best s=1, rational v showing strict loss when applicable',edge(*sys.argv[1:]))
    else:
        for t,expected in [((2,1,3,2),True),((3,1,1,4),True),((4,1,2,2),True),
                           ((4,1,1,3),True),((5,2,2,12),True),((299,100,100,400),False),
                           ((19,10,30,20),False),((10,1,1,2),False),((4,2,1,2),False),
                           ((s.Rational(7,3),1,s.Rational(7,4),4),True)]:
            result=edge(*t)
            assert result[0]==expected,(t,result)
            print(t,result)

