from c6_contacts import *
from c4_endpoint import *
from push_face import StrikeFace
import cert,correct,json,sys
from pathlib import Path
D=Path(__file__).resolve().parent
from itertools import combinations
def run(num,den,step,verify=True):
    H0,ps=ray(arb(num)/den)
    def edge(i,j,v):
        B=acb_mat(5,5);B[i,j]=v;B[j,i]=v.conjugate();return B
    other=[edge(i,j,v) for i,j in combinations(range(5),2) if (i,j)!=(0,1) for v in [acb(1),acb(0,1)]]
    vals=arb_mat([[differential(B,p)[0]-differential(B,ps[0])[0] for B in other] for p in ps[1:]])
    ids={(1,8):[8,16,7,1,0],(1,4):[17,16,7,1,0],(3,10):[17,13,15,5,3]}[num,den]
    assert not rect(vals,range(5),ids).det().contains(0)
    ds=[other[i] for i in ids];H0=H0+edge(0,1,acb(1,2)/step)
    def sysm(x):
        H=H0+sum((acb(y)*e for y,e in zip(x[24:],ds)),acb_mat(5,5))
        pts=[[acb(1)]+[acb(0,y).exp() for y in x[4*i:4*i+4]] for i in range(6)]
        val=[differential(H,p) for p in pts];dval=[[differential(B,p) for B in ds] for p in pts]
        b=[];J=[]
        for k,(v,g,hes) in enumerate(val):
            for i in range(4):
                b.append(g[i]);l=[0]*24;l[4*k:4*k+4]=hes[i]
                J.append(l+[t[1][i] for t in dval[k]])
        for k in range(1,6):
            b.append(val[k][0]-val[0][0]);l=[0]*24;l[:4]=[-v for v in val[0][1]];l[4*k:4*k+4]=val[k][1]
            J.append(l+[v[0]-u[0] for v,u in zip(dval[k],dval[0])])
        return arb_mat([[v] for v in b]),arb_mat(J),H,pts
    x=[a.arg().mid() for p in ps for a in p[1:]]+[arb(0)]*5
    for _ in range(10):
        b,J,*_=sysm(x);v=J.solve(b);x=[(a-v[k,0]).mid() for k,a in enumerate(x)]
    r=arb(2)**-90;box=[a+arb(0,r) for a in x]
    b,J,*_=sysm(x);inv=J.inv();_,Jb,H,pts=sysm(box)
    assert norm(inv*b)<r/2 and norm(arb_mat([[int(i==j) for i in range(29)] for j in range(29)])-inv*Jb)<arb(1)/2
    center=[round(float(a)*10**12) for a in x];u=[arb(t)/10**12 for t in center]
    rad=arb(2)/10**12;tile=[a+arb(0,rad) for a in u]
    b2,J2,*_=sysm(u);inv2=J2.inv();_,J3,*_=sysm(tile)
    assert norm(inv2*b2)<rad/2 and norm(arb_mat([[int(i==j) for i in range(29)] for j in range(29)])-inv2*J3)<arb(1)/2
    assert all(a.contains(v) for a,v in zip(tile,box))
    (D/f'c7_box{num}_{den}_{step}.json').write_text(json.dumps(dict(pivots=ids,center=center,den=10**12,radius_numerator=2)))
    assert all(abs(H[i,j])>0 for i,j in combinations(range(5),2))
    assert all(any(abs(t-u)>0 for t,u in zip(p,v)) for p,v in combinations(pts,2))
    for pt in pts:assert checkpsd(acb_mat(arb_mat(differential(-H,pt)[2])),arb(1)/10**7)
    # Six evaluations of first-coordinate monomials excluding both signs of z4.
    # Their four translates still occur in the bounded 50-word exponent list.
    ev=acb_mat([[acb(1),*p[1:4],*[v.conjugate() for v in p[1:4]]] for p in pts])
    pick=list(map(int,la.qr(np.array(ev.tolist(),complex),pivoting=True)[2][:6]))
    assert not rect(ev,range(6),pick).det().contains(0)
    print('multiplication interpolation minor',pick,flush=True)
    assert rk(pts)==20
    h=differential(H,pts[0])[0]-sum(H[i,i].real for i in range(5))
    cert.coeffs=lambda name:(arb(num)/den,h,H,[p[1:] for p in pts]);correct.D=D
    ids50=[i for i,w in enumerate(cert.rows(False)) if w.count(4)-w.count(-4) in [0,1]]
    f=cert.StrikeFace(f'c7d{num}_{den}_{step}',ids50)
    print('six ten-edge local maxima and extreme jet, d',num,den,'step',step,'columns',ids,'h',h,flush=True)
    if '--replay' not in sys.argv:f.fit()
    f.verify()
if __name__=='__main__':run(*map(int,sys.argv[1:4]))

