from c5_boundary import differential,arb,acb,acb_mat,arb_mat,norm,rect
from c5_cert import checkpsd
import numpy as np,scipy.linalg as la,itertools as it
from pathlib import Path
D=Path(__file__).resolve().parent
def value(B,t):
    z=[acb(1)]+[acb(0,a).exp() for a in t]
    v=[sum(B[i,j]*z[j] for j in range(5)) for i in range(2)]
    J=[[acb(0,1)*B[i,j]*z[j] for j in range(1,5)] for i in range(2)]
    return z,arb_mat([[g.real] for g in v]+[[g.imag] for g in v]),arb_mat([[u.real for u in row] for row in J]+[[u.imag for u in row] for row in J])
def rk(pts):
    basis=[acb_mat(5,5)];basis[0][0,0]=1
    for i,j in it.combinations(range(5),2):
        for v in [acb(1),acb(0,1)]:
            m=acb_mat(5,5);m[i,j]=v;m[j,i]=v.conjugate();basis.append(m)
    cols=[]
    for M in basis:
        c=[]
        for p in pts:
            e,g,h=differential(M,p);c.extend([e,*g])
        cols.append(c)
    A=arb_mat(list(map(list,zip(*cols))));V=np.array(A.tolist(),float)
    r=np.linalg.matrix_rank(V,tol=1e-9)
    rr=list(map(int,la.qr(V.T,pivoting=True)[2][:r]));cc=list(map(int,la.qr(V[rr],pivoting=True)[2][:r]))
    assert not rect(A,rr,cc).det().contains(0)
    return r
def ray(d):
    w=acb(-1,arb(3).sqrt())/2
    x=(1+d+((1+d)*(1-3*d)).sqrt())/2;y=1+d-x
    pts=[[acb(1),w**k]+[b+c*w**((j+k)%3)-d*w**((2*(j+k))%3) for j in range(3)] for k in range(3) for b,c in [(x,y),(y,x)]]
    P=[0,0,1,1,1];Q=[0,0,1,w**2,w];T=[acb(a).conjugate() for a in Q]
    E=acb_mat([[acb(P[j] if i==0 else (Q[j] if i==1 else 0))/6 for j in range(5)] for i in range(5)])
    H=E+E.conjugate().transpose()-acb_mat([[a.conjugate()*b/(18*d) for b in T] for a in T])
    for pt in pts:
        e,g,h=differential(-H,pt);assert checkpsd(acb_mat(arb_mat(h)),arb(1)/10**5)
        assert (e+1+d/2).contains(0) and all(q.contains(0) for q in g)
    return H,pts
def run():
    dat=np.load(D/'c6_six.npz');Z=dat['B'];B=acb_mat([[acb(int(v.real),int(v.imag)) for v in row] for row in Z])
    pts=[]
    for x in np.angle(dat['pts']):
        t=[arb(float(v)) for v in x]
        for _ in range(5):
            _,g,J=value(B,t);dt=J.solve(g);t=[(v-dt[j,0]).mid() for j,v in enumerate(t)]
        r=arb(2)**-64;box=[v+arb(0,r) for v in t]
        p,_,Jb=value(B,box);_,g,J=value(B,t);I=J.inv()
        assert norm(arb_mat(np.eye(4,dtype=int).tolist())-I*Jb)<arb(1)/2 and norm(I*g)<r/2
        assert all(any(not (a-b).contains(0) for a,b in zip(q,p)) for q in pts);pts.append(p)
    print('integer normal six regular contact jet rank',rk(pts))
    for n,k in [(1,8),(1,4),(3,10)]:
        h,pts=ray(arb(n)/k);print('Fourier face',n,k,'six regular contacts; jet rank',rk(pts))
if __name__=='__main__':run()


