"""Isolate the cold KKT solution by a rational chart and an outward contraction test."""
from intervals import *
from verify_algebraic import validate,HERE,np
from screen import cases
from itertools import combinations
def neg(z):return -z[0],-z[1]
def star(A):return [[cj(a) for a in row] for row in zip(*A)]
def dot(a,b):
    t=cz()
    for v,w in zip(a,b):t=add(t,mul(v,w))
    return t
def mm(A,B):return [[dot(a,b) for b in zip(*B)] for a in A]
def herm(v,n):
    A=[[cz() for _ in range(n)] for _ in range(n)]
    for i in range(n):A[i][i]=cz(v[i])
    for k,(i,j) in enumerate(combinations(range(n),2)):A[i][j]=cz(v[n+2*k],v[n+2*k+1]);A[j][i]=cj(A[i][j])
    return A
def form(x,sgn,perm,ret=False):
    k=7
    zs=[]
    for i in range(k):
        z=[cz(1)]
        for j in range(4):
            t=x[4*i+j];d=1+t*t;s=int(sgn[i,j]);z.append(cz(s*(1-t*t)/d,2*s*t/d))
        zs.append(z)
    w=x[28:35];p=x[35:]
    K=[[cz(p[2*i+j],p[6+2*i+j]) for j in range(2)] for i in range(3)]
    T=[[cz(int(i==j)) for j in range(2)] for i in range(2)]+K
    P=[[neg(t) for t in row] for row in star(K)]+[[cz(int(i==j)) for j in range(3)] for i in range(3)]
    C=herm(p[12:16],2);B=herm(p[16:],3)
    A=mm(mm(P,B),star(P));M=mm(mm(T,C),star(T))
    h=F(51419663,1048576);base=cases()["cold_2"][np.ix_(perm,perm)]
    G=[[add(A[i][j],cz(int(base[i,j].real),int(base[i,j].imag))) for j in range(5)] for i in range(5)]
    if ret:
        inv=np.argsort(perm);Z=[[z[i] for i in inv] for z in zs];G=[[G[i][j] for j in inv] for i in inv]
        return Z,G,iv(h)-sum(A[i][i][0] for i in range(5)),A,B,C
    g=[[mul(cj(z[i]),dot(G[i],z)) for i in range(5)] for z in zs]
    X=[[add(dot([mul(cz(l),z[i]) for l,z in zip(w,zs)],[cj(z[j]) for z in zs]),neg(M[i][j])) for j in range(5)] for i in range(5)]
    return [sum(v[0] for v in row)-h for row in g]+[2*v[1] for row in g for v in row[1:]]+[X[i][i][0]-1 for i in range(5)]+[t for i,j in combinations(range(5),2) for t in X[i][j]]

def isolate():
    r=np.load(HERE/"cold_refined.npz");xf=r["x"].copy();perm=r["perm"]
    a=xf[:28].reshape(7,4);sgn=np.where(np.cos(a)>0,1,-1)
    xf[:28]=(np.sin(a)/(sgn+np.cos(a))).ravel()
    x=[iv(float(t)) for t in xf];n=len(x);delta=iv(F(1,2**83))
    def mid(t):return (t.l+t.u)//2
    def diff(x):
        cols=[]
        for j in range(n):
            xp=x.copy();xm=x.copy();xp[j]+=delta;xm[j]-=delta
            cols.append([(a-b)/(2*delta) for a,b in zip(form(xp,sgn,perm),form(xm,sgn,perm))])
        return list(zip(*cols))
    J=diff(x)
    R=np.linalg.inv(np.array([[mid(t)/S for t in row] for row in J]))
    R=np.array([[round(F.from_float(float(t))*2**56) for t in row] for row in R],dtype=object)
    for _ in range(6):
        v=np.array([mid(t) for t in form(x,sgn,perm)],dtype=object)
        corr=R@v;x=[I.ends(mid(t)-int(d)//2**56,mid(t)-int(d)//2**56) for t,d in zip(x,corr)]
    radius=F(1,2**80);box=[I.ends(t.l-int(radius*S),t.u+int(radius*S)) for t in x]
    # Uniform second partial bound: |chart z|=1, first and second derivatives
    # <=2 and 4. Bounds below give |P_ij|,|T_ij|<=8, |B_ij|,|C_ij|<=8000.
    # In a score or gradient there are <=25*9 products z* P B P* z,
    # each differentiated twice by the product rule (<=25 ordered terms).
    assert max(max(abs(t.l),abs(t.u)) for t in box[35:47])<4*S
    assert max(max(abs(t.l),abs(t.u)) for t in box)<4000*S
    assert min(t.l for t in box[28:35])>0
    J=diff(x);M=np.array([[mid(t) for t in row] for row in J],dtype=object)
    jr=max(max(t.u-mid(t),mid(t)-t.l) for row in J for t in row)
    rem=np.eye(n,dtype=int).astype(object)*(S*2**56)-R@M
    ri=max(sum(abs(v) for v in row) for row in R)
    norm=F(max(sum(abs(v) for v in row) for row in rem),S*2**56)+F(ri,2**56)*n*(F(jr,S)+10**12*(F(1,2**83)+n*radius))
    assert norm<F(1,2)
    f=form(x,sgn,perm)
    residual=F(ri,2**56)*F(max(max(abs(t.l),abs(t.u)) for t in f),S)
    assert residual<(1-norm)*radius
    Z,G,mean,A,B,C=form(box,sgn,perm,True)
    def det(M):
        if len(M)==1:return M[0][0]
        z=cz()
        for j in range(len(M)):
            t=mul(M[0][j],det([[v for k,v in enumerate(row) if k!=j] for row in M[1:]]))
            z=add(z,neg(t) if j%2 else t)
        return z
    for m in [B,C]:
        for j in range(1,len(m)+1):assert det([row[:j] for row in m[:j]])[0].l>0
    trace=sum(A[i][i][0] for i in range(5))
    print("unique KKT root, contraction",float(norm),"trace scaled 10^14",trace.l*10**14//S,-(-trace.u*10**14//S),flush=True)
    return Z,G,mean
if __name__=="__main__":validate("cold_refined",*isolate())
