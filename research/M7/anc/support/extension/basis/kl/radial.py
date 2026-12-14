"""Algebraic contact systems for the full six-Pauli ray and eight-edge projection."""
from model import D
import itertools as it, numpy as np, json
from flint import arb,acb,arb_mat,ctx
ctx.prec=180
def ar(n):return n if isinstance(n,arb) else arb(n)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def sup(A):return max(sum(abs(A[i,j]).upper() for j in range(A.ncols())) for i in range(A.nrows()))
def labels(case):
    if case=='full':
        return [list(it.combinations(range(3),2)),list(it.combinations(range(3,6),2)),[(j,j+3) for j in range(3)],[(i,3+j) for i in range(3) for j in range(3) if i!=j]]
    return [[(1,3),(2,3)],[(1,4),(2,5),(0,4),(0,5)],[(0,3)],[(1,2)]]
def specs(case):
    # Each entry = multiple of pi plus linear combination of independent real angles.
    if case=='full':
        return ([(0,[0,0,0]),(0,[1,0,0]),(0,[0,0,0]),(0,[0,1,0]),(0,[0,0,1]),(0,[0,1,0])],
                [(0,[]),(ar(2)/3,[]),(-ar(2)/3,[]),(1,[]),(-ar(1)/3,[]),(ar(1)/3,[])])
    q=ar(1)/2
    return ([(0,[0]),(1,[1]),(1,[-1]),(1,[0]),(-q,[q]),(q,[-q])],
            [(0,[0,0,0]),(0,[1,1,0]),(0,[1,-1,0]),(0,[0,0,1]),(0,[q,q,0]),(0,[q,-q,0])])
def target(case):return [0,ar(1)/2,0,1/ar(2).sqrt()] if case=='full' else [1/ar(2).sqrt(),1/ar(2).sqrt(),0,0]
def jet(A,t,ls):
    z=[ar(k)*arb.pi()+dot(d,t) for k,d in A]; v=[];g=[];h=[];n=len(t)
    for group in ls:
        val=arb(0);grad=[arb(0)]*n;H=[[arb(0)]*n for _ in t]
        for i,j in group:
            sn,cs=(z[j]-z[i]).sin_cos();dif=[ar(y)-ar(x) for x,y in zip(A[i][1],A[j][1])]
            val+=cs
            for a in range(n):
                grad[a]-=sn*dif[a]
                for b in range(n):H[a][b]-=cs*dif[a]*dif[b]
        v.append(val/len(group));g.append([k/len(group) for k in grad]);h.append([[k/len(group) for k in row] for row in H])
    return v,g,h,z
def systems(case,x):
    spec=specs(case);ls=labels(case);m=target(case)
    n=[len(A[0][1]) for A in spec];count=sum(n)+6;y=x[-4:];p=x[-6];r=x[-5]
    obs=[jet(A,x[sum(n[:j]):sum(n[:j+1])],ls) for j,A in enumerate(spec)]
    F=[arb(0)]*count;J=arb_mat(count,count)
    for i in range(4):
        A,B=obs[0][0][i],obs[1][0][i];F[i]=p*A+(1-p)*B-r*m[i]
        J[i,count-6]=A-B;J[i,count-5]=-m[i]
    for j,(f,g,h,_) in enumerate(obs):
        off=sum(n[:j]);wt=p if j==0 else 1-p
        for a in range(n[j]):
            for i in range(4):
                J[i,off+a]=wt*g[i][a];J[4+off+a,count-4+i]=g[i][a]
            F[4+off+a]=sum(y[i]*g[i][a] for i in range(4))
            for k in range(n[j]):J[4+off+a,off+k]=sum(y[i]*h[i][a][k] for i in range(4))
            J[count-2,off+a]=(1 if j==0 else -1)*F[4+off+a]
    dif=[a-b for a,b in zip(obs[0][0],obs[1][0])]
    F[-2]=dot(y,dif);F[-1]=dot(y,m)-1
    for i in range(4):J[count-2,count-4+i]=dif[i];J[count-1,count-4+i]=m[i]
    return arb_mat(count,1,F),J,obs
def isolate(case):
    if case=='full':seed=[-1.89464,-1.09075,-.12611,.805,.95290083,-.22095658,.34670862,-.43125008,1.16905354]
    else:
        y=json.loads((D/'six_fit.json').read_text())['y']
        t=1.10343862;f=.7321707;d=np.angle(2*y[0]*np.cos(f)*np.exp(1j*t)+y[3])
        seed=[.93145768,t,f,d,.27,.992657246,2*y[0]*np.sqrt(2),4*y[1]*np.sqrt(2),y[3]*np.sqrt(2),y[4]*np.sqrt(2)]
    x=[arb(float(v)) for v in seed]
    for j in range(9):
        f,J,_=systems(case,x);dx=J.solve(f);x=[(k-dx[i,0]).mid() for i,k in enumerate(x)]
    rad=arb(2)**-110;box=[a+arb(0,rad) for a in x];f,J,_=systems(case,x);A=J.inv();_,K,obs=systems(case,box);n=len(x)
    assert sup(arb_mat([[int(i==j) for j in range(n)] for i in range(n)])-A*K)<arb(1)/2 and sup(A*f)<rad/2 and box[-6]>0 and box[-6]<1
    pts=[[acb(0,t).exp() for t in r[3]] for r in obs]
    return box,pts
def characters(case,pts):
    out=[]
    for z in pts:
        perms=[list(t)+[j+3 for j in t] for t in it.permutations(range(3))] if case=='full' else [[0,1,2,3,4,5],[0,2,1,3,5,4]]
        for perm in perms:
            u=[z[j]/z[perm[0]] for j in perm]
            for v in [u,[t.conjugate() for t in u]]:
                if not any(max(abs(a-b).upper() for a,b in zip(row,v))<arb(1)/10**12 for row in out):out.append(v)
    return out
if __name__=='__main__':
    for case in ['edge','full']:
        x,pts=isolate(case);r=characters(case,pts)
        print(case,'mixture',x[-6],'visibility',x[-5],'normal',x[-4:],'characters',len(r))

