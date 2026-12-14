"""Find and prove sharp contact certificates on nonlocal search endpoints."""
from model import *
from search import phase
import json,sys
import scipy.linalg as la
from scipy.optimize import root
from flint import acb,arb,acb_mat,arb_mat,ctx
ctx.prec=165
def matH(data):
    return matrix(np.array([complex(a,b) for a,b in data['h']]))/data['den']
def optima(H):
    t=np.array(list(it.product(range(4),repeat=4)));q=np.exp(.5j*np.pi*np.column_stack([np.zeros(len(t)),t]))
    for _ in range(70):
        for j in range(5):
            s=q@H[j];q[:,j]=np.where(abs(s)>1e-13,s/np.maximum(abs(s),1e-30),q[:,j])
    q=q/q[:,0,None]
    out=[]
    def jet(a):
        z=np.exp(1j*np.r_[0,a]);m=z.conj()[:,None]*H*z
        return 2*m.sum(1).imag[1:],2*(m.real-np.diag(m.sum(1).real))[1:,1:]
    for z in q:
        if any(np.max(abs(z-v[1]))<.06 for v in out):continue
        sol=root(lambda a:jet(a)[0],np.angle(z[1:]),jac=lambda a:jet(a)[1],tol=1e-12)
        u=np.exp(1j*np.r_[0,sol.x])
        if max(abs(jet(sol.x)[0]))>1e-8:continue
        if not any(max(abs(u-v[1]))<1e-5 for v in out):out.append((float(np.vdot(u,H@u).real),u))
    return sorted(out,key=lambda t:-t[0])
def eye(n):return acb_mat([[int(i==j) for j in range(n)] for i in range(n)])
def star(a):return a.conjugate().transpose()
def sup(a):return max(sum(abs(a[i,j]).upper() for j in range(a.ncols())) for i in range(a.nrows()))
def hball(row):
    H=acb_mat(5,5)
    for (i,j),(a,b) in zip(edges,row['h']):H[i,j]=acb(a,b)/row['den'];H[j,i]=H[i,j].conjugate()
    return H
def isolate(row,angles):
    H=hball(row)
    def jet(a):
        z=[acb(1)]+[acb(0,t).exp() for t in a]
        M=acb_mat([[z[i].conjugate()*H[i,j]*z[j] for j in range(5)] for i in range(5)])
        r=[sum(M[i,j] for j in range(5)) for i in range(5)]
        J=arb_mat([[2*(M[i,j]-(r[i] if i==j else 0)).real for j in range(1,5)] for i in range(1,5)])
        return z,sum(r).real,arb_mat(4,1,[2*t.imag for t in r[1:]]),J,M,r
    a=[arb(float(t)) for t in angles]
    for _ in range(5):
        _,_,g,J,_,_=jet(a);delta=J.solve(g);a=[(s-delta[i,0]).mid() for i,s in enumerate(a)]
    rad=arb(2)**-100;_,_,g,J,_,_=jet(a);A=J.inv()
    z,h,_,K,M,r=jet([v+arb(0,rad) for v in a])
    assert sup(arb_mat([[int(i==j) for j in range(4)] for i in range(4)])-A*K)<arb(1)/2 and sup(A*g)<rad/2
    L=acb_mat([[(r[i].real if i==j else 0)-M[i,j] for j in range(1,5)] for i in range(1,5)])
    return z,h,L
def l1(L):
    return all(acb_mat([[L[i,j] for j in range(k)] for i in range(k)]).det().real>0 for k in range(1,5))
def inspect():
    for name,row in json.loads((D/'global.json').read_text()).items():
        roots=optima(matH(row));h,z=roots[0];theta=np.angle(z[1:])
        _,ht,L=isolate(row,theta)
        print(name,'l1',l1(L),'heights',[(round(h-x,7)) for x,_ in roots[:5]],flush=True)
if __name__=='__main__':inspect()
