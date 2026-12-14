from pathlib import Path
import sys
D=Path(__file__).resolve().parent
sys.path.insert(0,str(D.parent/'kl'))
from model import Model,edges
import numpy as np
import itertools as it
from scipy.optimize import minimize,root
from scipy.linalg import block_diag
def frozen(name):
    from itertools import combinations
    e=np.eye(4)
    bases=[np.diag(a) for a in e]+[s*np.outer(e[i],e[j])+(s*np.outer(e[i],e[j])).conj().T for i,j in combinations(range(4),2) for s in (1,1j)]
    v=np.load(D/(name[4:]+'_target.npz'))['pars']
    # A dyadic section, with fixed real asymmetry to resolve accidental degenerate contacts.
    out=np.einsum('i,ijk->jk',np.rint(256*v)/256,bases)
    out+=np.diag([0,1,2,3])/1024
    return out
def skew(name):
    if name.startswith('opt_'):return frozen(name).imag
    s=np.triu(np.ones((4,4)),1);s-=s.T.copy()
    if name.startswith('cyc'):s[0,2]=s[2,0]=s[1,3]=s[3,1]=0;s[0,3]=-1;s[3,0]=1
    return s
def real(name):
    if name.startswith('opt_'):return frozen(name).real
    if name=='cycD':return np.diag([1.,1.25,1.5,.75])
    return np.eye(4)
def opt(name):
    s=skew(name);R=real(name)
    def ratio(a,more=False):
        z=np.exp(1j*a);v=1-z;m=1j*s
        if more:return np.vdot(v,R@v).real,np.vdot(v,m@v).real
        n=np.vdot(v,R@v).real;d=-np.vdot(v,m@v).real
        if d<=1e-12:return 100+abs(d),np.zeros(4)
        dn=2*(-1j*z.conj() * -1*(R@v)).real;dd=-2*(1j*z.conj()*(m@v)).real
        return n/d,(dn*d-n*dd)/d**2
    roots=[]
    for k in it.product(range(4),repeat=4):
        a=np.pi/2*np.array(k)
        if ratio(a,True)[1]>-.1:continue
        sol=minimize(ratio,a,jac=True,method='BFGS',tol=1e-11)
        a=np.angle(np.exp(1j*sol.x));r,grad=ratio(a)
        if max(abs(grad))>1e-5:continue
        if not any(max(abs(np.exp(1j*a)-np.exp(1j*b)))<1e-5 for _,b in roots):roots.append((r,a))
    roots.sort(key=lambda t:t[0])
    return roots
def ground(L):
    B=np.column_stack([np.ones(4),-np.eye(4)])
    M=B.T@L@B
    return M.trace().real,np.array([-M[i,j] for i,j in edges])
def ray():
    w=np.exp(2j*np.pi/3)
    r=(6*np.sqrt(2)-1+np.sqrt((6*np.sqrt(2)-1)**2-48))/12
    z=np.sqrt((1-r)/3);x,y=np.roots([1,-(1+z),z*(1+z)])
    # inner products use standard column convention; order a,b,W0,W1,W2.
    P=np.array([0,0,1,1,1])/3;Q=np.array([0,0,1,w**2,w])/3;T=Q.conj()
    a,b=np.eye(5)[:2]
    M=(np.outer(a,P)+np.outer(b,Q))/2;M=M+M.conj().T-np.outer(T.conj(),T)/(2*z)
    pts=[]
    for xx,yy in [(x,y),(y,x)]:
        for k in range(3):
            v=np.array([1,w**k]+[xx+yy*w**(j+k)-z*w**(2*(j+k)) for j in range(3)])
            pts.append(np.angle(v[1:]))
    return r,1+z/2-M.trace().real,np.array([M[i,j] for i,j in edges]),pts
if __name__=='__main__':
    for name in (sys.argv[1:] or ['cyc','trans','cycD','ray']):
        if name=='ray':r,h,H,points=ray()
        else:
            roots=opt(name); r=roots[0][0];points=[np.zeros(4)]+[a for p,a in roots if abs(p-r)<1e-6];h,H=ground(real(name)+1j*r*skew(name))
        print(name,'raw radius',r,'normalized',r*(np.linalg.norm(skew(name),2) if name!='ray' else 1),'h',h,'contacts',np.array(points),flush=True)
        np.savez(D/(name+'.npz'),r=r,h=h,H=H,points=points)
        for plus in [False,True]:
            m=Model(plus);sol=m.solve(H,iters=4500,tol=1e-7)
            print('lift',65+2*plus,-sol['info']['pobj']-h,sol['info']['status'],flush=True)


