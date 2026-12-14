from c6_sos import *
from faces import optima,matH
from scipy.optimize import minimize
def newton(o,c):
    n=o.n;P=o.P;E=o.basis;nv=o.nv
    a=o.At.T.toarray().reshape(nv,n,n)
    Z=E.T@a@E
    Op=o.A
    beta=o.B
    G=np.eye(n-1)*.02
    cost=c-1.5e-6*(Op@P.ravel()).real
    for j in range(85):
        r=cost-(Op@(E@G@E.T).ravel()).real
        loss=la.norm(r)
        if loss<5e-10:return E@G@E.T+P*1.5e-6
        J=G@Z;J=J+J.conj().transpose(0,2,1)
        H=(Op@(E@J@E.T).reshape(nv,-1).T).real
        H+=o.jjt
        step=la.solve(H+np.eye(nv)*max(1e-12,loss*.0001),r,assume_a='pos')
        T=E.T@(o.At@step).reshape(n,n)@E
        w=T@G;F=w+w.conj().T;R=w@T.conj().T
        d1=(Op@(E@F@E.T).ravel()).real;d2=(Op@(E@R@E.T).ravel()).real
        t=1
        while t>1e-9 and la.norm(r-t*d1-t*t*d2)>=loss:t*=.5
        if t<=1e-9:break
        G=G+t*F+t*t*R;G=(G+G.conj().T)/2
    return None
def run2(tag):
    obs=json.loads((D/f'c6_{tag}.json').read_text());locked=json.loads((D/f'c6_equal_{tag}.json').read_text());q0={};cache={}
    for q in obs:
        name=q['label']
        if name in locked:continue
        row=dict(h=q['h'],den=4096);H0=matH(row);best=optima(H0)[0][1]
        grid=np.arange(1024)[:,None];g=np.random.default_rng(624321).uniform(-np.pi,np.pi,(1024,5));us=np.exp(1j*g)
        for _ in range(125):
            for j in range(5):
                k=us@H0[j,:];us[:,j]=k/np.maximum(1e-20,abs(k))
        zz=us[np.argmax((us.conj()*(us@H0.T)).sum(axis=1).real)];zz=zz/zz[0]
        if np.vdot(zz,H0@zz).real>np.vdot(best,H0@best).real:best=zz
        z,h,L=isolate(row,np.angle(best[1:]))
        if l1(L):q0[name]=[5,np.angle(best[1:]).tolist()];continue
        H=hball(row);H=-acb_mat([[z[i].conjugate()*H[i,j]*z[j] for j in range(5)] for i in range(5)]);H[0,0]+=h;cache[name]=(H,z,np.angle(best[1:]).tolist())
    for w in [rows(False)[:5]+[(-1,2),(-1,3),(-1,4)],wordset(4),rows(False)]:
        if not cache:break
        cc=Center(w);J=np.zeros((cc.nv,5));J[0,0]=1
        for i,k in enumerate(cc.keys[1:],1):J[2*i-1,0]=1;J[2*i,1:]=exp(k)
        cc.jjt=J@J.T
        for name in list(cache):
            H,z,t=cache[name];c=cc.co(H,rows(False)[:5]);q=newton(cc,np.array(c,float))
            if q is None:continue
            floor=cc.verify(c,z,q)
            if floor>0:
                q0[name]=[len(w),t];del cache[name];np.savez_compressed(D/('c6more_'+tag+'_'+name.replace('/','_')+'.npz'),q=q)
        print(tag,len(w),'additional',len(q0),'unclosed',len(cache),flush=True)
        (D/f'c6_more_{tag}.json').write_text(json.dumps(q0))
if __name__=='__main__':run2(sys.argv[1])

