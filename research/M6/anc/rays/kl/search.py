"""Normalized support-gap ascent from structured nonlocal normals, with rational endpoint checks."""
from model import *
from scipy.optimize import minimize
import json,sys
def phase(h):
    H=matrix(h)
    u=np.arange(64)[:,None];j=np.arange(4)[None,:]
    q=np.exp(2j*np.pi*(np.floor(u/4**j)%4)/4);q=np.column_stack([np.ones(len(q)),q])
    ev,V=np.linalg.eigh(H);v=V[:,-1];v=np.exp(1j*np.angle(v));v=v/v[0]
    q=np.vstack([q,v])
    for _ in range(26):
        for k in range(5):
            s=q@H[k,:];q[:,k]=np.where(abs(s)>1e-11,s/np.maximum(abs(s),1e-30),q[:,k])
    vals=np.einsum('bi,ij,bj->b',q.conj(),H,q).real
    z=q[np.argmax(vals)];theta=np.angle(z[1:]/z[0])
    def obj(t):
        z=np.exp(1j*np.r_[0,t]);a=z.conj()*(H@z)
        return -a.sum().real,-2*a.imag[1:]
    sol=minimize(obj,theta,jac=True,method='BFGS',options={'gtol':1e-12})
    z=np.exp(1j*np.r_[0,sol.x]);return -sol.fun,z
def norm(h):return h/np.linalg.norm(h)
def hvec(fn):return np.array([complex(fn(i,j)) for i,j in edges])
def seeds():
    pal=hvec(lambda i,j:1 if (j-i)%5 in (1,4) else -1)
    cyclic=hvec(lambda i,j: (1j if j-i in (1,2) else -1j))
    trans=hvec(lambda i,j:1j)
    broken=cyclic.copy();broken[0]*=-1;broken[7]*=-1
    # Hermitian Paley conference matrix of order six indexed by infinity and F5.
    C=np.zeros((6,6));C[0,1:]=1;C[1:,0]=1;C[1:,1:]=matrix(pal).real
    # Delete a finite vertex, twist a triangle, breaking the real/gauge-real class.
    H=C[:5,:5].astype(complex);H[1,3]*=1j;H[3,1]=H[1,3].conjugate()
    conf=np.array([H[i,j] for i,j in edges])
    Z=np.array([[1,0],[0,1],[1,1],[1,1j],[2,-1+2j]],complex);Z/=np.linalg.norm(Z,axis=1)[:,None]
    Q=Z@np.linalg.inv(Z.conj().T@Z)@Z.conj().T
    flux=np.array([Q[i,j] for i,j in edges])
    return dict(regular=cyclic,paley=pal+cyclic/2,tournament=broken,transitive=trans,conference=conf,bargmann=flux,symmetric=hvec(lambda i,j:-1))
def feature(z):return np.array([z[i].conjugate()*z[j] for i,j in edges])
def sc_lower(hnum,hden,params):
    vals=[]
    for side,t in params:
        u=F(t,10**9);vals.append((side*(1-u*u)/(1+u*u),side*2*u/(1+u*u)))
    ans=F(0)
    for (i,j),h in zip(edges,hnum):
        a,b=vals[i];c,d=vals[j]
        ans+=2*(int(h.real)*(a*c+b*d)-int(h.imag)*(a*d-b*c))/hden
    return ans
def param(z):
    return [(s,round((s*x.imag)/(1+s*x.real)*10**9)) for x in z for s in [1 if x.real>=0 else -1]]
def certify(name,h,selector,models,sector=False):
    den=100000;hn=np.rint(h.real*den)+1j*np.rint(h.imag*den)
    h=hn/den;ph,z=phase(h);t=param(z);lo=sc_lower(hn,den,t)
    cert=dict(h=[[int(v.real),int(v.imag)] for v in hn],den=den,t=t,models=[])
    for label,m in models.items():
        sol=m.solve(h,2200,3e-7);T=m.factor(sol['y'])
        u=m.upper(hn,den,T)
        assert u>=lo
        np.savez_compressed(D/f'{name}_{label}.npz',**{str(k):v for k,v in enumerate(T)})
        cert['models'].append([label,str(u)])
        print(name,label,'certified width ceiling',int(np.ceil(float((u-lo)*1e6))),'/1e6',flush=True)
    cert['lower']=str(lo);return cert
def search():
    models={65:Model(),67:Model(True)};seed=seeds();out={};log=[]
    for n,(name,h0) in enumerate(seed.items()):
        if name in ['regular','paley','symmetric']:continue # exact by Fourier diagonalization
        # Test structured initial objectives, then allow all twenty components to vary.
        h=norm(h0);out[name]=certify(name,h,0,models)
        # Dense complex probe for escaping an exactly flat support-difference plateau.
        idxs=np.arange(1,11)
        probe=norm(np.cos(idxs*(n+1)*np.sqrt(2))+1j*np.sin(idxs*(n+2)*np.sqrt(3)))
        for tag,m in models.items():
            x=norm(h+.24*probe);best=None
            for k in range(4):
                sol=m.solve(x,950,1e-5);sf,z=phase(x)
                g=m.moments(sol['x']);res=g-feature(z)
                approx=2*np.real(x@res)
                log.append([name,tag,k,float(approx),float(abs(res).max())])
                if best is None or approx>best[0]:best=(approx,x.copy())
                # Projected subgradient; deterministic full-coordinate perturbation
                # keeps the bounded search moving if the active Grams coincide.
                grad=np.conj(res);grad-=x*np.real(np.vdot(x,grad))
                if np.linalg.norm(grad)<.015:
                    grad=np.cos((n+k+2)*idxs*np.sqrt(5))+1j*np.sin((k+3)*idxs*np.sqrt(7))
                x=norm(x+.16*norm(grad))
            label=f'{name}_from{tag}';out[label]=certify(label,best[1],tag,models)
        (D/'global.json').write_text(json.dumps(out))
        (D/'search_log.json').write_text(json.dumps(log))
def sectors():
    m=Model(sector=True);assert [len(b) for b in m.groups]==[16,4,25,4,16]
    h=seeds()['bargmann'];h[:4]=0
    # Vary every Hermitian off-diagonal coefficient on the four-generator block.
    ph,z=phase(h);x=norm(h)
    for i in range(3):
        sol=m.solve(x);g=m.moments(sol['x']);sc,z=phase(x)
        grad=np.conj(g-feature(z));grad[:4]=0
        if np.linalg.norm(grad)<.01:grad[4:]=np.exp(1j*np.arange(6)*(i+1))
        x=norm(x+.15*norm(grad))
    result=certify('unanchored',x,0,{0:m})
    (D/'sector.json').write_text(json.dumps({'unanchored':result}))
def check(path):
    data=json.loads(path.read_text());bounds=[]
    for name,row in data.items():
        h=np.array([complex(a,b) for a,b in row['h']]);den=row['den']
        lo=sc_lower(h,den,row['t']);assert str(lo)==row['lower']
        for tag,v in row['models']:
            m=Model(tag==67,tag==0);dat=np.load(D/f'{name}_{tag}.npz')
            out=m.upper(h,den,[dat[str(k)] for k in range(len(m.groups))]);assert str(out)==v and out>=lo
            bounds.append(out-lo)
    up=max(bounds);print(path.name,'exact count',len(bounds),'max width <',int(up*10**6)+1,'/1e6')
if __name__=='__main__':
    if 'search' in sys.argv: search()
    if 'sectors' in sys.argv:sectors()
    if 'check' in sys.argv:
        for fn in ['global.json','sector.json']:check(D/fn)


