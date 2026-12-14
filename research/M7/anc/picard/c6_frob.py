from c6_primes import f,x,y,r,sp,good
from math import comb
import sys,time,json
from pathlib import Path
D=Path(__file__).resolve().parent
def coeff(field,rho,sx,sy):
    poly=sp.Poly(-f.subs(r,rho),x,y)
    d={}
    for (i,j),v in poly.terms():
        if sx>=0 and i!=sx or sy>=0 and j!=sy:continue
        d[(i if sx==-1 else 0,j if sy==-1 else 0)]=int(v)
    return d
def traces(d,dim,p,l,kmax,mod):
    from flint import nmod_poly,nmod_mat
    E=(p-1)*l//2; deg=4*E;stride=deg+1
    idx=[(i,j) for i in range(2*l+1 if dim[0] else 1) for j in range(2*l+1 if dim[1] else 1)]
    if dim==(False,True):d={(j,0):v for (i,j),v in d.items()};idx=[(j,0) for i,j in idx];stride=1
    if not any(dim):return [pow(d.get((0,0),0),E*k,mod) for k in range(1,kmax+1)]
    dat=[0]*(max(i+stride*j for i,j in d)+1)
    for (i,j),v in d.items():dat[i+stride*j]=v%mod
    pol=nmod_poly(dat,mod)**E
    A=nmod_mat([[int(pol[(p*a-i)+stride*(p*b-j)]) if 0<=p*a-i<=deg and 0<=p*b-j<=deg else 0 for (i,j) in idx] for a,b in idx],mod)
    # Newton identities from successive powers, no division over modular ring.
    v=A;out=[]
    for k in range(1,kmax+1):
        out.append(sum(int(v[j,j]) for j in range(len(idx)))%mod)
        if k<kmax:v=v*A
    return out
def weight(s,l,M):
    k=(l-1)//2
    return sum((-1)**(j+j-k)*comb(2*j,j)*pow(4,-j,M)*comb(j,k) for j in range(k,s))%M
def run(p,rho,kmax):
    assert good(p,rho)=='good'
    extra=next(j for j in range(1,6) if p**j>44);s=kmax+extra;mod=p**s
    assert mod<2**64
    sums=[0]*kmax;parts={(a,b):coeff(p,rho,a,b) for a in [-1,0,4] for b in [-1,0,4]}
    for l in range(1,2*s,2):
        t=time.time();ds=[0]*kmax
        for (a,b),d in parts.items():
            v=traces(d,(a<0,b<0),p,l,kmax,mod);n=int(a<0)+int(b<0)
            for k,w in enumerate(v,1):ds[k-1]+=w*(p**k-1)**n
        for k in range(1,kmax+1):
            s0=k+extra
            if l<2*s0:sums[k-1]=(sums[k-1]+weight(s0,l,mod)*ds[k-1])%mod
        print('p',p,'character power',l,'elapsed',round(time.time()-t,2),flush=True)
    out=[]
    for k,a in enumerate(sums,1):
        q=p**k;md=q*p**extra
        tr=(2*q+(4*q if q%4==1 else 0)+a)%md
        if tr>md//2:tr-=md
        assert abs(tr)<=22*q
        out.append(tr)
    print('p',p,'traces',out,flush=True)
    (D/f'c6_tr_{p}_{rho}_{kmax}.json').write_text(json.dumps(out))
if __name__=='__main__':run(*map(int,sys.argv[1:]))

