from c6_frob import coeff,D
from c6_primes import good,x,y,sp,f,r,m
import numpy as np,json
def chk(p,sig):
    q=p*p;n=next(i for i in range(2,p) if pow(i,(p-1)//2,p)==p-1)
    inds=np.arange(q,dtype=np.int64);u=inds%p;v=inds//p
    ch=np.array([0 if i==0 else (1 if pow(i,(p-1)//2,p)==1 else -1) for i in range(p)])
    C=coeff(p,sig,-1,-1)
    def coeffs(Y):
        by=[]
        for i in range(5):
            a=b=0
            for j in reversed(range(5)):
                if Y is None:a=C.get((i,4),0)%p;b=0;break
                a,b=(a*Y[0]+n*b*Y[1]+C.get((i,j),0))%p,(a*Y[1]+b*Y[0])%p
            by.append((a,b))
        return by
    total=small=0
    for j in range(q+1):
        by=coeffs(None if j==q else (j%p,j//p));a0,b0=by[4];a,b=a0,b0
        for aa,bb in by[-2::-1]:a,b=(a*u+n*b*v+aa)%p,(a*v+b*u+bb)%p
        total+=int(ch[(a*a-n*b*b)%p].sum())+int(ch[(a0*a0-n*b0*b0)%p])
        if j<p or j==q:small+=int(ch[a[:p]].sum())+int(ch[a0])
    T=json.loads(next(D.glob(f'c6_tr_{p}_{sig}_*.json')).read_text())
    assert T[:2]==[small+(6 if p%4==1 else 2)*p,total+6*q]
    print('independent Fp and Fp2 character counts with the exceptional fibers',p,T[:2])
if __name__=='__main__':
    for p,b in [(11,1),(53,6),(59,7),(73,32)]:chk(p,b)

