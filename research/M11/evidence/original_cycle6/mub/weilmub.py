"""Odd finite fields, a complete Weyl MUB and a nonsplit Weil torus, NumPy/SciPy only."""
import itertools
import math
import numpy as np
from scipy.linalg import schur

class Field:
    def __init__(self,q):
        p=next(x for x in range(2,q+1) if q%x==0)
        h=1
        while p**h<q:h+=1
        self.q,self.p,self.h=q,p,h
        coeff=np.stack([np.arange(q)//p**i%p for i in range(h)],axis=1)
        powers=p**np.arange(h)
        self.add=((coeff[:,None,:]+coeff[None,:,:])%p)@powers
        self.neg=(-coeff%p)@powers
        if h==1:
            self.mul=np.outer(np.arange(q),np.arange(q))%p
        else:
            polys={9:[1,0,1],25:[2,0,1],27:[1,2,0,1]}
            mod=polys[q]
            self.mul=np.zeros((q,q),dtype=int)
            for j,k in itertools.product(range(q),repeat=2):
                a=np.convolve(coeff[j],coeff[k])
                for l in reversed(range(h,len(a))):
                    a[l-h:l+1]-=a[l]*np.array(mod)
                self.mul[j,k]=(a[:h]%p)@powers
        self.inv=np.array([0]+[int(np.flatnonzero(self.mul[i]==1)[0]) for i in range(1,q)])
        self.trace=np.zeros(q,dtype=int)
        for i in range(q):
            x=i
            for _ in range(h):
                self.trace[i]=self.add[self.trace[i],x]
                y=1
                for j in range(p):y=self.mul[x,y]
                x=y
        assert np.max(self.trace)<p
        self.omega=np.exp(2j*np.pi*np.arange(p)/p)
    def mub(self):
        q=self.q; x=np.arange(q)
        xx=self.mul[x,x]
        phases=[self.trace[self.add[self.mul[self.mul[a,self.inv[2]],xx][:,None],self.mul]] for a in range(q)]
        self.phase=np.asarray(phases)
        V=np.empty((q+1,q,q),dtype=complex)
        V[:q]=self.omega[self.phase]/math.sqrt(q)
        V[q]=np.eye(q)
        return V
    def torus(self,V):
        q=self.q;c=None
        for a in range(q):
            val=q; seen=[]
            while val not in seen:
                seen.append(val)
                val=a if val==q else (q if val==0 else self.add[a,self.neg[self.inv[val]]])
            if len(seen)==(q+1)//2:
                U=V[a]
                T,S=schur(U,output='complex')
                ev=np.diag(T)
                gaps=np.abs(ev[:,None]-ev[None,:])+np.eye(q)*3
                if np.min(gaps)>1/q:
                    c=a;break
        assert c is not None
        arg=np.argsort(np.mod(np.angle(ev),2*np.pi)+1e-12)
        S=S[:,arg]
        Vtor=np.abs(V.conj().swapaxes(1,2)@S)**2
        # Identical overlap rows reflect torus orbits; omit redundant constraints in LP.
        _,ix=np.unique(np.round(Vtor.reshape(-1,q),10),axis=0,return_index=True)
        return c,S,Vtor.reshape(-1,q)[np.sort(ix)],np.sort(ix)
