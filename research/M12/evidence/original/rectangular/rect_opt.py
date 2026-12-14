"""Global pair-cancelling Gram search. Input every integer is a support seed, without screening."""
import argparse, itertools, json, random, time
from pathlib import Path
import numpy as np

def equipartition(q, seed):
    rng=random.Random(seed)
    cols=[]
    for packet in range(q**3):
        rows=list(range(q*q))
        rng.shuffle(rows)
        cols.extend(rows[i:i+q] for i in range(0,q*q,q))
    return cols

class Model:
    def __init__(self,q,seed):
        self.q=q;self.m=q*q;self.k=q**4;self.d=q**3
        self.cols=equipartition(q,seed)
        self.supp=np.array([[j for j,s in enumerate(self.cols) if i in s] for i in range(q*q)])
        self.ib,self.jb=np.triu_indices(self.d,1)
        pairs=self.supp[:,self.ib]*self.k+self.supp[:,self.jb]
        self.pairs,self.inds,self.freq=np.unique(pairs.ravel(),return_inverse=True,return_counts=True)
        self.dia=np.arange(self.d);self.eye=np.eye(self.d)[None]
    def aff(self,Z):
        raw=Z[:,self.ib,self.jb]; flats=raw.ravel()
        total=np.bincount(self.inds,weights=flats.real,minlength=len(self.freq))
        if np.iscomplexobj(Z):
            total=total+1j*np.bincount(self.inds,weights=flats.imag,minlength=len(self.freq))
        raw-= (total/self.freq)[self.inds].reshape(raw.shape)
        out=np.empty_like(Z);out[:,self.ib,self.jb]=raw;out[:,self.jb,self.ib]=raw.conj()
        out[:,self.dia,self.dia]=1
        return out
    def random(self, rng):
        a=rng.normal(size=(self.m,self.d,self.d));return self.aff((a+a.transpose(0,2,1))/2)
    def pack(self, seed):
        rng=random.Random(seed)
        m,D=self.m,self.d;q=self.q
        rows=[set(s) for s in self.supp];original=[{j:t for t,j in enumerate(s)} for s in self.supp]
        g=np.zeros((m,D,D),complex);g[:,self.dia,self.dia]=1
        for h in range(min(q,4),1,-1):
            groups=list(itertools.combinations(range(m),h));rng.shuffle(groups)
            for subset in groups:
                shared=list(set.intersection(*(rows[i] for i in subset)))
                rng.shuffle(shared)
                for j in range(0,len(shared)-h+1,h):
                    cols=shared[j:j+h]
                    for x,i in enumerate(subset):
                        phase=np.exp(2j*np.pi*x*np.arange(h)/h)
                        js=[original[i][v] for v in cols]
                        g[i][np.ix_(js,js)]=phase[:,None]*np.conj(phase)
                        rows[i].difference_update(cols)
        return g
    def score(self,Z):
        evals=np.linalg.eigvalsh(Z)
        alpha=1/max(1.,1.-float(evals.min()))
        ev=np.maximum(0.,1.+alpha*(evals-1.))
        sp=ev.mean(axis=0)/self.d
        nz=sp[sp>0]
        return (float(np.mean(ev*np.log(np.maximum(ev,1)))/np.log(self.q)),
                float(-np.sum(nz*np.log2(nz))),float(nz@nz),alpha)
    def run(self, folder, seed):
        folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
        rng=np.random.default_rng(seed+817)
        best=-1; records=[]; bests={}
        def record(arr,label,keeparr=False):
            nonlocal best
            cand=self.aff(arr)
            area,entropy,purity,alpha=self.score(cand)
            res=dict(label=label,area=area,entropy=entropy,purity=purity,shrink=alpha)
            records.append(res)
            if area>best:
                best=area
                fixed=self.eye+alpha*(cand-self.eye)
                np.savez_compressed(folder/f'raw_{self.q}_{seed}.npz',A=fixed)
                bests.update(res)
        for s in range(12):
            g=self.pack(s+seed)
            record(g,'packing-'+str(s)); 
        init=np.load(folder/f'raw_{self.q}_{seed}.npz')['A']
        times={};start=time.monotonic()
        for s,rfrac in enumerate((.36,.46,.57,.7)):
            r=max(1,round(self.d*rfrac))
            Z=self.random(rng).astype(float)
            for it in range(40 if self.q<=4 else 28):
                eig,v=np.linalg.eigh(Z)
                p=v[:,:,-r:];proj=(p@p.swapaxes(1,2))*(self.d/r)
                aff=self.aff(proj)
                if it%5==4: record(aff,f'fixed-spectrum-{r}-{it}')
                Z=aff+.35*(aff-Z) if it>1 else aff
            times['fixed-spectrum']=time.monotonic()-start
        # A full SDP linearization. The linear tilt is trace-gradient within an ADMM split
        # for intersecting the unconstrained PSD cone and the global affine pair equations.
        # Finite iterates are repaired before any score is entered.
        raw=self.random(rng)
        startA=np.load(folder/f'raw_{self.q}_{seed}.npz')['A']
        # two independent starts, one based on Fourier packings, one diffuse.
        for restart,X in enumerate((init+.08*raw,self.aff(raw*.25+self.eye),startA+.06*raw)):
            A=self.aff(X);Y=np.zeros_like(A)
            for outer in range(5 if self.q<=4 else 4):
                eig,v=np.linalg.eigh(A)
                C=(v*(np.maximum(eig,0)**1.3)[:,None,:])@v.conj().swapaxes(1,2)
                C-=self.eye
                for it in range(18 if self.q<=4 else 14):
                    T=A-Y+.32*C
                    eigh,V=np.linalg.eigh(T)
                    ps=(V*np.maximum(eigh,0)[:,None,:])@V.conj().swapaxes(1,2)
                    old=A;A=self.aff(ps+Y);Y=Y+ps-A
                    if it in (6,13,17): record(A,f'global-ADMM-{restart}-{outer}-{it}')
                # clean primal for next tilt without relying on feasibility convergence
                alpha=self.score(A)[3];A=self.eye+alpha*(A-self.eye);Y*=.65
            times['all']=time.monotonic()-start
        (folder/f'search_{self.q}_{seed}.json').write_text(json.dumps(dict(q=self.q,seed=seed,
                         best=bests,times=times,records=records),indent=2))
        print(self.q,seed,bests,'seconds',times,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('q',type=int);p.add_argument('seed',type=int);p.add_argument('--out',default=str(Path(__file__).parent));a=p.parse_args()
    Model(a.q,a.seed).run(a.out,a.seed)
