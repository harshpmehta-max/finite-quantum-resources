"""Alternating projections at the exact purity floor. Diagnostics, no feasibility certificates."""
import sys,json
import numpy as np
from scipy.linalg import svd,eigh
from finite import make,ROOT

def run(m,d,kind,seed):
    cols=make(m,d,kind); k=m*m;mask=np.zeros((m,k),bool);mask[cols,np.arange(k)[:,None]]=True
    rng=np.random.default_rng(seed)
    target=mask / np.sqrt(d)
    X=rng.normal(size=(m,m,k))+1j*rng.normal(size=(m,m,k))
    hist={}
    for it in range(3001):
        X*=np.divide(target,np.linalg.norm(X,axis=1),out=np.zeros_like(target),where=mask)[:,None,:]
        X=X.reshape((k,k))
        U,s,V=svd(X,full_matrices=False,check_finite=False)
        if it in [0,10,100,1000,3000]:hist[it]=float(np.max(abs(s**2-1)))
        X=(U@V).reshape((m,m,k))
    print(kind,m,d,seed,hist,flush=True)
    return hist
if __name__=='__main__':
    family=sys.argv[1]
    for m in ([7] if family=='twist' else [4,5,6,7]):
        hist=run(m,3,family,6480)
        with (ROOT/'rank_floor_probes.jsonl').open('a') as file:
            file.write(json.dumps({'m':m,'d':3,'family':family,'seed':6480,'iterations_to_operator_residual':hist})+'\n')
