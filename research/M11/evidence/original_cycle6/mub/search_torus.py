"""Feasible torus contractions, with matching full-region linear-dual evaluations."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from weilmub import Field
ROOT=Path(__file__).resolve().parent
ORDERS=[7,9,11,13,17,19,23,25,27,29,31]
def params(q):
    return {'t2':2.,'t3':3.,'t4':4.,'sqrt':q**.5,'cbrt':q**(1/3)}
def probe(q):
    f=Field(q); V=f.mub()
    c,S,L,ix=f.torus(V); rng=np.random.default_rng(608000+q)
    rows={}
    def lp(t,a,obj):
        h=linprog(-obj,A_ub=L,b_ub=np.full(len(L),a),A_eq=np.ones((1,q)),b_eq=[t],bounds=(0,1),method='highs')
        assert h.success, h.message
        return h
    for name,t in params(q).items():
        a=(t+1)/(q+1)
        best=-1
        for start in range(54):
            h=rng.standard_normal(q)
            if start<q:h=np.eye(q)[start]+.01*h
            for j in range(12):
                s=lp(t,a,h); w=s.x
                if np.linalg.norm(w-h)<2e-8:break
                h=w
            val=w@w
            if val>best:
                best=val; win=w; certificate=lp(t,a,w)
        w=win; k=(S*w)@S.conj().T
        np.savez_compressed(ROOT/f'torus_{q}_{name}.npz',K=k,lam=w)
        h=certificate
        y=-h.ineqlin.marginals;tau=-float(h.eqlin.marginals[0]);v=np.maximum(0,w-tau-L.T@y).sum()
        dual=tau*t+a*sum(y)+v
        rows[name]=dict(t=t,torus=c,torus_rows=len(L),purity=best,lin_dual=float(dual),
                        lin_trace_dual=tau,lin_cap_duals=y.tolist(),lin_representatives=ix.tolist(),
                        torus_eigenweights=w.tolist(),spec=np.sort(w)[::-1].tolist(),max_overlap=(L@w).max(),
                        idempotence_residual_per_trace=1-best/t)
    (ROOT/f'torus_{q}.json').write_text(json.dumps(rows,indent=2))
    print(q,[(x,round(r['purity']/r['t'],3)) for x,r in rows.items()],flush=True)
if __name__=='__main__':
    for q in ORDERS:probe(q)
