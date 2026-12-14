"""Replay all claimed feasibility, dual upper and exact-rank certificates. No optimizer required."""
import json
import math
from pathlib import Path
from fractions import Fraction
import numpy as np
from certify import verify, trange, roots, S
from ranked import verify as verify_frame
from weilmub import Field

ROOT=Path(__file__).resolve().parent
def read(name):return json.loads((ROOT/name).read_text())
def close(a,b):return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-9)
def main():
    grid=read('mub_results.json'); rank_grid=read('rank_results.json')
    output=[]
    for row in grid:
        q=row['q']; name=row['param']; t=row['trace'];a=(t+1)/(q+1)
        f=Field(q);f.mub();cs=roots(f.p);t0,t1=trange(q,name)
        trace_term=verify(q,name)
        assert str(trace_term)==row['exact_dyadic_purity_trace_term']
        data=np.load(ROOT/f'cert_{q}_{name}.npz')
        nZ,nY,tau=int(np.trace(data['Z'])),int(np.sum(data['y'])),int(data['tau'])
        assert [nZ,nY,tau]==[row['lin_dual_traceZ_numerator'],row['lin_dual_cap_sum_numerator'],row['lin_dual_tau_offset_numerator']]
        dual=t*t/q+(t*tau+a*nY+nZ)/S
        assert close(dual,row['certified_lin_sdp_upper']) and close(t*t/q+float(trace_term),row['purity'])
        sp=np.linalg.eigvalsh((data['A']+1j*data['B'])/S)[::-1]+t/q
        assert np.allclose(sp,row['spectrum'],atol=1e-8)
        hi=math.floor(t/a+1e-10)
        global_upper=min(math.floor(t)+(t%1)**2,(q+1)*(hi*a*a+(t-hi*a)**2)-t*t)
        assert close(global_upper,row['global_purity_upper'])
        rankq=q;rankfile='full'
        for kind in ['rank','altrank']:
            path=ROOT/f'{kind}_{q}_{name}.npz'
            if not path.exists():continue
            raw=np.load(path);U,V=raw['U'],raw['V']
            N,cap,z=verify_frame(f,cs,t0,t1,U,V);k=U.shape[1]
            table=rank_grid if kind=='rank' else read(f'altrank_{q}.json')
            rr=next(r for r in table if r['q']==q and r['name']==name)
            assert k==rr['rank'] and close(float(z)*t*t,rr['purity'])
            if k<rankq:rankq,rankfile=k,path.name
        row1=dict(q=q,trace_label=name,t=t,primal_purity=row['purity'],linear_dual=dual,global_upper=global_upper,primal_spectrum=row['spectrum'],primary_matrix=f'cert_{q}_{name}.npz',independent_rank_witness=rankq,rank_file=rankfile,globally_certified=False)
        if 'parity_global_exact' in row:
            P=(np.eye(q)-np.eye(q)[f.neg])/2
            h=(q-1)//2;gamma=(t-h)/(q-h);k=P+gamma*(np.eye(q)-P)
            val=h+(q-h)*gamma*gamma
            assert close(val,global_upper) and close(val,row['parity_global_exact']['purity'])
            sp=[1]*h+[gamma]*(q-h);assert np.allclose(sp,row['parity_global_exact']['spectrum'])
            row1.update(primal_purity=val,linear_dual=val,global_upper=val,primary_matrix='analytic parity contraction',primal_spectrum=sp,globally_certified=True)
            if np.count_nonzero(sp)<rankq:row1.update(independent_rank_witness=int(np.count_nonzero(sp)),rank_file='analytic parity contraction')
        output.append(row1)
    (ROOT/'primary_grid.json').write_text(json.dumps(output,indent=1))
    print('Validated',len(output),'primary and dual certificates;',len(rank_grid),'torus-frame records;',sum(len(read(p.name)) for p in ROOT.glob('altrank_*.json')),'extra frame records.')
if __name__=='__main__':main()
