"""Integer global feasibility plus a posteriori eigenvalue intervals for full Gram candidates.
Run --make to quantize the raw optimizer, or omit it to verify the supplied integer certificate.
The JSON records natural-log evaluations for the explicit rational spectral lower endpoints.
"""
import argparse,itertools,json,math
from fractions import Fraction
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from pathlib import Path
import numpy as np
from rect_opt import Model
M=1<<20
S=1<<22

def matrix_norm(A):
    return max(int(np.abs(A).sum(axis=0).max()),int(np.abs(A).sum(axis=1).max()))
def pair_round(raw,model):
    out=np.rint(raw*M).astype(np.int64).ravel()
    tot=np.zeros(len(model.freq),dtype=np.int64);np.add.at(tot,model.inds,out)
    _, ix=np.unique(model.inds,return_index=True)
    out[ix]-=tot
    return out.reshape(model.m,-1).astype(np.int32)
def interval_grids(AR,AI):
    # Use only double-eigensolver candidate vectors; all decisive residual checks use integers.
    actual=(AR+1j*AI)/M
    ev,V=np.linalg.eigh(actual);P=np.rint(S*V.real).astype(np.int64);Q=np.rint(S*V.imag).astype(np.int64)
    le=np.rint(ev*M).astype(np.int64)
    d=len(le); assert d<=125 and np.abs(AR).max()<=2*M and np.abs(AI).max()<=2*M
    # Every multiplication/row norm here fits in int64 at the registered sizes.
    Qr=P.T@P+Q.T@Q-np.eye(d,dtype=np.int64)*(S*S);Qi=P.T@Q-Q.T@P
    # Thicken entrywise absolute value by |real|+|imag|.
    e=Fraction(matrix_norm(np.abs(Qr)+np.abs(Qi)),S*S)
    Rr=AR@P-AI@Q-P*le;Ri=AR@Q+AI@P-Q*le
    rho=Fraction(matrix_norm(np.abs(Rr)+np.abs(Ri)),M*S)
    L=Fraction(int(max(abs(le))),M)
    assert e<Fraction(1,4)
    eta=3*rho+4*L*e
    bound=[Fraction(int(x),M)-eta for x in le]
    assert bound[0]>0, (float(bound[0]),float(eta))
    return ev, le, eta

def rigorous_summaries(grid_lo,grid_hi,q):
    """Outward-rounded logarithms. Decimal.ln is correctly rounded nearest-even; take one outward ulp."""
    m=q*q; d=q**3
    def scalar_area(grid,mode):
        with localcontext() as ctx:
            ctx.prec=44;ctx.rounding=mode
            total=Decimal(0)
            quot=Decimal(q).ln()
            quot=quot.next_plus() if mode==ROUND_FLOOR else quot.next_minus()
            for row in grid:
                for ell in row:
                    if ell<=M:continue
                    x=Decimal(int(ell))/M # exact decimal for binary grid
                    lnx=x.ln()
                    lnx=lnx.next_minus() if mode==ROUND_FLOOR else lnx.next_plus()
                    total+=x*lnx
            return total/(m*d)/quot
    def output(x,mode):
        return float(x.quantize(Decimal("0.00001"),rounding=mode))
    with localcontext() as ctx:
        ctx.prec=44;ctx.rounding=ROUND_CEILING
        ln2=Decimal(2).ln().next_minus()
        et=Decimal(0)
        for u in np.sum(grid_hi,axis=0):
            y=Decimal(int(u))/(M*m*d)
            assert 0<y<Decimal("0.36")
            et+=y*(-y.ln().next_minus())/ln2
        eup=output(et,ROUND_CEILING)
    nums=[int(t) for t in np.sum(grid_lo,axis=0)]
    pur=Fraction(sum(x*x for x in nums),(M*m*d)**2)
    return dict(area_lower=output(scalar_area(grid_lo,ROUND_FLOOR),ROUND_FLOOR),
                area_upper_for_witness=output(scalar_area(grid_hi,ROUND_CEILING),ROUND_CEILING),
                entropy_upper_bits=eup,purity_lower=(pur*100000).__floor__()/100000)

def cancellation_counts(model,R,I):
    ur=R.ravel();ui=I.ravel();ids=model.inds;sort=np.argsort(ids,kind='stable')
    r=ur[sort];ii=ui[sort];counts=model.freq
    ptr=np.r_[0,np.cumsum(counts)[:-1]]
    assert not np.any(np.add.reduceat(r,ptr)) and not np.any(np.add.reduceat(ii,ptr))
    triple=irreduc=nonreal=0
    for st,l in zip(ptr,counts):
        if l<3: continue
        z=[(int(x),int(y)) for x,y in zip(r[st:st+l],ii[st:st+l]) if x or y]
        if len(z)<3:continue
        triple+=1
        if any(a[0]*b[1]!=a[1]*b[0] for a,b in itertools.combinations(z,2)):nonreal+=1
        if not any(sum(a[0] for a in sub)==0 and sum(a[1] for a in sub)==0 for t in range(2,len(z)//2+1) for sub in itertools.combinations(z,t)):
            irreduc+=1
    return dict(at_least_three=triple,irreducible_at_least_three=irreduc,noncollinear=nonreal)
def run(folder,q,seed,make):
    model=Model(q,seed);fn=folder/f'grams_{q}_{seed}.npz'
    if make:
        cand=np.load(folder/f'raw_{q}_{seed}.npz')['A']
        off=.998*cand[:,model.ib,model.jb];R=pair_round(off.real,model);I=pair_round(off.imag,model)
        np.savez_compressed(fn,real=R,imag=I)
    f=np.load(fn);R=f['real'].astype(np.int64);I=f['imag'].astype(np.int64)
    counts=cancellation_counts(model,R,I)
    low=[];high=[];spectra=[];error=[];gridlo=[];gridhi=[];eig_min=1;maxeig=0
    for i in range(model.m):
        X=np.eye(model.d,dtype=np.int64)*M;Y=np.zeros_like(X)
        X[model.ib,model.jb]=R[i];X[model.jb,model.ib]=R[i];Y[model.ib,model.jb]=I[i];Y[model.jb,model.ib]=-I[i]
        ev,le,eta=interval_grids(X,Y);egrid=math.ceil(eta*M);gridlo.append(np.maximum(0,le-egrid));gridhi.append(le+egrid);le=le.astype(float)/M;et=float(eta)
        low.append(le-et);high.append(le+et);spectra.append(ev);error.append(et)
        eig_min=min(eig_min,min(low[-1]));maxeig=max(maxeig,max(high[-1]))
    # Floors/ceilings to 1e-5 include a 1e-8 guard for evaluation of elementary functions.
    lb=lambda v: math.floor((v-1e-8)*1e5)/1e5
    ub=lambda v: math.ceil((v+1e-8)*1e5)/1e5
    lo=np.maximum(0.,low);hi=np.array(high);sp=np.mean(spectra,axis=0)/model.d
    vlo=lo.mean(axis=0)/model.d;vhi=hi.mean(axis=0)/model.d
    area=lb(np.mean(lo*np.log(np.maximum(lo,1)))/math.log(q))
    # x log(1/x) increasing on [0,1/e], which covers all these spectra.
    assert vhi.max()<1/math.e
    info=dict(q=q,seed=seed,integer_scale=M,singular_vector_scale=S,area_lower=area,
              area_upper_for_witness=ub(np.mean(hi*np.log(np.maximum(hi,1)))/math.log(q)),
              entropy_upper_bits=ub(np.sum(-vhi*np.log2(vhi))),entropy_numerical_bits=float(np.sum(-sp*np.log2(sp))),
              purity_lower=lb(float(vlo@vlo)),purity_numerical=float(sp@sp),rank=model.d,
              least_eigenvalue_lower=lb(eig_min),max_eigenvalue_upper=ub(maxeig),largest_eigen_error=ub(max(error)),
              cancellation=counts)
    info.update(rigorous_summaries(gridlo,gridhi,q))
    np.savez_compressed(folder/f'spectra_{q}_{seed}.npz',eigenvalues=spectra,abs_error_bounds=error,
                         per_row_lowers=lo,per_row_uppers=hi,aligned_environment_spectrum=sp)
    out=folder/f'cert_{q}_{seed}.json';out.write_text(json.dumps(info,indent=2))
    print(json.dumps(info))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('q',type=int);ap.add_argument('seed',type=int);ap.add_argument('--make',action='store_true');ap.add_argument('--out',default=str(Path(__file__).parent))
    a=ap.parse_args();run(Path(a.out),a.q,a.seed,a.make)
