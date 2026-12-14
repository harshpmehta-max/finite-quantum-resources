"""Rectangular coupling probes. Uses NumPy, SciPy and standard library only.
    OPENBLAS_NUM_THREADS=1 python finite.py
Results are real feasible witnesses (also complex-feasible); the analytic upper covers complex lifts.
"""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import json, argparse
import numpy as np
from scipy.linalg import eigh

ROOT=Path(__file__).resolve().parent
def make(m,d,kind):
    rng=np.random.default_rng(1771+100*m+d)
    cols=[]
    if kind=='twist':
        base=[(0,1,3),(1,2,4),(2,3,5),(3,4,6),(0,4,5),(1,5,6),(0,2,6)]
        for l in range(m):
            perm=rng.permutation(m)
            cols.extend(tuple(sorted(perm[list(c)])) for c in base)
    elif kind=='uniform':
        cols=[tuple(range(m))]*(m*m)
    else:
        for _ in range(m):
            perm=rng.permutation(m)
            for j in range(m):
                cols.append(tuple(sorted(perm[(j+np.arange(d))%m])))
        for _ in range(80*m*m):
            j,k=rng.choice(m*m,2,replace=False)
            c,f=list(cols[j]),list(cols[k])
            a,b=rng.integers(d,size=2)
            if c[a] not in f and f[b] not in c:
                c[a],f[b]=f[b],c[a];cols[j]=tuple(sorted(c));cols[k]=tuple(sorted(f))
    return np.array(cols,dtype=int)

def exact_pair(cols,m):
    multiplicities=defaultdict(list)
    for j,edge in enumerate(cols): multiplicities[tuple(edge)].append(j)
    odd=[e for e,items in multiplicities.items() if len(items)%2]
    h=np.bincount([i for e in odd for i in e],minlength=m)
    assert np.all(h%2==0)
    outgoing={i:set() for i in range(m)};adj={i:set() for i in range(m)}
    for i,j in odd: adj[i].add(j);adj[j].add(i)
    for start in range(m):
        v=start
        while adj[v]:
            w=min(adj[v]);adj[v].remove(w);adj[w].remove(v);outgoing[v].add(w);v=w
        assert v==start
    assert all(len(outgoing[i])==h[i]//2 for i in range(m))
    rank=m+max(h)//2
    spec=[sum(2*int(k<m-hi//2)+int(m-hi//2<=k<m+hi//2) for hi in h) for k in range(rank)]
    num=2*m*m
    purity=Fraction(sum(x*x for x in spec),num*num)
    dirs=np.zeros((len(cols),2,rank));ones=np.zeros(m,int)
    below=m-h//2;above=np.full(m,m)
    for (i,j),items in sorted(multiplicities.items()):
        npairs=len(items)//2
        for index in range(npairs):
            j1,j2=items[2*index:2*index+2]
            dirs[[j1,j2],0,ones[i]]=(1,1);ones[i]+=1
            dirs[[j1,j2],1,ones[j]]=(1,-1);ones[j]+=1
        if len(items)%2:
            for side,(v,w) in enumerate([(i,j),(j,i)]):
                lab=below if w in outgoing[v] else above
                dirs[items[-1],side,lab[v]]=1;lab[v]+=1
    gram=dirs.reshape(-1,rank)@dirs.reshape(-1,rank).T
    return gram,purity,spec,num,h

def matching_gram(cols,m,seed):
    # Saturate m*d copies on the left by rectangular edge coloring via
    # greedy color reuse. Each color is a matching, producing exact marginals.
    rng=np.random.default_rng(seed)
    k,d=cols.shape
    labels=np.zeros((k,d),int);rowcolors=[set() for _ in range(m)];colcolors=[set() for _ in range(k)]
    for index in rng.permutation(k*d):
        j,c=divmod(index,d);i=cols[j,c];cl=0
        while cl in rowcolors[i] or cl in colcolors[j]:cl+=1
        rowcolors[i].add(cl);colcolors[j].add(cl);labels[j,c]=cl
    signs=rng.choice([-1,1],size=k*d)
    return (labels.ravel()[:,None]==labels.ravel()[None,:])*np.outer(signs,signs)

class Affine:
    def __init__(self,cols,gp):
        k,d=cols.shape; rows=cols.ravel();columns=np.repeat(np.arange(k),d)
        u,v=np.triu_indices(k*d,1)
        withinrow=rows[u]==rows[v];withincol=columns[u]==columns[v]
        keep=withinrow | (withincol if gp else False)
        self.u,self.v=u[keep],v[keep]
        groups=np.where(withinrow[keep],columns[self.u]*k+columns[self.v],k*k+rows[self.u]*k+rows[self.v])
        _,self.labels,self.count=np.unique(groups,return_inverse=True,return_counts=True)
        self.n=k*d
    def project(self,M):
        out=M.copy()
        np.fill_diagonal(out,1.)
        vals=out[self.u,self.v]
        if len(vals):
            means=np.bincount(self.labels,weights=vals,minlength=len(self.count))/self.count
            out[self.u,self.v]=vals-means[self.labels];out[self.v,self.u]=out[self.u,self.v]
        return out

def sdp(C,aff,start,steps):
    # Solve max <C,X> subject to X>=0 and exact linear constraints via ADMM.
    # Scaling C only changes iteration speed. Final objective per tr=1 normalization.
    g=C/np.linalg.norm(C,2); z=start.copy();u=np.zeros_like(z)
    for i in range(steps):
        a=z-u+g;lam,vec=eigh(a,driver='evd',check_finite=False)
        keep=lam>0;x=(vec[:,keep]*lam[keep])@vec[:,keep].T
        zprev=z;z=aff.project(x+u);u+=x-z
        if i%20==19 and np.linalg.norm(x-z,'fro')<1e-7 and np.linalg.norm(z-zprev,'fro')<1e-7:break
    # A posteriori dual for this linear SDP, not for nonconvex purity.
    # C scaled to objective g. u belongs to the affine normals.
    normal=u
    maxev=eigh(g-normal,eigvals_only=True,driver='evr',subset_by_index=[len(g)-1,len(g)-1])[0]
    linear_upper=(np.trace(normal)+len(g)*maxev)*np.linalg.norm(C,2)/len(C)**2
    return z,i+1,np.linalg.norm(x-z,'fro'),linear_upper

def run(m,d,kind):
    cols=make(m,d,kind); name=f'{kind}_{m}x{m*m}_d{d}'
    np.savetxt(ROOT/(name+'_columns.csv'),cols,fmt='%d',delimiter=',')
    N=cols.size; basic={'instance':name,'m':m,'k':m*m,'d':d,'seed':1771+100*m+d}
    exact=(d==2)
    if exact:
        base,p,spec,num,h=exact_pair(cols,m)
        basic.update(exact=str(p),spectrum_counts=spec,spectrum_denominator=num,odd_degree=h.tolist())
    else:
        base=max((matching_gram(cols,m,seed) for seed in range(20)),key=lambda v:(v*v).sum())
    for gp in (False,True):
        aff=Affine(cols,gp);assert np.max(abs(aff.project(base)-base))<1e-10
        z=base.astype(float)
        record={**basic,'fibre':'both' if gp else 'input'}
        # Generic perturbation of the support functional gives the solver a direction at colored witnesses.
        best=z.copy()
        if not exact:
            rng=np.random.default_rng(717+m)
            B=rng.normal(size=(N,min(N,2*m)))
            z=.4*z+0.6*(B@B.T)/(2*m)
        iterlog=[]
        rounds=1 if exact else 6
        for a in range(rounds):
            C=z;steps=500 if exact else (450 if a==rounds-1 else 180)
            z,ni,err,upper=sdp(C,aff,best if a==0 else prev,steps)
            prev=z.copy()
            lo=eigh(z,eigvals_only=True,driver='evr',subset_by_index=[0,0])[0]
            fudge=max(1.e-7,-lo+1.e-7)
            z=(z+fudge*np.eye(N))/(1+fudge)
            val=(z*z).sum()/N**2
            iterlog.append(dict(steps=ni,primal_res=float(err),objective_support=float((C*z).sum()/N**2),
                                linear_upper_float=float(upper),purity_feasible_float=float(val),interior_shift=float(fudge)))
            if val>(best*best).sum()/N**2: best=z.copy()
        record.update(linear_SDP=iterlog,universal_upper=str(Fraction(1,m)),witness_purity_est=float((best*best).sum()/N**2))
        np.savez_compressed(ROOT/(name+'_'+record['fibre']+'.npz'),G=best,cols=cols)
        with (ROOT/'results.jsonl').open('a') as f: f.write(json.dumps(record)+'\n')
        print(name,record['fibre'],record.get('exact'),record['witness_purity_est'],flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--set',choices=('pair','rich','fano'),default='pair');p=ap.parse_args()
    if p.set=='fano': run(7,3,'twist')
    else:
        for m in range(4,8): run(m,2 if p.set=='pair' else 3,'random')
