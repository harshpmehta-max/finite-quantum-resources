"""Build and execute all three complete bath/system permutations from the saved primal."""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from itertools import product
import gzip,json
import numpy as np
from physical_three import physical

ROOT=Path(__file__).resolve().parent
def run():
    n,D,t=11,2,3
    cert=json.loads(gzip.decompress(next((ROOT/'certificates').glob('transducer_n11_a4-5_*.gz')).read_bytes()))
    m=physical(n,F(4,5),lambda m,o:m)
    val={k:F(cert['primal'].get(str(i),0)) for k,i in m.names.items() if k[0] in ('p','L','R','T')}
    scale=lcm(*(q.denominator for q in val.values()))
    data={k:int(v*scale) for k,v in val.items() if v}
    masses=[data.get(('p',h),0) for h in range(n+1)]
    off=np.cumsum([0]+[D**h*m for h,m in enumerate(masses)])
    B=int(off[-1]); energy=np.repeat(np.arange(n+1),np.diff(off))
    joint_energy=np.concatenate([energy]+[energy+1]*D)
    pairs=list(product((0,1),repeat=2))
    def span(h,part=None,k=None):
        if h<0 or h>n:return np.array([],dtype=int)
        start=off[h]
        if part is None:return np.arange(start,off[h+1])
        start+=D**h*sum(data.get((part,h,q),0) for q in pairs if q<k)
        return np.arange(start,start+D**h*data.get((part,h,k),0))
    def ids(h,x,part=None,k=None):
        inds=span(h,part,k)
        return inds if x==0 else np.concatenate([j*B+inds for j in range(1,D+1)])
    perms=[np.full((D+1)*B,-1,int) for _ in range(3)]
    for H in range(n+2):
        for x in (0,1):
            src=ids(H-x,x)
            dst=np.concatenate([ids(H-y,y,'L',L) for y in (0,1) for L in pairs if L[y]==x])
            assert len(src)==len(dst);perms[0][src]=dst
        for y in (0,1):
            dst=ids(H-y,y)
            src=np.concatenate([ids(H-x,x,'R',R) for x in (0,1) for R in pairs if R[x]==y])
            assert len(src)==len(dst);perms[2][src]=dst
        cursors={};targets={}
        for x,L in product((0,1),pairs):
            src=ids(H-x,x,'L',L); i=0
            for y,R in product((0,1),pairs):
                k=(y,R)
                if k not in targets:
                    targets[k]=ids(H-y,y,'R',R);cursors[k]=0
                count=D**H*data.get(('T',H-x,L,x,y,R),0)
                j=cursors[k]
                perms[1][src[i:i+count]]=targets[k][j:j+count]
                i+=count;cursors[k]+=count
            assert i==len(src)
        assert all(cursors[k]==len(targets[k]) for k in targets)
    for perm in perms:
        assert np.array_equal(np.sort(perm),np.arange((D+1)*B))
        assert np.array_equal(joint_energy[perm],joint_energy)
    expected_scale=scale*D**(n+t)
    fixture={}
    for x in product((0,1),repeat=t):
        history={():np.array(D**(n-energy),dtype=np.int64)}
        for j,xi in enumerate(x):
            nxt={}
            for prefix,w in history.items():
                for s in ([0] if xi==0 else list(range(1,D+1))):
                    dst=perms[j][s*B:(s+1)*B]
                    for band,mask in [(0,dst<B),(1,dst>=B)]:
                        key=prefix+(band,)
                        if key not in nxt:nxt[key]=np.zeros(B,dtype=np.int64)
                        np.add.at(nxt[key],dst[mask]%B,w[mask]*(D if xi==0 else 1))
            history=nxt
        for y,v in history.items():
            k=sum(i!=j for i,j in zip(x,y));p=F(int(v.sum()),expected_scale)
            assert p==F(4,5)**k*F(1,5)**(t-k)
            fixture[''.join(map(str,x))+':'+''.join(map(str,y))]=str(p)
    return dict(status='PASS',D=D,span=n,level_multiplicities_after_removing_D_to_h=masses,
                scale=scale,core_bath_dimension=B,each_permutation_size=(D+1)*B,
                full_wrapped_bath_dimension=B*(4*D)**t,
                permutation_count=3,energy_and_bijectivity_checked_for_every_basis_state=True,
                exact_forced_word_probabilities=fixture)
if __name__=='__main__':print(json.dumps(run(),indent=2))
