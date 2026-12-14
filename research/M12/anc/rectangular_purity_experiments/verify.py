"""Integer-only independent checks of the released feasibility/purity certificates."""
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
import json
import numpy as np
from finite import ROOT,exact_pair

def validate():
    for f in sorted(ROOT.glob('*_certificate.npz')):
        arc=np.load(f)
        A,K,den=arc['A'],arc['K'],int(arc['den']); name=f.stem.removesuffix('_certificate')
        instance,fibre=name.rsplit('_',1)
        cols=np.loadtxt(ROOT/(instance+'_columns.csv'),dtype=int,delimiter=',',ndmin=2)
        k,d=cols.shape; m=cols.max()+1; N=k*d
        assert A.shape==K.shape==(N,N)
        assert np.array_equal(A,A.T) and np.all(np.diag(A)==den)
        sums=defaultdict(int)
        for u in range(N):
            j,t=divmod(u,d);i=cols[j,t]
            for v in range(u):
                h,s=divmod(v,d);g=cols[h,s]
                if i==g:sums[('input',h,j)]+=int(A[u,v])
                if fibre=='both' and h==j:sums[('output',g,i)]+=int(A[u,v])
        assert all(v==0 for v in sums.values())
        R=A.astype(object)*den-K.astype(object)@K.T.astype(object)
        assert all(2*int(R[i,i])>sum(abs(int(x)) for x in R[i]) for i in range(N))
        val=Fraction(sum(int(x)*int(x) for x in A.ravel()),(N*den)**2)
        result=next(item for item in json.loads((ROOT/'certificates.json').read_text()) if item['witness']==name)
        assert str(val)==result['finite_purity_exact']
        print(name,'exact PSD, diagonals, marginal zeros, purity verified')
    for f in sorted(ROOT.glob('*_d2_columns.csv')):
        cols=np.loadtxt(f,dtype=int,delimiter=',');k,d=cols.shape;m=cols.max()+1
        G,p,spec,den,h=exact_pair(cols,m)
        # Integral frame Gram and exact TP/GP witnessed by construction; recheck constraints independently.
        from finite import Affine
        assert np.array_equal(Affine(cols,True).project(G),G)
        assert Fraction(int((G*G).sum()),G.shape[0]**2)==p
        print(f.stem,'exact majorizer purity',p)
if __name__=='__main__':validate()
