"""Certify each cubic-support lower witness with integer constraints and PSD arithmetic."""
from pathlib import Path
import numpy as np
import json
from fractions import Fraction
from finite import ROOT,Affine

def gershgorin_chol_witness(A,den):
    N=len(A)
    # K/den is a factor approximating chol(A/den) with an interior margin.
    L=np.linalg.cholesky(A/den-1e-7*np.eye(N))
    K=np.rint(L*den).astype(np.int64)
    R=A.astype(object)*den-K.astype(object)@K.T.astype(object)
    margin=min(2*int(R[i,i])-sum(abs(int(x)) for x in R[i]) for i in range(N))
    assert margin>0,margin
    return K,margin

def integerize(data,gp):
    cols=data['cols'];G=data['G']
    den=2**36;N=len(G);eps=2e-6  # eigenvalue margin and fixed rational denominator.
    A=np.rint(den*(G+eps*np.eye(N))/(1+eps)).astype(np.int64)
    np.fill_diagonal(A,den)
    aff=Affine(cols,gp)
    for group in np.unique(aff.labels):
        where=(aff.labels==group)
        i,j=aff.u[where],aff.v[where]
        A[i[0],j[0]]-=sum(map(int,A[i,j]));A[j[0],i[0]]=A[i[0],j[0]]
        assert sum(map(int,A[i,j]))==0
    assert np.all(A==A.T)
    K,margin=gershgorin_chol_witness(A,den)
    p=Fraction(sum(int(v)*int(v) for v in A.ravel()),(den*N)**2)
    return A,K,den,p,margin

def main():
    records=[]
    for fp in sorted(ROOT.glob('*_d3_*.npz')):
        if 'certificate' in fp.name:continue
        A,K,den,p,margin=integerize(np.load(fp),fp.stem.endswith('_both'))
        np.savez_compressed(ROOT/(fp.stem+'_certificate.npz'),A=A,K=K,den=den)
        rec={'witness':fp.stem,'finite_purity_exact':str(p),'finite_purity_decimal':float(p),'psd_margin_integer':str(margin)}
        print(rec,flush=True);records.append(rec)
    (ROOT/'certificates.json').write_text(json.dumps(records,indent=2))
if __name__=='__main__':main()
