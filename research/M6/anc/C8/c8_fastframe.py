import numpy as np
from math import lcm
from flint import fmpz_mat,nmod_mat
from fractions import Fraction as F
def frame(J):
    # Input is a Gaussian-integer rectangular matrix.
    z=np.array(J,complex);a=np.rint(z.real).astype('int64');b=np.rint(z.imag).astype('int64')
    assert np.array_equal(z,a+1j*b)
    p=1009;u=next(j for j in range(p) if (j*j+1)%p==0);r=(a+b*u)%p
    def piv(k):
        R,rank=nmod_mat(k.tolist(),p).rref()
        return [next(j for j in range(R.ncols()) if R[i,j]) for i in range(rank)]
    c=piv(r);q=piv(r[:,c].T);free=[j for j in range(a.shape[1]) if j not in c]
    A=a[q][:,c];B=b[q][:,c];rhs=-np.vstack([a[q][:,free],b[q][:,free]])
    Z=fmpz_mat(np.block([[A,-B],[B,A]]).tolist()).solve(fmpz_mat(rhs.tolist()));rank=len(c)
    tr=np.zeros((len(c)+len(free),len(free)),dtype=np.int64);ti=tr.copy();den=[]
    for j,k in enumerate(free):
        d=lcm(*[int(Z[i,j].q) for i in range(2*rank)])
        den.append(d);tr[k,j]=d
        for i,v in enumerate(c):
            tr[v,j]=int(Z[i,j].p)*(d//int(Z[i,j].q));ti[v,j]=int(Z[i+rank,j].p)*(d//int(Z[i+rank,j].q))
    aa=a.astype(object);bb=b.astype(object)
    assert not (aa@tr-bb@ti).any() and not (aa@ti+bb@tr).any()
    return tr+1j*ti,np.array(den,dtype=np.int64),free

