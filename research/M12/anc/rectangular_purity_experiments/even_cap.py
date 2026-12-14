"""Independent exact checking of the incidence, local triangles and signed matching of squares (q=2,4)."""
from pathlib import Path
import json
import numpy as np
from scipy.sparse import coo_matrix
from math import comb
from fractions import Fraction

ROOT=Path(__file__).resolve().parent

def mult_table(q):
    p={2:0b11,4:0b111}[q]
    def product(a,b):
        acc=0
        while b:
            if b&1: acc^=a
            a<<=1
            if a&q:a^=p
            b>>=1
        return acc
    return np.array([[product(a,b) for b in range(q)] for a in range(q)],dtype=int)

def run(q):
    F=mult_table(q);V=q**3; m=q*V; k=q**8;D=q**5
    # Relative quadratic extension z²+z+s: no roots in the base field.
    s=next(t for t in range(q) if all((F[x,x]^x^t)!=0 for x in range(q)))
    cap=np.array([u+q*v+q*q*(F[u,u]^F[u,v]^F[s,F[v,v]]) for u in range(q) for v in range(q)])
    scal=np.array([[F[x,v%q]+q*F[x,(v//q)%q]+q*q*F[x,v//(q*q)] for v in range(V)] for x in range(q)])
    for c1 in cap:
        for c2 in cap:
            if c1!=c2:
                assert all((c1^scal[t,c1^c2]) not in set(cap) for t in range(2,q))
    a=np.arange(k)%V
    b=np.arange(k)//V%V
    cidx=np.arange(k)//(V*V)
    c=cap[cidx]
    rows=[];colors=[];signs=[]
    for x in range(q):
        rows.append(x*V+(a^scal[x,b]^scal[F[x,x],c]))
        colors.append((cidx//2)*V+(b^c^(x//2)))
        signs.append(1-2*((cidx&1)*(x&1)))
    row=np.array(rows).T.copy();color=np.array(colors).T.copy();sign=np.array(signs).T.copy()
    assert np.all(np.bincount(row.ravel(),minlength=m)==D)
    assert np.all(np.bincount(color.ravel(),minlength=D//2)==2*m)
    ids=np.repeat(np.arange(k),q)
    key=color.ravel()*m+row.ravel()
    order=np.argsort(key,kind='stable').reshape(-1,2)
    assert np.all(key[order[:,0]]==key[order[:,1]])
    assert len(np.unique(key[order[:,0]]))==len(order)
    assert np.all(ids[order[:,0]]!=ids[order[:,1]])
    left,right=order[:,0],order[:,1]
    # Locate the other row of each rectangle. The two columns must again occur
    # together at that row and colour, and the Hadamard sign cancels their Gram.
    sl=left^1;sr=right^1
    assert np.all(key[sl]==key[sr])
    assert np.all(color.ravel()[left]==color.ravel()[sl])
    assert np.all(sign.ravel()[left]*sign.ravel()[right]+sign.ravel()[sl]*sign.ravel()[sr]==0)
    # At a fixed column, distinct x-pairs have distinct colours.
    assert np.all(np.diff(np.sort(color[:,::2],axis=1),axis=1)>0)
    assert np.all(sign.ravel()[left]*sign.ravel()[sl]+sign.ravel()[right]*sign.ravel()[sr]==0)
    # Check local clique decomposition at y=0 for every x. Constant translations
    # of all function values give the isomorphic link at every other y.
    stats=[]
    for x in range(q):
        inc=row[row[:,x]==x*V][:,np.arange(q)!=x]; N=len(inc)
        P=coo_matrix((np.ones(inc.size,dtype=np.int64),(np.repeat(np.arange(N),q-1),inc.ravel())),shape=(N,m)).tocsr()
        overlap=P@P.T;overlap.setdiag(0);overlap.eliminate_zeros()
        assert all(overlap.data==1)
        tri=int(((overlap@overlap).multiply(overlap)).sum())//6
        clique=sum(comb(int(n),3) for n in np.bincount(inc.ravel(),minlength=m))
        assert tri==clique
        stats.append(dict(x=x,incident_columns=N,edges=int(overlap.nnz//2),local_triangles=tri,second_row_clique_triangles=clique))
    p=Fraction(2,D); assert D//2==2**((D//2).bit_length()-1)
    return dict(q=q,m=m,k=k,d=q,D=D,s=s,positive_cells=k*q,environment_labels=D//2,rectangles=k*q//4,
                entries_per_label=2*m,local_checks=stats,purity=str(p),entropy_bits=(D//2).bit_length()-1)
if __name__=='__main__':
    records=[run(q) for q in [2,4]]
    print(json.dumps(records,indent=2))
    (ROOT/'even_cap_results.json').write_text(json.dumps(records,indent=2)+'\n')
