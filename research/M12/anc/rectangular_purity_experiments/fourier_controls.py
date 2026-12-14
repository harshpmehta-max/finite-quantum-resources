"""Integer-only GF(4) Fourier projections, line fibers, and plane/cap codegrees."""
from pathlib import Path
import json
from math import comb
import numpy as np
from even_cap import mult_table

ROOT=Path(__file__).resolve().parent
q=4
mul=mult_table(q)
sq=np.diag(mul)
tr=np.arange(q)^sq
assert set(tr.tolist())=={0,1}
lam=next(int(a) for a in range(q) if tr[a])
inv=np.array([0]+[int(np.where(mul[a]==1)[0][0]) for a in range(1,q)])
root=np.argsort(sq)
V=q**3
scale=np.array([[mul[x,v%q]+q*mul[x,(v//q)%q]+q*q*mul[x,v//(q*q)] for v in range(V)] for x in range(q)])

def color(u,v,w):
    den=lam^sq[u]^u
    assert np.all(den!=0)
    return root[mul[sq[v]^w,inv[den]]]

def fwht(v):
    out=v.astype(np.int64).copy()
    h=1
    while h<len(out):
        z=out.reshape(-1,2,h)
        a,b=z[:,0,:].copy(),z[:,1,:].copy()
        z[:,0,:]=a+b;z[:,1,:]=a-b
        h*=2
    return out

def trace_index(ids,digits):
    # Walsh bit-dot dual index for Tr(sum_j f_j xi_j).
    # The same 2-bit lookup applies to each GF(4) coordinate.
    lookup=tr[mul[:,1]]+2*tr[mul[:,2]]
    ans=np.zeros_like(ids)
    for j in range(digits): ans+=(q**j)*lookup[(ids//(q**j))%q]
    return ans

def projection_checks(c,evaluations,digits):
    k=len(c); ids=np.arange(k,dtype=np.int64)
    which=trace_index(ids,digits); assert np.array_equal(np.sort(which),ids)
    assert len(evaluations)==q
    records=[]
    for x,values in enumerate(evaluations):
        mask=(c==x)
        # k E_x(f,g) is the signed character sum on dual color x at f-g.
        kernel=fwht(mask)[which]
        hist=np.bincount(values)
        assert mask.sum()==k//q and np.all(hist==hist[0])
        assert kernel[0]==k//q and np.all(kernel[values!=0]==0)
        rank=int(hist[0]//q)
        # Every fiber translates to the zero fiber by a constant polynomial.
        zero=np.flatnonzero(values==0)
        B=kernel[np.bitwise_xor.outer(zero,zero)]
        assert np.array_equal(B@B,k*B)
        assert np.trace(B)==rank*k
        records.append(dict(x=x,dual_class_size=int(mask.sum()),fiber_size=len(zero),integer_projection_rank=rank,
                    nonzero_kernel_entries=int((kernel!=0).sum())))
    return records

def cubic():
    k=q**4; ids=np.arange(k)
    a,b,h,g=[(ids//q**j)%q for j in range(4)]
    colors=color(a,b,h)
    values=[a^mul[x,b]^mul[sq[x],h]^mul[mul[sq[x],x],g] for x in range(q)]
    for x in range(q):
        line=np.where(colors==x)[0]
        for t in range(q):
            delta=t+q*mul[t,x]+q**2*mul[t,sq[x]]+q**3*mul[t,mul[sq[x],x]]
            assert np.all(colors[line^delta]==x)
    rec=projection_checks(colors,values,4)
    H=np.array([1-2*tr[mul[a,v[0]]^mul[b,v[1]]^mul[h,v[2]]^mul[g,v[3]]] for v in zip(a,b,h,g)]).astype(np.int64)
    assert np.array_equal(H@H.T,k*np.eye(k,dtype=np.int64))
    projs=[]
    for x in range(q):
        E=H[:,colors==x]@H[:,colors==x].T
        for y in range(q):
            mask=(values[x]==y)
            P=E*mask[:,None]*mask[None,:]
            assert np.array_equal(P@P,k*P)
            assert np.trace(P)==k*16
            projs.append(P)
    assert np.array_equal(sum(projs),k*np.eye(k,dtype=np.int64))
    return dict(m=16,k=k,lambda_field_element=lam,serialized_digits='a,b,h,g from low to high',
                output_projections=len(projs),sum_is_identity=True,purity='1/16',entropy_bits=4,frequency_classes=rec)

def affine_line():
    # Vector coefficients a,b in V=GF(4)^3; h=h0+s e1. Translation h0*x²
    # is removed in the evaluations below, since only differences enter the kernel.
    k=V*V*q;ids=np.arange(k)
    a,b,s=ids%V,ids//V%V,ids//(V*V)
    colors=color(a%q,b%q,s)
    values=[a^scale[x,b]^mul[sq[x],s] for x in range(q)]
    for x in range(q):
        fiber=np.flatnonzero(colors==x)
        for t in range(V):
            delta=t+V*scale[x,t]+V**2*mul[sq[x],t%q]
            assert np.all(colors[fiber^delta]==x)
    rec=projection_checks(colors,values,7)
    return dict(m=q*V,k=k,leading_coefficient_direction=[1,0,0],number_of_uniform_environment_eigenvalues=V,
                purity='1/64',entropy_bits=6,frequency_classes=rec)

def mixed():
    cap=[u+q*v+q*q*(sq[u]^mul[u,v]^mul[lam,sq[v]]) for u in range(q) for v in range(q)]
    assert len(set(cap))==16
    k=q**8; ids=np.arange(k);a,b,idx=ids%V,ids//V%V,ids//V**2
    out=[]
    for t in range(q+1):
        plane=[u+q*v for v in range(t) for u in range(q)]
        available=[v for v in cap if v not in set(plane)]
        ncap=q*q-t*q
        slopes=plane+available[:ncap]
        assert len(set(slopes))==q*q
        c=np.asarray(slopes)[idx]
        rows=[x*V+(a^scale[x,b]^scale[sq[x],c]) for x in range(q)]
        m=q*V
        degrees=np.bincount(np.concatenate(rows),minlength=m)
        assert np.all(degrees==1024)
        # Count pairs by intersecting output rows on all 65,536 input columns.
        codegree=np.zeros((m,m),dtype=int)
        for x in range(q):
            for z in range(x+1,q):
                codegree+=np.bincount(m*rows[x]+rows[z],minlength=m*m).reshape(m,m)
        vals,counts=np.unique(codegree[np.triu_indices(m,1)],return_counts=True)
        hist={int(v):int(n) for v,n in zip(vals,counts)}
        assert hist=={0:q*comb(V,2),q*q:comb(q,2)*V**2}
        numrec=sum(comb(v,2)*n for v,n in hist.items())
        out.append(dict(t=t,plane_slopes=len(plane),cap_slopes=ncap,distinct_leading_coefficients=len(set(slopes)),m=m,k=k,
                 support_cells=k*q,row_degree=int(degrees[0]),column_degree=q,row_pair_codegree_histogram=hist,rectangles=numrec,
                 line_branch_rank=t*V,cap_branch_rank=ncap*V//2))
    return out

if __name__=='__main__':
    report=dict(cubic=cubic(),affine_line=affine_line(),mixed_plane_cap=mixed())
    (ROOT/'fourier_controls_results.json').write_text(json.dumps(report,indent=2)+'\n')
    print('scalar cubic',report['cubic']['m'],report['cubic']['k'],report['cubic']['purity'])
    print('affine line',report['affine_line']['m'],report['affine_line']['k'],report['affine_line']['purity'])
    for r in report['mixed_plane_cap']:print('mixture',r['t'],r['row_pair_codegree_histogram'],r['rectangles'])
