from c6_lattice import *
import json
from pathlib import Path
D=Path(__file__).resolve().parent
def lattice(mode):
    M=s.eye(12)
    if mode=='res':
        idx=list(range(6))+[8,11];B=M[:,idx];J=s.eye(8)[:,[0,1,4,5,2,3,7,6]]
    elif mode=='whole':
        B=M[:,:6].row_join(M[:,6:9]*s.ones(3,1))
        J=s.eye(7)[:,[0,1,4,5,2,3,6]];J[2,6]=1;J[4,6]=-1
    else:
        B=M[:,:11];J=s.eye(11)[:,[0,1,4,5,2,3,9,10,8,6,7]]
        J[:,8]=s.Matrix([0,0,1,0,-1,0,1,1,1,-1,-1])
    A=B.T*K*B
    assert J.T*A*J==A and J**2==s.eye(A.rows)
    return A,J
def scan(mode):
    A,J=lattice(mode);n=len(J[:,0]);den=max(abs(i) for i in smith_normal_form(A,domain=s.ZZ).diagonal());d=int(den)
    import numpy as np
    Aj=np.array(A.tolist(),dtype=np.int64);jj=np.array(J.tolist(),dtype=np.int64)
    gens=np.array((d*A.inv()).tolist(),np.int64).T;zero=(0,)*n
    def plus(a,b):return tuple((x+y)%d for x,y in zip(a,b))
    G={zero}
    for v0 in gens:
        v=tuple(map(int,v0%d));a=set(G);w=v
        while w not in G:
            a.update(plus(w,e) for e in G);w=plus(w,v)
        G=a
    assert len(G)==abs(A.det())
    def iso(v):
        a=np.array(v);return int(a@Aj@a)%(2*d*d)==0
    good=set(filter(iso,G))
    sub={frozenset([zero])};work=list(sub)
    while work:
        L=work.pop()
        for v in good-L:
            if not all(plus(u,v) in good for u in L):continue
            a=set(L);w=v
            while w not in L:
                a.update(plus(w,e) for e in L);w=plus(w,v)
            g=frozenset(a)
            if g not in sub:sub.add(g);work.append(g)
    stable=[l for l in sub if all(tuple(np.array(jj@np.array(w)%d)) in l for w in l)]
    def gen(L):
        S={zero};gs=[]
        for w in sorted(L):
            if w in S:continue
            gs.append(w);old=S.copy();a=w
            while a not in old:
                S.update(plus(a,v) for v in old);a=plus(a,w)
        return gs
    # exact invariant coset representatives in an overlattice: Jv-v needs an integral preimage under I-J.
    Z=(s.eye(n)-J);im=hermite_normal_form(Z)
    def invrep(v):
        b=(J-s.eye(n))*s.Matrix(v)/d
        if any(not q.is_Integer for q in b):return None
        if hermite_normal_form(im.row_join(b.applyfunc(lambda v: s.Integer(int(v)))))!=im:return None
        # With entries 0,+1,-1 in J, solve via Smith transforms if exact integral adjustments needed.
        return True
    tab=[]
    for l in sorted(stable,key=lambda l:(len(l),sorted(l))):
        points=[v for v in sorted(l) if invrep(v)]
        tab.append(dict(index=len(l),generators=gen(l),invariant_cosets=len(points)))
    print(mode,'det',A.det(),'exponent',d,'isotropic elements',len(good),'all/stable',len(sub),len(stable),'indices',[(l,sum(t['index']==l for t in tab)) for l in sorted({t['index'] for t in tab})])
    return dict(denominator=d,groups=tab)
if __name__=='__main__':
    for mode in ['res','whole','full']:scan(mode)


