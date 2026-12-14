"""Exact finite checks complementing the proofs in Paper_2_Final.tex."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json

from sympy import I, Matrix, Rational, Symbol, conjugate, cos, eye, pi, simplify, sin, sqrt, symbols


def check_thermal():
    p, a, b, gap = symbols("p a b gap", real=True)
    w = (-1+I*sqrt(3))/2
    z = [simplify(w**j) for j in range(3)]
    flip = Matrix([[0,1],[1,0]])
    ham = Matrix.diag(0,gap)
    bath = Matrix.diag(p,1-p)
    controls = [a*Matrix.diag(c,conjugate(c))+I*b*flip for c in z]
    for v in controls:
        assert (v.H*v-(a*a+b*b)*eye(2)).applyfunc(simplify).is_zero_matrix
        comm = ham*v-v*ham
        assert (comm.H*comm-gap**2*b**2*eye(2)).applyfunc(simplify).is_zero_matrix
    for i,j in product(range(3),repeat=2):
        c = z[(i-j)%3]
        expect = b*b+a*a*(p*c+(1-p)*conjugate(c))
        assert simplify((controls[i]*bath*controls[j].H).trace()-expect)==0
    r = Symbol("r",real=True)
    assert simplify(p*(1-r)-F(1,3)-(2*p-1)/3-p*(F(1,3)-r))==0
    third = F(1,3)
    cases = 0
    for p in (F(i,90) for i in range(45,91)):
        for r in (F(i,120) for i in range(161)):
            t = min(r,third)
            weights = (t,p*(1-t),(1-p)*(1-t))
            tv = sum(abs(w-third) for w in weights)/2
            assert tv==max((2*p-1)/3,third-r,p*(1-r)-third)
            assert (tv==(2*p-1)/3)==(r>=third)
            cases += 1
    p = F(3,4)
    purported = 2*(1-p)/3
    assert p*(1-purported)-third==F(7,24) > (2*p-1)/3
    before,after = (480,432,288,240,0),(479,432,288,240,1)
    mismatch = min(abs(sum(s)-480) for k in range(5) for s in combinations(before[1:],k))
    tv = F(sum(abs(x-y) for x,y in zip(before,after)),2*1440)
    assert max(after)<480 and F(mismatch,24*1440)-tv==F(1,1440)
    # Exact clock-residue counts for three nontrivial shells.
    g = [1,2,3]
    weights = [F(1,4),F(1,4),F(1,2)]
    n = 18
    clock = [w/k**2 for w,k in zip(weights,g) for _ in range(k*k)]
    clock += [F(0)]*(n-len(clock))
    assert sum(clock)==1
    assert sum(abs(w-F(1,n)) for w in clock)/2==sum(
        max(0,w-F(k*k,n)) for w,k in zip(weights,g))
    return {"curve_grid_cases":cases,"threshold_r":"1/3",
            "strict_interior_floor":"1/1440"}


def check_stars():
    for m in (2,3,5,9):
        v = Matrix([1]*m)/sqrt(m)
        orthogonal = Matrix([[0]]).row_join(v.T).col_join(v.row_join(eye(m)-v*v.T))
        assert orthogonal.T*orthogonal==eye(m+1)
        table = orthogonal.applyfunc(lambda x:x*x)
        star = Matrix(m+1,m+1,lambda i,j: 0 if i==j==0 else
                      F(1,m) if (i==0 or j==0) else F(m-1,m) if i==j else 0)
        eps = F(m-1,m*m)
        for j in range(m+1):
            assert sum(abs(table[i,j]-star[i,j]) for i in range(m+1))/2 == (0 if j==0 else eps)
        # The coset test checks real Pauli labels in the normalized Frobenius basis.
        s = 1
        while s*s<2*m:
            s *= 2
        coset = [(x,z) for x in range(s) if x%2 for z in range(s)][:m]
        paulis = [Matrix(s,s,lambda i,j: (-1)**((z&int(j)).bit_count())
                        if int(i)==(int(j)^x) else 0) for x,z in coset]
        assert all(u.T*u==eye(s) and u.trace()==0 for u in paulis)
        for u,w in combinations(paulis,2):
            product_label = u*w.T
            assert product_label.trace()==0
            assert all((product_label*z.T).trace()==0 for z in paulis)
    for m in range(2,513):
        eps = F(m-1,m*m)
        assert F(m,1+m*eps)>F(m,2)
        assert m*(1-eps)==m-1+F(1,m)
        s=1
        while s*s<2*m:
            s *= 2
        assert 2*m<=s*s<8*m
    return {"star_scale_checked_through":512}


def incidence(q):
    points=[v for v in product(range(q),repeat=3)
            if next((x for x in v if x),0)==1]
    return Matrix([[int(sum(x*y for x,y in zip(v,w))%q==0)
                    for w in points] for v in points])


def check_planes():
    q = Symbol("q", positive=True)
    n=q*q+q+1
    c=1/(sqrt(q)*(q+sqrt(q)+1))
    assert simplify(n*c*c-2*(q+1)*c/sqrt(q)+1/q)==0
    for q in (2,3,5,7):
        n = q*q+q+1
        a = incidence(q)
        j = Matrix.ones(n)
        assert a.shape==(n,n)
        assert a.T*a==q*eye(n)+j
        assert a.T*j==(q+1)*j
        c=1/(sqrt(q)*(q+sqrt(q)+1))
        assert simplify(n*c*c-2*(q+1)*c/sqrt(q)+F(1,q))==0
        off_mass = simplify(q*q*c*c)
        tol = off_mass + F(1,25*q*q)
        assert simplify(1-tol*q)>0
        assert simplify(off_mass-q/(q+sqrt(q)+1)**2)==0
    return {"exact_plane_orders":[2,3,5,7]}


def check_hopf_and_ame():
    g = Rational(1,1)/sqrt(5)
    vectors = [(2*g*cos(2*pi*j/5),2*g*sin(2*pi*j/5),g,0)
               for j in range(5)] + [(0,0,1,0)]
    controls=[]
    for x,y,z,w in vectors:
        a,b=x+I*y,z+I*w
        v=Matrix([[a,b],[-conjugate(b),conjugate(a)]])
        assert (v.H*v-eye(2)).applyfunc(simplify).is_zero_matrix
        assert (v*v.H/2-eye(2)/2).applyfunc(simplify).is_zero_matrix
        controls.append(v)
    for i,j in product(range(6),repeat=2):
        expect=1 if i==j else g if 5 in (i,j) or (i-j)%5 in (1,4) else -g
        v,w=controls[i],controls[j]
        assert simplify((v*w.H).trace()/2-expect)==0
    # The orthogonal Latin square construction gives all six two-coordinate marginals.
    rows=[(i,j,(i+j)%3,(i+2*j)%3) for i,j in product(range(3),repeat=2)]
    for a,b in combinations(range(4),2):
        assert Counter((row[a],row[b]) for row in rows)==Counter(product(range(3),repeat=2))
    return {"hopf_gram_entries":36,"ame_3_pair_marginals":6}


if __name__=="__main__":
    print(json.dumps({**check_thermal(),**check_stars(),**check_planes(),**check_hopf_and_ame()},indent=2))
