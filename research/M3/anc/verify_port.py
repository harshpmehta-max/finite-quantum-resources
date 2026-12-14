"""Exact seven-qubit, two-round process Choi replay. Requires SymPy."""
from itertools import product
from collections import defaultdict
import json
import sympy as sp

bits = (0, 1)
labels = ((0,0), (1,0), (1,1), (0,1))  # I, X, ZX (same channel as Y), Z
words = list(product(labels, repeat=2))
R = sp.Rational
I = sp.I


def map_state(state, operation):
    out = defaultdict(lambda: sp.S.Zero)
    for key, coeff in state.items():
        for new, a in operation(list(key)):
            out[tuple(new)] += coeff*a
    return {key:sp.expand(val) for key,val in out.items() if val!=0}


def sw(i,j):
    def op(v):
        v[i],v[j] = v[j],v[i]
        yield v,sp.S.One
    return op


def controlled_p(target,kind):
    def op(v):
        if kind == 'X':
            v[target] ^= v[4]
            yield v,sp.S.One
        else:
            yield v,(-1)**(v[target]*v[4])
    return op


def test(p):
    wt = dict(zip(labels,p))
    s = wt[1,0]+wt[1,1]
    c = [sp.sqrt(wt[j,0]/(s if j else 1-s)) for j in bits]
    d = [sp.sqrt(1-cj**2) for cj in c]
    programs = [(sp.S.One,sp.S.Zero),
                (c[0]*c[1]-d[0]*d[1], c[0]*d[1]+d[0]*c[1])]
    V = [sp.Matrix([[c[j], d[j]],[-d[j],c[j]]]) for j in bits]
    U = sp.zeros(4)
    for j,n,b in product(bits,repeat=3):
        U[2*b+j,2*j+n]=V[j][b,n]
    assert sp.simplify(U.H*U)==sp.eye(4)
    realigned = sp.Matrix(4,4, lambda i,k:U[2*(i//2)+(k//2),2*(i%2)+(k%2)])
    assert realigned.rank()==4
    def xx(v):
        yield v.copy(),sp.sqrt(1-s)
        v[3] ^= 1
        v[4] ^= 1
        yield v,I*sp.sqrt(s)
    def refresh(v):
        # The adjacent token at physical location 5 now contains u_m.
        j,n = v[4],v[5]
        for b in bits:
            vv=v.copy()
            vv[4],vv[5]=b,j
            yield vv,V[j][b,n]
    matrix=sp.zeros(16)
    for (e1,m), w in wt.items():
        if not w:
            continue
        # Three-qubit mixture; no inaccessible purification is simulated.
        state={(a,a,b,b,e1,m,i):amp/2 for a,b in product(bits,repeat=2)
               for i,amp in enumerate(programs[m]) if amp!=0}
        for step in (controlled_p(1,'X'),sw(4,5),controlled_p(1,'Z'),
                     sw(5,6),xx,refresh,controlled_p(3,'Z')):
            state=map_state(state,step)
        vec=sp.zeros(16,8)
        for (a,s1,b,s2,port,t1,t2),amp in state.items():
            for z1,z2 in product(bits,repeat=2):
                ix=words.index(((s1^a,z1),(s2^b,z2)))
                # Bell bra for (I x Z^z X^x)|Omega> on each pair.
                vec[ix,4*port+2*t1+t2]+=(-1)**(s1*z1+s2*z2)*amp/2
        vec=vec.applyfunc(sp.simplify)
        matrix+=w*vec*vec.H
        conditional=sp.diag(*[wt[p2] if p1==(e1,m) else 0 for p1,p2 in words])
        assert (vec*vec.H-conditional).applyfunc(sp.simplify)==sp.zeros(16)
    target=sp.diag(*[wt[p1]*wt[p2] for p1,p2 in words])
    assert (matrix-target).applyfunc(sp.simplify)==sp.zeros(16)
    return {"input_p":list(map(str,p)), "second_round_X_probability":str(s),
            "c":list(map(str,c)), "d":list(map(str,d)), "u1":list(map(str,programs[1])),
            "second_refresh_operator_Schmidt_rank":4,
            "exact_process_Choi_diagonal_in_Pauli_Bell_order":list(map(str,target.diagonal())),
            "exact_process_Choi_matrix_dimension":16,"maximum_residual":"0",
            "conditioned_process_residual_each_positive_initial_branch":"0",
            "attempted_three_round_continuation_cross_term_sum_abs_conditioned_e2_1":
            str(sp.simplify(c[1]*d[1]*sp.sqrt(s*(1-s))))}


if __name__=="__main__":
    out={"basis":"A1,S1,A2,S2,B0,T1,T2; two normalized Bell inputs",
         "round1_layers":["CX(B0,S1)","SWAP(B0,T1)","CZ(B0,S1) concurrent SWAP(T1,T2)"],
         "round2_layers":["exp(i theta X_S2 X_B0)","controlled-V then SWAP as a single U(4) on B0,T1","CZ(B0,S2)"],
         "arithmetic":"exact SymPy rational, real radicals and i",
         "sympy":sp.__version__,"witnesses":[test(p) for p in
         [(R(1,2),R(1,4),R(1,4),R(0)),(R(1,2),R(3,10),R(3,20),R(1,20))]]}
    print(json.dumps(out,indent=2))

