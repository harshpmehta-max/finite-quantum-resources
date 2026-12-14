"""Finite checks for the new Sustain examples.

Pauli calculations use floating-point matrices and are fixture checks, not a
replacement for the all-probability analytic proof. The signed-permutation,
beta-swap and common-shell records use exact symbolic/rational arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
import json
import numpy as np
import sympy as sp

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Z=np.diag([1,-1]).astype(complex)
SWAP=np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]],complex)
CX=np.block([[I,np.zeros((2,2))],[np.zeros((2,2)),X]])
CZ=np.diag([1,1,1,-1]).astype(complex)

def embedded(gate, wires, n=5):
    """Column-action matrix, first named wire most significant locally."""
    out=np.zeros((2**n,2**n),complex)
    for col in range(2**n):
        bits=[(col>>(n-1-i))&1 for i in range(n)]
        local=sum(bits[w]<<(len(wires)-1-j) for j,w in enumerate(wires))
        for target in range(2**len(wires)):
            b=bits.copy()
            for j,w in enumerate(wires): b[w]=(target>>(len(wires)-1-j))&1
            row=sum(v<<(n-1-j) for j,v in enumerate(b))
            out[row,col]+=gate[target,local]
    return out

def pauli_fixture(probs):
    p=np.array([[probs[0],probs[3]],[probs[1],probs[2]]],float)
    s=p[1].sum()
    rows=[p[j]/p[j].sum() if p[j].sum()>0 else np.array([1.,0.]) for j in (0,1)]
    c=np.sqrt([r[0] for r in rows]);d=np.sqrt([r[1] for r in rows])
    v=[np.array([[c[j],d[j]],[-d[j],c[j]]]) for j in (0,1)]
    programs=[np.array([1.,0.]), np.array([c[0]*c[1]-d[0]*d[1],d[0]*c[1]+c[0]*d[1]])]
    refresh=np.zeros((4,4),complex)
    for j,a,b in product((0,1),repeat=3): refresh[2*b+j,2*j+a]=v[j][b,a]
    pulse=np.sqrt(1-s)*np.eye(4)+1j*np.sqrt(s)*np.kron(X,X)
    # Global order S1,S2,B0,T1,T2. Round 1 uses S1, round 2 S2.
    operations=[(CX,(2,0)),(SWAP,(2,3)),(CZ,(2,0)),(SWAP,(3,4)),
                (pulse,(1,2)),(refresh,(2,3)),(CZ,(2,1))]
    U=np.eye(32,dtype=complex)
    for gate,wires in operations: U=embedded(gate,wires)@U
    unity=float(np.linalg.norm(U.conj().T@U-np.eye(32),ord=2))
    assert unity<2e-14
    J=np.zeros((16,16),complex)
    for a,m in product((0,1),repeat=2):
        bath=np.kron(np.kron(I[:,a],I[:,m]),programs[m])
        W=U@np.kron(np.eye(4),bath[:,None])
        for b in range(8):
            K=W.reshape(4,8,4)[:,b,:]
            vec=K.reshape(-1)
            J+=p[a,m]*np.outer(vec,vec.conj())/4
    target=np.zeros_like(J)
    for a,b,c0,d0 in product((0,1),repeat=4):
        K=np.kron(np.linalg.matrix_power(Z,b)@np.linalg.matrix_power(X,a),
                  np.linalg.matrix_power(Z,d0)@np.linalg.matrix_power(X,c0))
        vec=K.reshape(-1)
        target+=p[a,b]*p[c0,d0]*np.outer(vec,vec.conj())/4
    err=float(np.max(abs(J-target)))
    assert err<2e-14
    return dict(probabilities_I_X_Y_Z=list(probs),max_process_choi_entry_error=err,
                unitary_operator_residual=unity)

def signed_permutation():
    e=lambda i,j:sp.eye(3)[:,i]*sp.eye(3)[j,:]
    raw=[e(0,0)-e(2,2), e(1,0), e(0,1), e(2,1)+e(1,2)]
    U=sp.BlockMatrix([[raw[0],raw[1]],[raw[2],raw[3]]]).as_explicit()
    assert U.T*U==sp.eye(6)
    comparator=[v/sp.sqrt(2) for v in raw]
    target=[(e(0,0)-e(2,2))/sp.sqrt(2),(e(1,0)+e(2,1))/sp.sqrt(2),
            (e(0,1)+e(1,2))/sp.sqrt(2)]
    channel=lambda ks,A:sum((k*A*k.H for k in ks),sp.zeros(3))
    for i,j in product(range(3),repeat=2):
        assert channel(comparator,e(j,j))[i,i]==channel(target,e(j,j))[i,i]
        assert channel(comparator,e(i,j))[i,j]==channel(target,e(i,j))[i,j]
    vec=lambda k:sp.Matrix(list(k))
    J=sum((vec(k)*vec(k).H for k in comparator),sp.zeros(9))/3
    P=sum((vec(k)*vec(k).H/(vec(k).H*vec(k))[0] for k in target),sp.zeros(9))
    leakage=sp.simplify(sp.trace((sp.eye(9)-P)*J))
    assert leakage==sp.Rational(1,3)
    assert channel(comparator,e(0,1))[1,2]==0
    assert channel(target,e(0,1))[1,2]==sp.Rational(1,2)
    assert channel(comparator,e(1,2))[0,1]==0
    assert channel(target,e(1,2))[0,1]==sp.Rational(1,2)
    return dict(arithmetic='Exact SymPy rational/surd matrices',joint_dimension=6,
                bath_dimension=2,unitary=True,populations_equal=True,retained_coherences_equal=True,
                support_leakage=str(leakage),target_transfer='1/2',comparator_transfer='0')

def beta_swap():
    records=[]
    for z in (F(1,2),F(1,3),F(2,3)):
        for s in range(2,10):
            weights=[z**j/sum(z**i for i in range(s)) for j in range(s)]
            def destination(x,j):
                if x==0 and j>0:return 1,j-1
                if x==1 and j<s-1:return 0,j+1
                return x,j
            assert len({destination(x,j) for x in (0,1) for j in range(s)})==2*s
            table=[[F(0),F(0)],[F(0),F(0)]]
            for j in range(s):
                assert destination(0,j)[1]!=destination(1,j)[1]
                for x in (0,1): table[destination(x,j)[0]][x]+=weights[j]
            es=(1-z)*z**(s-1)/(1-z**s)
            target=[[1-z,F(1)],[z,F(0)]]
            errors=[sum(abs(table[y][x]-target[y][x]) for y in (0,1))/2 for x in (0,1)]
            assert errors==[z*es,es]
            records.append(dict(z=str(z),dimension=s,exact_half_diamond_error=str(es)))
    return dict(arithmetic='Exact rational permutation/channel calculations',fixtures=records)

def common_shell():
    scores=[]
    for h in range(8):
        chsh=F(0)
        for s,r in product((0,1),repeat=2):
            if h not in (0,7):
                distribution={(a,b):F(int((a^b)==s*r),2) for a,b in product((0,1),repeat=2)}
            else:
                probs=lambda setting:([F(1),F(0)] if setting==0 else [F(1,2)]*2) if h==0 else ([F(1,2)]*2 if setting==0 else [F(0),F(1)])
                pa,pb=probs(s),probs(r)
                distribution={(a,b):pa[a]*pb[b] for a,b in product((0,1),repeat=2)}
            assert sum(distribution.values())==1
            for (a,b),p in distribution.items():
                if p: assert 0<=h-a+s<=7 and 0<=h+r-b<=7
            corr=sum(((-1)**(a+b))*p for (a,b),p in distribution.items())
            chsh+=((-1)**(s*r))*corr
        scores.append(chsh)
    assert scores==[F(1)]+[F(4)]*6+[F(-1)]
    assert sum(scores)/8==3
    return dict(arithmetic='Exact rational conditional tables',shell_scores=list(map(str,scores)),
                average_score='3',physical_upper='2*sqrt(2)',
                interpretation='Nonphysical comparison table, not a realizable CHSH violation')

if __name__=='__main__':
    fixtures=[(1.,0.,0.,0.),(0.,1.,0.,0.),(0.,0.,1.,0.),(0.,0.,0.,1.),
              (.5,.25,.25,0.),(.5,.3,.15,.05),(.25,.25,.25,.25),
              (.7,0.,0.,.3),(0.,.7,.3,0.),(.625,.125,.125,.125)]
    result=dict(pauli_two_use=[pauli_fixture(p) for p in fixtures],
                signed_permutation=signed_permutation(),beta_swap=beta_swap(),common_shell=common_shell())
    Path(__file__).with_name('revision_examples_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(dict(pauli_fixtures=len(fixtures),
                         pauli_max_error=max(x['max_process_choi_entry_error'] for x in result['pauli_two_use']),
                         signed_permutation=result['signed_permutation'],
                         beta_swap_fixtures=len(result['beta_swap']['fixtures']),
                         common_shell=result['common_shell']),indent=2))
