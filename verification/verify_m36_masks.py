"""Exact symbolic check of the 36-level target used in Verify and Sustain.

Normal forms in the twisted Z^9 crossed product encode all powers of the
irrational phase symbolically. This verifies the eighteen unitary blocks,
sixteen trace labels, normalization-defect linear system, seed coverage,
and rank of the alternating form. It does not verify the asymptotic finite
Weyl approximation or the stability constants.
"""
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path
import sympy as sp

N=9
B=[[0]*N for _ in range(N)]
for i in range(N):
    B[i][(i+1)%N]=1
    B[(i+1)%N][i]=-1

def base_product(x,p,y,q):
    c=sum(B[j][i]*x[j]*y[i] for i in range(N) for j in range(i+1,N))
    return tuple(a+b for a,b in zip(x,y)),p+q+c

def automorphism(x,p,s):
    step=1 if s>=0 else -1
    for _ in range(abs(s)):
        y=(0,)*N
        q=p
        for i,a in enumerate(x):
            v=[0]*N
            v[(i+step)%N]=a
            phase=a if step==1 and i==8 else (-a if step==-1 and i==0 else 0)
            y,q=base_product(y,q,tuple(v),phase)
        x,p=y,q
    return x,p

@dataclass(frozen=True)
class Word:
    x: tuple=(0,)*N
    s: int=0
    p: int=0
    sign: int=1
    def __mul__(self,other):
        y,q=automorphism(other.x,other.p,self.s)
        z,r=base_product(self.x,self.p,y,q)
        return Word(z,self.s+other.s,r,self.sign*other.sign)
    def star(self):
        invx=tuple(-a for a in self.x)
        _,c=base_product(self.x,self.p,invx,0)
        z,r=automorphism(invx,-c,-self.s)
        return Word(z,-self.s,r,self.sign)
    def scalar(self,phase=0,sign=1):
        return Word(self.x,self.s,self.p+phase,self.sign*sign)
    def label(self):
        return self.x,self.s
    def term(self):
        return self.x,self.s,self.p

I=Word()
T=Word(s=1)
w=[]
for i in range(N):
    x=[0]*N
    x[i]=1
    w.append(Word(tuple(x)))

def relation_block(a,d,b,c):
    assert a*d==b*c
    return [[a,b],[d.star(),c.star().scalar(sign=-1)]]

blocks=[]
for i in range(N):
    if i%2==0:
        blocks.append(relation_block(T,w[i],w[(i+1)%N].scalar(phase=int(i==8)),T))
    else:
        blocks.append(relation_block(T.star(),w[i+1],w[i],T.star()))
seeds=[(0,1),(1,3),(0,3),(0,4)]
for i,j in seeds:
    blocks.append(relation_block(w[i],w[j],w[j].scalar(phase=B[i][j]),w[i]))
for v in (T,w[0],w[1],w[3],w[4]):
    blocks.append([[v,I],[I,v.star().scalar(sign=-1)]])

for block in blocks:
    for side in ('row','column'):
        for i in range(2):
            for j in range(2):
                terms=Counter()
                for k in range(2):
                    term=block[i][k]*block[j][k].star() if side=='row' else block[k][i].star()*block[k][j]
                    terms[term.term()]+=term.sign
                terms={a:b for a,b in terms.items() if b}
                assert terms==({I.term():2} if i==j else {}),(side,i,j,terms)

labels=sorted({v.label() for b in blocks for row in b for v in row})
assert len(blocks)==18 and len(labels)==16
label_index={v:i for i,v in enumerate(labels)}
counts=Counter(v.label() for b in blocks for row in b for v in row)
defect_rows=[]
for b in blocks:
    for row in b:
        r=[0]*len(labels)
        for v in row:
            r[label_index[v.label()]]+=1
        defect_rows.append(r)
defect_rank=sp.Matrix(defect_rows).rank()
assert defect_rank==16
covered={tuple(sorted(((i+t)%N,(j+t)%N))) for i,j in seeds for t in range(N)}
assert len(covered)==N*(N-1)//2
amat=sp.Matrix([B[i]+[-1] for i in range(N)]+[[1]*N+[0]])
assert amat.rank()==10
result=dict(status='PASS',unitary_blocks=len(blocks),system_dimension=2*len(blocks),
            distinct_trace_labels=len(labels),nonempty_disjoint_masks=True,
            row_defect_system_rank=defect_rank,seed_pairs_covered=len(covered),
            alternating_form_rank=amat.rank(),alternating_form_determinant=int(amat.det()),
            label_slot_counts=sorted(counts.values()),
            scope='Exact structural certificate only; does not verify asymptotic approximation or stability constants')
Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
